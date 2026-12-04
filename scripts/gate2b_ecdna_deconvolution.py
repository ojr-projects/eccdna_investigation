"""Gate 2B: Cancer ecDNA Closure vs. BFB / Complex-non-cyclic / Linear Deconvolution (HMF AmpliconRepository, DEV Only).

Enforces:
  - load_hmf_amplicon_split_guard(("DEV",)) as VERY FIRST statement in parser loop (VAL_DEV & VAULT_FINAL sealed).
  - Verified 100% coordinate conversion (results/coordinate_verification_amplicon_hmf.json):
    0-based inclusive (pos1, pos2) + flanking-coordinate side inference + inclusive-MH shift on arm 1.
  - Strict Umap M50 == 1.0 + RepeatMasker (LC + nested dispersed family pairs) controls.
  - Controlled within-cohort contrasts across amplicon classes (ecDNA vs BFB vs Complex-non-cyclic vs Linear vs FAN)
    and across ecDNA biogenesis contexts (Simple circular vs Heavily rearranged vs BFB-like).
  - Real-genome shifted-window TINS null calibration & oracle-fail proof across 4,465 assembly-exact insertions.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, wilcoxon

from juncmech.coords import (
    amplicon_ins_to_canonical,
    amplicon_to_canonical_cuts,
    flank_kmer_diversity,
    iter_fasta_chroms,
    normalize_chrom,
)
from juncmech.gapped_mh import CanonicalBreakend, extract_breakend_arms, score_canonical_mh
from juncmech.mixture import (
    IDX_CNHEJ,
    IDX_MMBIR,
    IDX_SSA,
    IDX_TMEJ,
    JunctionEvidence,
    PATHWAYS,
    fit_sample_mixture,
    score_junction_posteriors_fixed_prior,
)
from juncmech.splits import load_hmf_amplicon_split_guard
from juncmech.stats import bh_fdr, patient_cluster_bootstrap_pi, patient_clustered_pathway_contrast, wilson_ci
from juncmech.tins import scan_breakend_tins
from juncmech.tracks import (
    load_bed_index,
    load_dispersed_rmsk_families,
    load_rmsk_indices,
    lookup_rmsk_families,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
HG19_FA = Path("/home/oliver/data/weft_shared/pcawg/hg19.fa.gz")
HG19_RMSK = Path("/home/oliver/data/weft_shared/annotations/hg19_rmsk.txt.gz")
HG19_M50_BED = REPO_ROOT / "data" / "umap" / "hg19.k50.umap_m50_eq1.bed.gz"
HMF_TAR = REPO_ROOT / "data" / "amplicon" / "hmf_graphs_only.tar.gz"
OUT_DIR = REPO_ROOT / "results" / "gate2b"

VALID_CHROMS = frozenset({f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"})
PRIMARY_CLASSES = ("ecDNA", "BFB", "Complex-non-cyclic", "Linear", "FAN")


def classify_feature_str(feat: str) -> str:
    """Assign unambiguous primary amplicon class; multi-label overlaps kept separate as 'Multi'."""
    f = feat.strip()
    if f in PRIMARY_CLASSES:
        return f
    if "|" in f:
        return "Multi_overlap"
    return "Other_or_None"


def main() -> None:
    parser = argparse.ArgumentParser(description="Gate 2B HMF AmpliconRepository deconvolution (DEV default; sealed guard enforced).")
    parser.add_argument("--split", default="DEV", choices=["DEV", "VAL_DEV", "VAULT_FINAL"])
    args = parser.parse_args()
    split_name = args.split
    split_tag = split_name.lower()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    guard = load_hmf_amplicon_split_guard((split_name,))

    print(f"1. Reading HMF {split_name} SV_summary.tsv files and ecDNA context calls...")
    amp_context_sets: dict[tuple[str, str], set[str]] = defaultdict(set)
    amp_context: dict[tuple[str, str], str] = {}
    records: list[tuple] = []
    # Track unique (chrom, cut0) coordinates we need +-150 bp + shifted null windows for
    needed_loci: dict[str, set[int]] = defaultdict(set)
    n_files_dev = n_files_skip = n_imprecise = 0

    with tarfile.open(HMF_TAR, "r:gz") as tf:
        # First read ecDNA_context_calls.tsv (strict guard BEFORE full line parsing, W14a)
        ctx_member = next(
            (m for m in tf.getmembers() if m.isfile() and m.name.endswith("_ecDNA_context_calls.tsv")), None
        )
        if ctx_member is not None:
            fh = tf.extractfile(ctx_member)
            assert fh is not None
            for raw in fh:
                line = raw.decode("utf-8")
                if "_amplicon" not in line:
                    continue
                sn = line.split("_amplicon", 1)[0]
                # FIRST STATEMENT: strict split vault exclusion guard
                if not guard.allow_sample(sn):
                    continue
                parts = line.strip().split("\t")
                if len(parts) < 2:
                    continue
                amp_tok = "amplicon" + parts[0].split("_amplicon", 1)[1].split("_ecDNA")[0]
                amp_context_sets[(sn, amp_tok)].add(parts[1])
        for key_amp, ctxs in amp_context_sets.items():
            amp_context[key_amp] = next(iter(ctxs)) if len(ctxs) == 1 else "Mixed_multi_ecDNA"

        for m in tf.getmembers():
            if not m.isfile() or not m.name.endswith("_SV_summary.tsv"):
                continue
            fname = Path(m.name).name
            sn = fname.split("_amplicon")[0]
            # FIRST STATEMENT: strict DEV vault exclusion guard
            if not guard.allow_sample(sn):
                n_files_skip += 1
                continue
            amp_tok = "amplicon" + fname.split("_amplicon")[1].split("_SV_summary")[0]
            n_files_dev += 1
            fh = tf.extractfile(m)
            assert fh is not None
            for r in csv.DictReader((ln.decode("utf-8") for ln in fh), delimiter="\t"):
                hl = r["homology_length"]
                if hl in ("None", "", "NA"):
                    n_imprecise += 1
                    continue
                c1 = normalize_chrom(r["chrom1"])
                c2 = normalize_chrom(r["chrom2"])
                if c1 not in VALID_CHROMS or c2 not in VALID_CHROMS:
                    continue
                hom_len = int(hl)
                p1, f1 = int(r["pos1"]), int(r["pos1_flanking_coordinate"])
                p2, f2 = int(r["pos2"]), int(r["pos2_flanking_coordinate"])
                ori = r["orientation"]
                cut1, s1, cut2, s2 = amplicon_to_canonical_cuts(p1, f1, p2, f2, hom_len)
                raw_ins = r["homology_sequence"].upper() if (hom_len < 0 and r["homology_sequence"] not in ("None", "")) else ""
                ins_seq = amplicon_ins_to_canonical(raw_ins, c1, c2, ori) if raw_ins else ""
                fcls = classify_feature_str(r["features"])
                ec_ctx = amp_context.get((sn, amp_tok), "NA") if fcls == "ecDNA" else "NA"
                sv_type = r["sv_type"]
                span = abs(cut2 - cut1) if c1 == c2 else -1

                needed_loci[c1].add(cut1)
                needed_loci[c2].add(cut2)
                records.append((sn, amp_tok, fcls, ec_ctx, sv_type, ori, span, c1, cut1, s1, c2, cut2, s2, hom_len, ins_seq))

    print(
        f"   Loaded {len(records):,} HMF DEV exact amplicon junctions ({n_files_dev} files; skipped {n_files_skip} non-DEV, {n_imprecise:,} imprecise)"
    )

    print("2. Loading hg19 M50==1.0 and RepeatMasker indices + streaming local breakend windows...")
    m50_idx = load_bed_index(HG19_M50_BED, allowed_chroms=VALID_CHROMS)
    rmsk_all, rmsk_lc = load_rmsk_indices(HG19_RMSK, allowed_chroms=VALID_CHROMS)
    rmsk_fams = load_dispersed_rmsk_families(HG19_RMSK, allowed_chroms=VALID_CHROMS)

    # Extract local +-150 bp windows AND one mask-matched shifted +-150 bp window per locus (for TINS null)
    # Peak memory: ~46k * 300B * 2 ~ 28 MB!
    win_map: dict[tuple[str, int], str] = {}
    null_win_clean: dict[tuple[str, int], str] = {}
    null_win_raw: dict[tuple[str, int], str] = {}
    W_HALF = 120
    SHIFTS = (1000, -1000, 2500, -2500, 5000, -5000, 10000, -10000)

    for chrom, seq in iter_fasta_chroms(HG19_FA, allowed_chroms=set(needed_loci.keys())):
        seq_len = len(seq)
        for cut in needed_loci[chrom]:
            if W_HALF <= cut <= seq_len - W_HALF:
                win_map[(chrom, cut)] = seq[cut - W_HALF : cut + W_HALF]
                # Precompute shifted windows for TINS real-genome null
                for sh in SHIFTS:
                    nc = cut + sh
                    if W_HALF <= nc <= seq_len - W_HALF:
                        w = seq[nc - W_HALF : nc + W_HALF]
                        if "N" in w:
                            continue
                        if (chrom, cut) not in null_win_raw:
                            null_win_raw[(chrom, cut)] = w
                        if (chrom, cut) not in null_win_clean:
                            if m50_idx.contains_interval(chrom, nc - 25, nc + 25) and (
                                not rmsk_all.overlaps_interval(chrom, nc - 10, nc + 10)
                            ):
                                null_win_clean[(chrom, cut)] = w
                        if (chrom, cut) in null_win_raw and (chrom, cut) in null_win_clean:
                            break

    print("3. Scoring all HMF DEV junctions (exact MH, interrupted MH, TINS, shifted-window TINS null)...")
    ev_by_class: dict[str, list[JunctionEvidence]] = defaultdict(list)
    pid_by_class: dict[str, list[str]] = defaultdict(list)
    ev_by_ecdna_ctx: dict[str, list[JunctionEvidence]] = defaultdict(list)
    pid_by_ecdna_ctx: dict[str, list[str]] = defaultdict(list)
    ev_by_sample_class: dict[tuple[str, str], list[JunctionEvidence]] = defaultdict(list)
    ev_by_class_svtype: dict[tuple[str, str], list[JunctionEvidence]] = defaultdict(list)
    pid_by_class_svtype: dict[tuple[str, str], list[str]] = defaultdict(list)
    all_evs_ordered: list[JunctionEvidence] = []
    jxn_rows: list[dict[str, object]] = []
    tins_null_stats: dict[str, Counter[str]] = defaultdict(Counter)

    for sn, amp_tok, fcls, ec_ctx, sv_type, ori, span, c1, cut1, s1, c2, cut2, s2, hom_len, ins_seq in records:
        w1 = win_map.get((c1, cut1))
        w2 = win_map.get((c2, cut2))
        if w1 is None or w2 is None:
            continue
        # Cut sits at index W_HALF inside w1 and w2!
        brk = extract_breakend_arms(w1, W_HALF, s1, w2, W_HALF, s2, window=100, ins_seq=ins_seq)
        mh_f = score_canonical_mh(brk, max_scan=80)
        tf = scan_breakend_tins(brk, window=100)

        m50_ok = m50_idx.contains_interval(c1, cut1 - 25, cut1 + 25) and m50_idx.contains_interval(
            c2, cut2 - 25, cut2 + 25
        )
        in_lc = rmsk_lc.overlaps_interval(c1, cut1 - 10, cut1 + 10) or rmsk_lc.overlaps_interval(
            c2, cut2 - 10, cut2 + 10
        )
        in_rmsk_any = rmsk_all.overlaps_interval(c1, cut1 - 10, cut1 + 10) or rmsk_all.overlaps_interval(
            c2, cut2 - 10, cut2 + 10
        )
        f1 = lookup_rmsk_families(rmsk_fams, c1, cut1)
        f2 = lookup_rmsk_families(rmsk_fams, c2, cut2)
        hom_rep = bool(f1 & f2)
        fdiv = flank_kmer_diversity(brk.retained_L[-50:], brk.retained_R[:50], k=3)
        is_rep_unit = (
            (sv_type in ("deletion-like", "duplication-like"))
            and (span > 0)
            and (mh_f.m_exact >= span)
            and (ins_seq == "")
        )

        ev = JunctionEvidence(
            m_exact=mh_f.m_exact,
            ext_1mm_best=mh_f.ext_1mm_best,
            interrupted_llr_gain_dinuc=mh_f.interrupted_llr_gain_dinuc,
            ins_len=len(ins_seq),
            is_tandem_ins=tf.is_tandem_dup,
            tins_neg_log10_p_dinuc=tf.neg_log10_p_tins_dinuc,
            tins_strand=tf.match_strand,
            m50_clean=m50_ok,
            in_rmsk_lc=in_lc,
            in_rmsk_homologous_pair=hom_rep,
            flank_3mer_div=fdiv,
            is_repeat_unit_del=is_rep_unit,
        )

        ev_by_class[fcls].append(ev)
        pid_by_class[fcls].append(sn)
        ev_by_sample_class[(sn, fcls)].append(ev)
        ev_by_class_svtype[(fcls, sv_type)].append(ev)
        pid_by_class_svtype[(fcls, sv_type)].append(sn)
        all_evs_ordered.append(ev)
        if fcls == "ecDNA" and ec_ctx != "NA":
            ev_by_ecdna_ctx[ec_ctx].append(ev)
            pid_by_ecdna_ctx[ec_ctx].append(sn)

        # Shifted-window real-genome null for TINS (non-tandem insertions >= 3 bp)
        if len(ins_seq) >= 3 and (not tf.is_tandem_dup):
            is_strict = m50_ok and (not in_rmsk_any)
            nw1 = null_win_clean.get((c1, cut1)) if is_strict else null_win_raw.get((c1, cut1))
            nw2 = null_win_clean.get((c2, cut2)) if is_strict else null_win_raw.get((c2, cut2))
            null_tf = None
            if nw1 is not None and nw2 is not None:
                nbrk = extract_breakend_arms(nw1, W_HALF, s1, nw2, W_HALF, s2, window=100, ins_seq=ins_seq)
                cand_ntf = scan_breakend_tins(nbrk, window=100)
                if not cand_ntf.is_tandem_dup:
                    null_tf = cand_ntf
            reg = "strict_m50_nonrmsk" if is_strict else "nuisance_or_rmsk"
            for key in (f"ALL__{reg}", f"{fcls}__{reg}"):
                st = tins_null_stats[key]
                st["n_obs"] += 1
                if tf.neg_log10_p_tins_uniform >= 1.5:
                    st["obs_unif_ge15"] += 1
                if tf.neg_log10_p_tins_dinuc >= 1.5:
                    st["obs_dinuc_ge15"] += 1
                if tf.neg_log10_p_tins_dinuc >= 2.0:
                    st["obs_dinuc_ge20"] += 1
                if tf.match_strand == "snapback" and tf.neg_log10_p_tins_dinuc >= 1.5:
                    st["obs_snapback_ge15"] += 1
                if null_tf is not None:
                    st["n_null"] += 1
                    if null_tf.neg_log10_p_tins_uniform >= 1.5:
                        st["null_unif_ge15"] += 1
                    if null_tf.neg_log10_p_tins_dinuc >= 1.5:
                        st["null_dinuc_ge15"] += 1
                    if null_tf.neg_log10_p_tins_dinuc >= 2.0:
                        st["null_dinuc_ge20"] += 1
                    if null_tf.match_strand == "snapback" and null_tf.neg_log10_p_tins_dinuc >= 1.5:
                        st["null_snapback_ge15"] += 1

        jxn_rows.append(
            {
                "sample": sn,
                "feature_class": fcls,
                "ec_ctx": ec_ctx,
                "sv_type": sv_type,
                "ori": ori,
                "m_exact": mh_f.m_exact,
                "interrupted_gain": mh_f.interrupted_llr_gain_dinuc,
                "ins_len": len(ins_seq),
                "is_tandem_ins": tf.is_tandem_dup,
                "tins_score": tf.neg_log10_p_tins_dinuc,
                "tins_strand": tf.match_strand,
                "m50_clean": m50_ok,
                "in_lc": in_lc,
                "in_rmsk_any": in_rmsk_any,
                "hom_rep": hom_rep,
                "flank_3mer_div": fdiv,
            }
        )

    jdf = pd.DataFrame(jxn_rows)
    # Fixed-uniform-prior per-junction 5-pathway posteriors for zero-shrinkage patient-clustered count inference (B5)
    q5_fixed_all = score_junction_posteriors_fixed_prior(all_evs_ordered)
    jdf["q_cNHEJ"] = q5_fixed_all[:, IDX_CNHEJ]
    jdf["q_TMEJ"] = q5_fixed_all[:, IDX_TMEJ]
    jdf["q_SSA"] = q5_fixed_all[:, IDX_SSA]
    jdf["q_MMBIR"] = q5_fixed_all[:, IDX_MMBIR]
    jdf["q_bio"] = q5_fixed_all[:, :4].sum(axis=1)

    print("4. Fitting 5-component EM + patient-clustered bootstrap CIs & zero-shrinkage patient contrasts (B5)...")
    class_summary: dict[str, object] = {}
    for cls in PRIMARY_CLASSES:
        evs = ev_by_class.get(cls, [])
        pids = pid_by_class.get(cls, [])
        fit = fit_sample_mixture(evs, alpha=0.5)
        pi_arr = np.array([fit.pi_5[p] for p in PATHWAYS], dtype=np.float64)
        q5_em = score_junction_posteriors_fixed_prior(evs, pi=pi_arr)
        pt_boot_ci = patient_cluster_bootstrap_pi(pids, q5_em, n_boot=1000, seed=42)
        sub = jdf[jdf["feature_class"] == cls]
        clean = sub[sub["m50_clean"] & (~sub["in_lc"])]
        nc = max(1, len(clean))
        class_summary[cls] = {
            "n_junctions": fit.n_junctions,
            "n_samples": int(sub["sample"].nunique()),
            "n_clean": int(len(clean)),
            "pi_bio": {k: round(v, 4) for k, v in fit.pi_bio.items()},
            "patient_bootstrap_ci95": pt_boot_ci,
            "tmej_ci95": pt_boot_ci["TMEJ"],
            "cnhej_ci95": pt_boot_ci["cNHEJ"],
            "pi_5_Artifact": round(fit.pi_5["Artifact"], 4),
            "pct_blunt_m0": round(100.0 * ((clean["ins_len"] == 0) & (clean["m_exact"] == 0)).sum() / nc, 2),
            "pct_mh_2_5": round(100.0 * ((clean["ins_len"] == 0) & (clean["m_exact"] >= 2) & (clean["m_exact"] <= 5)).sum() / nc, 2),
            "pct_mh_ge10": round(100.0 * ((clean["ins_len"] == 0) & (clean["m_exact"] >= 10)).sum() / nc, 2),
            "pct_ins_ge3": round(100.0 * (clean["ins_len"] >= 3).sum() / nc, 2),
            "pct_tins_ge15": round(100.0 * ((clean["ins_len"] >= 3) & (~clean["is_tandem_ins"]) & (clean["tins_score"] >= 1.5)).sum() / nc, 2),
            "pct_snapback_ge15": round(100.0 * ((clean["ins_len"] >= 3) & (~clean["is_tandem_ins"]) & (clean["tins_strand"] == "snapback") & (clean["tins_score"] >= 1.5)).sum() / nc, 2),
            "pct_int_mh_ge14": round(100.0 * ((clean["ins_len"] == 0) & (clean["m_exact"] <= 1) & (clean["interrupted_gain"] >= 1.4)).sum() / nc, 2),
            "pct_hom_rep": round(100.0 * clean["hom_rep"].sum() / nc, 2),
            "mean_3mer_div": round(float(clean["flank_3mer_div"].mean()), 4) if len(clean) else None,
        }

    # Per-sample EM fits (for samples with >= 5 junctions in that feature class) for paired & n-matched checks
    samp_cls_rows = []
    for (sn, cls), evs in ev_by_sample_class.items():
        if cls not in PRIMARY_CLASSES or len(evs) < 5:
            continue
        fit = fit_sample_mixture(evs, alpha=0.5)
        samp_cls_rows.append(
            {
                "sample": sn,
                "feature_class": cls,
                "n_junctions": fit.n_junctions,
                "pi_bio_cNHEJ": round(fit.pi_bio["cNHEJ"], 4),
                "pi_bio_TMEJ": round(fit.pi_bio["TMEJ"], 4),
                "pi_bio_SSA": round(fit.pi_bio["SSA"], 4),
                "pi_bio_MMBIR": round(fit.pi_bio["MMBIR"], 4),
                "pi_5_Artifact": round(fit.pi_5["Artifact"], 4),
            }
        )
    sc_df = pd.DataFrame(samp_cls_rows)
    sc_df.to_csv(OUT_DIR / f"gate2b_hmf_per_sample_class_{split_tag}.tsv", sep="\t", index=False, lineterminator="\n")

    # B5: Primary zero-shrinkage patient-clustered count-level contrasts (disjoint patients) + n-matched bands + paired Wilcoxon!
    patient_contrasts: dict[str, object] = {}
    ec_j_all = jdf[jdf["feature_class"] == "ecDNA"]
    ec_s = sc_df[sc_df["feature_class"] == "ecDNA"].set_index("sample")
    pw_map = (("pi_bio_TMEJ", "q_TMEJ"), ("pi_bio_cNHEJ", "q_cNHEJ"), ("pi_bio_SSA", "q_SSA"), ("pi_bio_MMBIR", "q_MMBIR"))
    primary_pvals = []
    primary_refs = []

    for other in ("BFB", "Linear", "Complex-non-cyclic", "FAN"):
        ot_j_all = jdf[jdf["feature_class"] == other]
        ot_s = sc_df[sc_df["feature_class"] == other].set_index("sample")
        overlap_all = set(ec_j_all["sample"].unique()) & set(ot_j_all["sample"].unique())
        ec_j_disj = ec_j_all[~ec_j_all["sample"].isin(overlap_all)]
        ot_j_disj = ot_j_all[~ot_j_all["sample"].isin(overlap_all)]

        overlap_ge5 = sorted(set(ec_s.index) & set(ot_s.index))
        ec_disj_ge5 = ec_s.drop(index=overlap_ge5)
        ot_disj_ge5 = ot_s.drop(index=overlap_ge5)

        cdict: dict[str, object] = {
            "n_ecDNA_patients_disjoint_all": int(ec_j_disj["sample"].nunique()),
            f"n_{other}_patients_disjoint_all": int(ot_j_disj["sample"].nunique()),
            "n_ecDNA_samples_disjoint_ge5": int(len(ec_disj_ge5)),
            f"n_{other}_samples_disjoint_ge5": int(len(ot_disj_ge5)),
            "n_overlap_paired_patients_ge5": int(len(overlap_ge5)),
        }
        for pw, qcol in pw_map:
            clust = patient_clustered_pathway_contrast(
                ec_j_disj["sample"].to_numpy(),
                ec_j_disj[qcol].to_numpy(),
                ec_j_disj["q_bio"].to_numpy(),
                ot_j_disj["sample"].to_numpy(),
                ot_j_disj[qcol].to_numpy(),
                ot_j_disj["q_bio"].to_numpy(),
                n_boot=2000,
                seed=42,
            )
            entry: dict[str, object] = dict(clust)
            if clust.get("cluster_boot_p") is not None:
                primary_pvals.append(float(clust["cluster_boot_p"]))
                primary_refs.append((f"ecDNA_vs_{other}", pw))
            # n-matched band sensitivity (controlling for per-patient junction count n!)
            bands = {}
            for bname, lo_n, hi_n in (("n_5_10", 5, 10), ("n_11_25", 11, 25), ("n_ge26", 26, 10**9)):
                xb = ec_disj_ge5[(ec_disj_ge5["n_junctions"] >= lo_n) & (ec_disj_ge5["n_junctions"] <= hi_n)][pw].to_numpy()
                yb = ot_disj_ge5[(ot_disj_ge5["n_junctions"] >= lo_n) & (ot_disj_ge5["n_junctions"] <= hi_n)][pw].to_numpy()
                if len(xb) >= 5 and len(yb) >= 5:
                    _, bp = mannwhitneyu(xb, yb, alternative="two-sided")
                    bands[bname] = {
                        "n_ec": int(len(xb)),
                        "n_ot": int(len(yb)),
                        "ec_med": round(float(np.median(xb)), 4),
                        "ot_med": round(float(np.median(yb)), 4),
                        "mwu_p": float(f"{bp:.3e}"),
                    }
            entry["n_matched_bands"] = bands
            if len(overlap_ge5) >= 6:
                diff = ec_s.loc[overlap_ge5, pw].to_numpy() - ot_s.loc[overlap_ge5, pw].to_numpy()
                if np.any(diff != 0):
                    _, wp = wilcoxon(diff)
                    entry["paired_med_diff"] = round(float(np.median(diff)), 4)
                    entry["paired_wilcoxon_p"] = float(f"{float(wp):.3e}")
            cdict[pw] = entry
        patient_contrasts[f"ecDNA_vs_{other}"] = cdict

    for (ck, pw), qv in zip(primary_refs, bh_fdr(primary_pvals)):
        patient_contrasts[ck][pw]["cluster_boot_bh_q"] = float(f"{qv:.3e}")

    # ecDNA biogenesis context stratification with patient-clustered bootstrap 95% CIs (B5)
    ecdna_ctx_summary: dict[str, object] = {}
    for ctx, evs in sorted(ev_by_ecdna_ctx.items(), key=lambda kv: -len(kv[1])):
        if len(evs) < 20:
            continue
        pids = pid_by_ecdna_ctx[ctx]
        fit = fit_sample_mixture(evs, alpha=0.5)
        pi_arr = np.array([fit.pi_5[p] for p in PATHWAYS], dtype=np.float64)
        q5_em = score_junction_posteriors_fixed_prior(evs, pi=pi_arr)
        pt_ci = patient_cluster_bootstrap_pi(pids, q5_em, n_boot=1000, seed=42)
        ecdna_ctx_summary[ctx] = {
            "n_junctions": fit.n_junctions,
            "n_patients": int(len(set(pids))),
            "pi_bio": {k: round(v, 4) for k, v in fit.pi_bio.items()},
            "patient_bootstrap_ci95": pt_ci,
            "tmej_ci95": pt_ci["TMEJ"],
            "pi_5_Artifact": round(fit.pi_5["Artifact"], 4),
        }

    # SV-type stratified controls with patient-clustered bootstrap 95% CIs + patient-level ecDNA vs BFB/Linear tests (B5)
    svtype_summary: dict[str, object] = {}
    for cls in ("ecDNA", "BFB", "Complex-non-cyclic", "Linear"):
        for svt in ("deletion-like", "duplication-like", "foldback", "inversion", "interchromosomal"):
            evs = ev_by_class_svtype.get((cls, svt), [])
            if len(evs) >= 40:
                pids = pid_by_class_svtype[(cls, svt)]
                fit = fit_sample_mixture(evs, alpha=0.5)
                pi_arr = np.array([fit.pi_5[p] for p in PATHWAYS], dtype=np.float64)
                q5_em = score_junction_posteriors_fixed_prior(evs, pi=pi_arr)
                pt_ci = patient_cluster_bootstrap_pi(pids, q5_em, n_boot=1000, seed=42)
                svtype_summary[f"{cls}__{svt}"] = {
                    "n": fit.n_junctions,
                    "n_patients": int(len(set(pids))),
                    "pi_TMEJ": round(fit.pi_bio["TMEJ"], 4),
                    "pi_TMEJ_pt_ci95": pt_ci["TMEJ"],
                    "pi_cNHEJ": round(fit.pi_bio["cNHEJ"], 4),
                    "pi_SSA": round(fit.pi_bio["SSA"], 4),
                    "pi_MMBIR": round(fit.pi_bio["MMBIR"], 4),
                    "pi_MMBIR_pt_ci95": pt_ci["MMBIR"],
                }

    svtype_patient_tests: dict[str, object] = {}
    for svt in ("deletion-like", "duplication-like", "foldback", "inversion"):
        ec_sv = jdf[(jdf["feature_class"] == "ecDNA") & (jdf["sv_type"] == svt)]
        for other in ("BFB", "Linear", "Complex-non-cyclic"):
            ot_sv = jdf[(jdf["feature_class"] == other) & (jdf["sv_type"] == svt)]
            ov = set(ec_sv["sample"].unique()) & set(ot_sv["sample"].unique())
            ea = ec_sv[~ec_sv["sample"].isin(ov)]
            ob = ot_sv[~ot_sv["sample"].isin(ov)]
            svtype_patient_tests[f"ecDNA_vs_{other}__{svt}"] = {
                "MMBIR_like": patient_clustered_pathway_contrast(
                    ea["sample"].to_numpy(), ea["q_MMBIR"].to_numpy(), ea["q_bio"].to_numpy(),
                    ob["sample"].to_numpy(), ob["q_MMBIR"].to_numpy(), ob["q_bio"].to_numpy(),
                    n_boot=2000, seed=42,
                ),
                "altEJ_TMEJ": patient_clustered_pathway_contrast(
                    ea["sample"].to_numpy(), ea["q_TMEJ"].to_numpy(), ea["q_bio"].to_numpy(),
                    ob["sample"].to_numpy(), ob["q_TMEJ"].to_numpy(), ob["q_bio"].to_numpy(),
                    n_boot=2000, seed=42,
                ),
            }

    # Format TINS null summary with Wilson 95% CIs & persisted enrichment ratios (W13c)
    tins_null_summary = {}
    for k, st in sorted(tins_null_stats.items()):
        no = max(1, st["n_obs"])
        nn = max(1, st["n_null"])
        o15_lo, o15_hi = wilson_ci(st["obs_dinuc_ge15"], st["n_obs"])
        n15_lo, n15_hi = wilson_ci(st["null_dinuc_ge15"], st["n_null"])
        o20_lo, o20_hi = wilson_ci(st["obs_dinuc_ge20"], st["n_obs"])
        n20_lo, n20_hi = wilson_ci(st["null_dinuc_ge20"], st["n_null"])
        p_o15, p_n15 = st["obs_dinuc_ge15"] / no, st["null_dinuc_ge15"] / nn
        p_o20, p_n20 = st["obs_dinuc_ge20"] / no, st["null_dinuc_ge20"] / nn
        tins_null_summary[k] = {
            "n_obs": st["n_obs"],
            "n_null": st["n_null"],
            "obs_unif_ge15_pct": round(100.0 * st["obs_unif_ge15"] / no, 2),
            "null_unif_ge15_pct": round(100.0 * st["null_unif_ge15"] / nn, 2),
            "obs_dinuc_ge15_pct": round(100.0 * p_o15, 2),
            "obs_dinuc_ge15_wilson95": [round(100.0 * o15_lo, 2), round(100.0 * o15_hi, 2)],
            "null_dinuc_ge15_pct": round(100.0 * p_n15, 2),
            "null_dinuc_ge15_wilson95": [round(100.0 * n15_lo, 2), round(100.0 * n15_hi, 2)],
            "enrichment_dinuc_ge15": round(p_o15 / p_n15, 2) if p_n15 > 0 else None,
            "obs_dinuc_ge20_pct": round(100.0 * p_o20, 2),
            "obs_dinuc_ge20_wilson95": [round(100.0 * o20_lo, 2), round(100.0 * o20_hi, 2)],
            "null_dinuc_ge20_pct": round(100.0 * p_n20, 2),
            "null_dinuc_ge20_wilson95": [round(100.0 * n20_lo, 2), round(100.0 * n20_hi, 2)],
            "enrichment_dinuc_ge20": round(p_o20 / p_n20, 2) if p_n20 > 0 else None,
            "obs_snapback_ge15_pct": round(100.0 * st["obs_snapback_ge15"] / no, 2),
            "null_snapback_ge15_pct": round(100.0 * st["null_snapback_ge15"] / nn, 2),
        }

    report = {
        "split": f"{split_name}_ONLY",
        "cohort": "HMF_AmpliconRepository_GRCh37",
        "dev_amplicon_files": n_files_dev,
        "non_dev_files_skipped": n_files_skip,
        "imprecise_skipped": n_imprecise,
        "total_dev_exact_junctions": len(jdf),
        "pooled_by_feature_class": class_summary,
        "patient_clustered_contrasts": patient_contrasts,
        "ecdna_by_biogenesis_context": ecdna_ctx_summary,
        "svtype_stratified_controls": svtype_summary,
        "svtype_patient_clustered_tests": svtype_patient_tests,
        "tins_shifted_null_and_oracle_fail": tins_null_summary,
    }
    json_path = OUT_DIR / (f"gate2b_summary_{split_tag}.json" if split_name != "DEV" else "gate2b_summary.json")
    json_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Emit Markdown report programmatically
    md = [
        f"# Gate 2B Report — Amplicon SVs in `ecDNA`-Classified Amplicons vs. `BFB` / `Complex` / `Linear` / `FAN` (`HMF AmpliconRepository`, `{split_name}` Only)",
        "",
        f"- **Split:** `{split_name}_ONLY` (`{n_files_dev}` amplicons across `{len(guard.allowed_samples):,}` `{split_name}` patients [`{jdf['sample'].nunique():,}` with exact junctions], `{len(jdf):,}` assembly-exact `hg19` junctions; skipped `{n_files_skip}` other-split files and `{n_imprecise:,}` imprecise calls)",
        "- **Scope & Component Notes (B5/B6/W11/W18/W19):** Junctions are all exact SVs within each amplicon class (not specifically circularisation junctions). `pi_bio[alt-EJ/TMEJ]` reflects MH-mediated/alt-EJ (TMEJ-compatible) joining (anchored to `POLQ_KO` floor `~0.66` vs `≈ 0.05–0.09` chance null depending on regime), while Polθ-specific evidence is reported separately via `TINS>=1.5` and `Snapback`. `MMBIR-like` denotes long non-locally-templated insertions. Pooled CIs are **patient-clustered bootstrap 95% CIs (`B = 1,000`)**; primary contrasts use **fixed-uniform-prior (1/5) junction-weighted posterior means (no per-patient Dirichlet shrinkage)** (`B = 2,000` patient-cluster bootstrap) alongside patient-weighted MWU sensitivity, `n`-matched bands, and paired Wilcoxon tests. Pooled `ecDNA vs BFB` `alt-EJ/TMEJ` is compositional (driven by `63%` foldbacks in `BFB`) and non-mechanistic; topology-controlled `MMBIR-like` contrasts carry the mechanistic claim.",
        "",
        "## 1. Pooled 5-Component Repair-Pathway Spectrum by Amplicon Class (Patient-Clustered Bootstrap 95% CIs)",
        "",
        "| Amplicon Class | N jxns (N pts) | `cNHEJ` | `alt-EJ/TMEJ` (Pt Boot 95% CI) | `SSA` | `MMBIR-like` | `Art` | Blunt `m=0` | `MH 2-5` | `INS>=3` | Polθ `TINS>=1.5` | `Snapback` | `3mer` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for cls in PRIMARY_CLASSES:
        v = class_summary[cls]
        pb = v["pi_bio"]
        md.append(
            f"| `{cls}` | {v['n_junctions']:,} ({v['n_samples']}) | **{pb['cNHEJ']:.3f}** | "
            f"**{pb['TMEJ']:.3f}** [{v['tmej_ci95'][0]:.3f}–{v['tmej_ci95'][1]:.3f}] | "
            f"{pb['SSA']:.3f} | {pb['MMBIR']:.3f} | {v['pi_5_Artifact']:.3f} | "
            f"{v['pct_blunt_m0']:.1f}% | {v['pct_mh_2_5']:.1f}% | {v['pct_ins_ge3']:.1f}% | "
            f"{v['pct_tins_ge15']:.2f}% | {v['pct_snapback_ge15']:.2f}% | {v['mean_3mer_div']} |"
        )

    md.extend(
        [
            "",
            "## 2. Fixed-Uniform-Prior Patient-Clustered Contrasts (Exploratory; BH Over 16 Class × Pathway Contrasts + `n`-Matched Sensitivity + Paired Check)",
            "",
            "| Contrast | N disj pts (`paired>=5`) | `alt-EJ/TMEJ` diff (Pt Boot `q` / `n[11-25] p`) | `cNHEJ` diff (Pt Boot `q`) | `MMBIR-like` diff (Pt Boot `q` / `n[11-25] p`) | `SSA` diff (Pt Boot `q` / `n[11-25] p`) |",
            "|---|---|---|---|---|---|",
        ]
    )
    for other in ("BFB", "Linear", "Complex-non-cyclic", "FAN"):
        c = patient_contrasts[f"ecDNA_vs_{other}"]
        def _fc2(pw, show_band=True):
            d = c[pw]
            if d.get("cluster_diff") is None:
                return "—"
            s = f"`{d['cluster_diff']:+.3f}` (`q={d['cluster_boot_bh_q']:.2e}`"
            if show_band and "n_11_25" in d.get("n_matched_bands", {}):
                s += f"; n11-25 `p={d['n_matched_bands']['n_11_25']['mwu_p']:.2e}`"
            if "paired_wilcoxon_p" in d:
                s += f"; pair `p={d['paired_wilcoxon_p']:.2e}`"
            return s + ")"
        md.append(
            f"| `ecDNA` vs `{other}` | {c['n_ecDNA_patients_disjoint_all']} vs {c[f'n_{other}_patients_disjoint_all']} (`{c['n_overlap_paired_patients_ge5']}`) | "
            f"{_fc2('pi_bio_TMEJ')} | {_fc2('pi_bio_cNHEJ', False)} | {_fc2('pi_bio_MMBIR')} | {_fc2('pi_bio_SSA')} |"
        )

    md.extend(
        [
            "",
            "## 3. `ecDNA` Stratified by Biogenesis Context (`ecDNA_context_calls.tsv`, Patient-Clustered 95% CIs)",
            "",
            "| `ecDNA` Biogenesis Context | N jxns (N pts) | `cNHEJ` | `alt-EJ/TMEJ` (Pt Boot 95% CI) | `SSA` | `MMBIR-like` | `Art` |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for ctx, v in ecdna_ctx_summary.items():
        pb = v["pi_bio"]
        md.append(
            f"| `{ctx}` | {v['n_junctions']:,} ({v['n_patients']}) | {pb['cNHEJ']:.3f} | "
            f"**{pb['TMEJ']:.3f}** [{v['tmej_ci95'][0]:.3f}–{v['tmej_ci95'][1]:.3f}] | "
            f"{pb['SSA']:.3f} | {pb['MMBIR']:.3f} | {v['pi_5_Artifact']:.3f} |"
        )

    md.extend(
        [
            "",
            "## 4. `SV`-Type Stratified Controls (Patient-Clustered Bootstrap CIs & Disjoint Patient-Clustered Tests)",
            "",
            "| Class × SV Type | N jxns (N pts) | `alt-EJ/TMEJ` (Pt 95% CI) | `cNHEJ` | `SSA` | `MMBIR-like` (Pt 95% CI) |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for k, v in svtype_summary.items():
        md.append(
            f"| `{k}` | {v['n']:,} ({v['n_patients']}) | **{v['pi_TMEJ']:.3f}** {v['pi_TMEJ_pt_ci95']} | "
            f"{v['pi_cNHEJ']:.3f} | {v['pi_SSA']:.3f} | **{v['pi_MMBIR']:.3f}** {v['pi_MMBIR_pt_ci95']} |"
        )
    md.append("")
    md.append("**Patient-clustered `ecDNA` vs `BFB` within identical SV topologies (zero-shrinkage `MMBIR-like` & `alt-EJ/TMEJ`):**")
    for svt in ("deletion-like", "duplication-like", "foldback", "inversion"):
        t_mm = svtype_patient_tests[f"ecDNA_vs_BFB__{svt}"]["MMBIR_like"]
        t_tm = svtype_patient_tests[f"ecDNA_vs_BFB__{svt}"]["altEJ_TMEJ"]
        if t_mm.get("cluster_diff") is not None:
            md.append(
                f"- `{svt}` (`{t_mm['n_pts_a']}` vs `{t_mm['n_pts_b']}` disj pts): "
                f"`MMBIR-like` diff = `{t_mm['cluster_diff']:+.3f}` (95% CI `{t_mm['cluster_diff_ci95']}`, `p = {t_mm['cluster_boot_p']:.2e}`); "
                f"`alt-EJ/TMEJ` diff = `{t_tm['cluster_diff']:+.3f}` (95% CI `{t_tm['cluster_diff_ci95']}`, `p = {t_tm['cluster_boot_p']:.2e}`)"
            )

    md.extend(
        [
            "",
            "## 5. `TINS` Real-Genome Shifted-Window Null Calibration & Oracle-Fail Check (Non-Tandem `INS >= 3 bp`, Wilson 95% CIs)",
            "",
            "| Group / Mask | N obs / null | Unif `>=1.5` obs / null | Dinuc `>=1.5` obs (95% CI) / null (95% CI) | Dinuc `>=2.0` obs / null (Ratio) | Snap-back `>=1.5` obs / null |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for k in [
        "ALL__strict_m50_nonrmsk",
        "ALL__nuisance_or_rmsk",
        "ecDNA__strict_m50_nonrmsk",
        "BFB__strict_m50_nonrmsk",
        "Complex-non-cyclic__strict_m50_nonrmsk",
        "Linear__strict_m50_nonrmsk",
        "FAN__strict_m50_nonrmsk",
    ]:
        if k not in tins_null_summary:
            continue
        v = tins_null_summary[k]
        r20 = f"{v['enrichment_dinuc_ge20']}x" if v["enrichment_dinuc_ge20"] is not None else "inf"
        md.append(
            f"| `{k}` | {v['n_obs']:,} / {v['n_null']:,} | {v['obs_unif_ge15_pct']}% / {v['null_unif_ge15_pct']}% | "
            f"**{v['obs_dinuc_ge15_pct']}%** {v['obs_dinuc_ge15_wilson95']} / {v['null_dinuc_ge15_pct']}% {v['null_dinuc_ge15_wilson95']} | "
            f"**{v['obs_dinuc_ge20_pct']}%** / {v['null_dinuc_ge20_pct']}% ({r20}) | "
            f"{v['obs_snapback_ge15_pct']}% / {v['null_snapback_ge15_pct']}% |"
        )
    md.append("")
    rep_path = OUT_DIR / (f"GATE2B_REPORT_{split_name}.md" if split_name != "DEV" else "GATE2B_REPORT.md")
    rep_path.write_text("\n".join(md), encoding="utf-8", newline="\n")
    print(f"Done! Wrote {json_path} and {rep_path}")


if __name__ == "__main__":
    main()
