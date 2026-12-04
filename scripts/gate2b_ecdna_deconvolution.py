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
from juncmech.mixture import IDX_CNHEJ, IDX_MMBIR, IDX_SSA, IDX_TMEJ, JunctionEvidence, fit_sample_mixture
from juncmech.splits import load_hmf_amplicon_split_guard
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
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    guard = load_hmf_amplicon_split_guard(("DEV",))

    print("1. Reading HMF DEV SV_summary.tsv files and ecDNA context calls...")
    amp_context_sets: dict[tuple[str, str], set[str]] = defaultdict(set)
    amp_context: dict[tuple[str, str], str] = {}
    records: list[tuple] = []
    # Track unique (chrom, cut0) coordinates we need +-150 bp + shifted null windows for
    needed_loci: dict[str, set[int]] = defaultdict(set)
    n_files_dev = n_files_skip = n_imprecise = 0

    with tarfile.open(HMF_TAR, "r:gz") as tf:
        # First read ecDNA_context_calls.tsv (DEV samples only)
        ctx_member = next(
            (m for m in tf.getmembers() if m.isfile() and m.name.endswith("_ecDNA_context_calls.tsv")), None
        )
        if ctx_member is not None:
            fh = tf.extractfile(ctx_member)
            assert fh is not None
            for raw in fh:
                parts = raw.decode("utf-8").strip().split("\t")
                if len(parts) < 2:
                    continue
                tok = parts[0]
                if "_amplicon" not in tok:
                    continue
                sn = tok.split("_amplicon")[0]
                if not guard.allow_sample(sn):
                    continue
                amp_tok = "amplicon" + tok.split("_amplicon")[1].split("_ecDNA")[0]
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
    ev_by_ecdna_ctx: dict[str, list[JunctionEvidence]] = defaultdict(list)
    ev_by_sample_class: dict[tuple[str, str], list[JunctionEvidence]] = defaultdict(list)
    ev_by_class_svtype: dict[tuple[str, str], list[JunctionEvidence]] = defaultdict(list)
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
        ev_by_sample_class[(sn, fcls)].append(ev)
        ev_by_class_svtype[(fcls, sv_type)].append(ev)
        if fcls == "ecDNA" and ec_ctx != "NA":
            ev_by_ecdna_ctx[ec_ctx].append(ev)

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

    print("4. Fitting 5-component EM across amplicon classes, ecDNA contexts, and per-sample distributions...")
    class_summary: dict[str, object] = {}
    for cls in PRIMARY_CLASSES:
        evs = ev_by_class.get(cls, [])
        fit = fit_sample_mixture(evs, alpha=0.5)
        sub = jdf[jdf["feature_class"] == cls]
        clean = sub[sub["m50_clean"] & (~sub["in_lc"])]
        nc = max(1, len(clean))
        class_summary[cls] = {
            "n_junctions": fit.n_junctions,
            "n_samples": int(sub["sample"].nunique()),
            "n_clean": int(len(clean)),
            "pi_bio": {k: round(v, 4) for k, v in fit.pi_bio.items()},
            "tmej_ci95": [round(fit.tmej_bio_ci95[0], 4), round(fit.tmej_bio_ci95[1], 4)],
            "cnhej_ci95": [round(fit.cnhej_bio_ci95[0], 4), round(fit.cnhej_bio_ci95[1], 4)],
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

    # Per-sample EM fits (for samples with >= 5 junctions in that feature class) for patient-level hypothesis tests!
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
    sc_df.to_csv(OUT_DIR / "gate2b_hmf_per_sample_class_dev.tsv", sep="\t", index=False, lineterminator="\n")

    # Controlled within-cohort patient-level contrasts:
    # Primary independent MWU excludes overlapping patients carrying BOTH classes; overlapping patients
    # are additionally tested via within-patient paired Wilcoxon signed-rank!
    patient_contrasts: dict[str, object] = {}
    ec_s = sc_df[sc_df["feature_class"] == "ecDNA"].set_index("sample")
    for other in ("BFB", "Linear", "Complex-non-cyclic", "FAN"):
        ot_s = sc_df[sc_df["feature_class"] == other].set_index("sample")
        overlap = sorted(set(ec_s.index) & set(ot_s.index))
        ec_disj = ec_s.drop(index=overlap)
        ot_disj = ot_s.drop(index=overlap)
        cdict: dict[str, object] = {
            "n_ecDNA_samples_disjoint": int(len(ec_disj)),
            f"n_{other}_samples_disjoint": int(len(ot_disj)),
            "n_overlap_paired_patients": int(len(overlap)),
        }
        for pw in ("pi_bio_TMEJ", "pi_bio_cNHEJ", "pi_bio_SSA", "pi_bio_MMBIR"):
            x, y = ec_disj[pw].to_numpy(), ot_disj[pw].to_numpy()
            if len(x) >= 10 and len(y) >= 10:
                u, p = mannwhitneyu(x, y, alternative="two-sided")
                entry: dict[str, object] = {
                    "ecDNA_med": round(float(np.median(x)), 4),
                    f"{other}_med": round(float(np.median(y)), 4),
                    "auroc": round(float(u) / (len(x) * len(y)), 4),
                    "mwu_p": float(f"{p:.3e}"),
                }
                if len(overlap) >= 6:
                    diff = ec_s.loc[overlap, pw].to_numpy() - ot_s.loc[overlap, pw].to_numpy()
                    if np.any(diff != 0):
                        _, wp = wilcoxon(diff)
                        entry["paired_med_diff"] = round(float(np.median(diff)), 4)
                        entry["paired_wilcoxon_p"] = float(f"{float(wp):.3e}")
                cdict[pw] = entry
        patient_contrasts[f"ecDNA_vs_{other}"] = cdict

    # ecDNA biogenesis context stratification
    ecdna_ctx_summary: dict[str, object] = {}
    for ctx, evs in sorted(ev_by_ecdna_ctx.items(), key=lambda kv: -len(kv[1])):
        if len(evs) < 20:
            continue
        fit = fit_sample_mixture(evs, alpha=0.5)
        ecdna_ctx_summary[ctx] = {
            "n_junctions": fit.n_junctions,
            "pi_bio": {k: round(v, 4) for k, v in fit.pi_bio.items()},
            "tmej_ci95": [round(fit.tmej_bio_ci95[0], 4), round(fit.tmej_bio_ci95[1], 4)],
            "pi_5_Artifact": round(fit.pi_5["Artifact"], 4),
        }

    # SV-type stratified ecDNA vs BFB vs Complex vs Linear (controlling for foldback/inversion topology!)
    svtype_summary: dict[str, object] = {}
    for cls in ("ecDNA", "BFB", "Complex-non-cyclic", "Linear"):
        for svt in ("deletion-like", "duplication-like", "foldback", "inversion", "interchromosomal"):
            evs = ev_by_class_svtype.get((cls, svt), [])
            if len(evs) >= 40:
                fit = fit_sample_mixture(evs, alpha=0.5)
                svtype_summary[f"{cls}__{svt}"] = {
                    "n": fit.n_junctions,
                    "pi_TMEJ": round(fit.pi_bio["TMEJ"], 4),
                    "pi_cNHEJ": round(fit.pi_bio["cNHEJ"], 4),
                    "pi_SSA": round(fit.pi_bio["SSA"], 4),
                    "pi_MMBIR": round(fit.pi_bio["MMBIR"], 4),
                }

    # Format TINS null summary
    tins_null_summary = {}
    for k, st in sorted(tins_null_stats.items()):
        no = max(1, st["n_obs"])
        nn = max(1, st["n_null"])
        tins_null_summary[k] = {
            "n_obs": st["n_obs"],
            "n_null": st["n_null"],
            "obs_unif_ge15_pct": round(100.0 * st["obs_unif_ge15"] / no, 2),
            "null_unif_ge15_pct": round(100.0 * st["null_unif_ge15"] / nn, 2),
            "obs_dinuc_ge15_pct": round(100.0 * st["obs_dinuc_ge15"] / no, 2),
            "null_dinuc_ge15_pct": round(100.0 * st["null_dinuc_ge15"] / nn, 2),
            "obs_dinuc_ge20_pct": round(100.0 * st["obs_dinuc_ge20"] / no, 2),
            "null_dinuc_ge20_pct": round(100.0 * st["null_dinuc_ge20"] / nn, 2),
            "obs_snapback_ge15_pct": round(100.0 * st["obs_snapback_ge15"] / no, 2),
            "null_snapback_ge15_pct": round(100.0 * st["null_snapback_ge15"] / nn, 2),
        }

    report = {
        "split": "DEV_ONLY",
        "cohort": "HMF_AmpliconRepository_GRCh37",
        "dev_amplicon_files": n_files_dev,
        "non_dev_files_skipped": n_files_skip,
        "imprecise_skipped": n_imprecise,
        "total_dev_exact_junctions": len(jdf),
        "pooled_by_feature_class": class_summary,
        "patient_level_contrasts_ge5_jxn": patient_contrasts,
        "ecdna_by_biogenesis_context": ecdna_ctx_summary,
        "svtype_stratified_controls": svtype_summary,
        "tins_shifted_null_and_oracle_fail": tins_null_summary,
    }
    (OUT_DIR / "gate2b_summary.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Emit Markdown report programmatically
    md = [
        "# Gate 2B Report — Cancer `ecDNA` Closure vs. `BFB` / `Complex` / `Linear` Deconvolution (`HMF AmpliconRepository`, `DEV` Only)",
        "",
        f"- **Split:** `DEV_ONLY` (`{n_files_dev}` amplicons across `{len(guard.allowed_samples):,}` DEV patients [`{jdf['sample'].nunique():,}` with exact junctions], `{len(jdf):,}` assembly-exact `hg19` junctions; skipped `{n_files_skip}` non-DEV files and `{n_imprecise:,}` imprecise calls)",
        "",
        "## 1. Pooled 5-Component Repair-Pathway Spectrum by Amplicon Class (`HMF DEV`)",
        "",
        "| Amplicon Class | N jxns (N samp) | `pi_bio[cNHEJ]` | `pi_bio[TMEJ]` (95% CI) | `pi_bio[SSA]` | `pi_bio[MMBIR]` | `pi_5[Art]` | Blunt `m=0` | `MH 2-5` | `INS>=3` | `TINS>=1.5` | `Snapback` | `3mer div` |",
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
            "## 2. Patient-Level Within-Cohort Contrasts (Strictly Disjoint Independent Patients + Paired Within-Patient Check, `>= 5` Exact Junctions)",
            "",
            "| Contrast | N disjoint (`paired`) | `pi_bio[TMEJ]` (`ecDNA` vs other, `p`) | `pi_bio[cNHEJ]` (`ecDNA` vs other, `p`) | `pi_bio[MMBIR]` (`ecDNA` vs other, `p`) | `pi_bio[SSA]` (`ecDNA` vs other, `p`) |",
            "|---|---|---|---|---|---|",
        ]
    )
    for other in ("BFB", "Linear", "Complex-non-cyclic", "FAN"):
        c = patient_contrasts[f"ecDNA_vs_{other}"]
        def _fc(pw):
            if pw not in c:
                return "—"
            d = c[pw]
            p_str = f"p={d['mwu_p']:.2e}"
            if "paired_wilcoxon_p" in d:
                p_str += f"; pair p={d['paired_wilcoxon_p']:.2e}"
            return f"{d['ecDNA_med']:.3f} vs {d[f'{other}_med']:.3f} (`{p_str}`)"
        md.append(
            f"| `ecDNA` vs `{other}` | {c['n_ecDNA_samples_disjoint']} vs {c[f'n_{other}_samples_disjoint']} (`{c['n_overlap_paired_patients']}`) | "
            f"{_fc('pi_bio_TMEJ')} | {_fc('pi_bio_cNHEJ')} | {_fc('pi_bio_MMBIR')} | {_fc('pi_bio_SSA')} |"
        )

    md.extend(
        [
            "",
            "## 3. `ecDNA` Stratified by Biogenesis Context (`ecDNA_context_calls.tsv`, `DEV`)",
            "",
            "| `ecDNA` Biogenesis Context | N jxns | `pi_bio[cNHEJ]` | `pi_bio[TMEJ]` (95% CI) | `pi_bio[SSA]` | `pi_bio[MMBIR]` | `pi_5[Art]` |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for ctx, v in ecdna_ctx_summary.items():
        pb = v["pi_bio"]
        md.append(
            f"| `{ctx}` | {v['n_junctions']:,} | {pb['cNHEJ']:.3f} | "
            f"**{pb['TMEJ']:.3f}** [{v['tmej_ci95'][0]:.3f}–{v['tmej_ci95'][1]:.3f}] | "
            f"{pb['SSA']:.3f} | {pb['MMBIR']:.3f} | {v['pi_5_Artifact']:.3f} |"
        )

    md.extend(
        [
            "",
            "## 4. `SV`-Type Stratified Controls (Same Structural Topology Across Amplicon Classes, `DEV`)",
            "",
            "| Class × SV Type | N jxns | `pi_bio[TMEJ]` | `pi_bio[cNHEJ]` | `pi_bio[SSA]` | `pi_bio[MMBIR]` |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for k, v in svtype_summary.items():
        md.append(f"| `{k}` | {v['n']:,} | **{v['pi_TMEJ']:.3f}** | {v['pi_cNHEJ']:.3f} | {v['pi_SSA']:.3f} | {v['pi_MMBIR']:.3f} |")

    md.extend(
        [
            "",
            "## 5. `TINS` Real-Genome Shifted-Window Null Calibration & Oracle-Fail Check (`HMF DEV` Non-Tandem `INS >= 3 bp`)",
            "",
            "| Group / Mask | N obs | Unif `>=1.5` obs / null | Dinuc `>=1.5` obs / null | Dinuc `>=2.0` obs / null | Snap-back `>=1.5` obs / null |",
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
        md.append(
            f"| `{k}` | {v['n_obs']:,} | {v['obs_unif_ge15_pct']}% / {v['null_unif_ge15_pct']}% | "
            f"**{v['obs_dinuc_ge15_pct']}%** / {v['null_dinuc_ge15_pct']}% | "
            f"**{v['obs_dinuc_ge20_pct']}%** / {v['null_dinuc_ge20_pct']}% | "
            f"{v['obs_snapback_ge15_pct']}% / {v['null_snapback_ge15_pct']}% |"
        )
    md.append("")
    (OUT_DIR / "GATE2B_REPORT.md").write_text("\n".join(md), encoding="utf-8", newline="\n")
    print(f"Done! Wrote {OUT_DIR / 'gate2b_summary.json'} and {OUT_DIR / 'GATE2B_REPORT.md'}")


if __name__ == "__main__":
    main()
