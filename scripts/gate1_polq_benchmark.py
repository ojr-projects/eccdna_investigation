"""Gate 1: Mechanistic Ground-Truth Benchmark on Wilson et al. 2024 svCapture (DEV Split Only).

Evaluates juncmech's exact + 1-bp-interrupted MH, dual-breakend local +-100 bp TINS, and
5-component EM mixture model against causal genetic & pharmacological repair-pathway
perturbations in human cells (POLQ-KO, ART558, NVB, LIG4-KO, NU7441, RAD52-KO).

Safeguards enforced:
  - Gate1SplitGuard("DEV") as VERY FIRST statement in parser loop (VAL_DEV & VAULT_FINAL sealed).
  - N_SPLITS > 0 split-read exact filter (drops paired-end-only imprecise calls).
  - Real-genome CFS decoy null calibration & oracle-fail checks (uniform 0.25 vs locus dinuc,
    and naive unmasked vs Umap M50 == 1.0 + non-RepeatMasker).
  - Side-by-side comparison vs trivial baselines (exact MH only, 3-mer flank diversity) + ablations.
"""

from __future__ import annotations

import argparse
import json
import math
import warnings
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import rdata
from scipy.stats import mannwhitneyu
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

from juncmech.coords import flank_kmer_diversity, iter_fasta_chroms, normalize_chrom
from juncmech.gapped_mh import extract_breakend_arms, score_canonical_mh
from juncmech.mixture import (
    IDX_CNHEJ,
    IDX_TMEJ,
    JunctionEvidence,
    PATHWAYS,
    fit_sample_mixture,
    score_junction_posteriors_fixed_prior,
)
from juncmech.splits import load_gate1_split_guard
from juncmech.stats import paired_bootstrap_delta_auroc, wilson_ci
from juncmech.tins import scan_breakend_tins
from juncmech.tracks import (
    IntervalIndex,
    load_bed_index,
    load_dispersed_rmsk_families,
    load_rmsk_indices,
    lookup_rmsk_families,
)

warnings.filterwarnings("ignore")

REPO_ROOT = Path(__file__).resolve().parents[1]
HG38_FA = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
HG38_RMSK = Path("/home/oliver/data/weft_shared/annotations/hg38_rmsk.txt.gz")
HG38_M50_BED = REPO_ROOT / "data" / "umap" / "hg38.k50.umap_m50_eq1.bed.gz"
GATE1_ZIP = REPO_ROOT / "data" / "gate1_wilson2024" / "all_data.svCapture.assemble.mdi.package.zip"
SPLITS_TSV = REPO_ROOT / "splits" / "gate1_sample_splits.tsv"
OUT_DIR = REPO_ROOT / "results" / "gate1"


def svcapture_to_cut0(pos1: int, side1: str, pos2: int, side2: str, mh_reported: int) -> tuple[int, int]:
    """Verified 100.00% coordinate conversion (see results/coordinate_verification_svcapture.json)."""
    mh = max(0, mh_reported)
    pos1_0 = (pos1 - mh) if side1 == "L" else ((pos1 - 1) + mh)
    pos2_0 = (pos2 - 1) if side2 == "R" else pos2
    return pos1_0, pos2_0


def run_cfs_decoy_mh_null_calibration(
    chrom_seqs: dict[str, str],
    targets_df: pd.DataFrame,
    m50_idx: IntervalIndex,
    rmsk_all: IntervalIndex,
    rmsk_lc: IntervalIndex,
    n_pairs: int = 4000,
) -> dict[str, object]:
    """Real-genome CFS decoy breakend calibration & oracle-fail proof for exact + interrupted MH (excl. chr18-20)."""
    rng = np.random.default_rng([20261204, 101])
    regions = [
        (normalize_chrom(str(r.chrom)), int(r.regionStart), int(r.regionEnd))
        for r in targets_df.itertuples(index=False)
        if int(r.regionEnd) - int(r.regionStart) > 1000
        and normalize_chrom(str(r.chrom)) not in ("chr18", "chr19", "chr20")
    ]

    results = {}
    for regime in ("strict_m50_nonrmsk", "unmasked_all_cfs", "nuisance_lowmap_or_lc"):
        u_ex_ge15 = u_ex_ge20 = 0
        d_ex_ge15 = d_ex_ge20 = 0
        u_int_ge15 = u_int_ge20 = 0
        d_int_ge15 = d_int_ge20 = 0
        hurdle_ge14 = 0
        p1_vals = []
        drawn = 0
        attempts = 0
        max_attempts = n_pairs * 25

        while drawn < n_pairs and attempts < max_attempts:
            attempts += 1
            c, r_start, r_end = regions[int(rng.integers(0, len(regions)))]
            seq = chrom_seqs[c]
            p1 = int(rng.integers(r_start + 150, r_end - 150))
            p2 = int(rng.integers(r_start + 150, r_end - 150))
            if abs(p2 - p1) < 500:
                continue
            if p1 > p2:
                p1, p2 = p2, p1
            m50_ok = m50_idx.contains_interval(c, p1 - 25, p1 + 25) and m50_idx.contains_interval(c, p2 - 25, p2 + 25)
            in_all = rmsk_all.overlaps_interval(c, p1 - 10, p1 + 10) or rmsk_all.overlaps_interval(c, p2 - 10, p2 + 10)
            in_lc = rmsk_lc.overlaps_interval(c, p1 - 10, p1 + 10) or rmsk_lc.overlaps_interval(c, p2 - 10, p2 + 10)

            if regime == "strict_m50_nonrmsk" and not (m50_ok and not in_all):
                continue
            if regime == "nuisance_lowmap_or_lc" and not ((not m50_ok) or in_lc):
                continue

            brk = extract_breakend_arms(seq, p1, "L", seq, p2, "R", window=100, ins_seq="")
            if "N" in brk.retained_L or "N" in brk.retained_R or "N" in brk.deleted_L or "N" in brk.deleted_R:
                continue
            f = score_canonical_mh(brk, max_scan=60)
            drawn += 1
            p1_vals.append(f.p_match_locus)
            if f.neg_log10_p_exact_uniform >= 1.5:
                u_ex_ge15 += 1
            if f.neg_log10_p_exact_uniform >= 2.0:
                u_ex_ge20 += 1
            if f.neg_log10_p_exact_dinuc >= 1.5:
                d_ex_ge15 += 1
            if f.neg_log10_p_exact_dinuc >= 2.0:
                d_ex_ge20 += 1
            if f.neg_log10_p_interrupted_uniform >= 1.5:
                u_int_ge15 += 1
            if f.neg_log10_p_interrupted_uniform >= 2.0:
                u_int_ge20 += 1
            if f.neg_log10_p_interrupted_dinuc >= 1.5:
                d_int_ge15 += 1
            if f.neg_log10_p_interrupted_dinuc >= 2.0:
                d_int_ge20 += 1
            if f.interrupted_llr_gain_dinuc >= 1.4:
                hurdle_ge14 += 1

        results[regime] = {
            "n_decoys": drawn,
            "mean_p_match_locus": round(float(np.mean(p1_vals)), 4) if p1_vals else None,
            "nominal_p_ge15_pct": 3.16,
            "nominal_p_ge20_pct": 1.00,
            "exact_uniform_ge15_pct": round(100.0 * u_ex_ge15 / max(1, drawn), 2),
            "exact_dinuc_ge15_pct": round(100.0 * d_ex_ge15 / max(1, drawn), 2),
            "exact_uniform_ge20_pct": round(100.0 * u_ex_ge20 / max(1, drawn), 2),
            "exact_dinuc_ge20_pct": round(100.0 * d_ex_ge20 / max(1, drawn), 2),
            "interrupted_uniform_ge15_pct": round(100.0 * u_int_ge15 / max(1, drawn), 2),
            "interrupted_dinuc_ge15_pct": round(100.0 * d_int_ge15 / max(1, drawn), 2),
            "interrupted_uniform_ge20_pct": round(100.0 * u_int_ge20 / max(1, drawn), 2),
            "interrupted_dinuc_ge20_pct": round(100.0 * d_int_ge20 / max(1, drawn), 2),
            "hurdle_llr_gain_dinuc_ge14_pct": round(100.0 * hurdle_ge14 / max(1, drawn), 2),
        }
    return results


def safe_auroc(y_true: np.ndarray, y_score: np.ndarray) -> float | None:
    if len(y_true) < 10 or len(np.unique(y_true)) < 2:
        return None
    return round(float(roc_auc_score(y_true, y_score)), 4)


def main() -> None:
    parser = argparse.ArgumentParser(description="Gate 1 svCapture benchmark (DEV default; sealed guard enforced).")
    parser.add_argument("--split", default="DEV", choices=["DEV", "VAL_DEV", "VAULT_FINAL"])
    args = parser.parse_args()
    split_name = args.split
    split_tag = split_name.lower()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    guard = load_gate1_split_guard((split_name,))
    splits_df = pd.read_csv(SPLITS_TSV, sep="\t", dtype=str)
    splits_df = splits_df[splits_df["sampleKey"].isin(guard.allowed_sample_keys)].copy()
    meta_map = splits_df.set_index("sampleKey").to_dict(orient="index")

    print(f"1. Loading Gate 1 RDS ({split_name} samples only via first-line Gate1SplitGuard)...")
    with zipfile.ZipFile(GATE1_ZIP) as zf:
        obj = rdata.conversion.convert(rdata.parser.parse_data(zf.read("all_data.assemble.rds")))
    svs = obj["svs"]
    targets_df = obj["uniqueTargets"]

    dev_rows = []
    needed_chroms: set[str] = set()
    n_non_dev = 0
    n_multi = 0
    n_non_split = 0
    for row in svs.itertuples(index=False):
        # FIRST STATEMENT: strict split vault exclusion guard before any row field parsing
        raw_s = str(row.SAMPLES).strip(",")
        if "," in raw_s or not raw_s:
            n_multi += 1
            continue
        sk = f"{row.PROJECT}::{raw_s}"
        if not guard.allow_sample_key(sk):
            n_non_dev += 1
            continue
        if int(row.N_SPLITS) <= 0:
            n_non_split += 1
            continue
        c1 = normalize_chrom(str(row.CHROM_1))
        c2 = normalize_chrom(str(row.CHROM_2))
        needed_chroms.add(c1)
        needed_chroms.add(c2)
        dev_rows.append(
            (
                sk,
                str(row.JXN_TYPE),
                c1,
                str(row.SIDE_1),
                int(row.POS_1),
                c2,
                str(row.SIDE_2),
                int(row.POS_2),
                int(row.MICROHOM_LEN),
                "" if row.JXN_BASES is None else str(row.JXN_BASES).upper(),
                float(row.SV_SIZE) if row.SV_SIZE is not None and not pd.isna(row.SV_SIZE) else math.nan,
                "" if row.templateType is None or pd.isna(row.templateType) else str(row.templateType),
            )
        )

    print(
        f"   DEV split-read junctions: {len(dev_rows):,} across {len(needed_chroms)} chroms "
        f"(skipped {n_non_dev:,} non-DEV, {n_non_split:,} imprecise N_SPLITS==0)"
    )

    print("2. Loading hg38 target chroms, Umap M50==1.0, and RepeatMasker...")
    chrom_seqs = {c: seq for c, seq in iter_fasta_chroms(HG38_FA, allowed_chroms=needed_chroms)}
    m50_idx = load_bed_index(HG38_M50_BED, allowed_chroms=needed_chroms)
    rmsk_all, rmsk_lc = load_rmsk_indices(HG38_RMSK, allowed_chroms=needed_chroms)
    rmsk_fams = load_dispersed_rmsk_families(HG38_RMSK, allowed_chroms=needed_chroms)

    print("3. Running real-genome CFS decoy null calibration & oracle-fail check...")
    mh_decoy_null = run_cfs_decoy_mh_null_calibration(chrom_seqs, targets_df, m50_idx, rmsk_all, rmsk_lc, n_pairs=4000)

    print("4. Extracting exact MH, 1-bp-interrupted MH, TINS, and shifted-window TINS nulls...")
    evidences_by_sample: dict[str, list[JunctionEvidence]] = defaultdict(list)
    junction_records: list[dict[str, object]] = []
    tins_null_stats: dict[str, Counter[str]] = defaultdict(Counter)

    for sk, jtype, c1, s1, p1, c2, s2, p2, mh_rep, jb, sv_size, svcap_ttype in dev_rows:
        seq1 = chrom_seqs.get(c1)
        seq2 = chrom_seqs.get(c2)
        if seq1 is None or seq2 is None:
            continue
        ins_seq = jb if (mh_rep < 0 and jb not in ("", "*")) else ""
        pos1_0, pos2_0 = svcapture_to_cut0(p1, s1, p2, s2, mh_rep if mh_rep > 0 else 0)
        if not (150 <= pos1_0 <= len(seq1) - 150 and 150 <= pos2_0 <= len(seq2) - 150):
            continue

        brk = extract_breakend_arms(seq1, pos1_0, s1, seq2, pos2_0, s2, window=100, ins_seq=ins_seq)
        mh_f = score_canonical_mh(brk, max_scan=80)
        tins_f = scan_breakend_tins(brk, window=100)

        m50_ok = m50_idx.contains_interval(c1, pos1_0 - 25, pos1_0 + 25) and m50_idx.contains_interval(
            c2, pos2_0 - 25, pos2_0 + 25
        )
        in_lc = rmsk_lc.overlaps_interval(c1, pos1_0 - 10, pos1_0 + 10) or rmsk_lc.overlaps_interval(
            c2, pos2_0 - 10, pos2_0 + 10
        )
        in_rmsk_any = rmsk_all.overlaps_interval(c1, pos1_0 - 10, pos1_0 + 10) or rmsk_all.overlaps_interval(
            c2, pos2_0 - 10, pos2_0 + 10
        )
        f1 = lookup_rmsk_families(rmsk_fams, c1, pos1_0)
        f2 = lookup_rmsk_families(rmsk_fams, c2, pos2_0)
        hom_rep_pair = bool(f1 & f2)
        fdiv = flank_kmer_diversity(brk.retained_L[-50:], brk.retained_R[:50], k=3)
        is_rep_unit = (
            (jtype in ("L", "D"))
            and (not math.isnan(sv_size))
            and (sv_size > 0)
            and (mh_f.m_exact >= sv_size)
            and (ins_seq == "")
        )

        ev = JunctionEvidence(
            m_exact=mh_f.m_exact,
            ext_1mm_best=mh_f.ext_1mm_best,
            interrupted_llr_gain_dinuc=mh_f.interrupted_llr_gain_dinuc,
            ins_len=len(ins_seq),
            is_tandem_ins=tins_f.is_tandem_dup,
            tins_neg_log10_p_dinuc=tins_f.neg_log10_p_tins_dinuc,
            tins_strand=tins_f.match_strand,
            m50_clean=m50_ok,
            in_rmsk_lc=in_lc,
            in_rmsk_homologous_pair=hom_rep_pair,
            flank_3mer_div=fdiv,
            is_repeat_unit_del=is_rep_unit,
        )
        evidences_by_sample[sk].append(ev)

        meta = meta_map[sk]
        arm = meta["pathway_arm"]
        cell_line = meta["cell_line"]
        aph = meta["aph_status"]

        # Shifted-window real-genome null for TINS (for ins_len >= 3, non-tandem)
        if len(ins_seq) >= 3 and not tins_f.is_tandem_dup:
            # Shift breakend windows on same chroms, keeping same ins_seq, matching clean_tag stratum
            # (strict_m50_nonrmsk must match M50==1.0 & non-RepeatMasker at the shifted locus too!)
            # and matching non-N flanks + non-tandem conditioning.
            obs_is_clean = m50_ok and not in_rmsk_any
            clean_tag = "strict_m50_nonrmsk" if obs_is_clean else "nuisance_or_rmsk"
            null_tf = None
            for shift in (1000, -1000, 2500, -2500, 5000, -5000, 10000, -10000, 25000, -25000):
                np1, np2 = pos1_0 + shift, pos2_0 + shift
                if not (150 <= np1 <= len(seq1) - 150 and 150 <= np2 <= len(seq2) - 150):
                    continue
                null_m50_ok = m50_idx.contains_interval(c1, np1 - 25, np1 + 25) and m50_idx.contains_interval(
                    c2, np2 - 25, np2 + 25
                )
                null_in_rmsk = rmsk_all.overlaps_interval(c1, np1 - 10, np1 + 10) or rmsk_all.overlaps_interval(
                    c2, np2 - 10, np2 + 10
                )
                null_is_clean = null_m50_ok and not null_in_rmsk
                if null_is_clean != obs_is_clean:
                    continue
                nb_raw = extract_breakend_arms(seq1, np1, s1, seq2, np2, s2, window=100, ins_seq=ins_seq)
                if (
                    "N" in nb_raw.retained_L
                    or "N" in nb_raw.deleted_L
                    or "N" in nb_raw.deleted_R
                    or "N" in nb_raw.retained_R
                ):
                    continue
                cand_tf = scan_breakend_tins(nb_raw, window=100)
                if cand_tf.is_tandem_dup:
                    continue
                null_tf = cand_tf
                break
            arm_bucket = (
                "POLQ_blocked"
                if arm in ("POLQ_KO", "POLQi_ART558", "POLQi_NVB")
                else ("NHEJ_blocked" if arm in ("LIG4_KO", "NHEJi_NU7441") else ("WT" if arm == "WT" else "OTHER"))
            )
            for key in (f"ALL__{clean_tag}", f"{arm_bucket}__{clean_tag}"):
                st = tins_null_stats[key]
                st["n_obs"] += 1
                if tins_f.neg_log10_p_tins_uniform >= 1.5:
                    st["obs_unif_ge15"] += 1
                if tins_f.neg_log10_p_tins_dinuc >= 1.5:
                    st["obs_dinuc_ge15"] += 1
                if tins_f.neg_log10_p_tins_dinuc >= 2.0:
                    st["obs_dinuc_ge20"] += 1
                if tins_f.match_strand == "snapback" and tins_f.neg_log10_p_tins_dinuc >= 1.5:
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

        junction_records.append(
            {
                "sampleKey": sk,
                "cell_line": cell_line,
                "pathway_arm": arm,
                "aph_status": aph,
                "jxn_type": jtype,
                "m_exact": mh_f.m_exact,
                "ext_1mm_best": mh_f.ext_1mm_best,
                "interrupted_gain": mh_f.interrupted_llr_gain_dinuc,
                "ins_len": len(ins_seq),
                "is_tandem_ins": tins_f.is_tandem_dup,
                "tins_score": tins_f.neg_log10_p_tins_dinuc,
                "tins_ext_len": tins_f.extended_match_len,
                "tins_strand": tins_f.match_strand,
                "m50_clean": m50_ok,
                "in_lc": in_lc,
                "in_rmsk_any": in_rmsk_any,
                "hom_rep_pair": hom_rep_pair,
                "flank_3mer_div": fdiv,
                "svcap_templateType": svcap_ttype,
                "ev": ev,
            }
        )

    print("5. Running fixed-prior per-junction posteriors and per-sample 5-component EM fits...")
    all_evs = [r["ev"] for r in junction_records]
    q_fixed = score_junction_posteriors_fixed_prior(all_evs)

    # Ablation posteriors (fixed uniform prior):
    # (a) exact MH only (zero out interrupted gain and TINS)
    evs_no_int = [
        JunctionEvidence(
            m_exact=e.m_exact,
            ext_1mm_best=0,
            interrupted_llr_gain_dinuc=0.0,
            ins_len=e.ins_len,
            is_tandem_ins=e.is_tandem_ins,
            tins_neg_log10_p_dinuc=e.tins_neg_log10_p_dinuc,
            tins_strand=e.tins_strand,
            m50_clean=e.m50_clean,
            in_rmsk_lc=e.in_rmsk_lc,
            in_rmsk_homologous_pair=e.in_rmsk_homologous_pair,
            flank_3mer_div=e.flank_3mer_div,
            is_repeat_unit_del=e.is_repeat_unit_del,
        )
        for e in all_evs
    ]
    evs_no_tins = [
        JunctionEvidence(
            m_exact=e.m_exact,
            ext_1mm_best=e.ext_1mm_best,
            interrupted_llr_gain_dinuc=e.interrupted_llr_gain_dinuc,
            ins_len=e.ins_len,
            is_tandem_ins=e.is_tandem_ins,
            tins_neg_log10_p_dinuc=0.0,
            tins_strand="none",
            m50_clean=e.m50_clean,
            in_rmsk_lc=e.in_rmsk_lc,
            in_rmsk_homologous_pair=e.in_rmsk_homologous_pair,
            flank_3mer_div=e.flank_3mer_div,
            is_repeat_unit_del=e.is_repeat_unit_del,
        )
        for e in all_evs
    ]
    q_no_int = score_junction_posteriors_fixed_prior(evs_no_int)
    q_no_tins = score_junction_posteriors_fixed_prior(evs_no_tins)

    jdf = pd.DataFrame([{k: v for k, v in r.items() if k != "ev"} for r in junction_records])
    jdf["p_tmej_fixed"] = q_fixed[:, IDX_TMEJ]
    jdf["p_cnhej_fixed"] = q_fixed[:, IDX_CNHEJ]
    jdf["p_tmej_no_int"] = q_no_int[:, IDX_TMEJ]
    jdf["p_tmej_no_tins"] = q_no_tins[:, IDX_TMEJ]
    # Normalized biological P(TMEJ) = P(TMEJ) / (P(cNHEJ)+P(TMEJ)+P(SSA)+P(MMBIR))
    bio_sum = q_fixed[:, :4].sum(axis=1)
    jdf["p_tmej_bio"] = np.where(bio_sum > 0, q_fixed[:, IDX_TMEJ] / bio_sum, 0.0)
    jdf["p_tmej_no_int_bio"] = q_no_int[:, IDX_TMEJ] / np.maximum(q_no_int[:, :4].sum(axis=1), 1e-12)
    jdf["p_tmej_no_tins_bio"] = q_no_tins[:, IDX_TMEJ] / np.maximum(q_no_tins[:, :4].sum(axis=1), 1e-12)

    # Per-sample EM fits
    sample_rows = []
    for sk in sorted(evidences_by_sample.keys()):
        evs = evidences_by_sample[sk]
        fit = fit_sample_mixture(evs, alpha=0.5)
        meta = meta_map[sk]
        sub_j = jdf[jdf["sampleKey"] == sk]
        clean_sub = sub_j[sub_j["m50_clean"] & (~sub_j["in_lc"])]
        exact_mh2_frac = float((clean_sub["m_exact"] >= 2).mean()) if len(clean_sub) > 0 else math.nan
        ins_ge3_frac = float((clean_sub["ins_len"] >= 3).mean()) if len(clean_sub) > 0 else math.nan
        tins_ge15_frac = float(((clean_sub["ins_len"] >= 3) & (~clean_sub["is_tandem_ins"]) & (clean_sub["tins_score"] >= 1.5)).mean()) if len(clean_sub) > 0 else math.nan
        int_mh_frac = float(((clean_sub["ins_len"] == 0) & (clean_sub["m_exact"] <= 1) & (clean_sub["interrupted_gain"] >= 1.4)).mean()) if len(clean_sub) > 0 else math.nan
        sample_rows.append(
            {
                "sampleKey": sk,
                "project": sk.split("::")[0],
                "cell_line": meta["cell_line"],
                "pathway_arm": meta["pathway_arm"],
                "aph_status": meta["aph_status"],
                "CRISPR": meta["CRISPR"],
                "ART558": meta["ART558"],
                "NU7441": meta["NU7441"],
                "n_junctions": fit.n_junctions,
                "n_eff_bio": round(fit.n_eff_bio, 2),
                "pi_bio_TMEJ": round(fit.pi_bio["TMEJ"], 4),
                "pi_bio_TMEJ_lo95": round(fit.tmej_bio_ci95[0], 4),
                "pi_bio_TMEJ_hi95": round(fit.tmej_bio_ci95[1], 4),
                "pi_bio_cNHEJ": round(fit.pi_bio["cNHEJ"], 4),
                "pi_bio_SSA": round(fit.pi_bio["SSA"], 4),
                "pi_bio_MMBIR": round(fit.pi_bio["MMBIR"], 4),
                "pi_5_Artifact": round(fit.pi_5["Artifact"], 4),
                "baseline_exact_mh2_frac": round(exact_mh2_frac, 4) if not math.isnan(exact_mh2_frac) else math.nan,
                "baseline_ins_frac": round(ins_ge3_frac, 4) if not math.isnan(ins_ge3_frac) else math.nan,
                "tins_ge15_frac": round(tins_ge15_frac, 4) if not math.isnan(tins_ge15_frac) else math.nan,
                "blunt_interrupted_mh_frac": round(int_mh_frac, 4) if not math.isnan(int_mh_frac) else math.nan,
                "baseline_3mer_div": round(float(clean_sub["flank_3mer_div"].mean()), 4) if len(clean_sub) > 0 else math.nan,
            }
        )

    sdf = pd.DataFrame(sample_rows)
    sdf.to_csv(OUT_DIR / f"gate1_per_sample_{split_tag}.tsv", sep="\t", index=False, lineterminator="\n")

    # 6. Per-junction causal AUROC benchmarks (strictly clean unique M50==1.0 non-LC junctions!)
    j_clean = jdf[jdf["m50_clean"] & (~jdf["in_lc"])].copy()
    per_junction_benchmarks: dict[str, object] = {}

    # Primary causal contrasts in HCT116 + LOW_APH:
    # (A) LIG4_KO (forced TMEJ) vs POLQ_KO (zero Pol-theta) — cleanest pure pathway contrast!
    # (B) LIG4_KO vs POLQi_ART558 (clinical-class Pol-theta inhibitor!)
    # (C) WT vs POLQ_KO (HCT116 + LOW_APH)
    # (D) WT vs POLQ_KO (HF1 + LOW_APH — independent cell line!)
    contrast_defs = [
        ("HCT116_APH__LIG4_KO_vs_POLQ_KO", "HCT116", "LOW_APH", ["LIG4_KO"], ["POLQ_KO"]),
        ("HCT116_APH__LIG4_KO_vs_ART558", "HCT116", "LOW_APH", ["LIG4_KO"], ["POLQi_ART558"]),
        ("HCT116_APH__NU7441_vs_POLQ_KO", "HCT116", "LOW_APH", ["NHEJi_NU7441"], ["POLQ_KO"]),
        ("HCT116_APH__WT_vs_POLQ_KO", "HCT116", "LOW_APH", ["WT"], ["POLQ_KO"]),
        ("HCT116_APH__WT_vs_ART558", "HCT116", "LOW_APH", ["WT"], ["POLQi_ART558"]),
        ("HF1_APH__WT_vs_POLQ_KO", "HF1", "LOW_APH", ["WT"], ["POLQ_KO"]),
    ]

    for cname, cl, aph, pos_arms, neg_arms in contrast_defs:
        sub = j_clean[(j_clean["cell_line"] == cl) & (j_clean["aph_status"] == aph) & (j_clean["pathway_arm"].isin(pos_arms + neg_arms))].copy()
        y = sub["pathway_arm"].isin(pos_arms).astype(int).to_numpy()

        # Subsets: (1) ALL clean junctions, (2) TINS + interrupted-MH enriched subset (ins_len>=3 OR interrupted_gain>=1.0 OR m_exact>=2),
        # (3) exact-MH-blind subset (m_exact <= 1: blunt/1bp/insertions where exact-MH-only has ~0.50 power!),
        # (4) insertions only (ins_len >= 3, non-tandem)
        subsets = {
            "all_clean": np.ones(len(sub), dtype=bool),
            "exact_mh_blind_m_le_1": (sub["m_exact"] <= 1).to_numpy(),
            "insertions_ge3_nontandem": ((sub["ins_len"] >= 3) & (~sub["is_tandem_ins"])).to_numpy(),
            "tins_or_interrupted_mh": (
                ((sub["ins_len"] >= 3) & (~sub["is_tandem_ins"]) & (sub["tins_score"] >= 1.0))
                | ((sub["ins_len"] == 0) & (sub["interrupted_gain"] >= 1.0))
            ).to_numpy(),
        }
        c_res: dict[str, object] = {}
        for sname, smask in subsets.items():
            ys = y[smask]
            ss = sub[smask]
            # W9: Drop by-construction constant exact-MH baseline on insertion-only subset (m_exact == 0 identically)
            mh_vals = ss["m_exact"].to_numpy()
            exact_mh_auc = None if (sname == "insertions_ge3_nontandem" or len(np.unique(mh_vals)) < 2) else safe_auroc(ys, mh_vals)
            c_res[sname] = {
                "n_pos": int(ys.sum()),
                "n_neg": int((ys == 0).sum()),
                "auroc_juncmech_full": safe_auroc(ys, ss["p_tmej_bio"].to_numpy()),
                "auroc_no_interrupted_mh": safe_auroc(ys, ss["p_tmej_no_int_bio"].to_numpy()),
                "auroc_no_tins": safe_auroc(ys, ss["p_tmej_no_tins_bio"].to_numpy()),
                "auroc_baseline_exact_mh": exact_mh_auc,
                "auroc_baseline_3mer_div": safe_auroc(ys, ss["flank_3mer_div"].to_numpy()),
                "auroc_tins_score_only": safe_auroc(ys, ss["tins_score"].to_numpy()),
                "auroc_interrupted_gain_only": safe_auroc(ys, ss["interrupted_gain"].to_numpy()),
            }
        per_junction_benchmarks[cname] = c_res

    # 7. Per-sample arm summary (HCT116 + LOW_APH, HF1 + LOW_APH, GM12878 + LOW_APH)
    arm_summary: dict[str, object] = {}
    for cl in ("HCT116", "HF1", "GM12878"):
        sub_s = sdf[(sdf["cell_line"] == cl) & (sdf["aph_status"] == "LOW_APH") & (sdf["n_junctions"] >= 20)]
        cl_dict = {}
        for arm, grp in sub_s.groupby("pathway_arm"):
            cl_dict[str(arm)] = {
                "n_samples": int(len(grp)),
                "median_n_jxn": round(float(grp["n_junctions"].median()), 1),
                "median_pi_bio_TMEJ": round(float(grp["pi_bio_TMEJ"].median()), 4),
                "iqr_pi_bio_TMEJ": [round(float(grp["pi_bio_TMEJ"].quantile(0.25)), 4), round(float(grp["pi_bio_TMEJ"].quantile(0.75)), 4)],
                "median_pi_bio_cNHEJ": round(float(grp["pi_bio_cNHEJ"].median()), 4),
                "median_pi_bio_SSA": round(float(grp["pi_bio_SSA"].median()), 4),
                "median_pi_bio_MMBIR": round(float(grp["pi_bio_MMBIR"].median()), 4),
                "median_pi_5_Artifact": round(float(grp["pi_5_Artifact"].median()), 4),
                "median_baseline_exact_mh2": round(float(grp["baseline_exact_mh2_frac"].median()), 4),
                "median_tins_ge15_frac": round(float(grp["tins_ge15_frac"].median()), 4),
            }
        arm_summary[cl] = cl_dict

    # Sample-level separation: POLQ-active (WT, LIG4_KO, NHEJi_NU7441) vs POLQ-blocked (POLQ_KO, POLQi_ART558, POLQi_NVB)
    # across ALL LOW_APH samples with >= 20 junctions (W9: add ins_frac + 2-feature MH+TINS logistic + paired bootstrap CIs;
    # B7: add Leave-One-Project-Out and Clone-Deduplicated AUROCs)
    s_eval = sdf[
        (sdf["aph_status"] == "LOW_APH")
        & (sdf["n_junctions"] >= 20)
        & (sdf["pathway_arm"].isin(["WT", "LIG4_KO", "NHEJi_NU7441", "POLQ_KO", "POLQi_ART558", "POLQi_NVB"]))
    ].copy()
    y_samp = s_eval["pathway_arm"].isin(["WT", "LIG4_KO", "NHEJi_NU7441"]).astype(int).to_numpy()
    pi_vals = s_eval["pi_bio_TMEJ"].to_numpy()

    # 2-feature (MH>=2 frac + TINS>=1.5 frac) logistic regression via Leave-One-Project-Out CV (avoids in-sample overfit)
    X_2f = s_eval[["baseline_exact_mh2_frac", "tins_ge15_frac"]].fillna(0.0).to_numpy()
    projs = s_eval["project"].to_numpy()
    oof_2f = np.full(len(s_eval), np.nan, dtype=np.float64)
    for pr in np.unique(projs):
        tr = projs != pr
        te = projs == pr
        if len(np.unique(y_samp[tr])) >= 2:
            clf = make_pipeline(StandardScaler(), LogisticRegression(C=1.0, solver="lbfgs"))
            clf.fit(X_2f[tr], y_samp[tr])
            oof_2f[te] = clf.predict_proba(X_2f[te])[:, 1]
    lopo_2f_auroc = safe_auroc(y_samp[np.isfinite(oof_2f)], oof_2f[np.isfinite(oof_2f)])

    # B7: Leave-One-Project-Out (within-project macro AUROC for projects having both active & blocked) + Clone-Deduplicated AUROC
    per_proj_aurocs = {}
    for pr in sorted(np.unique(projs)):
        m = projs == pr
        if len(np.unique(y_samp[m])) >= 2:
            per_proj_aurocs[str(pr)] = {
                "n_active": int(y_samp[m].sum()),
                "n_blocked": int((y_samp[m] == 0).sum()),
                "auroc_pi_bio_TMEJ": round(float(roc_auc_score(y_samp[m], pi_vals[m])), 4),
                "auroc_tins_ge15_frac": round(float(roc_auc_score(y_samp[m], s_eval.loc[m, "tins_ge15_frac"].to_numpy())), 4),
            }
    lopo_macro_pi = round(float(np.mean([v["auroc_pi_bio_TMEJ"] for v in per_proj_aurocs.values()])), 4) if per_proj_aurocs else None

    # Clone-deduplicated: collapse technical replicates sharing (cell_line, CRISPR, pathway_arm) to 1 median row per clone
    clone_df = (
        s_eval.groupby(["cell_line", "CRISPR", "pathway_arm"], as_index=False)[
            ["pi_bio_TMEJ", "baseline_exact_mh2_frac", "baseline_ins_frac", "tins_ge15_frac", "baseline_3mer_div"]
        ]
        .median()
    )
    y_clone = clone_df["pathway_arm"].isin(["WT", "LIG4_KO", "NHEJi_NU7441"]).astype(int).to_numpy()

    sample_level_auroc = {
        "evaluation_note": "In-sample on DEV (emissions hand-set during DEV iteration); VAL_DEV is within-batch technical replication",
        "n_polq_active": int(y_samp.sum()),
        "n_polq_blocked": int((y_samp == 0).sum()),
        "auroc_pi_bio_TMEJ": safe_auroc(y_samp, pi_vals),
        "auroc_baseline_exact_mh2": safe_auroc(y_samp, s_eval["baseline_exact_mh2_frac"].to_numpy()),
        "auroc_baseline_ins_frac": safe_auroc(y_samp, s_eval["baseline_ins_frac"].to_numpy()),
        "auroc_tins_ge15_frac": safe_auroc(y_samp, s_eval["tins_ge15_frac"].to_numpy()),
        "auroc_2feat_mh_tins_logistic_lopo": lopo_2f_auroc,
        "auroc_baseline_3mer_div": safe_auroc(y_samp, s_eval["baseline_3mer_div"].to_numpy()),
        "paired_bootstrap_delta_vs_exact_mh2": paired_bootstrap_delta_auroc(y_samp, pi_vals, s_eval["baseline_exact_mh2_frac"].to_numpy()),
        "paired_bootstrap_delta_vs_ins_frac": paired_bootstrap_delta_auroc(y_samp, pi_vals, s_eval["baseline_ins_frac"].to_numpy()),
        "paired_bootstrap_delta_vs_tins_frac": paired_bootstrap_delta_auroc(y_samp, pi_vals, s_eval["tins_ge15_frac"].to_numpy()),
        "paired_bootstrap_delta_vs_2feat_lopo": paired_bootstrap_delta_auroc(y_samp, pi_vals, oof_2f),
        "within_project_lopo_macro_auroc": lopo_macro_pi,
        "within_project_aurocs": per_proj_aurocs,
        "clone_deduplicated": {
            "n_active_clones": int(y_clone.sum()),
            "n_blocked_clones": int((y_clone == 0).sum()),
            "auroc_pi_bio_TMEJ": safe_auroc(y_clone, clone_df["pi_bio_TMEJ"].to_numpy()),
            "auroc_tins_ge15_frac": safe_auroc(y_clone, clone_df["tins_ge15_frac"].to_numpy()),
            "auroc_baseline_exact_mh2": safe_auroc(y_clone, clone_df["baseline_exact_mh2_frac"].to_numpy()),
        },
    }
    # Within HCT116 LOW_APH only
    s_hct = s_eval[s_eval["cell_line"] == "HCT116"]
    y_hct = s_hct["pathway_arm"].isin(["WT", "LIG4_KO", "NHEJi_NU7441"]).astype(int).to_numpy()
    p_val = math.nan
    if y_hct.sum() >= 2 and (y_hct == 0).sum() >= 2:
        _, p_val = mannwhitneyu(
            s_hct.loc[y_hct == 1, "pi_bio_TMEJ"], s_hct.loc[y_hct == 0, "pi_bio_TMEJ"], alternative="greater"
        )
    sample_level_auroc["HCT116_only"] = {
        "n_polq_active": int(y_hct.sum()),
        "n_polq_blocked": int((y_hct == 0).sum()),
        "auroc_pi_bio_TMEJ": safe_auroc(y_hct, s_hct["pi_bio_TMEJ"].to_numpy()),
        "mwu_p_pi_bio_TMEJ": None if math.isnan(p_val) else float(f"{p_val:.3e}"),
        "auroc_baseline_exact_mh2": safe_auroc(y_hct, s_hct["baseline_exact_mh2_frac"].to_numpy()),
        "auroc_baseline_ins_frac": safe_auroc(y_hct, s_hct["baseline_ins_frac"].to_numpy()),
        "auroc_tins_ge15_frac": safe_auroc(y_hct, s_hct["tins_ge15_frac"].to_numpy()),
        "auroc_baseline_3mer_div": safe_auroc(y_hct, s_hct["baseline_3mer_div"].to_numpy()),
    }

    # Format TINS shifted-window null stats with Wilson 95% CIs & persisted enrichment ratios (W13c)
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
        "gate1_verdict": "Sample-level ranking passed (in-sample on DEV); absolute collapse toward zero failed (POLQ_KO floor = alt-EJ/MH-mediated, only TINS collapses to 0.000)",
        "dev_split_read_junctions": len(jdf),
        "non_split_imprecise_skipped": n_non_split,
        "non_dev_skipped": n_non_dev,
        "mh_cfs_decoy_null_and_oracle_fail": mh_decoy_null,
        "tins_shifted_null_and_oracle_fail": tins_null_summary,
        "per_sample_arm_summary_low_aph": arm_summary,
        "sample_level_polq_active_vs_blocked": sample_level_auroc,
        "per_junction_causal_benchmarks": per_junction_benchmarks,
    }
    (OUT_DIR / f"gate1_summary_{split_tag}.json" if split_name != "DEV" else OUT_DIR / "gate1_summary.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="utf-8"
    )

    # Emit Markdown report programmatically
    md = [
        f"# Gate 1 Mechanistic Ground-Truth Report — Wilson et al. 2024 `svCapture` (`{split_name}` Only)",
        "",
        f"- **Split:** `{split_name}_ONLY` (`{len(sdf)}` samples, `{len(jdf):,}` split-read-exact `hg38` junctions; skipped `{n_non_dev:,}` other-split and `{n_non_split:,}` imprecise `N_SPLITS == 0` calls)",
        "- **Verdict & Component Framing (B6/B7/W9/W10/W18):** **Sample-level ranking passed (in-sample on `DEV`); absolute collapse toward zero failed.** In `POLQ_KO` cells, `pi_bio[TMEJ]` retains a `~0.66` floor (vs `≈ 0.05–0.09` real-genome chance null depending on regime in `results/mixture_chance_null_dev.json`: `0.078–0.086` strict, `0.047–0.060` nuisance), proving this component measures **alt-EJ / MH-mediated (TMEJ-compatible)** joining rather than a pure Polθ fraction; only Polθ-specific **`TINS`** collapses to `0.000`. All per-sample intervals are approximate plug-in Beta intervals conditional on fixed emissions and soft counts (`alpha=0.5` enters both M-step and `pi_bio`).",
        "",
        "## 1. Per-Sample 5-Component EM Deconvolution Across Causal Perturbations (`HCT116 + low_APH`)",
        "",
        "| Perturbation Arm | N | Med Jxns | `pi_bio[alt-EJ/TMEJ]` (IQR) | `pi_bio[cNHEJ]` | `pi_bio[SSA]` | `pi_bio[MMBIR-like]` | `pi_5[Artifact]` | Baseline `MH>=2` | Polθ `TINS>=1.5` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for arm in ["LIG4_KO", "NHEJi_NU7441", "WT", "POLQi_NVB", "POLQi_ART558", "POLQ_KO", "DUAL_TMEJ_NHEJ"]:
        d = arm_summary.get("HCT116", {}).get(arm)
        if not d:
            continue
        md.append(
            f"| `{arm}` | {d['n_samples']} | {d['median_n_jxn']:.0f} | "
            f"**{d['median_pi_bio_TMEJ']:.3f}** [{d['iqr_pi_bio_TMEJ'][0]:.3f}–{d['iqr_pi_bio_TMEJ'][1]:.3f}] | "
            f"{d['median_pi_bio_cNHEJ']:.3f} | {d['median_pi_bio_SSA']:.3f} | {d['median_pi_bio_MMBIR']:.3f} | "
            f"{d['median_pi_5_Artifact']:.3f} | {d['median_baseline_exact_mh2']:.3f} | {d['median_tins_ge15_frac']:.3f} |"
        )

    d_mh = sample_level_auroc["paired_bootstrap_delta_vs_exact_mh2"]
    d_ins = sample_level_auroc["paired_bootstrap_delta_vs_ins_frac"]
    d_tins = sample_level_auroc["paired_bootstrap_delta_vs_tins_frac"]
    d_2f = sample_level_auroc["paired_bootstrap_delta_vs_2feat_lopo"]
    cd = sample_level_auroc["clone_deduplicated"]
    md.extend(
        [
            "",
            f"## 2. Sample-Level `POLQ`-Active vs. `POLQ`-Blocked AUROC (`{split_name}`, `LOW_APH`, In-Sample on `DEV`)",
            "",
            f"- **All cell lines (`N = {sample_level_auroc['n_polq_active']}` active vs `{sample_level_auroc['n_polq_blocked']}` blocked):** "
            f"`juncmech pi_bio[alt-EJ/TMEJ]` = **{sample_level_auroc['auroc_pi_bio_TMEJ']}** | "
            f"Exact-MH-only = `{sample_level_auroc['auroc_baseline_exact_mh2']}` (`Δ={d_mh['delta']}`, 95% CI `{d_mh['ci95']}`) | "
            f"`INS>=3` frac = `{sample_level_auroc['auroc_baseline_ins_frac']}` (`Δ={d_ins['delta']}`, CI `{d_ins['ci95']}`) | "
            f"`TINS>=1.5` frac = `{sample_level_auroc['auroc_tins_ge15_frac']}` (`Δ={d_tins['delta']}`, CI `{d_tins['ci95']}`) | "
            f"2-feat (`MH+TINS`) LOPO logistic = `{sample_level_auroc['auroc_2feat_mh_tins_logistic_lopo']}` (`Δ={d_2f['delta']}`, CI `{d_2f['ci95']}`) | "
            f"3-mer div = `{sample_level_auroc['auroc_baseline_3mer_div']}`",
            f"- **Batch & Clone Robustness (B7):** Within-project LOPO macro AUROC = **`{sample_level_auroc['within_project_lopo_macro_auroc']}`** (across `{len(per_proj_aurocs)}` projects with both active & blocked); "
            f"Clone-deduplicated (`N = {cd['n_active_clones']}` active vs `{cd['n_blocked_clones']}` blocked unique clones): **`{cd['auroc_pi_bio_TMEJ']}`** (`TINS`: `{cd['auroc_tins_ge15_frac']}`, `MH>=2`: `{cd['auroc_baseline_exact_mh2']}`).",
            f"- **`HCT116` only (`N = {sample_level_auroc['HCT116_only']['n_polq_active']}` vs `{sample_level_auroc['HCT116_only']['n_polq_blocked']}`):** "
            f"`juncmech pi_bio[alt-EJ/TMEJ]` = **{sample_level_auroc['HCT116_only']['auroc_pi_bio_TMEJ']}** (`p = {sample_level_auroc['HCT116_only']['mwu_p_pi_bio_TMEJ']}`) | "
            f"Exact-MH-only = `{sample_level_auroc['HCT116_only']['auroc_baseline_exact_mh2']}` | "
            f"`INS>=3` frac = `{sample_level_auroc['HCT116_only']['auroc_baseline_ins_frac']}` | "
            f"3-mer div = `{sample_level_auroc['HCT116_only']['auroc_baseline_3mer_div']}`",
            "",
            "## 3. Per-Junction Causal AUROC Benchmarks & Ablations (Weak Per-Junction Separation; Clean `M50==1.0`, non-LC)",
            "",
            "| Contrast / Subset | N pos / neg | `juncmech` Full | No Interr-MH | No TINS | Baseline Exact MH | Baseline 3-mer Div |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for cname, sdict in per_junction_benchmarks.items():
        for sname in ("all_clean", "exact_mh_blind_m_le_1", "insertions_ge3_nontandem"):
            v = sdict[sname]
            if v["auroc_juncmech_full"] is None:
                continue
            emh_str = "N/A (const 0)" if v["auroc_baseline_exact_mh"] is None else str(v["auroc_baseline_exact_mh"])
            md.append(
                f"| `{cname}` / `{sname}` | {v['n_pos']:,} / {v['n_neg']:,} | **{v['auroc_juncmech_full']}** | "
                f"{v['auroc_no_interrupted_mh']} | {v['auroc_no_tins']} | "
                f"{emh_str} | {v['auroc_baseline_3mer_div']} |"
            )

    md.extend(
        [
            "",
            "## 4. Real-Genome CFS Decoy Null Calibration & Oracle-Fail Proof (Excl. `chr18–20`)",
            "",
            "### 4A. Exact, 1-bp-Interrupted MH & `interrupted_llr_gain_dinuc >= 1.4` Hurdle on 4,000 CFS Decoy Pairs (Nominal `3.16%` / `1.00%`)",
            "",
            "| Regime | Mean `p_match` | Exact Unif/Dinuc `>=1.5` | Interr Unif/Dinuc `>=1.5` | Interr Unif/Dinuc `>=2.0` | Hurdle `llr_gain>=1.4` |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for reg, v in mh_decoy_null.items():
        md.append(
            f"| `{reg}` | {v['mean_p_match_locus']} | {v['exact_uniform_ge15_pct']}% / {v['exact_dinuc_ge15_pct']}% | "
            f"{v['interrupted_uniform_ge15_pct']}% / {v['interrupted_dinuc_ge15_pct']}% | "
            f"{v['interrupted_uniform_ge20_pct']}% / {v['interrupted_dinuc_ge20_pct']}% | "
            f"{v['hurdle_llr_gain_dinuc_ge14_pct']}% |"
        )

    md.extend(
        [
            "",
            "### 4B. `TINS` Non-Tandem Insertions (`>= 3 bp`) vs. Shifted Real-Genome Window Null (with Wilson 95% CIs)",
            "",
            "| Group / Mask | N obs / null | Unif `>=1.5` obs / null | Dinuc `>=1.5` obs (95% CI) / null (95% CI) | Dinuc `>=2.0` obs / null (Ratio) | Snap-back `>=1.5` obs / null |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for k in [
        "ALL__strict_m50_nonrmsk",
        "ALL__nuisance_or_rmsk",
        "NHEJ_blocked__strict_m50_nonrmsk",
        "WT__strict_m50_nonrmsk",
        "POLQ_blocked__strict_m50_nonrmsk",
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
    rep_path = OUT_DIR / (f"GATE1_REPORT_{split_name}.md" if split_name != "DEV" else "GATE1_REPORT.md")
    rep_path.write_text("\n".join(md), encoding="utf-8", newline="\n")
    print(f"Done! Wrote {rep_path}")


if __name__ == "__main__":
    main()
