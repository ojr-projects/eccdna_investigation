"""Gate 0: 1-Hour Local Feasibility & Power Check on Open PCAWG (DEV Split Only).

Measures on DEV ICGC PCAWG donors (VAL_DEV and VAULT_FINAL strictly sealed via SplitGuard):
  1. Per-tumor junction counts: DEL >= 5 bp, DEL >= 12 bp, TMEJ-MH DEL (2 <= m < L),
     INS >= 3 bp / >= 5 bp / >= 6 bp, and unique-mappable (Umap M50 == 1.0) non-repeat yields.
  2. Exact local +-100 bp TINS candidates split into:
       - tandem_dup (immediate adjacent + copy)
       - direct_non_tandem_tins (+ copy inside +-100 bp, non-adjacent)
       - snapback_inv_tins (revcomp copy inside +-100 bp)
     benchmarked against a real-genome shifted-window empirical null + oracle-fail check
     (naive unmasked vs. Umap M50 == 1.0 + non-RepeatMasker).
  3. Per-tumor subclonal junction power using exact purity + local CNA -> CCF_1 + binomial test,
     evaluating the pre-registered Kill/Pivot Trigger (median >= 15 subclonal junctions per HRD tumor).
  4. HRD (BRCA1/2 drivers, ID6-high, SBS3-high) vs. HRP within-cohort contrasts alongside
     trivial baselines (exact MH / ID6 fraction, 3-mer diversity, SBS3).
"""

from __future__ import annotations

import csv
import gzip
import json
import math
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom, mannwhitneyu

from juncmech.coords import exact_deletion_mh, flank_kmer_diversity, iter_fasta_chroms, normalize_chrom
from juncmech.splits import load_pcawg_split_guard
from juncmech.tins import scan_exact_tins
from juncmech.tracks import IntervalIndex, load_bed_index, load_rmsk_indices

REPO_ROOT = Path(__file__).resolve().parents[1]
SHARED_PCAWG = Path("/home/oliver/data/weft_shared/pcawg")
HG19_FA = SHARED_PCAWG / "hg19.fa.gz"
HG19_RMSK = Path("/home/oliver/data/weft_shared/annotations/hg19_rmsk.txt.gz")
PCAWG_MAF = SHARED_PCAWG / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
SBS_CSV = SHARED_PCAWG / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv"

DATA_DIR = REPO_ROOT / "data"
META_DIR = DATA_DIR / "pcawg_meta"
UMAP_M50_EQ1_BED = DATA_DIR / "umap" / "hg19.k50.umap_m50_eq1.bed.gz"
UMAP_S50_BED = DATA_DIR / "umap" / "hg19.k50.umap.bed.gz"

OUT_DIR = REPO_ROOT / "results" / "gate0"

AUTOSOMES = frozenset({f"chr{i}" for i in range(1, 23)})
ALL_CHROMS = AUTOSOMES | {"chrX", "chrY"}
HRR_GENES = frozenset({"BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D"})
BRCA_GENES = frozenset({"BRCA1", "BRCA2"})


def load_dev_metadata(guard) -> tuple[pd.DataFrame, dict[str, str]]:
    """Build 1-row-per-DEV-donor metadata table (ICGC open WGS preferred aliquots)."""
    # 1. Preferred aliquots & purity/ploidy/coverage from icgc_sample_annotations_summary_table.txt
    ann = pd.read_csv(META_DIR / "icgc_sample_annotations_summary_table.txt", sep="\t", dtype=str)
    # FIRST FILTER: strict DEV guard (donor + aliquot)
    ann = ann[
        ann["icgc_donor_id"].isin(guard.allowed_donors) & ann["tumour_aliquot_id"].isin(guard.allowed_aliquots)
    ].copy()
    # Keep preferred aliquot per donor (fallback: first)
    ann["is_pref_num"] = (ann["is_preferred"].str.upper() == "TRUE").astype(int)
    ann = ann.sort_values(["icgc_donor_id", "is_pref_num", "tumour_aliquot_id"], ascending=[True, False, True])
    ann = ann.drop_duplicates(subset=["icgc_donor_id"], keep="first").copy()

    for col in [
        "purity",
        "ploidy",
        "cov_tumour",
        "nrpcc",
        "num_subclones",
        "num_clonal_indels",
        "num_subclonal_indels",
        "num_clonal_svs",
        "num_subclonal_svs",
    ]:
        ann[col] = pd.to_numeric(ann[col], errors="coerce")

    # Map aliquot -> specimen via splits manifest (guarded aliquots only)
    ali_df = pd.read_csv(REPO_ROOT / "splits" / "pcawg_aliquot_splits.tsv", sep="\t", dtype=str)
    ali_df = ali_df[ali_df["aliquot_id"].isin(guard.allowed_aliquots)].copy()
    aliquot_to_spec = dict(zip(ali_df["aliquot_id"], ali_df["icgc_specimen_id"]))
    ann["icgc_specimen_id"] = ann["tumour_aliquot_id"].map(aliquot_to_spec)

    # 2. ID83 signatures (ID6) keyed by icgc_specimen_id
    id_df = pd.read_csv(META_DIR / "PCAWG_SigProfiler_ID_signatures_in_samples.csv")
    id_df = id_df[id_df["Sample Names"].isin(guard.allowed_specimens)].copy()
    id_cols = [c for c in id_df.columns if c.startswith("ID")]
    id_df["id_total"] = id_df[id_cols].sum(axis=1)
    id_df["id6_count"] = id_df["ID6"]
    id_df["id6_frac"] = np.where(id_df["id_total"] > 0, id_df["ID6"] / id_df["id_total"], 0.0)
    id_df = id_df[["Sample Names", "id_total", "id6_count", "id6_frac"]].drop_duplicates("Sample Names")

    # 3. SBS signatures (SBS3) keyed by icgc_specimen_id
    sbs_df = pd.read_csv(SBS_CSV)
    sbs_df = sbs_df[sbs_df["Sample Names"].isin(guard.allowed_specimens)].copy()
    sbs_cols = [c for c in sbs_df.columns if c.startswith("SBS")]
    sbs_df["sbs_total"] = sbs_df[sbs_cols].sum(axis=1)
    sbs_df["sbs3_count"] = sbs_df["SBS3"]
    sbs_df["sbs3_frac"] = np.where(sbs_df["sbs_total"] > 0, sbs_df["SBS3"] / sbs_df["sbs_total"], 0.0)
    sbs_df = sbs_df[["Sample Names", "sbs_total", "sbs3_count", "sbs3_frac"]].drop_duplicates("Sample Names")

    # 4. Somatic/germline BRCA1/2 & HRR drivers (TableS3) keyed by sample_id (= tumour_aliquot_id)
    drv = pd.read_csv(
        META_DIR / "TableS3_panorama_driver_mutations_ICGC_samples.public.tsv.gz",
        sep="\t",
        dtype=str,
    )
    drv = drv[drv["sample_id"].isin(guard.allowed_aliquots)].copy()
    brca_any = set(drv[drv["gene"].isin(BRCA_GENES)]["sample_id"])
    brca_biallelic = set(
        drv[
            drv["gene"].isin(BRCA_GENES)
            & drv["biallelic"].notna()
            & (~drv["biallelic"].str.strip().str.lower().isin({"no", "", "na", "nan"}))
        ]["sample_id"]
    )
    hrr_any = set(drv[drv["gene"].isin(HRR_GENES)]["sample_id"])

    meta = ann.merge(id_df, left_on="icgc_specimen_id", right_on="Sample Names", how="left").drop(
        columns=["Sample Names"]
    )
    meta = meta.merge(sbs_df, left_on="icgc_specimen_id", right_on="Sample Names", how="left").drop(
        columns=["Sample Names"]
    )
    meta["brca_driver"] = meta["tumour_aliquot_id"].isin(brca_any)
    meta["brca_biallelic"] = meta["tumour_aliquot_id"].isin(brca_biallelic)
    meta["hrr_driver"] = meta["tumour_aliquot_id"].isin(hrr_any)
    meta["id6_high"] = (meta["id6_count"].fillna(0) >= 50) & (meta["id6_frac"].fillna(0) >= 0.15)
    meta["sbs3_high"] = (meta["sbs3_count"].fillna(0) >= 500) & (meta["sbs3_frac"].fillna(0) >= 0.20)
    meta["hrd_any"] = meta["brca_driver"] | meta["id6_high"]
    meta["hrp_clean"] = (
        (~meta["hrr_driver"])
        & (meta["id6_count"].fillna(0) == 0)
        & (meta["sbs3_count"].fillna(0) == 0)
        & meta["id_total"].notna()
    )

    aliquot_to_donor = dict(zip(meta["tumour_aliquot_id"], meta["icgc_donor_id"]))
    return meta.set_index("icgc_donor_id"), aliquot_to_donor


def load_dev_cna(guard, allowed_preferred_aliquots: set[str]) -> dict[str, dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]]:
    """Load consensus CNA segments (start, end, total_cn) for preferred DEV aliquots only."""
    cna: dict[str, dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]] = {}
    tar_path = META_DIR / "consensus.20170119.somatic.cna.icgc.public.tar.gz"
    with tarfile.open(tar_path, "r:gz") as tf:
        for member in tf.getmembers():
            if not member.isfile() or not member.name.endswith(".txt"):
                continue
            aliquot_id = Path(member.name).name.split(".")[0]
            # FIRST STATEMENT: vault exclusion guard
            if not guard.allow_aliquot(aliquot_id):
                continue
            if aliquot_id not in allowed_preferred_aliquots:
                continue
            fh = tf.extractfile(member)
            assert fh is not None
            per_c: dict[str, list[tuple[int, int, float]]] = defaultdict(list)
            header = fh.readline().decode("utf-8").strip().split("\t")
            c_idx = header.index("chromosome")
            s_idx = header.index("start")
            e_idx = header.index("end")
            t_idx = header.index("total_cn")
            for raw_line in fh:
                parts = raw_line.decode("utf-8").strip().split("\t")
                if len(parts) <= t_idx or parts[t_idx] in ("NA", "", "NaN"):
                    continue
                ch = normalize_chrom(parts[c_idx])
                if ch not in AUTOSOMES:
                    continue
                per_c[ch].append(
                    (int(round(float(parts[s_idx]))) - 1, int(round(float(parts[e_idx]))), float(parts[t_idx]))
                )
            donor_map: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
            for ch, rows in per_c.items():
                rows.sort()
                donor_map[ch] = (
                    np.asarray([r[0] for r in rows], dtype=np.int32),
                    np.asarray([r[1] for r in rows], dtype=np.int32),
                    np.asarray([r[2] for r in rows], dtype=np.float32),
                )
            cna[aliquot_id] = donor_map
    return cna


def lookup_total_cn(
    cna_map: dict[str, dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]],
    aliquot_id: str,
    chrom: str,
    pos0: int,
) -> float:
    by_c = cna_map.get(aliquot_id)
    if by_c is None:
        return math.nan
    tup = by_c.get(chrom)
    if tup is None:
        return math.nan
    starts, ends, cns = tup
    idx = int(np.searchsorted(starts, pos0, side="right")) - 1
    if idx < 0:
        return math.nan
    if pos0 < int(ends[idx]):
        return float(cns[idx])
    return math.nan


def find_matched_null_pos(
    chrom_seq: str,
    pos0: int,
    require_mask: bool,
    m50_idx: IntervalIndex,
    rmsk_all: IntervalIndex,
    chrom: str,
) -> int | None:
    """Return a real-genome shifted locus on the same chrom (+-500 bp up to +-10 kb)."""
    n = len(chrom_seq)
    for shift in (500, -500, 1000, -1000, 2000, -2000, 5000, -5000, 10000, -10000):
        npos = pos0 + shift
        if npos < 150 or npos + 150 >= n:
            continue
        if "N" in chrom_seq[npos - 100 : npos + 100]:
            continue
        if require_mask:
            if not m50_idx.contains_interval(chrom, npos - 25, npos + 25):
                continue
            if rmsk_all.overlaps_interval(chrom, npos - 10, npos + 10):
                continue
        return npos
    return None


def summarize_group(df: pd.DataFrame, mask: pd.Series, cols: list[str]) -> dict[str, object]:
    sub = df[mask]
    out: dict[str, object] = {"n_donors": int(len(sub))}
    if len(sub) == 0:
        return out
    for c in cols:
        vals = sub[c].dropna()
        if len(vals) == 0:
            out[c] = None
        else:
            out[c] = {
                "median": round(float(vals.median()), 3),
                "iqr": [round(float(vals.quantile(0.25)), 3), round(float(vals.quantile(0.75)), 3)],
                "mean": round(float(vals.mean()), 3),
                "pct_ge_15": round(float((vals >= 15).mean() * 100.0), 1),
                "pct_ge_30": round(float((vals >= 30).mean() * 100.0), 1),
            }
    return out


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    guard = load_pcawg_split_guard(("DEV",))

    print("1. Loading DEV metadata and CNA segments...")
    meta, aliquot_to_donor = load_dev_metadata(guard)
    preferred_aliquots = set(aliquot_to_donor.keys())
    cna_map = load_dev_cna(guard, preferred_aliquots)
    print(f"   DEV ICGC donors with annotations: {len(meta)} (CNA loaded for {len(cna_map)} aliquots)")

    print("2. Loading Umap M50==1.0, S50, and RepeatMasker indices...")
    m50_idx = load_bed_index(UMAP_M50_EQ1_BED, allowed_chroms=ALL_CHROMS)
    s50_idx = load_bed_index(UMAP_S50_BED, allowed_chroms=ALL_CHROMS)
    rmsk_all, rmsk_lc = load_rmsk_indices(HG19_RMSK, allowed_chroms=ALL_CHROMS)

    print("3. Streaming PCAWG ICGC MAF (DEV preferred aliquots only)...")
    # Store compact tuples per chromosome:
    # (donor_id, aliquot_id, vt, s0, e0, alt_seq, alt_cnt, ref_cnt, vaf)
    indels_by_chrom: dict[str, list[tuple]] = defaultdict(list)
    vtype_dev_counts: Counter[str] = Counter()
    dev_donors_in_maf: set[str] = set()
    n_non_dev_skipped = 0
    n_non_pref_skipped = 0

    with gzip.open(PCAWG_MAF, "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            # FIRST STATEMENT: strict DEV vault exclusion guard
            donor_id = row["Donor_ID"]
            if not guard.allow_donor(donor_id):
                n_non_dev_skipped += 1
                continue
            aliquot_id = row["Tumor_Sample_Barcode"]
            if aliquot_id not in preferred_aliquots:
                n_non_pref_skipped += 1
                continue
            dev_donors_in_maf.add(donor_id)
            vt = row["Variant_Type"]
            vtype_dev_counts[vt] += 1
            if vt not in ("DEL", "INS"):
                continue
            chrom = normalize_chrom(row["Chromosome"])
            if chrom not in ALL_CHROMS:
                continue
            s1 = int(row["Start_position"])
            e1 = int(row["End_position"])
            if vt == "DEL":
                s0, e0 = s1 - 1, e1
                alt_seq = ""
            else:
                # Verified 100% in verify_pcawg_coordinates.py:
                # INS break_pos0 == Start_position (inserted between s1-1 and s1)
                s0, e0 = s1, s1
                alt_seq = row["Tumor_Seq_Allele2"].upper()
            try:
                t_alt = int(row["t_alt_count"]) if row["t_alt_count"] not in ("", "NA", "None") else -1
                t_ref = int(row["t_ref_count"]) if row["t_ref_count"] not in ("", "NA", "None") else -1
                vaf = float(row["i_VAF"]) if row["i_VAF"] not in ("", "NA", "None") else math.nan
            except ValueError:
                t_alt, t_ref, vaf = -1, -1, math.nan
            indels_by_chrom[chrom].append((donor_id, aliquot_id, vt, s0, e0, alt_seq, t_alt, t_ref, vaf))

    total_dev_indels = sum(len(v) for v in indels_by_chrom.values())
    print(f"   Collected {total_dev_indels:,} DEV DEL/INS rows (skipped {n_non_dev_skipped:,} non-DEV rows)")

    # Per-donor counters
    donor_stats: dict[str, Counter[str]] = defaultdict(Counter)
    donor_div_sum: Counter[str] = Counter()
    donor_div_n: Counter[str] = Counter()

    # Global TINS + oracle-fail counters (stratified by length >=5, >=6 and mask status)
    tins_global: dict[str, Counter[str]] = defaultdict(Counter)
    # Also track per-donor TINS in HRD vs HRP
    donor_ins5_null_hits: Counter[str] = Counter()

    # Purity lookup
    purity_map = meta["purity"].to_dict()
    hrd_map = meta["hrd_any"].to_dict()
    hrp_map = meta["hrp_clean"].to_dict()

    print("4. Scoring junctions chromosome-by-chromosome against hg19 + Umap M50 + RepeatMasker...")
    for chrom, seq in iter_fasta_chroms(HG19_FA, allowed_chroms=set(indels_by_chrom.keys())):
        rows = indels_by_chrom[chrom]
        seq_len = len(seq)
        is_autosome = chrom in AUTOSOMES

        for donor_id, aliquot_id, vt, s0, e0, alt_seq, t_alt, t_ref, vaf in rows:
            if s0 < 150 or e0 + 150 >= seq_len:
                continue

            # Mappability & RepeatMasker context
            if vt == "DEL":
                m50_ok = m50_idx.contains_interval(chrom, s0 - 25, s0) and m50_idx.contains_interval(
                    chrom, e0, e0 + 25
                )
                s50_ok = s50_idx.contains_interval(chrom, s0 - 25, s0) and s50_idx.contains_interval(
                    chrom, e0, e0 + 25
                )
                in_rmsk_all = rmsk_all.overlaps_interval(chrom, s0 - 10, e0 + 10)
                in_rmsk_lc = rmsk_lc.overlaps_interval(chrom, s0 - 10, e0 + 10)
            else:
                m50_ok = m50_idx.contains_interval(chrom, s0 - 25, s0 + 25)
                s50_ok = s50_idx.contains_interval(chrom, s0 - 25, s0 + 25)
                in_rmsk_all = rmsk_all.overlaps_interval(chrom, s0 - 10, s0 + 10)
                in_rmsk_lc = rmsk_lc.overlaps_interval(chrom, s0 - 10, s0 + 10)

            clean_strict = m50_ok and (not in_rmsk_all)
            clean_non_lc = m50_ok and (not in_rmsk_lc)

            # Exact CCF_1 & subclonal classification on autosomes (C_n = 2)
            is_ccf_evaluable = False
            is_subclonal_ccf07 = False
            is_subclonal_stat = False
            is_clonal_stat = False
            depth = t_alt + t_ref if (t_alt > 0 and t_ref >= 0) else 0
            rho = purity_map.get(donor_id, math.nan)
            if is_autosome and depth >= 15 and not math.isnan(rho) and 0.20 <= rho <= 1.0:
                ct = lookup_total_cn(cna_map, aliquot_id, chrom, s0)
                if not math.isnan(ct) and ct >= 1.0:
                    p_clonal1 = rho / (rho * ct + (1.0 - rho) * 2.0)
                    if 0.0 < p_clonal1 <= 1.0:
                        obs_vaf = t_alt / depth
                        ccf1 = obs_vaf / p_clonal1
                        is_ccf_evaluable = True
                        if ccf1 < 0.70:
                            is_subclonal_ccf07 = True
                            p_sub = float(binom.cdf(t_alt, depth, p_clonal1))
                            if p_sub < 0.05:
                                is_subclonal_stat = True
                        elif ccf1 >= 0.80:
                            is_clonal_stat = True

            ds = donor_stats[donor_id]

            if vt == "DEL":
                dlen = e0 - s0
                ds["del_all"] += 1
                if dlen >= 5:
                    ds["del_ge5_all"] += 1
                    if m50_ok:
                        ds["del_ge5_m50"] += 1
                    if s50_ok:
                        ds["del_ge5_s50"] += 1
                    if clean_non_lc:
                        ds["del_ge5_m50_nonlc"] += 1
                    if clean_strict:
                        ds["del_ge5_strict"] += 1
                        # Trivial 3-mer diversity baseline on +-50 bp reference flanks (no cross-junction 3-mers)
                        donor_div_sum[donor_id] += flank_kmer_diversity(seq[s0 - 50 : s0], seq[e0 : e0 + 50], k=3)
                        donor_div_n[donor_id] += 1

                        m_shift, m_cap, _, is_rep_unit = exact_deletion_mh(seq, s0, e0)
                        if not is_rep_unit:
                            ds["del_ge5_strict_nonrepunit"] += 1
                            if m_cap >= 2:
                                ds["del_ge5_strict_mh2"] += 1
                            if m_cap == 0:
                                ds["del_ge5_strict_blunt"] += 1
                            if is_ccf_evaluable:
                                ds["del_ge5_strict_ccf_eval"] += 1
                                if is_subclonal_ccf07:
                                    ds["del_ge5_strict_sub_ccf07"] += 1
                                if is_subclonal_stat:
                                    ds["del_ge5_strict_sub_stat"] += 1
                                    if m_cap >= 2:
                                        ds["del_ge5_strict_sub_stat_mh2"] += 1
                                if is_clonal_stat:
                                    ds["del_ge5_strict_clonal"] += 1
                                    if m_cap >= 2:
                                        ds["del_ge5_strict_clonal_mh2"] += 1
                if dlen >= 12:
                    ds["del_ge12_all"] += 1
                    if clean_strict:
                        m_shift, m_cap, _, is_rep_unit = exact_deletion_mh(seq, s0, e0)
                        if not is_rep_unit:
                            ds["del_ge12_strict"] += 1
                            if m_cap >= 2:
                                ds["del_ge12_strict_mh2"] += 1
                            if is_subclonal_ccf07:
                                ds["del_ge12_strict_sub_ccf07"] += 1
                            if is_subclonal_stat:
                                ds["del_ge12_strict_sub_stat"] += 1
            else:
                # INS
                ilen = len(alt_seq)
                ds["ins_all"] += 1
                if ilen < 3 or any(b not in "ACGT" for b in alt_seq):
                    if ilen >= 3:
                        tins_global["skipped"]["non_acgt"] += 1
                    continue
                ds["ins_ge3_all"] += 1
                if clean_strict:
                    ds["ins_ge3_strict"] += 1
                if ilen >= 5:
                    ds["ins_ge5_all"] += 1
                    if clean_strict:
                        ds["ins_ge5_strict"] += 1
                        if is_subclonal_ccf07:
                            ds["ins_ge5_strict_sub_ccf07"] += 1
                        if is_subclonal_stat:
                            ds["ins_ge5_strict_sub_stat"] += 1
                if ilen >= 6:
                    ds["ins_ge6_all"] += 1
                    if clean_strict:
                        ds["ins_ge6_strict"] += 1

                # TINS scanning for INS >= 5 bp (and >= 6 bp subset) with oracle-fail + real-genome null
                if ilen >= 5:
                    obs = scan_exact_tins(seq, s0, alt_seq, window=100)
                    # Determine regimes: naive_unfiltered vs strict_masked vs nuisance_only (low-map or repeat)
                    regimes = ["naive_all"]
                    if clean_strict:
                        regimes.append("strict_m50_nonrmsk")
                    elif (not m50_ok) or in_rmsk_lc:
                        regimes.append("nuisance_lowmap_or_lc")

                    # Matched shifted real-genome null locus
                    npos_unmasked = find_matched_null_pos(seq, s0, False, m50_idx, rmsk_all, chrom)
                    null_unmasked = (
                        scan_exact_tins(seq, npos_unmasked, alt_seq, window=100)
                        if npos_unmasked is not None
                        else None
                    )
                    npos_strict = (
                        find_matched_null_pos(seq, s0, True, m50_idx, rmsk_all, chrom) if clean_strict else None
                    )
                    null_strict = (
                        scan_exact_tins(seq, npos_strict, alt_seq, window=100) if npos_strict is not None else None
                    )

                    cohort_tags = ["ALL"]
                    if hrd_map.get(donor_id, False):
                        cohort_tags.append("HRD")
                    elif hrp_map.get(donor_id, False):
                        cohort_tags.append("HRP")

                    for reg in regimes:
                        null_m = null_strict if reg == "strict_m50_nonrmsk" else null_unmasked
                        for ltag in (["ge5", "ge6"] if ilen >= 6 else ["ge5"]):
                            for ctag in cohort_tags:
                                key = f"{reg}__{ltag}__{ctag}"
                                tg = tins_global[key]
                                tg["n_obs"] += 1
                                if obs.is_tandem_dup:
                                    tg["obs_tandem_dup"] += 1
                                if obs.has_direct_non_tandem:
                                    tg["obs_direct_nontandem"] += 1
                                if (not obs.is_tandem_dup) and obs.has_snapback_inv:
                                    tg["obs_snapback_inv"] += 1
                                if obs.is_non_tandem_tins:
                                    tg["obs_any_nontandem_tins"] += 1
                                if (not obs.is_tandem_dup) and obs.is_non_tandem_tins:
                                    tg["obs_pure_nontandem_tins"] += 1
                                if null_m is not None:
                                    tg["n_null"] += 1
                                    if null_m.is_tandem_dup:
                                        tg["null_tandem_dup"] += 1
                                    if null_m.has_direct_non_tandem:
                                        tg["null_direct_nontandem"] += 1
                                    if (not null_m.is_tandem_dup) and null_m.has_snapback_inv:
                                        tg["null_snapback_inv"] += 1
                                    if null_m.is_non_tandem_tins:
                                        tg["null_any_nontandem_tins"] += 1
                                    if (not null_m.is_tandem_dup) and null_m.is_non_tandem_tins:
                                        tg["null_pure_nontandem_tins"] += 1

                    if clean_strict:
                        if obs.is_tandem_dup:
                            ds["ins_ge5_strict_tandem"] += 1
                        if (not obs.is_tandem_dup) and obs.is_non_tandem_tins:
                            ds["ins_ge5_strict_pure_tins"] += 1
                        if (not obs.is_tandem_dup) and obs.has_snapback_inv:
                            ds["ins_ge5_strict_snapback"] += 1
                        if null_strict is not None and (not null_strict.is_tandem_dup) and null_strict.is_non_tandem_tins:
                            donor_ins5_null_hits[donor_id] += 1

    # Assemble per-donor table
    stat_cols = [
        "del_all",
        "del_ge5_all",
        "del_ge5_m50",
        "del_ge5_s50",
        "del_ge5_m50_nonlc",
        "del_ge5_strict",
        "del_ge5_strict_nonrepunit",
        "del_ge5_strict_mh2",
        "del_ge5_strict_blunt",
        "del_ge5_strict_ccf_eval",
        "del_ge5_strict_sub_ccf07",
        "del_ge5_strict_sub_stat",
        "del_ge5_strict_sub_stat_mh2",
        "del_ge5_strict_clonal",
        "del_ge5_strict_clonal_mh2",
        "del_ge12_all",
        "del_ge12_strict",
        "del_ge12_strict_mh2",
        "del_ge12_strict_sub_ccf07",
        "del_ge12_strict_sub_stat",
        "ins_all",
        "ins_ge3_all",
        "ins_ge3_strict",
        "ins_ge5_all",
        "ins_ge5_strict",
        "ins_ge5_strict_sub_ccf07",
        "ins_ge5_strict_sub_stat",
        "ins_ge5_strict_tandem",
        "ins_ge5_strict_pure_tins",
        "ins_ge5_strict_snapback",
        "ins_ge6_all",
        "ins_ge6_strict",
    ]
    rows_out = []
    for donor_id, mrow in meta.iterrows():
        ds = donor_stats.get(donor_id, Counter())
        rec = {
            "icgc_donor_id": donor_id,
            "tumour_aliquot_id": mrow["tumour_aliquot_id"],
            "histology": mrow["histology_abbreviation"],
            "purity": mrow["purity"],
            "ploidy": mrow["ploidy"],
            "cov_tumour": mrow["cov_tumour"],
            "nrpcc": mrow["nrpcc"],
            "pcawg_num_subclones": mrow["num_subclones"],
            "pcawg_num_clonal_indels": mrow["num_clonal_indels"],
            "pcawg_num_subclonal_indels": mrow["num_subclonal_indels"],
            "id6_count": mrow["id6_count"],
            "id6_frac": mrow["id6_frac"],
            "sbs3_count": mrow["sbs3_count"],
            "sbs3_frac": mrow["sbs3_frac"],
            "brca_driver": bool(mrow["brca_driver"]),
            "brca_biallelic": bool(mrow["brca_biallelic"]),
            "hrr_driver": bool(mrow["hrr_driver"]),
            "id6_high": bool(mrow["id6_high"]),
            "sbs3_high": bool(mrow["sbs3_high"]),
            "hrd_any": bool(mrow["hrd_any"]),
            "hrp_clean": bool(mrow["hrp_clean"]),
        }
        for c in stat_cols:
            rec[c] = int(ds.get(c, 0))
        rec["tmej_informative_strict_total"] = rec["del_ge5_strict_nonrepunit"] + rec["ins_ge5_strict"]
        rec["tmej_informative_sub_ccf07"] = rec["del_ge5_strict_sub_ccf07"] + rec["ins_ge5_strict_sub_ccf07"]
        rec["tmej_informative_sub_stat"] = rec["del_ge5_strict_sub_stat"] + rec["ins_ge5_strict_sub_stat"]
        rec["del_ge5_mh2_frac"] = (
            rec["del_ge5_strict_mh2"] / rec["del_ge5_strict_nonrepunit"]
            if rec["del_ge5_strict_nonrepunit"] >= 5
            else math.nan
        )
        rec["mean_flank_3mer_div"] = (
            donor_div_sum[donor_id] / donor_div_n[donor_id] if donor_div_n[donor_id] > 0 else math.nan
        )
        rec["ins_ge5_strict_null_tins"] = int(donor_ins5_null_hits.get(donor_id, 0))
        rows_out.append(rec)

    df = pd.DataFrame(rows_out)
    # Keep donors that actually appear in the open ICGC MAF (including 0-indel tumors)
    df["in_icgc_maf"] = df["icgc_donor_id"].isin(dev_donors_in_maf)
    df_maf = df[df["in_icgc_maf"]].copy()

    per_tumor_tsv = OUT_DIR / "gate0_per_tumor_dev.tsv"
    df.to_csv(per_tumor_tsv, sep="\t", index=False, lineterminator="\n")

    # Summary metrics across strata
    key_power_cols = [
        "del_ge5_all",
        "del_ge5_strict_nonrepunit",
        "del_ge5_strict_mh2",
        "del_ge12_strict",
        "ins_ge3_strict",
        "ins_ge5_strict",
        "ins_ge5_strict_pure_tins",
        "ins_ge5_strict_snapback",
        "ins_ge6_strict",
        "tmej_informative_strict_total",
        "tmej_informative_sub_ccf07",
        "tmej_informative_sub_stat",
        "del_ge5_strict_sub_ccf07",
        "del_ge5_strict_sub_stat",
        "del_ge12_strict_sub_stat",
        "pcawg_num_subclonal_indels",
        "cov_tumour",
        "nrpcc",
    ]
    strata = {
        "ALL_DEV_MAF": pd.Series(True, index=df_maf.index),
        "BRCA_driver": df_maf["brca_driver"],
        "BRCA_biallelic": df_maf["brca_biallelic"],
        "ID6_high": df_maf["id6_high"],
        "SBS3_high": df_maf["sbs3_high"],
        "HRD_any": df_maf["hrd_any"],
        "HRD_deep_cov45": df_maf["hrd_any"] & (df_maf["cov_tumour"] >= 45),
        "HRD_high_nrpcc15": df_maf["hrd_any"] & (df_maf["nrpcc"] >= 15),
        "HRD_has_subclone": df_maf["hrd_any"] & (df_maf["pcawg_num_subclones"] >= 1),
        "HRP_clean": df_maf["hrp_clean"],
    }
    strata_summary = {name: summarize_group(df_maf, m, key_power_cols) for name, m in strata.items()}

    # Within-cohort contrasts: (1) independent genetic BRCA_biallelic vs HRP_clean (zero ID6 circularity),
    # and (2) HRD_any vs HRP_clean.
    def _run_contrasts(pos_df: pd.DataFrame, neg_df: pd.DataFrame) -> dict[str, object]:
        out_c: dict[str, object] = {}
        for metric in [
            "del_ge5_mh2_frac",
            "id6_frac",
            "sbs3_frac",
            "mean_flank_3mer_div",
            "ins_ge5_strict_pure_tins",
            "ins_ge5_strict_snapback",
        ]:
            x = pos_df[metric].dropna().to_numpy()
            y = neg_df[metric].dropna().to_numpy()
            if len(x) >= 5 and len(y) >= 5:
                u, pval = mannwhitneyu(x, y, alternative="two-sided")
                auroc = float(u) / (len(x) * len(y))
                out_c[metric] = {
                    "n_pos": int(len(x)),
                    "n_neg": int(len(y)),
                    "pos_median": round(float(np.median(x)), 4),
                    "neg_median": round(float(np.median(y)), 4),
                    "auroc": round(auroc, 4),
                    "mwu_p": float(f"{pval:.3e}"),
                }
        return out_c

    hrp_sub = df_maf[df_maf["hrp_clean"]]
    contrasts_brca_biallelic = _run_contrasts(df_maf[df_maf["brca_biallelic"]], hrp_sub)
    contrasts_hrd_any = _run_contrasts(df_maf[df_maf["hrd_any"]], hrp_sub)

    # Format TINS rates (both all-INS and non-tandem-conditioned denominators) and oracle-fail table
    tins_summary: dict[str, object] = {}
    for key, cnt in sorted(tins_global.items()):
        if key == "skipped":
            tins_summary[key] = dict(cnt)
            continue
        n_obs = cnt["n_obs"]
        n_null = cnt["n_null"]
        obs_pure = cnt["obs_pure_nontandem_tins"]
        null_pure = cnt["null_pure_nontandem_tins"]
        obs_snap = cnt["obs_snapback_inv"]
        null_snap = cnt["null_snapback_inv"]
        obs_tand = cnt["obs_tandem_dup"]
        null_tand = cnt["null_tandem_dup"]
        n_obs_nt = n_obs - obs_tand
        n_null_nt = n_null - null_tand
        tins_summary[key] = {
            "n_obs": n_obs,
            "n_null": n_null,
            "n_obs_nontandem": n_obs_nt,
            "n_null_nontandem": n_null_nt,
            "obs_tandem_pct": round(100.0 * obs_tand / n_obs, 2) if n_obs else 0.0,
            "null_tandem_pct": round(100.0 * null_tand / n_null, 2) if n_null else 0.0,
            "obs_pure_tins_n": obs_pure,
            "obs_pure_tins_pct": round(100.0 * obs_pure / n_obs, 2) if n_obs else 0.0,
            "null_pure_tins_n": null_pure,
            "null_pure_tins_pct": round(100.0 * null_pure / n_null, 2) if n_null else 0.0,
            "obs_pure_tins_given_nt_pct": round(100.0 * obs_pure / n_obs_nt, 2) if n_obs_nt else 0.0,
            "null_pure_tins_given_nt_pct": round(100.0 * null_pure / n_null_nt, 2) if n_null_nt else 0.0,
            "pure_tins_given_nt_enrichment": round((obs_pure / n_obs_nt) / (null_pure / n_null_nt), 2)
            if (n_obs_nt and n_null_nt and null_pure > 0)
            else None,
            "obs_snapback_n": obs_snap,
            "obs_snapback_given_nt_pct": round(100.0 * obs_snap / n_obs_nt, 2) if n_obs_nt else 0.0,
            "null_snapback_n": null_snap,
            "null_snapback_given_nt_pct": round(100.0 * null_snap / n_null_nt, 2) if n_null_nt else 0.0,
            "snapback_given_nt_enrichment": round((obs_snap / n_obs_nt) / (null_snap / n_null_nt), 2)
            if (n_obs_nt and n_null_nt and null_snap > 0)
            else None,
        }

    # Global mappability filter attrition check (S50 vs M50 vs RepeatMasker)
    attrition = {
        "del_ge5_all": int(df_maf["del_ge5_all"].sum()),
        "del_ge5_s50": int(df_maf["del_ge5_s50"].sum()),
        "del_ge5_m50": int(df_maf["del_ge5_m50"].sum()),
        "del_ge5_m50_nonlc": int(df_maf["del_ge5_m50_nonlc"].sum()),
        "del_ge5_strict_m50_nonrmsk": int(df_maf["del_ge5_strict"].sum()),
        "del_ge5_strict_nonrepunit": int(df_maf["del_ge5_strict_nonrepunit"].sum()),
    }

    report = {
        "split": "DEV_ONLY",
        "dev_donors_annotated": int(len(meta)),
        "dev_donors_in_icgc_maf": int(len(df_maf)),
        "maf_dev_vtype_counts": dict(vtype_dev_counts),
        "non_dev_maf_rows_skipped": n_non_dev_skipped,
        "del_ge5_filter_attrition": attrition,
        "strata_power": strata_summary,
        "tins_and_oracle_fail": tins_summary,
        "brca_biallelic_vs_hrp_contrasts": contrasts_brca_biallelic,
        "hrd_any_vs_hrp_contrasts": contrasts_hrd_any,
    }

    summary_json = OUT_DIR / "gate0_summary.json"
    summary_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Emit concise markdown report programmatically
    md = [
        "# Gate 0 Feasibility Report — Open PCAWG (`DEV` Split Only)",
        "",
        f"- **Split:** `DEV_ONLY` (`{len(df_maf)}` ICGC donors with MAF + annotations; `{n_non_dev_skipped:,}` non-`DEV` MAF rows skipped at first-line guard)",
        f"- **DEL >= 5 bp attrition:** Total `{attrition['del_ge5_all']:,}` -> S50 `{attrition['del_ge5_s50']:,}` -> M50==1.0 `{attrition['del_ge5_m50']:,}` -> M50 + non-LC `{attrition['del_ge5_m50_nonlc']:,}` -> M50 + non-RepeatMasker `{attrition['del_ge5_strict_m50_nonrmsk']:,}` -> non-repeat-unit `{attrition['del_ge5_strict_nonrepunit']:,}`",
        "",
        "## 1. Per-Tumor Junction & Subclonal Power (Medians & % >= 15)",
        "",
        "| Stratum | N | `DEL>=5` strict | `DEL>=12` strict | `INS>=5` strict | Pure `TINS>=5` | Subclonal `CCF<0.7` (`DEL5+INS5`) | Subclonal `p<0.05` (`DEL5+INS5`) | PCAWG subclonal indels |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for sname in [
        "ALL_DEV_MAF",
        "HRP_clean",
        "HRD_any",
        "BRCA_driver",
        "BRCA_biallelic",
        "ID6_high",
        "HRD_deep_cov45",
        "HRD_has_subclone",
    ]:
        s = strata_summary[sname]
        n = s["n_donors"]
        if n == 0:
            continue
        def _fmt(k: str, show_pct: bool = False) -> str:
            v = s.get(k)
            if v is None:
                return "—"
            if show_pct:
                return f"{v['median']:.1f} ({v['pct_ge_15']:.0f}% >=15)"
            return f"{v['median']:.1f} [{v['iqr'][0]:.0f}–{v['iqr'][1]:.0f}]"
        md.append(
            f"| `{sname}` | {n} | {_fmt('del_ge5_strict_nonrepunit')} | {_fmt('del_ge12_strict')} | "
            f"{_fmt('ins_ge5_strict')} | {_fmt('ins_ge5_strict_pure_tins')} | "
            f"{_fmt('tmej_informative_sub_ccf07', True)} | {_fmt('tmej_informative_sub_stat', True)} | "
            f"{_fmt('pcawg_num_subclonal_indels', True)} |"
        )

    md.extend(
        [
            "",
            "## 2. `TINS` Local Template Signal (Non-Tandem Conditioned) vs. Real-Genome Shifted Null & Oracle-Fail",
            "",
            "| Regime / Length / Cohort | N all / N non-tandem | Tandem dup obs / null | Pure `TINS` given non-tandem (obs / null) | Enrichment | Snap-back inv given non-tandem (obs / null) | Enrichment |",
            "|---|---:|---:|---:|---:|---:|---:|",
        ]
    )
    for k in [
        "naive_all__ge5__ALL",
        "nuisance_lowmap_or_lc__ge5__ALL",
        "strict_m50_nonrmsk__ge5__ALL",
        "strict_m50_nonrmsk__ge5__HRD",
        "strict_m50_nonrmsk__ge5__HRP",
        "strict_m50_nonrmsk__ge6__ALL",
        "strict_m50_nonrmsk__ge6__HRD",
        "strict_m50_nonrmsk__ge6__HRP",
    ]:
        if k not in tins_summary:
            continue
        v = tins_summary[k]
        pure_enr = f"{v['pure_tins_given_nt_enrichment']}x" if v["pure_tins_given_nt_enrichment"] is not None else "—"
        snap_enr = f"{v['snapback_given_nt_enrichment']}x" if v["snapback_given_nt_enrichment"] is not None else "—"
        md.append(
            f"| `{k}` | {v['n_obs']:,} / {v['n_obs_nontandem']:,} | {v['obs_tandem_pct']:.1f}% / {v['null_tandem_pct']:.2f}% | "
            f"{v['obs_pure_tins_given_nt_pct']:.2f}% ({v['obs_pure_tins_n']}) / {v['null_pure_tins_given_nt_pct']:.2f}% ({v['null_pure_tins_n']}) | "
            f"{pure_enr} | "
            f"{v['obs_snapback_given_nt_pct']:.2f}% ({v['obs_snapback_n']}) / {v['null_snapback_given_nt_pct']:.2f}% ({v['null_snapback_n']}) | "
            f"{snap_enr} |"
        )

    md.extend(
        [
            "",
            "## 3. Within-Cohort `BRCA_biallelic` vs. `HRP_clean` Contrasts (Independent Genetic Truth, Zero `ID6` Circularity)",
            "",
            "| Metric | N BRCA_bi / HRP | BRCA_bi median | HRP median | AUROC | MWU p |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for m, v in contrasts_brca_biallelic.items():
        md.append(
            f"| `{m}` | {v['n_pos']} / {v['n_neg']} | {v['pos_median']} | {v['neg_median']} | {v['auroc']} | {v['mwu_p']:.3e} |"
        )
    md.append("")
    (OUT_DIR / "GATE0_REPORT.md").write_text("\n".join(md), encoding="utf-8", newline="\n")
    print(f"Done! Wrote {summary_json} and {OUT_DIR / 'GATE0_REPORT.md'}")


if __name__ == "__main__":
    main()
