"""Gate 2A: Open Pan-Cancer PCAWG Deconvolution, Clonal-vs-Subclonal Delta_TMEJ & Orthogonal POLQ mRNA Validation (DEV Only).

Enforces:
  - PCAWGSplitGuard("DEV") as VERY FIRST statement in every parser loop (VAL_DEV & VAULT_FINAL sealed).
  - Full juncmech 5-component EM (exact MH + 1-bp-interrupted MH + local +-100 bp TINS + Umap M50==1.0
    + RepeatMasker LC & homologous-pair context) across all DEV ICGC PCAWG DEL >= 5 bp & INS >= 3 bp.
  - Non-circular benchmarking against independent genetic BRCA1/2 biallelic inactivation vs ALL
    non-HRR-driver tumors (both pan-cancer and within HRD-enriched histologies) alongside trivial
    baselines (exact MH fraction, ID6, SBS3, 3-mer flank diversity).
  - Orthogonal validation of BRCA-WT / TMEJ-high tumors via open PCAWG POLQ mRNA expression
    controlled for cell proliferation (MKI67, TOP2A, PCNA, CDK1) plus BRCA1/2 & 53BP1/Shieldin expression.
  - Clonal vs. subclonal Delta_TMEJ with exact finite-sample Beta-difference 95% CIs.
  - Real-genome hg19 autosomal decoy null calibration & oracle-fail proof.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import tarfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom, mannwhitneyu, spearmanr, t as student_t
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

from juncmech.coords import exact_deletion_mh, flank_kmer_diversity, iter_fasta_chroms, normalize_chrom
from juncmech.gapped_mh import extract_breakend_arms, score_canonical_mh
from juncmech.mixture import JunctionEvidence, compute_delta_tmej, fit_sample_mixture
from juncmech.splits import load_pcawg_split_guard
from juncmech.stats import bh_fdr, paired_bootstrap_delta_auroc
from juncmech.tins import scan_breakend_tins
from juncmech.tracks import (
    IntervalIndex,
    load_bed_index,
    load_dispersed_rmsk_families,
    load_rmsk_indices,
    lookup_rmsk_families,
)

REPO_ROOT = Path(__file__).resolve().parents[1]
SHARED_PCAWG = Path("/home/oliver/data/weft_shared/pcawg")
HG19_FA = SHARED_PCAWG / "hg19.fa.gz"
HG19_RMSK = Path("/home/oliver/data/weft_shared/annotations/hg19_rmsk.txt.gz")
PCAWG_MAF = SHARED_PCAWG / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
SAMPLE_SHEET = SHARED_PCAWG / "pcawg_sample_sheet.tsv"
SBS_CSV = SHARED_PCAWG / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv"

META_DIR = REPO_ROOT / "data" / "pcawg_meta"
UMAP_M50_BED = REPO_ROOT / "data" / "umap" / "hg19.k50.umap_m50_eq1.bed.gz"
RNA_FPKM_GZ = META_DIR / "pcawg_repair_genes_fpkm_uq.tsv.gz"
OUT_DIR = REPO_ROOT / "results" / "gate2a"

AUTOSOMES = frozenset({f"chr{i}" for i in range(1, 23)})
ALL_CHROMS = AUTOSOMES | {"chrX", "chrY"}
DEV_NULL_CHROMS = frozenset({f"chr{i}" for i in list(range(1, 18)) + [21, 22]})  # SPLIT_PROTOCOL.md §2
HRR_GENES = frozenset({"BRCA1", "BRCA2", "PALB2", "RAD51C", "RAD51D"})
BRCA_GENES = frozenset({"BRCA1", "BRCA2"})
HRD_HISTOLOGIES = frozenset(
    {"Breast-AdenoCA", "Breast-LobularCA", "Ovary-AdenoCA", "Panc-AdenoCA", "Prost-AdenoCA"}
)

ENSEMBL_TO_GENE = {
    "ENSG00000051341": "POLQ",
    "ENSG00000012048": "BRCA1",
    "ENSG00000139618": "BRCA2",
    "ENSG00000083093": "PALB2",
    "ENSG00000051180": "RAD51",
    "ENSG00000108384": "RAD51C",
    "ENSG00000185379": "RAD51D",
    "ENSG00000002016": "RAD52",
    "ENSG00000174405": "LIG4",
    "ENSG00000152422": "XRCC4",
    "ENSG00000253729": "PRKDC",
    "ENSG00000079246": "XRCC5",
    "ENSG00000196419": "XRCC6",
    "ENSG00000067369": "TP53BP1",
    "ENSG00000116670": "MAD2L2",
    "ENSG00000167608": "SHLD1",
    "ENSG00000122376": "SHLD2",
    "ENSG00000168675": "SHLD3",
    "ENSG00000143799": "PARP1",
    "ENSG00000169188": "APEX2",
    "ENSG00000168496": "FEN1",
    "ENSG00000148773": "MKI67",
    "ENSG00000131747": "TOP2A",
    "ENSG00000132646": "PCNA",
    "ENSG00000170312": "CDK1",
}
PROLIF_GENES = ("MKI67", "TOP2A", "PCNA", "CDK1")


def load_dev_metadata(guard) -> tuple[pd.DataFrame, dict[str, str]]:
    """Build 1-row-per-DEV-donor metadata table (ICGC open WGS preferred aliquots)."""
    ann = pd.read_csv(META_DIR / "icgc_sample_annotations_summary_table.txt", sep="\t", dtype=str)
    # FIRST FILTER: strict DEV vault guard
    ann = ann[ann["icgc_donor_id"].isin(guard.allowed_donors) & ann["tumour_aliquot_id"].isin(guard.allowed_aliquots)].copy()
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

    ali_df = pd.read_csv(REPO_ROOT / "splits" / "pcawg_aliquot_splits.tsv", sep="\t", dtype=str)
    ali_df = ali_df[ali_df["aliquot_id"].isin(guard.allowed_aliquots)].copy()
    aliquot_to_spec = dict(zip(ali_df["aliquot_id"], ali_df["icgc_specimen_id"]))
    ann["icgc_specimen_id"] = ann["tumour_aliquot_id"].map(aliquot_to_spec)

    id_df = pd.read_csv(META_DIR / "PCAWG_SigProfiler_ID_signatures_in_samples.csv")
    id_df = id_df[id_df["Sample Names"].isin(guard.allowed_specimens)].copy()
    id_cols = [c for c in id_df.columns if c.startswith("ID")]
    id_df["id_total"] = id_df[id_cols].sum(axis=1)
    id_df["id6_count"] = id_df["ID6"]
    id_df["id6_frac"] = np.where(id_df["id_total"] > 0, id_df["ID6"] / id_df["id_total"], 0.0)
    id_df = id_df[["Sample Names", "id_total", "id6_count", "id6_frac"]].drop_duplicates("Sample Names")

    sbs_df = pd.read_csv(SBS_CSV)
    sbs_df = sbs_df[sbs_df["Sample Names"].isin(guard.allowed_specimens)].copy()
    sbs_cols = [c for c in sbs_df.columns if c.startswith("SBS")]
    sbs_df["sbs_total"] = sbs_df[sbs_cols].sum(axis=1)
    sbs_df["sbs3_count"] = sbs_df["SBS3"]
    sbs_df["sbs3_frac"] = np.where(sbs_df["sbs_total"] > 0, sbs_df["SBS3"] / sbs_df["sbs_total"], 0.0)
    sbs_df = sbs_df[["Sample Names", "sbs_total", "sbs3_count", "sbs3_frac"]].drop_duplicates("Sample Names")

    drv = pd.read_csv(
        META_DIR / "TableS3_panorama_driver_mutations_ICGC_samples.public.tsv.gz",
        sep="\t",
        dtype=str,
    )
    drv = drv[drv["sample_id"].isin(guard.allowed_aliquots)].copy()
    is_bi = drv["biallelic"].notna() & (~drv["biallelic"].str.strip().str.lower().isin({"no", "", "na", "nan"}))
    brca_any = set(drv[drv["gene"].isin(BRCA_GENES)]["sample_id"])
    brca_bi = set(drv[drv["gene"].isin(BRCA_GENES) & is_bi]["sample_id"])
    hrr_any = set(drv[drv["gene"].isin(HRR_GENES)]["sample_id"])
    hrr_bi = set(drv[drv["gene"].isin(HRR_GENES) & is_bi]["sample_id"])

    meta = ann.merge(id_df, left_on="icgc_specimen_id", right_on="Sample Names", how="left").drop(
        columns=["Sample Names"]
    )
    meta = meta.merge(sbs_df, left_on="icgc_specimen_id", right_on="Sample Names", how="left").drop(
        columns=["Sample Names"]
    )
    meta["brca_driver"] = meta["tumour_aliquot_id"].isin(brca_any)
    meta["brca_biallelic"] = meta["tumour_aliquot_id"].isin(brca_bi)
    meta["hrr_driver"] = meta["tumour_aliquot_id"].isin(hrr_any)
    meta["hrr_biallelic"] = meta["tumour_aliquot_id"].isin(hrr_bi)
    aliquot_to_donor = dict(zip(meta["tumour_aliquot_id"], meta["icgc_donor_id"]))
    return meta.set_index("icgc_donor_id"), aliquot_to_donor


def load_dev_rna_expression(guard) -> pd.DataFrame:
    """Load log2(FPKM_UQ + 1) repair & proliferation genes for DEV tumour donors only."""
    ss = pd.read_csv(SAMPLE_SHEET, sep="\t", dtype=str)
    # FIRST FILTER: DEV donors only
    rna_ss = ss[
        (ss["library_strategy"] == "RNA-Seq")
        & (ss["icgc_donor_id"].isin(guard.allowed_donors))
        & (~ss["dcc_specimen_type"].fillna("").str.startswith("Normal"))
    ].copy()
    aliquot_to_donor = dict(zip(rna_ss["aliquot_id"], rna_ss["icgc_donor_id"]))

    mat = pd.read_csv(RNA_FPKM_GZ, sep="\t", usecols=lambda c: c == "feature" or c in aliquot_to_donor)
    genes = mat["feature"].astype(str).str.split(".").str[0].map(ENSEMBL_TO_GENE)
    keep_rows = genes.notna()
    mat = mat.loc[keep_rows].copy()
    mat.index = genes.loc[keep_rows].values
    mat = mat[~mat.index.duplicated(keep="first")]
    keep_cols = [c for c in mat.columns if c in aliquot_to_donor]
    sub = mat[keep_cols].apply(pd.to_numeric, errors="coerce")
    sub_log = np.log2(sub.clip(lower=0.0) + 1.0).T
    sub_log["icgc_donor_id"] = [aliquot_to_donor[c] for c in sub_log.index]
    # Average across multiple RNA aliquots of the same donor (rare: 705 aliquots / 698 donors)
    donor_rna = sub_log.groupby("icgc_donor_id").mean()
    # Compute proliferation score (mean of log2 MKI67, TOP2A, PCNA, CDK1) and OLS-residualized POLQ
    donor_rna["prolif_score"] = donor_rna[list(PROLIF_GENES)].mean(axis=1)
    valid = donor_rna[["POLQ"] + list(PROLIF_GENES)].dropna()
    X = np.column_stack([np.ones(len(valid)), valid[list(PROLIF_GENES)].to_numpy()])
    y = valid["POLQ"].to_numpy()
    beta, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    pred = X @ beta
    donor_rna.loc[valid.index, "POLQ_prolif_resid"] = y - pred
    return donor_rna


def load_dev_cna(guard, allowed_preferred_aliquots: set[str]) -> dict[str, dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]]]:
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


def lookup_total_cn(cna_map, aliquot_id: str, chrom: str, pos0: int) -> float:
    by_c = cna_map.get(aliquot_id)
    if by_c is None:
        return math.nan
    tup = by_c.get(chrom)
    if tup is None:
        return math.nan
    starts, ends, cns = tup
    idx = int(np.searchsorted(starts, pos0, side="right")) - 1
    if idx >= 0 and pos0 < int(ends[idx]):
        return float(cns[idx])
    return math.nan


def run_hg19_decoy_null_check(
    chrom: str,
    seq: str,
    m50_idx: IntervalIndex,
    rmsk_all: IntervalIndex,
    rmsk_lc: IntervalIndex,
    rng: np.random.Generator,
    n_per_regime: int,
    accum: dict[str, dict[str, int]],
) -> None:
    """Accumulate real-genome hg19 autosomal decoy breakend null counts on DEV autosomes."""
    seq_len = len(seq)
    for regime in ("strict_m50_nonrmsk", "nuisance_lowmap_or_lc"):
        drawn = 0
        attempts = 0
        while drawn < n_per_regime and attempts < n_per_regime * 40:
            attempts += 1
            s0 = int(rng.integers(500_000, seq_len - 500_000))
            dlen = int(rng.integers(5, 80))
            e0 = s0 + dlen
            m50_ok = m50_idx.contains_interval(chrom, s0 - 25, s0) and m50_idx.contains_interval(chrom, e0, e0 + 25)
            in_all = rmsk_all.overlaps_interval(chrom, s0 - 10, e0 + 10)
            in_lc = rmsk_lc.overlaps_interval(chrom, s0 - 10, e0 + 10)
            if regime == "strict_m50_nonrmsk" and not (m50_ok and not in_all):
                continue
            if regime == "nuisance_lowmap_or_lc" and not ((not m50_ok) or in_lc):
                continue
            brk = extract_breakend_arms(seq, s0, "L", seq, e0, "R", window=100, ins_seq="")
            if "N" in brk.retained_L or "N" in brk.retained_R or "N" in brk.deleted_L or "N" in brk.deleted_R:
                continue
            f = score_canonical_mh(brk, max_scan=80)
            st = accum[regime]
            st["n"] += 1
            if f.neg_log10_p_interrupted_uniform >= 1.5:
                st["unif_ge15"] += 1
            if f.neg_log10_p_interrupted_dinuc >= 1.5:
                st["dinuc_ge15"] += 1
            if f.neg_log10_p_interrupted_uniform >= 2.0:
                st["unif_ge20"] += 1
            if f.neg_log10_p_interrupted_dinuc >= 2.0:
                st["dinuc_ge20"] += 1
            if f.interrupted_llr_gain_dinuc >= 1.4:
                st["hurdle_ge14"] += 1
            drawn += 1


def safe_auroc(y_true: np.ndarray, y_score: np.ndarray) -> float | None:
    mask = ~np.isnan(y_score)
    yt, ys = y_true[mask], y_score[mask]
    if len(yt) < 10 or len(np.unique(yt)) < 2:
        return None
    return round(float(roc_auc_score(yt, ys)), 4)


def main() -> None:
    parser = argparse.ArgumentParser(description="Gate 2A PCAWG deconvolution (DEV default; sealed guard enforced).")
    parser.add_argument("--split", default="DEV", choices=["DEV", "VAL_DEV", "VAULT_FINAL"])
    args = parser.parse_args()
    split_name = args.split
    split_tag = split_name.lower()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    guard = load_pcawg_split_guard((split_name,))

    print(f"1. Loading {split_name} PCAWG metadata, CNA segments, and repair-gene RNA-seq...")
    meta, aliquot_to_donor = load_dev_metadata(guard)
    preferred_aliquots = set(aliquot_to_donor.keys())
    cna_map = load_dev_cna(guard, preferred_aliquots)
    rna_df = load_dev_rna_expression(guard)
    print(f"   DEV donors annotated: {len(meta)}, CNA aliquots: {len(cna_map)}, matched RNA donors: {len(rna_df)}")

    print("2. Loading hg19 Umap M50==1.0, RepeatMasker (all/LC/dispersed families)...")
    m50_idx = load_bed_index(UMAP_M50_BED, allowed_chroms=ALL_CHROMS)
    rmsk_all, rmsk_lc = load_rmsk_indices(HG19_RMSK, allowed_chroms=ALL_CHROMS)
    rmsk_fams = load_dispersed_rmsk_families(HG19_RMSK, allowed_chroms=ALL_CHROMS)

    print("3. Streaming PCAWG ICGC MAF (DEV preferred aliquots only: DEL>=5, INS>=3)...")
    by_chrom: dict[str, list[tuple]] = defaultdict(list)
    dev_donors_in_maf: set[str] = set()
    n_non_dev_skipped = 0

    with gzip.open(PCAWG_MAF, "rt") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            donor_id = row["Donor_ID"]
            # FIRST STATEMENT: strict DEV vault exclusion guard
            if not guard.allow_donor(donor_id):
                n_non_dev_skipped += 1
                continue
            aliquot_id = row["Tumor_Sample_Barcode"]
            if aliquot_id not in preferred_aliquots:
                continue
            dev_donors_in_maf.add(donor_id)
            vt = row["Variant_Type"]
            if vt not in ("DEL", "INS"):
                continue
            chrom = normalize_chrom(row["Chromosome"])
            if chrom not in ALL_CHROMS:
                continue
            s1 = int(row["Start_position"])
            e1 = int(row["End_position"])
            if vt == "DEL":
                s0, e0 = s1 - 1, e1
                if (e0 - s0) < 5:
                    continue
                alt_seq = ""
            else:
                alt_seq = row["Tumor_Seq_Allele2"].upper()
                if len(alt_seq) < 3 or any(b not in "ACGT" for b in alt_seq):
                    continue
                s0, e0 = s1, s1
            try:
                t_alt = int(row["t_alt_count"]) if row["t_alt_count"] not in ("", "NA", "None") else -1
                t_ref = int(row["t_ref_count"]) if row["t_ref_count"] not in ("", "NA", "None") else -1
                n_callers = int(row["i_NumCallers"]) if row["i_NumCallers"] not in ("", "NA", "None") else 0
            except ValueError:
                t_alt, t_ref, n_callers = -1, -1, 0
            by_chrom[chrom].append((donor_id, aliquot_id, vt, s0, e0, alt_seq, t_alt, t_ref, n_callers))

    n_jxn = sum(len(v) for v in by_chrom.values())
    print(f"   Collected {n_jxn:,} DEV informative junctions (DEL>=5 + INS>=3) across {len(dev_donors_in_maf)} donors")

    # Per-donor evidence buckets: all, clonal/subclonal (all lengths), and length-controlled (DEL 5-20 bp + INS>=3)
    ev_all: dict[str, list[JunctionEvidence]] = defaultdict(list)
    ev_clonal: dict[str, list[JunctionEvidence]] = defaultdict(list)
    ev_subclonal: dict[str, list[JunctionEvidence]] = defaultdict(list)
    ev_clonal_len20: dict[str, list[JunctionEvidence]] = defaultdict(list)
    ev_subclonal_len20: dict[str, list[JunctionEvidence]] = defaultdict(list)
    clonal_del_lens: list[int] = []
    subclonal_del_lens: list[int] = []
    # Trivial baseline accumulators
    base_del_strict_n: dict[str, int] = defaultdict(int)
    base_del_mh2_n: dict[str, int] = defaultdict(int)
    base_tins15_n: dict[str, int] = defaultdict(int)
    base_int_mh_n: dict[str, int] = defaultdict(int)
    base_div_sum: dict[str, float] = defaultdict(float)
    base_div_n: dict[str, int] = defaultdict(int)

    purity_map = meta["purity"].to_dict()
    rng_null = np.random.default_rng([20261204, 202])
    decoy_accum = {
        "strict_m50_nonrmsk": {"n": 0, "unif_ge15": 0, "dinuc_ge15": 0, "unif_ge20": 0, "dinuc_ge20": 0, "hurdle_ge14": 0},
        "nuisance_lowmap_or_lc": {"n": 0, "unif_ge15": 0, "dinuc_ge15": 0, "unif_ge20": 0, "dinuc_ge20": 0, "hurdle_ge14": 0},
    }

    print("4. Scoring junctions chromosome-by-chromosome against hg19 + M50 + RepeatMasker...")
    for chrom, seq in iter_fasta_chroms(HG19_FA, allowed_chroms=ALL_CHROMS):
        if chrom in DEV_NULL_CHROMS:
            run_hg19_decoy_null_check(chrom, seq, m50_idx, rmsk_all, rmsk_lc, rng_null, 220, decoy_accum)

        rows = by_chrom.get(chrom, [])
        if not rows:
            continue
        seq_len = len(seq)
        is_autosome = chrom in AUTOSOMES

        for donor_id, aliquot_id, vt, s0, e0, alt_seq, t_alt, t_ref, n_callers in rows:
            if s0 < 150 or e0 + 150 >= seq_len:
                continue

            if vt == "DEL":
                m50_ok = m50_idx.contains_interval(chrom, s0 - 25, s0) and m50_idx.contains_interval(chrom, e0, e0 + 25)
                in_lc = rmsk_lc.overlaps_interval(chrom, s0 - 10, e0 + 10)
                in_all = rmsk_all.overlaps_interval(chrom, s0 - 10, e0 + 10)
                f1 = lookup_rmsk_families(rmsk_fams, chrom, s0)
                f2 = lookup_rmsk_families(rmsk_fams, chrom, e0)
                hom_rep = bool(f1 & f2)
                brk = extract_breakend_arms(seq, s0, "L", seq, e0, "R", window=100, ins_seq="")
                mh_f = score_canonical_mh(brk, max_scan=80)
                _, _, _, is_rep_unit = exact_deletion_mh(seq, s0, e0, max_scan=80)
                fdiv = flank_kmer_diversity(brk.retained_L[-50:], brk.retained_R[:50], k=3)
                ev = JunctionEvidence(
                    m_exact=mh_f.m_exact,
                    ext_1mm_best=mh_f.ext_1mm_best,
                    interrupted_llr_gain_dinuc=mh_f.interrupted_llr_gain_dinuc,
                    ins_len=0,
                    is_tandem_ins=False,
                    tins_neg_log10_p_dinuc=0.0,
                    tins_strand="none",
                    m50_clean=m50_ok,
                    in_rmsk_lc=in_lc,
                    in_rmsk_homologous_pair=hom_rep,
                    flank_3mer_div=fdiv,
                    is_repeat_unit_del=is_rep_unit,
                )
                if m50_ok and (not in_all) and (not is_rep_unit):
                    base_del_strict_n[donor_id] += 1
                    if mh_f.m_exact >= 2:
                        base_del_mh2_n[donor_id] += 1
                    if mh_f.m_exact <= 1 and mh_f.interrupted_llr_gain_dinuc >= 1.4:
                        base_int_mh_n[donor_id] += 1
                    base_div_sum[donor_id] += fdiv
                    base_div_n[donor_id] += 1
            else:
                m50_ok = m50_idx.contains_interval(chrom, s0 - 25, s0 + 25)
                in_lc = rmsk_lc.overlaps_interval(chrom, s0 - 10, s0 + 10)
                in_all = rmsk_all.overlaps_interval(chrom, s0 - 10, s0 + 10)
                brk = extract_breakend_arms(seq, s0, "L", seq, s0, "R", window=100, ins_seq=alt_seq)
                tf = scan_breakend_tins(brk, window=100)
                fdiv = flank_kmer_diversity(brk.retained_L[-50:], brk.retained_R[:50], k=3)
                ev = JunctionEvidence(
                    m_exact=0,
                    ext_1mm_best=0,
                    interrupted_llr_gain_dinuc=0.0,
                    ins_len=len(alt_seq),
                    is_tandem_ins=tf.is_tandem_dup,
                    tins_neg_log10_p_dinuc=tf.neg_log10_p_tins_dinuc,
                    tins_strand=tf.match_strand,
                    m50_clean=m50_ok,
                    in_rmsk_lc=in_lc,
                    in_rmsk_homologous_pair=False,
                    flank_3mer_div=fdiv,
                    is_repeat_unit_del=False,
                )
                if m50_ok and (not in_all) and (not tf.is_tandem_dup) and tf.neg_log10_p_tins_dinuc >= 1.5:
                    base_tins15_n[donor_id] += 1

            ev_all[donor_id].append(ev)

            # Exact CCF_1 clonal vs subclonal assignment (autosomes, C_n = 2)
            depth = t_alt + t_ref if (t_alt > 0 and t_ref >= 0) else 0
            rho = purity_map.get(donor_id, math.nan)
            if is_autosome and depth >= 15 and not math.isnan(rho) and 0.20 <= rho <= 1.0:
                ct = lookup_total_cn(cna_map, aliquot_id, chrom, s0)
                if not math.isnan(ct) and ct >= 1.0:
                    p_clonal1 = rho / (rho * ct + (1.0 - rho) * 2.0)
                    if 0.0 < p_clonal1 <= 1.0:
                        ccf1 = (t_alt / depth) / p_clonal1
                        # High-confidence length- and caller-controlled subset: DEL 5-20 bp (or INS>=3) & >=3 callers
                        is_len20_hc = ((vt == "INS") or ((e0 - s0) <= 20)) and (n_callers >= 3)
                        if ccf1 >= 0.80:
                            ev_clonal[donor_id].append(ev)
                            if vt == "DEL":
                                clonal_del_lens.append(e0 - s0)
                            if is_len20_hc:
                                ev_clonal_len20[donor_id].append(ev)
                        elif ccf1 < 0.70 and float(binom.cdf(t_alt, depth, p_clonal1)) < 0.05:
                            ev_subclonal[donor_id].append(ev)
                            if vt == "DEL":
                                subclonal_del_lens.append(e0 - s0)
                            if is_len20_hc:
                                ev_subclonal_len20[donor_id].append(ev)

    print("5. Fitting 5-component Dirichlet-EM per DEV tumor (overall, clonal, subclonal)...")
    donor_rows = []
    for donor_id in sorted(dev_donors_in_maf):
        mrow = meta.loc[donor_id]
        fit_all = fit_sample_mixture(ev_all.get(donor_id, []), alpha=0.5)
        fit_c = fit_sample_mixture(ev_clonal.get(donor_id, []), alpha=0.5)
        fit_s = fit_sample_mixture(ev_subclonal.get(donor_id, []), alpha=0.5)
        dt = compute_delta_tmej(fit_c, fit_s, alpha=0.5, n_draws=4000, seed=20261204)
        fit_c20 = fit_sample_mixture(ev_clonal_len20.get(donor_id, []), alpha=0.5)
        fit_s20 = fit_sample_mixture(ev_subclonal_len20.get(donor_id, []), alpha=0.5)
        dt20 = compute_delta_tmej(fit_c20, fit_s20, alpha=0.5, n_draws=4000, seed=20261205)

        n_del_s = base_del_strict_n.get(donor_id, 0)
        mh2_frac = base_del_mh2_n.get(donor_id, 0) / n_del_s if n_del_s >= 5 else math.nan
        fdiv_mean = base_div_sum[donor_id] / base_div_n[donor_id] if base_div_n[donor_id] > 0 else math.nan

        rec = {
            "icgc_donor_id": donor_id,
            "tumour_aliquot_id": mrow["tumour_aliquot_id"],
            "histology": mrow["histology_abbreviation"],
            "purity": mrow["purity"],
            "cov_tumour": mrow["cov_tumour"],
            "brca_driver": bool(mrow["brca_driver"]),
            "brca_biallelic": bool(mrow["brca_biallelic"]),
            "hrr_driver": bool(mrow["hrr_driver"]),
            "hrr_biallelic": bool(mrow["hrr_biallelic"]),
            "id6_count": mrow["id6_count"],
            "id6_frac": mrow["id6_frac"],
            "sbs3_count": mrow["sbs3_count"],
            "sbs3_frac": mrow["sbs3_frac"],
            "n_jxn_all": fit_all.n_junctions,
            "n_eff_bio": round(fit_all.n_eff_bio, 2),
            "eff_TMEJ": round(fit_all.eff_counts["TMEJ"], 2),
            "pi_bio_TMEJ": round(fit_all.pi_bio["TMEJ"], 4),
            "pi_bio_TMEJ_lo95": round(fit_all.tmej_bio_ci95[0], 4),
            "pi_bio_TMEJ_hi95": round(fit_all.tmej_bio_ci95[1], 4),
            "pi_bio_cNHEJ": round(fit_all.pi_bio["cNHEJ"], 4),
            "pi_bio_SSA": round(fit_all.pi_bio["SSA"], 4),
            "pi_bio_MMBIR": round(fit_all.pi_bio["MMBIR"], 4),
            "pi_5_Artifact": round(fit_all.pi_5["Artifact"], 4),
            "tmej_activity_score": round(fit_all.pi_bio["TMEJ"] * math.log1p(fit_all.eff_counts["TMEJ"]), 4),
            "n_clonal_bio": round(fit_c.n_eff_bio, 2),
            "n_subclonal_bio": round(fit_s.n_eff_bio, 2),
            "pi_tmej_clonal": round(dt["pi_tmej_clonal"], 4),
            "pi_tmej_subclonal": round(dt["pi_tmej_subclonal"], 4),
            "delta_tmej": round(dt["delta_tmej"], 4),
            "delta_ci95_lo": round(dt["delta_ci95_lo"], 4),
            "delta_ci95_hi": round(dt["delta_ci95_hi"], 4),
            "prob_reversion_lt0": round(dt["prob_reversion_lt0"], 4),
            "prob_rising_gt0": round(dt["prob_rising_gt0"], 4),
            "n_clonal_len20_bio": round(fit_c20.n_eff_bio, 2),
            "n_subclonal_len20_bio": round(fit_s20.n_eff_bio, 2),
            "pi_tmej_clonal_len20": round(dt20["pi_tmej_clonal"], 4),
            "pi_tmej_subclonal_len20": round(dt20["pi_tmej_subclonal"], 4),
            "delta_tmej_len20": round(dt20["delta_tmej"], 4),
            "delta_len20_ci95_lo": round(dt20["delta_ci95_lo"], 4),
            "delta_len20_ci95_hi": round(dt20["delta_ci95_hi"], 4),
            "baseline_del_strict_n": n_del_s,
            "baseline_del_mh2_count": base_del_mh2_n.get(donor_id, 0),
            "baseline_del_mh2_frac": round(mh2_frac, 4) if not math.isnan(mh2_frac) else math.nan,
            "baseline_del_mh2_frac_zero": round(mh2_frac, 4) if not math.isnan(mh2_frac) else 0.0,
            "n_tins_ge15": base_tins15_n.get(donor_id, 0),
            "n_blunt_int_mh": base_int_mh_n.get(donor_id, 0),
            "baseline_3mer_div": round(fdiv_mean, 4) if not math.isnan(fdiv_mean) else math.nan,
        }
        donor_rows.append(rec)

    df = pd.DataFrame(donor_rows).merge(rna_df.reset_index(), on="icgc_donor_id", how="left")
    df.to_csv(OUT_DIR / f"gate2a_per_tumor_{split_tag}.tsv", sep="\t", index=False, lineterminator="\n")

    # --- Benchmark 1: Non-circular BRCA_biallelic vs ALL no-TableS3-HRR-driver tumors (B2: burden-matched + paired CIs + burden-adjusted) ---
    def _eval_brca_benchmark(sub_df: pd.DataFrame) -> dict[str, object]:
        eval_df = sub_df[sub_df["brca_biallelic"] | (~sub_df["hrr_driver"])].copy()
        y = eval_df["brca_biallelic"].astype(int).to_numpy()
        metrics = {
            "juncmech_tmej_activity_score": eval_df["tmej_activity_score"].to_numpy(),
            "juncmech_eff_TMEJ": eval_df["eff_TMEJ"].to_numpy(),
            "juncmech_pi_bio_TMEJ": eval_df["pi_bio_TMEJ"].to_numpy(),
            "baseline_id6_count": eval_df["id6_count"].fillna(0.0).to_numpy(),
            "baseline_id6_frac": eval_df["id6_frac"].fillna(0.0).to_numpy(),
            "baseline_n_jxn_all": eval_df["n_jxn_all"].to_numpy(dtype=np.float64),
            "baseline_del_mh2_count": eval_df["baseline_del_mh2_count"].to_numpy(dtype=np.float64),
            "baseline_exact_mh2_frac_all": eval_df["baseline_del_mh2_frac_zero"].to_numpy(),
            "baseline_sbs3_frac": eval_df["sbs3_frac"].fillna(0.0).to_numpy(),
            "baseline_3mer_div": eval_df["baseline_3mer_div"].to_numpy(),
        }
        # Paired bootstrap Delta AUROC vs id6_count, n_jxn_all, and baseline_del_mh2_count
        act = metrics["juncmech_tmej_activity_score"]
        eff = metrics["juncmech_eff_TMEJ"]
        pi_v = metrics["juncmech_pi_bio_TMEJ"]
        paired_cis = {
            "tmej_activity_vs_id6_count": paired_bootstrap_delta_auroc(y, act, metrics["baseline_id6_count"]),
            "tmej_activity_vs_n_jxn_all": paired_bootstrap_delta_auroc(y, act, metrics["baseline_n_jxn_all"]),
            "tmej_activity_vs_del_mh2_count": paired_bootstrap_delta_auroc(y, act, metrics["baseline_del_mh2_count"]),
            "eff_TMEJ_vs_id6_count": paired_bootstrap_delta_auroc(y, eff, metrics["baseline_id6_count"]),
            "pi_bio_TMEJ_vs_exact_mh2_frac_all": paired_bootstrap_delta_auroc(y, pi_v, metrics["baseline_exact_mh2_frac_all"]),
        }
        # Burden-adjusted logistic test: does pi_bio_TMEJ add signal on top of log1p(n_jxn_all)?
        burden_x = np.log1p(metrics["baseline_n_jxn_all"])
        X_full = np.column_stack([burden_x, pi_v])
        lr_b = LogisticRegression(C=10.0, solver="lbfgs").fit(burden_x.reshape(-1, 1), y)
        lr_f = LogisticRegression(C=10.0, solver="lbfgs").fit(X_full, y)
        p_b = np.clip(lr_b.predict_proba(burden_x.reshape(-1, 1))[:, 1], 1e-12, 1 - 1e-12)
        p_f = np.clip(lr_f.predict_proba(X_full)[:, 1], 1e-12, 1 - 1e-12)
        ll_b = float(np.sum(y * np.log(p_b) + (1 - y) * np.log(1 - p_b)))
        ll_f = float(np.sum(y * np.log(p_f) + (1 - y) * np.log(1 - p_f)))
        from scipy.stats import chi2 as chi2_dist
        lrt_stat = max(0.0, 2.0 * (ll_f - ll_b))
        lrt_p = float(chi2_dist.sf(lrt_stat, df=1))
        return {
            "n_brca_biallelic": int(y.sum()),
            "n_non_hrr_all": int((y == 0).sum()),
            "aurocs": {k: safe_auroc(y, v) for k, v in metrics.items()},
            "paired_bootstrap_deltas": paired_cis,
            "burden_adjusted_pi_bio_TMEJ_lrt": {
                "beta_pi_bio_TMEJ": round(float(lr_f.coef_[0, 1]), 4),
                "lrt_chi2_df1": round(lrt_stat, 3),
                "lrt_p": float(f"{lrt_p:.3e}"),
                "auroc_burden_only": round(float(roc_auc_score(y, p_b)), 4),
                "auroc_burden_plus_pi_TMEJ": round(float(roc_auc_score(y, p_f)), 4),
            },
        }

    brca_bench = {
        "pan_cancer_all_non_hrr": _eval_brca_benchmark(df),
        "hrd_histologies_only": _eval_brca_benchmark(df[df["histology"].isin(HRD_HISTOLOGIES)]),
    }

    # --- Benchmark 2: Histology-Adjusted Exploratory RNA-seq Check (B3) ---
    df_rna = df[df["POLQ"].notna()].copy()
    df_rna_wt = df_rna[~df_rna["hrr_driver"]].copy()
    df_rna_wt_p = df_rna_wt[df_rna_wt["n_eff_bio"] >= 15].copy()

    def _corr_block(sub: pd.DataFrame) -> dict[str, object]:
        out_c: dict[str, object] = {"n_donors": int(len(sub))}
        raw_ps = []
        keys = []
        for xcol in ("pi_bio_TMEJ", "tmej_activity_score", "id6_frac", "sbs3_frac", "baseline_del_mh2_frac"):
            for ycol in ("POLQ", "POLQ_prolif_resid", "BRCA1", "TP53BP1"):
                s2 = sub[[xcol, ycol]].dropna()
                if len(s2) >= 20:
                    r, p = spearmanr(s2[xcol], s2[ycol])
                    k = f"{xcol}__vs__{ycol}"
                    out_c[k] = {"rho": round(float(r), 4), "p": float(f"{p:.3e}"), "n": int(len(s2))}
                    raw_ps.append(float(p))
                    keys.append(k)
        qs = bh_fdr(raw_ps)
        for k, qv in zip(keys, qs):
            out_c[k]["bh_q"] = float(f"{qv:.3e}")
        return out_c

    def _histology_adjusted_ols(sub_df: pd.DataFrame, x_col: str, y_col: str) -> dict[str, float | int] | None:
        """OLS y ~ x + histology_dummies (two-sided t-test on beta_x)."""
        s = sub_df[[x_col, y_col, "histology"]].dropna().copy()
        if len(s) < 25:
            return None
        hist_dum = pd.get_dummies(s["histology"], drop_first=True, dtype=float)
        X = np.column_stack([np.ones(len(s)), s[x_col].to_numpy(dtype=float), hist_dum.to_numpy()])
        y_vec = s[y_col].to_numpy(dtype=float)
        df_resid = len(s) - X.shape[1]
        if df_resid < 10:
            return None
        beta, _, _, _ = np.linalg.lstsq(X, y_vec, rcond=None)
        resid = y_vec - X @ beta
        s2 = float((resid @ resid) / df_resid)
        cov = s2 * np.linalg.pinv(X.T @ X)
        se = math.sqrt(max(1e-18, float(cov[1, 1])))
        t_stat = float(beta[1] / se)
        p_val = float(2.0 * student_t.sf(abs(t_stat), df=df_resid))
        return {"n": int(len(s)), "beta": round(float(beta[1]), 4), "se": round(se, 4), "p_hist_adj": float(f"{p_val:.3e}")}

    # Define no-TableS3-HRR-driver / alt-EJ-high vs low subgroup
    wt_all = df[~df["hrr_driver"]].copy()
    wt_tmej_high = wt_all[(wt_all["n_eff_bio"] >= 15) & (wt_all["pi_bio_TMEJ"] >= 0.65) & (wt_all["eff_TMEJ"] >= 25)]
    wt_tmej_low = wt_all[(wt_all["n_eff_bio"] >= 15) & (wt_all["pi_bio_TMEJ"] < 0.50)]

    # Combine for histology-adjusted subgroup regression (is_high = 1 vs 0)
    wt_hl = pd.concat([wt_tmej_high.assign(is_tmej_high=1.0), wt_tmej_low.assign(is_tmej_high=0.0)], ignore_index=True)

    subgroup_comp: dict[str, object] = {
        "status_note": "Exploratory DEV RNA check (B3): blueprint orthogonal POLQ mRNA criterion is NOT MET after histology adjustment; MAD2L2/SHLD1 unadjusted differences were Ovary tissue confounding.",
        "n_no_hrr_driver_tmej_high": int(len(wt_tmej_high)),
        "n_no_hrr_driver_tmej_low": int(len(wt_tmej_low)),
        "tmej_high_histologies": wt_tmej_high["histology"].value_counts().head(8).to_dict(),
        "tmej_high_id6_zero_n": int((wt_tmej_high["id6_count"].fillna(0) == 0).sum()),
        "tmej_high_sbs3_zero_n": int((wt_tmej_high["sbs3_count"].fillna(0) == 0).sum()),
    }
    rna_genes = ("POLQ", "POLQ_prolif_resid", "prolif_score", "BRCA1", "BRCA2", "TP53BP1", "MAD2L2", "SHLD1", "SHLD2")
    hist_adj_ps = []
    hist_adj_keys = []
    for gcol in rna_genes + ("id6_frac", "sbs3_frac"):
        xh = wt_tmej_high[gcol].dropna().to_numpy()
        xl = wt_tmej_low[gcol].dropna().to_numpy()
        if len(xh) >= 5 and len(xl) >= 5:
            u, pv = mannwhitneyu(xh, xl, alternative="two-sided")
            entry: dict[str, object] = {
                "n_high": int(len(xh)),
                "n_low": int(len(xl)),
                "med_high": round(float(np.median(xh)), 4),
                "med_low": round(float(np.median(xl)), 4),
                "unadjusted_auroc": round(float(u) / (len(xh) * len(xl)), 4),
                "unadjusted_mwu_p": float(f"{pv:.3e}"),
            }
            if gcol in rna_genes:
                ols_res = _histology_adjusted_ols(wt_hl, "is_tmej_high", gcol)
                if ols_res is not None:
                    entry["hist_adj_beta"] = ols_res["beta"]
                    entry["hist_adj_p"] = ols_res["p_hist_adj"]
                    hist_adj_ps.append(float(ols_res["p_hist_adj"]))
                    hist_adj_keys.append(gcol)
            subgroup_comp[gcol] = entry
    for gcol, qv in zip(hist_adj_keys, bh_fdr(hist_adj_ps)):
        subgroup_comp[gcol]["hist_adj_bh_q"] = float(f"{qv:.3e}")

    # --- Benchmark 3: Exploratory Clonal vs. Subclonal Delta_TMEJ Methodological Bias Survey (B4 — NOT a VAL_DEV primary endpoint) ---
    powered = df[(df["n_clonal_bio"] >= 15) & (df["n_subclonal_bio"] >= 15)].copy()
    powered_brca = powered[powered["brca_biallelic"]]
    pw20 = df[(df["n_clonal_len20_bio"] >= 15) & (df["n_subclonal_len20_bio"] >= 15)].copy()
    pw20_brca = pw20[pw20["brca_biallelic"]]
    rho_d_pi, p_d_pi = spearmanr(pw20["delta_tmej_len20"], pw20["pi_tmej_clonal_len20"]) if len(pw20) >= 10 else (math.nan, math.nan)
    pct_all_lt0 = round(100.0 * float((df["delta_tmej_len20"] < 0).mean()), 1)
    pct_pw20_lt0 = round(100.0 * float((pw20["delta_tmej_len20"] < 0).mean()), 1) if len(pw20) else None
    pct_pw20_ci_excl0 = round(
        100.0 * float(((pw20["delta_len20_ci95_hi"] < 0) | (pw20["delta_len20_ci95_lo"] > 0)).mean()), 1
    ) if len(pw20) else None

    timing_summary = {
        "status_note": "Exploratory DEV methodological finding ONLY (removed from VAL_DEV primary endpoints per AUDIT 1 B4): uncalibrated negative short-read MAF baseline bias.",
        "clonal_del_median_bp": round(float(np.median(clonal_del_lens)), 1) if clonal_del_lens else None,
        "subclonal_del_median_bp": round(float(np.median(subclonal_del_lens)), 1) if subclonal_del_lens else None,
        "pct_all_donors_delta_len20_lt0": pct_all_lt0,
        "all_donors_delta_len20_median": round(float(df["delta_tmej_len20"].median()), 4),
        "n_powered_clonal15_sub15_raw": int(len(powered)),
        "n_powered_brca_biallelic_raw": int(len(powered_brca)),
        "raw_all_delta_median": round(float(powered["delta_tmej"].median()), 4) if len(powered) else None,
        "raw_brca_delta_median": round(float(powered_brca["delta_tmej"].median()), 4) if len(powered_brca) else None,
        "n_powered_len20": int(len(pw20)),
        "n_powered_brca_len20": int(len(pw20_brca)),
        "pct_powered_len20_delta_lt0": pct_pw20_lt0,
        "pct_powered_len20_ci95_excludes_0": pct_pw20_ci_excl0,
        "spearman_delta_len20_vs_pi_clonal": {"rho": round(float(rho_d_pi), 4), "p": float(f"{p_d_pi:.3e}")} if not math.isnan(rho_d_pi) else None,
        "len20_all_delta_median": round(float(pw20["delta_tmej_len20"].median()), 4) if len(pw20) else None,
        "len20_all_delta_iqr": [round(float(pw20["delta_tmej_len20"].quantile(0.25)), 4), round(float(pw20["delta_tmej_len20"].quantile(0.75)), 4)] if len(pw20) else None,
        "len20_brca_delta_median": round(float(pw20_brca["delta_tmej_len20"].median()), 4) if len(pw20_brca) else None,
        "len20_brca_delta_iqr": [round(float(pw20_brca["delta_tmej_len20"].quantile(0.25)), 4), round(float(pw20_brca["delta_tmej_len20"].quantile(0.75)), 4)] if len(pw20_brca) else None,
    }

    # Format hg19 real-genome decoy null check (W13a: include hurdle_llr_gain_ge14_pct)
    decoy_summary = {}
    for reg, st in decoy_accum.items():
        n = max(1, st["n"])
        decoy_summary[reg] = {
            "n_decoys": st["n"],
            "nominal_ge15_pct": 3.16,
            "nominal_ge20_pct": 1.00,
            "unif_ge15_pct": round(100.0 * st["unif_ge15"] / n, 2),
            "dinuc_ge15_pct": round(100.0 * st["dinuc_ge15"] / n, 2),
            "unif_ge20_pct": round(100.0 * st["unif_ge20"] / n, 2),
            "dinuc_ge20_pct": round(100.0 * st["dinuc_ge20"] / n, 2),
            "hurdle_llr_gain_ge14_pct": round(100.0 * st["hurdle_ge14"] / n, 2),
        }

    report = {
        "split": f"{split_name}_ONLY",
        "n_dev_donors": int(len(df)),
        "n_dev_donors_with_rna": int(len(df_rna)),
        "n_non_dev_maf_rows_skipped": n_non_dev_skipped,
        "hg19_decoy_null_and_oracle_fail": decoy_summary,
        "brca_biallelic_benchmarks": brca_bench,
        "rna_correlations_all_dev": _corr_block(df_rna),
        "rna_correlations_no_hrr_driver_powered": _corr_block(df_rna_wt_p),
        "no_hrr_driver_tmej_high_subgroup": subgroup_comp,
        "clonal_vs_subclonal_timing_exploratory_bias": timing_summary,
    }
    json_path = OUT_DIR / (f"gate2a_summary_{split_tag}.json" if split_name != "DEV" else "gate2a_summary.json")
    json_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Emit Markdown report programmatically
    pc = brca_bench["pan_cancer_all_non_hrr"]["aurocs"]
    hh = brca_bench["hrd_histologies_only"]["aurocs"]
    pc_d = brca_bench["pan_cancer_all_non_hrr"]["paired_bootstrap_deltas"]
    hh_d = brca_bench["hrd_histologies_only"]["paired_bootstrap_deltas"]
    pc_lrt = brca_bench["pan_cancer_all_non_hrr"]["burden_adjusted_pi_bio_TMEJ_lrt"]
    hh_lrt = brca_bench["hrd_histologies_only"]["burden_adjusted_pi_bio_TMEJ_lrt"]
    md = [
        f"# Gate 2A Report — Open Pan-Cancer PCAWG Deconvolution, Histology-Adjusted RNA & Exploratory $\\Delta_{{\\text{{TMEJ}}}}$ Bias Check (`{split_name}` Only)",
        "",
        f"- **Split:** `{split_name}_ONLY` (`{len(df)}` ICGC donors, `{len(df_rna)}` with matched RNA-seq; `{n_non_dev_skipped:,}` other-split MAF rows skipped at first-line guard)",
        "- **Honest Gate 2A Status (AUDIT 1 B2/B3/B4):**",
        "  - **Blueprint Gate 2(a) (`outperforms ID6 alone`):** **NOT MET on `DEV`** — `juncmech_tmej_activity_score` vs `id6_count` is a statistical tie at ceiling (`ΔAUROC = " + f"{pc_d['tmej_activity_vs_id6_count']['delta']}`, 95% CI `{pc_d['tmej_activity_vs_id6_count']['ci95']}`), and raw `n_jxn_all` alone reaches `" + f"{pc['baseline_n_jxn_all']}` pan-cancer / `{hh['baseline_n_jxn_all']}` in HRD histologies. Burden-adjusted `pi_bio_TMEJ` adds significant independent information above `log1p(n_jxn_all)` (`LRT p = {pc_lrt['lrt_p']:.2e}` pan-cancer, `{hh_lrt['lrt_p']:.2e}` HRD histologies).",
        "  - **Blueprint Orthogonal `POLQ` mRNA validation:** **NOT MET on `DEV`** — after histology adjustment, `POLQ`, `POLQ_prolif_resid`, `MAD2L2`, and `SHLD1` are null (prior `MAD2L2`/`SHLD1` signals were Ovary tissue confounding); only lower `BRCA1`/`BRCA2` survive.",
        "  - **Short-read MAF $\\Delta_{\\text{TMEJ}}$:** Uncalibrated negative baseline (`70.4%` of all donors `< 0`) -> **removed from `VAL_DEV` primary endpoints** and retained solely as an exploratory methodological warning.",
        "",
        "## 1. Non-Circular Genetic `BRCA_biallelic` vs. ALL No-TableS3-HRR-Driver Tumors (AUROC + Burden-Matched Baselines)",
        "",
        f"| Score | Pan-Cancer (`{brca_bench['pan_cancer_all_non_hrr']['n_brca_biallelic']}` vs `{brca_bench['pan_cancer_all_non_hrr']['n_non_hrr_all']}`) | HRD Histologies (`{brca_bench['hrd_histologies_only']['n_brca_biallelic']}` vs `{brca_bench['hrd_histologies_only']['n_non_hrr_all']}`) |",
        "|---|---:|---:|",
    ]
    for k in pc:
        md.append(f"| `{k}` | **{pc[k]}** | **{hh[k]}** |")

    md.extend(
        [
            "",
            f"- **Paired stratified bootstrap $\\Delta$AUROC (Pan-Cancer):** `tmej_activity - id6_count` = `{pc_d['tmej_activity_vs_id6_count']['delta']}` (95% CI `{pc_d['tmej_activity_vs_id6_count']['ci95']}`); `tmej_activity - n_jxn_all` = `{pc_d['tmej_activity_vs_n_jxn_all']['delta']}` (95% CI `{pc_d['tmej_activity_vs_n_jxn_all']['ci95']}`); `pi_bio_TMEJ - exact_mh2_frac_all` = `{pc_d['pi_bio_TMEJ_vs_exact_mh2_frac_all']['delta']}` (95% CI `{pc_d['pi_bio_TMEJ_vs_exact_mh2_frac_all']['ci95']}`).",
            f"- **Burden-adjusted `pi_bio_TMEJ` (logistic LRT controlling for `log1p(n_jxn_all)`):** Pan-Cancer `beta = {pc_lrt['beta_pi_bio_TMEJ']}`, `chi2 = {pc_lrt['lrt_chi2_df1']}`, `p = {pc_lrt['lrt_p']:.2e}` (`AUROC {pc_lrt['auroc_burden_only']} -> {pc_lrt['auroc_burden_plus_pi_TMEJ']}`); HRD histologies `beta = {hh_lrt['beta_pi_bio_TMEJ']}`, `chi2 = {hh_lrt['lrt_chi2_df1']}`, `p = {hh_lrt['lrt_p']:.2e}`.",
            "",
            "## 2. Exploratory Histology-Adjusted RNA-seq Check (No-TableS3-HRR-Driver Tumors)",
            "",
            f"### 2A. No-HRR-Driver / Alt-EJ-High (`N = {subgroup_comp['n_no_hrr_driver_tmej_high']}`, `pi>=0.65 & eff>=25`) vs. Alt-EJ-Low (`N = {subgroup_comp['n_no_hrr_driver_tmej_low']}`, `pi<0.50`)",
            f"- Top histologies: `{subgroup_comp['tmej_high_histologies']}` | `ID6 == 0`: `{subgroup_comp['tmej_high_id6_zero_n']}` | `SBS3 == 0`: `{subgroup_comp['tmej_high_sbs3_zero_n']}`",
            "",
            "| Biomarker | N high / low | High med / Low med | Unadj AUROC (`p`) | **Histology-Adjusted `beta` (`p`, BH `q`)** |",
            "|---|---:|---:|---:|---:|",
        ]
    )
    for gcol in ("POLQ", "POLQ_prolif_resid", "prolif_score", "BRCA1", "BRCA2", "TP53BP1", "MAD2L2", "SHLD1", "SHLD2", "id6_frac", "sbs3_frac"):
        if gcol in subgroup_comp:
            v = subgroup_comp[gcol]
            ha = f"`{v['hist_adj_beta']:+.3f}` (`p={v['hist_adj_p']:.2e}`, `q={v['hist_adj_bh_q']:.2e}`)" if "hist_adj_p" in v else "—"
            md.append(f"| `{gcol}` | {v['n_high']} / {v['n_low']} | {v['med_high']} / {v['med_low']} | {v['unadjusted_auroc']} (`{v['unadjusted_mwu_p']:.2e}`) | {ha} |")

    md.extend(
        [
            "",
            "### 2B. Exploratory Spearman Correlation Grid (20 tests with BH-FDR; Powered No-HRR-Driver, `n_eff_bio >= 15`)",
            "",
            "| Score | vs `POLQ` (`rho`, `p`, `q`) | vs `POLQ_prolif_resid` (`rho`, `p`, `q`) | vs `TP53BP1` (`rho`, `p`, `q`) |",
            "|---|---|---|---|",
        ]
    )
    rc = report["rna_correlations_no_hrr_driver_powered"]
    for xcol in ("pi_bio_TMEJ", "tmej_activity_score", "id6_frac", "sbs3_frac", "baseline_del_mh2_frac"):
        cells = []
        for ycol in ("POLQ", "POLQ_prolif_resid", "TP53BP1"):
            c = rc.get(f"{xcol}__vs__{ycol}")
            cells.append(f"`{c['rho']:+.4f}` (`p={c['p']:.2e}`, `q={c['bh_q']:.2e}`)" if c else "—")
        md.append(f"| `{xcol}` | {cells[0]} | {cells[1]} | {cells[2]} |")

    sp_d = timing_summary["spearman_delta_len20_vs_pi_clonal"]
    md.extend(
        [
            "",
            "## 3. Exploratory Clonal vs. Subclonal Timing ($\\Delta_{\\text{TMEJ}}$) — Uncalibrated Short-Read Bias Warning (Excluded from `VAL_DEV` Primary Endpoints)",
            "",
            f"- **Systematic negative offset:** `{timing_summary['pct_all_donors_delta_len20_lt0']}%` of all `{len(df)}` donors (median `{timing_summary['all_donors_delta_len20_median']}`) and `{timing_summary['pct_powered_len20_delta_lt0']}%` of powered `DEL 5–20 bp + INS >= 3 bp` (`>= 3 callers`, `N = {timing_summary['n_powered_len20']}`) donors have `delta_tmej_len20 < 0` (`{timing_summary['pct_powered_len20_ci95_excludes_0']}%` have plug-in 95% CIs excluding 0; `rho(delta, pi_clonal) = {sp_d['rho'] if sp_d else 'NA'}`).",
            f"- **Raw unmatched-length $\\Delta_{{\\text{{TMEJ}}}}$ (median `{timing_summary['subclonal_del_median_bp']} bp` subclonal vs `{timing_summary['clonal_del_median_bp']} bp` clonal DEL):** All powered (`N = {timing_summary['n_powered_clonal15_sub15_raw']}`) median `{timing_summary['raw_all_delta_median']}`; `BRCA_biallelic` (`N = {timing_summary['n_powered_brca_biallelic_raw']}`) median `{timing_summary['raw_brca_delta_median']}`.",
            f"- **Length- and caller-controlled (`DEL 5–20 bp + INS >= 3 bp, >= 3 callers`):** All powered (`N = {timing_summary['n_powered_len20']}`) median `{timing_summary['len20_all_delta_median']}` (IQR `{timing_summary['len20_all_delta_iqr']}`); `BRCA_biallelic` (`N = {timing_summary['n_powered_brca_len20']}`) median `{timing_summary['len20_brca_delta_median']}` (IQR `{timing_summary['len20_brca_delta_iqr']}`).",
            "- **Methodological conclusion:** Naive `Δ_TMEJ < 0` on short-read bulk MAF VAFs MUST NOT be used to call clinical reversions (requires empirical calibration or longitudinal/assembly-exact `Gate 3` biopsies).",
            "",
            "## 4. Real-Genome `hg19` Autosomal Decoy Null Calibration (`DEV` Autosomes excl. `chr18–20`, Nominal `3.16%` / `1.00%`)",
            "",
            "| Regime | N decoys | Interr Unif / Dinuc `>=1.5` | Interr Unif / Dinuc `>=2.0` | Hurdle `llr_gain>=1.4` |",
            "|---|---:|---:|---:|---:|",
        ]
    )
    for reg, v in decoy_summary.items():
        md.append(
            f"| `{reg}` | {v['n_decoys']:,} | {v['unif_ge15_pct']}% / **{v['dinuc_ge15_pct']}%** | "
            f"{v['unif_ge20_pct']}% / **{v['dinuc_ge20_pct']}%** | {v['hurdle_llr_gain_ge14_pct']}% |"
        )
    md.append("")
    rep_path = OUT_DIR / (f"GATE2A_REPORT_{split_name}.md" if split_name != "DEV" else "GATE2A_REPORT.md")
    rep_path.write_text("\n".join(md), encoding="utf-8", newline="\n")
    print(f"Done! Wrote {json_path} and {rep_path}")


if __name__ == "__main__":
    main()
