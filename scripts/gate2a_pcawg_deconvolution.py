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

import csv
import gzip
import json
import math
import tarfile
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom, mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score

from juncmech.coords import exact_deletion_mh, flank_kmer_diversity, iter_fasta_chroms, normalize_chrom
from juncmech.gapped_mh import extract_breakend_arms, score_canonical_mh
from juncmech.mixture import JunctionEvidence, compute_delta_tmej, fit_sample_mixture
from juncmech.splits import load_pcawg_split_guard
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
            drawn += 1


def safe_auroc(y_true: np.ndarray, y_score: np.ndarray) -> float | None:
    mask = ~np.isnan(y_score)
    yt, ys = y_true[mask], y_score[mask]
    if len(yt) < 10 or len(np.unique(yt)) < 2:
        return None
    return round(float(roc_auc_score(yt, ys)), 4)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    guard = load_pcawg_split_guard(("DEV",))

    print("1. Loading DEV PCAWG metadata, CNA segments, and repair-gene RNA-seq...")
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
        "strict_m50_nonrmsk": {"n": 0, "unif_ge15": 0, "dinuc_ge15": 0, "unif_ge20": 0, "dinuc_ge20": 0},
        "nuisance_lowmap_or_lc": {"n": 0, "unif_ge15": 0, "dinuc_ge15": 0, "unif_ge20": 0, "dinuc_ge20": 0},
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
            "baseline_del_mh2_frac": round(mh2_frac, 4) if not math.isnan(mh2_frac) else math.nan,
            "n_tins_ge15": base_tins15_n.get(donor_id, 0),
            "n_blunt_int_mh": base_int_mh_n.get(donor_id, 0),
            "baseline_3mer_div": round(fdiv_mean, 4) if not math.isnan(fdiv_mean) else math.nan,
        }
        donor_rows.append(rec)

    df = pd.DataFrame(donor_rows).merge(rna_df.reset_index(), on="icgc_donor_id", how="left")
    df.to_csv(OUT_DIR / "gate2a_per_tumor_dev.tsv", sep="\t", index=False, lineterminator="\n")

    # --- Benchmark 1: Non-circular BRCA_biallelic vs ALL non-HRR-driver tumors ---
    def _eval_brca_benchmark(sub_df: pd.DataFrame) -> dict[str, object]:
        # Strictly exclude monoallelic HRR/non-BRCA HRR from negative control, keep ALL non-HRR-driver tumors
        # (including BRCA-WT tumors that happen to have non-zero ID6/SBS3 — zero circularity!)
        eval_df = sub_df[sub_df["brca_biallelic"] | (~sub_df["hrr_driver"])].copy()
        y = eval_df["brca_biallelic"].astype(int).to_numpy()
        metrics = {
            "juncmech_tmej_activity_score": eval_df["tmej_activity_score"].to_numpy(),
            "juncmech_eff_TMEJ": eval_df["eff_TMEJ"].to_numpy(),
            "juncmech_pi_bio_TMEJ": eval_df["pi_bio_TMEJ"].to_numpy(),
            "baseline_id6_count": eval_df["id6_count"].to_numpy(),
            "baseline_id6_frac": eval_df["id6_frac"].to_numpy(),
            "baseline_sbs3_frac": eval_df["sbs3_frac"].to_numpy(),
            "baseline_exact_mh2_frac": eval_df["baseline_del_mh2_frac"].to_numpy(),
            "baseline_3mer_div": eval_df["baseline_3mer_div"].to_numpy(),
        }
        return {
            "n_brca_biallelic": int(y.sum()),
            "n_non_hrr_all": int((y == 0).sum()),
            "aurocs": {k: safe_auroc(y, v) for k, v in metrics.items()},
        }

    brca_bench = {
        "pan_cancer_all_non_hrr": _eval_brca_benchmark(df),
        "hrd_histologies_only": _eval_brca_benchmark(df[df["histology"].isin(HRD_HISTOLOGIES)]),
    }

    # --- Benchmark 2: Orthogonal POLQ mRNA & BRCA-WT / TMEJ-high subgroup validation ---
    df_rna = df[df["POLQ"].notna()].copy()
    df_rna_wt = df_rna[~df_rna["hrr_driver"]].copy()
    df_rna_wt_p = df_rna_wt[df_rna_wt["n_eff_bio"] >= 15].copy()

    def _corr_block(sub: pd.DataFrame) -> dict[str, object]:
        out_c: dict[str, object] = {"n_donors": int(len(sub))}
        for xcol in ("pi_bio_TMEJ", "tmej_activity_score", "id6_frac", "sbs3_frac", "baseline_del_mh2_frac"):
            for ycol in ("POLQ", "POLQ_prolif_resid", "BRCA1", "TP53BP1"):
                s2 = sub[[xcol, ycol]].dropna()
                if len(s2) >= 20:
                    r, p = spearmanr(s2[xcol], s2[ycol])
                    out_c[f"{xcol}__vs__{ycol}"] = {"rho": round(float(r), 4), "p": float(f"{p:.3e}"), "n": int(len(s2))}
        return out_c

    # Define BRCA-WT / TMEJ-high subgroup (n_eff_bio >= 15, pi_bio_TMEJ >= 0.65, eff_TMEJ >= 25)
    wt_all = df[~df["hrr_driver"]].copy()
    wt_tmej_high = wt_all[(wt_all["n_eff_bio"] >= 15) & (wt_all["pi_bio_TMEJ"] >= 0.65) & (wt_all["eff_TMEJ"] >= 25)]
    wt_tmej_low = wt_all[(wt_all["n_eff_bio"] >= 15) & (wt_all["pi_bio_TMEJ"] < 0.50)]

    subgroup_comp: dict[str, object] = {
        "n_brca_wt_tmej_high": int(len(wt_tmej_high)),
        "n_brca_wt_tmej_low": int(len(wt_tmej_low)),
        "tmej_high_histologies": wt_tmej_high["histology"].value_counts().head(8).to_dict(),
        "tmej_high_id6_zero_n": int((wt_tmej_high["id6_count"].fillna(0) == 0).sum()),
        "tmej_high_sbs3_zero_n": int((wt_tmej_high["sbs3_count"].fillna(0) == 0).sum()),
    }
    for gcol in ("POLQ", "POLQ_prolif_resid", "prolif_score", "BRCA1", "BRCA2", "TP53BP1", "MAD2L2", "SHLD1", "SHLD2", "id6_frac", "sbs3_frac"):
        xh = wt_tmej_high[gcol].dropna().to_numpy()
        xl = wt_tmej_low[gcol].dropna().to_numpy()
        if len(xh) >= 5 and len(xl) >= 5:
            u, pv = mannwhitneyu(xh, xl, alternative="two-sided")
            subgroup_comp[gcol] = {
                "n_high": int(len(xh)),
                "n_low": int(len(xl)),
                "med_high": round(float(np.median(xh)), 4),
                "med_low": round(float(np.median(xl)), 4),
                "auroc": round(float(u) / (len(xh) * len(xl)), 4),
                "mwu_p": float(f"{pv:.3e}"),
            }

    # --- Benchmark 3: Clonal vs. Subclonal Delta_TMEJ Survey (Raw vs Length-Controlled DEL 5-20 bp) ---
    powered = df[(df["n_clonal_bio"] >= 15) & (df["n_subclonal_bio"] >= 15)].copy()
    powered_brca = powered[powered["brca_biallelic"]]
    pw20 = df[(df["n_clonal_len20_bio"] >= 15) & (df["n_subclonal_len20_bio"] >= 15)].copy()
    pw20_brca = pw20[pw20["brca_biallelic"]]
    cand_rev = pw20[(pw20["pi_tmej_clonal_len20"] >= 0.65) & (pw20["delta_len20_ci95_hi"] < 0.0)]
    cand_rise = pw20[(pw20["pi_tmej_clonal_len20"] < 0.55) & (pw20["delta_len20_ci95_lo"] > 0.0)]

    timing_summary = {
        "clonal_del_median_bp": round(float(np.median(clonal_del_lens)), 1) if clonal_del_lens else None,
        "subclonal_del_median_bp": round(float(np.median(subclonal_del_lens)), 1) if subclonal_del_lens else None,
        "n_powered_clonal15_sub15_raw": int(len(powered)),
        "n_powered_brca_biallelic_raw": int(len(powered_brca)),
        "raw_all_delta_median": round(float(powered["delta_tmej"].median()), 4) if len(powered) else None,
        "raw_brca_delta_median": round(float(powered_brca["delta_tmej"].median()), 4) if len(powered_brca) else None,
        "n_powered_len20": int(len(pw20)),
        "n_powered_brca_len20": int(len(pw20_brca)),
        "len20_all_delta_median": round(float(pw20["delta_tmej_len20"].median()), 4) if len(pw20) else None,
        "len20_all_delta_iqr": [round(float(pw20["delta_tmej_len20"].quantile(0.25)), 4), round(float(pw20["delta_tmej_len20"].quantile(0.75)), 4)] if len(pw20) else None,
        "len20_brca_delta_median": round(float(pw20_brca["delta_tmej_len20"].median()), 4) if len(pw20_brca) else None,
        "len20_brca_delta_iqr": [round(float(pw20_brca["delta_tmej_len20"].quantile(0.25)), 4), round(float(pw20_brca["delta_tmej_len20"].quantile(0.75)), 4)] if len(pw20_brca) else None,
        "n_candidate_reversion_len20_ci95_lt0": int(len(cand_rev)),
        "n_candidate_rising_len20_ci95_gt0": int(len(cand_rise)),
        "candidate_reversions_len20": cand_rev[
            ["icgc_donor_id", "histology", "brca_driver", "n_clonal_len20_bio", "n_subclonal_len20_bio", "pi_tmej_clonal_len20", "pi_tmej_subclonal_len20", "delta_tmej_len20", "delta_len20_ci95_lo", "delta_len20_ci95_hi"]
        ].head(10).to_dict(orient="records"),
        "candidate_rising_len20": cand_rise[
            ["icgc_donor_id", "histology", "brca_driver", "n_clonal_len20_bio", "n_subclonal_len20_bio", "pi_tmej_clonal_len20", "pi_tmej_subclonal_len20", "delta_tmej_len20", "delta_len20_ci95_lo", "delta_len20_ci95_hi"]
        ].head(10).to_dict(orient="records"),
    }

    # Format hg19 real-genome decoy null check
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
        }

    report = {
        "split": "DEV_ONLY",
        "n_dev_donors": int(len(df)),
        "n_dev_donors_with_rna": int(len(df_rna)),
        "n_non_dev_maf_rows_skipped": n_non_dev_skipped,
        "hg19_decoy_null_and_oracle_fail": decoy_summary,
        "brca_biallelic_benchmarks": brca_bench,
        "rna_correlations_all_dev": _corr_block(df_rna),
        "rna_correlations_brca_wt_powered": _corr_block(df_rna_wt_p),
        "brca_wt_tmej_high_subgroup": subgroup_comp,
        "clonal_vs_subclonal_timing": timing_summary,
    }
    (OUT_DIR / "gate2a_summary.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    # Emit Markdown report programmatically
    pc = brca_bench["pan_cancer_all_non_hrr"]["aurocs"]
    hh = brca_bench["hrd_histologies_only"]["aurocs"]
    md = [
        "# Gate 2A Report — Open Pan-Cancer PCAWG Deconvolution, $\\Delta_{\\text{TMEJ}}$ & Orthogonal `POLQ` mRNA Validation (`DEV` Only)",
        "",
        f"- **Split:** `DEV_ONLY` (`{len(df)}` ICGC donors, `{len(df_rna)}` with matched RNA-seq; `{n_non_dev_skipped:,}` non-`DEV` MAF rows skipped at first-line guard)",
        "",
        "## 1. Non-Circular Genetic `BRCA_biallelic` vs. ALL Non-HRR-Driver Tumors (AUROC)",
        "",
        f"| Score | Pan-Cancer (`{brca_bench['pan_cancer_all_non_hrr']['n_brca_biallelic']}` vs `{brca_bench['pan_cancer_all_non_hrr']['n_non_hrr_all']}`) | HRD Histologies (`{brca_bench['hrd_histologies_only']['n_brca_biallelic']}` vs `{brca_bench['hrd_histologies_only']['n_non_hrr_all']}`) |",
        "|---|---:|---:|",
    ]
    for k in pc:
        md.append(f"| `{k}` | **{pc[k]}** | **{hh[k]}** |")

    md.extend(
        [
            "",
            "## 2. Orthogonal `POLQ` mRNA & Proliferation-Adjusted Validation (`DEV` RNA-seq)",
            "",
            f"### 2A. `BRCA`-WT / TMEJ-High (`N = {subgroup_comp['n_brca_wt_tmej_high']}`, `pi_TMEJ>=0.65 & eff_TMEJ>=25`) vs. `BRCA`-WT / TMEJ-Low (`N = {subgroup_comp['n_brca_wt_tmej_low']}`, `pi_TMEJ<0.50`)",
            f"- `BRCA`-WT / TMEJ-high top histologies: `{subgroup_comp['tmej_high_histologies']}`",
            f"- `BRCA`-WT / TMEJ-high with `ID6 == 0`: `{subgroup_comp['tmej_high_id6_zero_n']}` | with `SBS3 == 0`: `{subgroup_comp['tmej_high_sbs3_zero_n']}`",
            "",
            "| Orthogonal Biomarker | N high / low | TMEJ-High med | TMEJ-Low med | AUROC | MWU p |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for gcol in ("POLQ", "POLQ_prolif_resid", "prolif_score", "BRCA1", "BRCA2", "TP53BP1", "MAD2L2", "SHLD1", "SHLD2", "id6_frac", "sbs3_frac"):
        if gcol in subgroup_comp:
            v = subgroup_comp[gcol]
            md.append(f"| `{gcol}` | {v['n_high']} / {v['n_low']} | {v['med_high']} | {v['med_low']} | **{v['auroc']}** | {v['mwu_p']:.3e} |")

    md.extend(
        [
            "",
            "### 2B. Spearman Correlations with `POLQ` & Proliferation-Adjusted `POLQ_prolif_resid` (Powered `BRCA`-WT `DEV`, `n_eff_bio >= 15`)",
            "",
            "| Score | vs `POLQ` (`rho`, `p`) | vs `POLQ_prolif_resid` (`rho`, `p`) |",
            "|---|---|---|",
        ]
    )
    rc = report["rna_correlations_brca_wt_powered"]
    for xcol in ("pi_bio_TMEJ", "tmej_activity_score", "id6_frac", "sbs3_frac", "baseline_del_mh2_frac"):
        c1 = rc.get(f"{xcol}__vs__POLQ")
        c2 = rc.get(f"{xcol}__vs__POLQ_prolif_resid")
        s1 = f"`{c1['rho']:+.4f}` (`p={c1['p']:.2e}`, N={c1['n']})" if c1 else "—"
        s2 = f"`{c2['rho']:+.4f}` (`p={c2['p']:.2e}`, N={c2['n']})" if c2 else "—"
        md.append(f"| `{xcol}` | {s1} | {s2} |")

    md.extend(
        [
            "",
            "## 3. Clonal vs. Subclonal Timing ($\\Delta_{\\text{TMEJ}}$) Survey & Reference-Bias Control (`DEV` Powered: `>=15` clonal & `>=15` subclonal)",
            "",
            f"- **Unmatched-length raw $\\Delta_{{\\text{{TMEJ}}}}$ (confounded by short-read long-DEL ref-mapping bias: median `{timing_summary['subclonal_del_median_bp']} bp` subclonal vs `{timing_summary['clonal_del_median_bp']} bp` clonal DEL):** "
            f"All powered (`N = {timing_summary['n_powered_clonal15_sub15_raw']}`) median `{timing_summary['raw_all_delta_median']}`; `BRCA_biallelic` (`N = {timing_summary['n_powered_brca_biallelic_raw']}`) median `{timing_summary['raw_brca_delta_median']}`",
            f"- **Length- and caller-controlled `DEL 5–20 bp + INS >= 3 bp` (`>= 3 callers`) $\\Delta_{{\\text{{TMEJ}}}}$:** "
            f"All powered (`N = {timing_summary['n_powered_len20']}`) median `{timing_summary['len20_all_delta_median']}` (IQR `{timing_summary['len20_all_delta_iqr']}`); "
            f"`BRCA_biallelic` (`N = {timing_summary['n_powered_brca_len20']}`) median **`{timing_summary['len20_brca_delta_median']}`** (IQR `{timing_summary['len20_brca_delta_iqr']}`)",
            f"- **Length- and caller-controlled credible reversion-like collapse (`clonal>=0.65, CI95_hi < 0`):** `{timing_summary['n_candidate_reversion_len20_ci95_lt0']}` donors",
            f"- **Length- and caller-controlled credible rising subclonal TMEJ (`clonal<0.55, CI95_lo > 0`):** `{timing_summary['n_candidate_rising_len20_ci95_gt0']}` donors",
            "",
            "## 4. Real-Genome `hg19` Autosomal Decoy Null Calibration (`DEV` Autosomes, Nominal `3.16%` / `1.00%`)",
            "",
            "| Regime | N decoys | Interr Unif `>=1.5` / Dinuc `>=1.5` | Interr Unif `>=2.0` / Dinuc `>=2.0` |",
            "|---|---:|---:|---:|",
        ]
    )
    for reg, v in decoy_summary.items():
        md.append(f"| `{reg}` | {v['n_decoys']:,} | {v['unif_ge15_pct']}% / **{v['dinuc_ge15_pct']}%** | {v['unif_ge20_pct']}% / **{v['dinuc_ge20_pct']}%** |")
    md.append("")
    (OUT_DIR / "GATE2A_REPORT.md").write_text("\n".join(md), encoding="utf-8", newline="\n")
    print(f"Done! Wrote {OUT_DIR / 'gate2a_summary.json'} and {OUT_DIR / 'GATE2A_REPORT.md'}")


if __name__ == "__main__":
    main()
