"""Option B (Experiment 2): 1-bp-Mismatch-Tolerant Local TINS Benchmark (Gate 1 DEV Only).

Tests whether 1-bp-mismatch-tolerant local +-100 bp TINS (src/juncmech/tins_1mm.py) rescues
additional genuine Pol-theta templated insertions (L >= 7 bp, exact_score < 1.5, 1mm_score >= 1.5)
in POLQ-active (WT, LIG4_KO, NHEJi_NU7441) vs POLQ-blocked (POLQ_KO, ART558, NVB) svCapture DEV
samples while remaining strictly calibrated on real-genome shifted-window nulls!
"""

from __future__ import annotations

import json
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import rdata

from juncmech.coords import iter_fasta_chroms, normalize_chrom
from juncmech.gapped_mh import extract_breakend_arms
from juncmech.splits import load_gate1_split_guard
from juncmech.stats import wilson_ci
from juncmech.tins_1mm import scan_breakend_tins_1mm
from juncmech.tracks import load_bed_index, load_rmsk_indices

REPO_ROOT = Path(__file__).resolve().parents[1]
HG38_FA = Path("/home/oliver/data/weft_shared/hg38.fa.gz")
HG38_RMSK = Path("/home/oliver/data/weft_shared/annotations/hg38_rmsk.txt.gz")
HG38_M50_BED = REPO_ROOT / "data" / "umap" / "hg38.k50.umap_m50_eq1.bed.gz"
GATE1_ZIP = REPO_ROOT / "data" / "gate1_wilson2024" / "all_data.svCapture.assemble.mdi.package.zip"
SPLITS_TSV = REPO_ROOT / "splits" / "gate1_sample_splits.tsv"
OUT_DIR = REPO_ROOT / "results" / "optionb_1mm_tins"


def svcapture_to_cut0(pos1: int, side1: str, pos2: int, side2: str, mh_reported: int) -> tuple[int, int]:
    mh = max(0, mh_reported)
    pos1_0 = (pos1 - mh) if side1 == "L" else ((pos1 - 1) + mh)
    pos2_0 = (pos2 - 1) if side2 == "R" else pos2
    return pos1_0, pos2_0


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    guard = load_gate1_split_guard(("DEV",))
    splits_df = pd.read_csv(SPLITS_TSV, sep="\t", dtype=str)
    splits_df = splits_df[splits_df["sampleKey"].isin(guard.allowed_sample_keys)].copy()
    meta_map = splits_df.set_index("sampleKey").to_dict(orient="index")

    print("1. Loading Gate 1 DEV insertions >= 7 bp (first-line Gate1SplitGuard)...")
    with zipfile.ZipFile(GATE1_ZIP) as zf:
        obj = rdata.conversion.convert(rdata.parser.parse_data(zf.read("all_data.assemble.rds")))
    svs = obj["svs"]

    dev_ins = []
    needed_chroms: set[str] = set()
    for row in svs.itertuples(index=False):
        raw_s = str(row.SAMPLES).strip(",")
        if "," in raw_s or not raw_s:
            continue
        sk = f"{row.PROJECT}::{raw_s}"
        if not guard.allow_sample_key(sk):
            continue
        if int(row.N_SPLITS) <= 0:
            continue
        mh_rep = int(row.MICROHOM_LEN)
        if mh_rep > -7:
            continue
        jb = "" if row.JXN_BASES is None else str(row.JXN_BASES).upper()
        if len(jb) < 7 or not all(b in "ACGT" for b in jb):
            continue
        c1, c2 = normalize_chrom(str(row.CHROM_1)), normalize_chrom(str(row.CHROM_2))
        needed_chroms.add(c1)
        needed_chroms.add(c2)
        dev_ins.append((sk, c1, str(row.SIDE_1), int(row.POS_1), c2, str(row.SIDE_2), int(row.POS_2), mh_rep, jb))

    print(f"   Collected {len(dev_ins):,} Gate 1 DEV insertions >= 7 bp")
    chrom_seqs = {c: seq for c, seq in iter_fasta_chroms(HG38_FA, allowed_chroms=needed_chroms)}
    m50_idx = load_bed_index(HG38_M50_BED, allowed_chroms=needed_chroms)
    rmsk_all, _ = load_rmsk_indices(HG38_RMSK, allowed_chroms=needed_chroms)

    stats: dict[str, Counter[str]] = defaultdict(Counter)
    for sk, c1, s1, p1, c2, s2, p2, mh_rep, ins_seq in dev_ins:
        seq1, seq2 = chrom_seqs.get(c1), chrom_seqs.get(c2)
        if seq1 is None or seq2 is None:
            continue
        pos1_0, pos2_0 = svcapture_to_cut0(p1, s1, p2, s2, 0)
        if not (6000 <= pos1_0 <= len(seq1) - 6000 and 6000 <= pos2_0 <= len(seq2) - 6000):
            continue

        brk = extract_breakend_arms(seq1, pos1_0, s1, seq2, pos2_0, s2, window=100, ins_seq=ins_seq)
        tf = scan_breakend_tins_1mm(brk, window=100, min_len_1mm=7)
        if tf.is_tandem_dup:
            continue

        m50_ok = m50_idx.contains_interval(c1, pos1_0 - 25, pos1_0 + 25) and m50_idx.contains_interval(
            c2, pos2_0 - 25, pos2_0 + 25
        )
        in_rmsk = rmsk_all.overlaps_interval(c1, pos1_0 - 10, pos1_0 + 10) or rmsk_all.overlaps_interval(
            c2, pos2_0 - 10, pos2_0 + 10
        )
        is_strict = m50_ok and (not in_rmsk)
        reg = "strict_m50_nonrmsk" if is_strict else "nuisance_or_rmsk"

        # Mask-matched shifted-window null
        null_tf = None
        for shift in (1500, -1500, 3500, -3500, 5000, -5000):
            np1, np2 = pos1_0 + shift, pos2_0 + shift
            if is_strict:
                if not (
                    m50_idx.contains_interval(c1, np1 - 25, np1 + 25)
                    and m50_idx.contains_interval(c2, np2 - 25, np2 + 25)
                    and (not rmsk_all.overlaps_interval(c1, np1 - 10, np1 + 10))
                    and (not rmsk_all.overlaps_interval(c2, np2 - 10, np2 + 10))
                ):
                    continue
            nbrk = extract_breakend_arms(seq1, np1, s1, seq2, np2, s2, window=100, ins_seq=ins_seq)
            if "N" in nbrk.retained_L or "N" in nbrk.deleted_L or "N" in nbrk.deleted_R or "N" in nbrk.retained_R:
                continue
            cand = scan_breakend_tins_1mm(nbrk, window=100, min_len_1mm=7)
            if not cand.is_tandem_dup:
                null_tf = cand
                break

        arm = meta_map[sk]["pathway_arm"]
        grp = (
            "POLQ_KO"
            if arm == "POLQ_KO"
            else (
                "POLQi_ART558_NVB"
                if arm in ("POLQi_ART558", "POLQi_NVB")
                else ("POLQ_active" if arm in ("WT", "LIG4_KO", "NHEJi_NU7441") else "OTHER")
            )
        )
        for key in (f"ALL__{reg}", f"{grp}__{reg}"):
            st = stats[key]
            st["n_obs"] += 1
            if tf.exact_score_dinuc >= 1.5:
                st["obs_exact_ge15"] += 1
            if tf.best_combined_dinuc >= 1.5:
                st["obs_comb_ge15"] += 1
            if tf.rescued_by_1mm:
                st["obs_rescued_1mm"] += 1
            if tf.score_1mm_uniform >= 1.5:
                st["obs_1mm_unif_ge15"] += 1
            if null_tf is not None:
                st["n_null"] += 1
                if null_tf.exact_score_dinuc >= 1.5:
                    st["null_exact_ge15"] += 1
                if null_tf.best_combined_dinuc >= 1.5:
                    st["null_comb_ge15"] += 1
                if null_tf.rescued_by_1mm:
                    st["null_rescued_1mm"] += 1
                if null_tf.score_1mm_uniform >= 1.5:
                    st["null_1mm_unif_ge15"] += 1

    out = {"split": "DEV_ONLY", "min_ins_len": 7, "groups": {}}
    md = [
        "# Option B (Experiment 2) — 1-bp-Mismatch-Tolerant `TINS` Benchmark (`Gate 1 DEV`, `INS >= 7 bp`)",
        "",
        "| Group / Mask | N obs / null | Exact `>=1.5` obs / null | Combined (Exact+1mm) `>=1.5` obs / null | Rescued by 1mm Only obs / null | 1mm Uniform Null `>=1.5` |",
        "|---|---:|---:|---:|---:|---:|",
    ]
    for k in [
        "ALL__strict_m50_nonrmsk",
        "ALL__nuisance_or_rmsk",
        "POLQ_active__strict_m50_nonrmsk",
        "POLQi_ART558_NVB__strict_m50_nonrmsk",
        "POLQ_KO__strict_m50_nonrmsk",
    ]:
        if k not in stats:
            continue
        st = stats[k]
        no, nn = max(1, st["n_obs"]), max(1, st["n_null"])
        rec = {
            "n_obs": st["n_obs"],
            "n_null": st["n_null"],
            "obs_exact_ge15_pct": round(100.0 * st["obs_exact_ge15"] / no, 2),
            "null_exact_ge15_pct": round(100.0 * st["null_exact_ge15"] / nn, 2),
            "obs_comb_ge15_pct": round(100.0 * st["obs_comb_ge15"] / no, 2),
            "null_comb_ge15_pct": round(100.0 * st["null_comb_ge15"] / nn, 2),
            "obs_rescued_1mm_n": st["obs_rescued_1mm"],
            "obs_rescued_1mm_pct": round(100.0 * st["obs_rescued_1mm"] / no, 2),
            "null_rescued_1mm_pct": round(100.0 * st["null_rescued_1mm"] / nn, 2),
            "null_1mm_unif_ge15_pct": round(100.0 * st["null_1mm_unif_ge15"] / nn, 2),
        }
        out["groups"][k] = rec
        md.append(
            f"| `{k}` | {rec['n_obs']:,} / {rec['n_null']:,} | {rec['obs_exact_ge15_pct']}% / {rec['null_exact_ge15_pct']}% | "
            f"**{rec['obs_comb_ge15_pct']}%** / {rec['null_comb_ge15_pct']}% | "
            f"**+{rec['obs_rescued_1mm_n']} ({rec['obs_rescued_1mm_pct']}%)** / {rec['null_rescued_1mm_pct']}% | {rec['null_1mm_unif_ge15_pct']}% |"
        )
    md.append("")
    (OUT_DIR / "optionb_1mm_tins_summary_dev.json").write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")
    (OUT_DIR / "OPTIONB_1MM_TINS_REPORT_DEV.md").write_text("\n".join(md), encoding="utf-8", newline="\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
