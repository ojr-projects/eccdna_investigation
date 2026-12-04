"""Deterministic sample-level DEV / VAL_DEV / VAULT_FINAL split generator for Gate 2B HMF AmpliconRepository.

Reads ONLY sample-level amplicon classification profiles from hmf_graphs_only.tar.gz
(zero SV junction rows read) and locks 60% DEV / 20% VAL_DEV / 20% VAULT_FINAL stratified
by sample top amplicon class. PCAWG AmpliconRepository samples inherit the already-locked
donor-level splits in splits/pcawg_donor_splits.tsv (SPLIT_PROTOCOL.md).
"""

from __future__ import annotations

import hashlib
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
HMF_TAR = REPO_ROOT / "data" / "amplicon" / "hmf_graphs_only.tar.gz"
SPLITS_DIR = REPO_ROOT / "splits"
SEED_TUPLE = [20261204, 3]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def assign_splits(samples: list[str], rng: np.random.Generator) -> list[tuple[str, str]]:
    ordered = sorted(samples)
    n = len(ordered)
    if n < 3:
        return [(s, "DEV") for s in ordered]
    n_val = max(1, int(round(0.20 * n)))
    n_vault = max(1, int(round(0.20 * n)))
    n_dev = n - n_val - n_vault
    perm = rng.permutation(n)
    labels = ["DEV"] * n_dev + ["VAL_DEV"] * n_val + ["VAULT_FINAL"] * n_vault
    return sorted((ordered[int(i)], lbl) for i, lbl in zip(perm, labels))


def main() -> None:
    SPLITS_DIR.mkdir(parents=True, exist_ok=True)
    with tarfile.open(HMF_TAR, "r:gz") as tf:
        prof_member = next(m for m in tf.getmembers() if m.name.endswith("_amplicon_classification_profiles.tsv"))
        fh = tf.extractfile(prof_member)
        assert fh is not None
        prof = pd.read_csv(fh, sep="\t", dtype=str)

    # Summarize each HMF sample by highest amplicon class (for balanced stratification)
    def _top_class(grp: pd.DataFrame) -> str:
        if (grp["ecDNA+"] == "Positive").any():
            return "ecDNA+"
        if (grp["BFB+"] == "Positive").any():
            return "BFB+"
        classes = set(grp["amplicon_decomposition_class"].fillna(""))
        if "Complex-non-cyclic" in classes:
            return "Complex-non-cyclic"
        if "Linear" in classes:
            return "Linear"
        return "Other_or_NoFSCNA"

    samp_rows = []
    for sname, grp in prof.groupby("sample_name"):
        samp_rows.append(
            {
                "sample_name": str(sname),
                "top_amplicon_class": _top_class(grp),
                "n_amplicons": int(len(grp)),
            }
        )
    sdf = pd.DataFrame(samp_rows).sort_values("sample_name")

    rng = np.random.default_rng(SEED_TUPLE)
    split_map: dict[str, str] = {}
    for cls in sorted(sdf["top_amplicon_class"].unique().tolist()):
        slist = sdf.loc[sdf["top_amplicon_class"] == cls, "sample_name"].tolist()
        for s, sp in assign_splits(slist, rng):
            split_map[s] = sp

    sdf["split"] = sdf["sample_name"].map(split_map)
    assert sdf["sample_name"].nunique() == len(sdf)
    assert sdf["split"].isin(["DEV", "VAL_DEV", "VAULT_FINAL"]).all()

    out_tsv = SPLITS_DIR / "hmf_amplicon_splits.tsv"
    sdf.to_csv(out_tsv, sep="\t", index=False, lineterminator="\n")

    hashes = {
        "scripts/build_gate2b_splits.py": sha256_file(Path(__file__).resolve()),
        "data/amplicon/hmf_graphs_only.tar.gz": sha256_file(HMF_TAR),
        "splits/hmf_amplicon_splits.tsv": sha256_file(out_tsv),
    }

    summary = (
        sdf.groupby(["top_amplicon_class", "split"])["sample_name"]
        .count()
        .unstack(fill_value=0)
        .reindex(columns=["DEV", "VAL_DEV", "VAULT_FINAL"], fill_value=0)
    )
    summary["TOTAL"] = summary.sum(axis=1)
    totals = summary.sum(axis=0)

    lines = [
        "# Gate 2B Split Protocol & Vault Manifest (`splits/GATE2B_SPLIT_PROTOCOL.md`)",
        "",
        "> **Two-Vault Split Law (`AGENTS.md` §2.3):** `VAL_DEV` and `VAULT_FINAL` remain physically sealed and untouched throughout `Mode A — SANDBOX`. PCAWG `AmpliconRepository` samples inherit the exact donor-level splits in `splits/SPLIT_PROTOCOL.md`; Hartwig `AmpliconRepository` samples use the stratified sample-level splits below.",
        "",
        "## 1. Hartwig Medical Foundation (`AmpliconRepository` Project `6af0c30870857c346362ae23`, `GRCh37`) Split",
        "- **Splitting unit:** `sample_name` (1 unique sample per patient in HMF AmpliconRepository).",
        "- **Stratification:** Sample top amplicon class (`ecDNA+`, `BFB+`, `Complex-non-cyclic`, `Linear`, `Other_or_NoFSCNA`) at 60% `DEV` / 20% `VAL_DEV` / 20% `VAULT_FINAL`.",
        f"- **RNG & Seed:** `numpy.random.default_rng({SEED_TUPLE})`.",
        "- **Regenerating script:** `scripts/build_gate2b_splits.py`",
        "",
        "| Top Amplicon Class | `DEV` (60%) | `VAL_DEV` (20%, SEALED) | `VAULT_FINAL` (20%, SEALED) | Total |",
        "|---|---:|---:|---:|---:|",
    ]
    for cls, r in summary.iterrows():
        lines.append(f"| `{cls}` | {r['DEV']} | {r['VAL_DEV']} | {r['VAULT_FINAL']} | {r['TOTAL']} |")
    lines.append(
        f"| **ALL HMF AMPLICON SAMPLES** | **{totals['DEV']}** | **{totals['VAL_DEV']}** | **{totals['VAULT_FINAL']}** | **{totals['TOTAL']}** |"
    )
    lines.extend(["", "## 2. SHA256 Integrity Ledger", "", "| Artifact | SHA256 |", "|---|---|"])
    for k, v in hashes.items():
        lines.append(f"| `{k}` | `{v}` |")
    lines.append("")

    proto_md = SPLITS_DIR / "GATE2B_SPLIT_PROTOCOL.md"
    proto_md.write_text("\n".join(lines), encoding="utf-8", newline="\n")
    print(f"Wrote {out_tsv} ({len(sdf)} samples) and {proto_md}")


if __name__ == "__main__":
    main()
