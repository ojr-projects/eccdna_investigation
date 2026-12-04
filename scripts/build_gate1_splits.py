"""Deterministic sample-level DEV / VAL_DEV / VAULT_FINAL split generator for Gate 1 (Wilson et al. 2024).

Reads ONLY sample metadata (`obj["samples"]` from all_data.assemble.rds — zero SV outcome data)
and writes:
  - splits/gate1_sample_splits.tsv
  - splits/GATE1_SPLIT_PROTOCOL.md (with SHA256 ledger, keeping PCAWG SPLIT_PROTOCOL.md untouched)
"""

from __future__ import annotations

import hashlib
import warnings
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import rdata

warnings.filterwarnings("ignore")

REPO_ROOT = Path(__file__).resolve().parent.parent
GATE1_ZIP = REPO_ROOT / "data" / "gate1_wilson2024" / "all_data.svCapture.assemble.mdi.package.zip"
SPLITS_DIR = REPO_ROOT / "splits"
SEED_TUPLE = [20261204, 2]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def classify_pathway_arm(row: pd.Series) -> str:
    crispr = str(row.get("CRISPR", "-"))
    art558 = str(row.get("ART558", "-")) not in ("-", "nan", "None", "")
    nvb = str(row.get("..150uM_NVB", "-")) not in ("-", "nan", "None", "")
    nu7441 = str(row.get("..2uM_NU7441", "-")) not in ("-", "nan", "None", "")

    polq_ko = crispr.startswith("POLQ:")
    lig4_ko = crispr.startswith("LIG4:")
    rad52_ko = crispr.startswith("RAD52:")

    tmej_block = polq_ko or art558 or nvb
    nhej_block = lig4_ko or nu7441

    if tmej_block and nhej_block:
        return "DUAL_TMEJ_NHEJ"
    if polq_ko:
        return "POLQ_KO"
    if art558:
        return "POLQi_ART558"
    if nvb:
        return "POLQi_NVB"
    if lig4_ko:
        return "LIG4_KO"
    if nu7441:
        return "NHEJi_NU7441"
    if rad52_ko:
        return "RAD52_KO"
    return "WT"


def assign_stratum_splits(keys: list[str], rng: np.random.Generator) -> list[tuple[str, str]]:
    ordered = sorted(keys)
    n = len(ordered)
    if n == 1:
        return [(ordered[0], "DEV")]
    if n == 2:
        perm = rng.permutation(2)
        return sorted([(ordered[int(perm[0])], "DEV"), (ordered[int(perm[1])], "VAL_DEV")])
    n_val = max(1, int(round(0.20 * n)))
    n_vault = max(1, int(round(0.20 * n)))
    n_dev = n - n_val - n_vault
    assert n_dev >= 1 and (n_dev + n_val + n_vault == n)
    perm = rng.permutation(n)
    labels = ["DEV"] * n_dev + ["VAL_DEV"] * n_val + ["VAULT_FINAL"] * n_vault
    return sorted((ordered[int(i)], lbl) for i, lbl in zip(perm, labels))


def main() -> None:
    SPLITS_DIR.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(GATE1_ZIP) as zf:
        raw = zf.read("all_data.assemble.rds")
    obj = rdata.conversion.convert(rdata.parser.parse_data(raw))
    samples = obj["samples"].copy()

    # Keep metadata columns strictly (zero SV count columns read or written)
    samples["pathway_arm"] = samples.apply(classify_pathway_arm, axis=1)
    samples["aph_status"] = np.where(
        samples["low_APH"].astype(str).isin(["-", "nan", "None", ""]), "NO_APH", "LOW_APH"
    )
    samples["stratum"] = samples["cell_line"].astype(str) + "__" + samples["pathway_arm"].astype(str)

    rng = np.random.default_rng(SEED_TUPLE)
    split_map: dict[str, str] = {}
    for stratum in sorted(samples["stratum"].unique().tolist()):
        keys = samples.loc[samples["stratum"] == stratum, "sampleKey"].astype(str).tolist()
        for k, sp in assign_stratum_splits(keys, rng):
            split_map[k] = sp

    out = pd.DataFrame(
        {
            "sampleKey": samples["sampleKey"].astype(str),
            "project": samples["project"].astype(str),
            "sample": samples["sample"].astype(str),
            "sample_id": samples["sample_id"].astype(str),
            "cell_line": samples["cell_line"].astype(str),
            "genome": samples["genome"].astype(str),
            "aph_status": samples["aph_status"].astype(str),
            "low_APH": samples["low_APH"].astype(str),
            "cell_cycle": samples["cell_cycle"].astype(str),
            "CRISPR": samples["CRISPR"].astype(str),
            "ART558": samples["ART558"].astype(str),
            "NVB": samples["..150uM_NVB"].astype(str),
            "NU7441": samples["..2uM_NU7441"].astype(str),
            "pathway_arm": samples["pathway_arm"].astype(str),
            "split": samples["sampleKey"].astype(str).map(split_map),
        }
    ).sort_values(["cell_line", "pathway_arm", "sampleKey"])

    assert out["sampleKey"].nunique() == len(out)
    assert out["split"].isin(["DEV", "VAL_DEV", "VAULT_FINAL"]).all()

    out_tsv = SPLITS_DIR / "gate1_sample_splits.tsv"
    out.to_csv(out_tsv, sep="\t", index=False, lineterminator="\n")

    hashes = {
        "scripts/build_gate1_splits.py": sha256_file(Path(__file__).resolve()),
        "data/gate1_wilson2024/all_data.svCapture.assemble.mdi.package.zip": sha256_file(GATE1_ZIP),
        "splits/gate1_sample_splits.tsv": sha256_file(out_tsv),
    }

    summary = (
        out.groupby(["pathway_arm", "split"])["sampleKey"]
        .count()
        .unstack(fill_value=0)
        .reindex(columns=["DEV", "VAL_DEV", "VAULT_FINAL"], fill_value=0)
    )
    summary["TOTAL"] = summary.sum(axis=1)
    totals = summary.sum(axis=0)

    lines = [
        "# Gate 1 Split Protocol & Vault Manifest (`splits/GATE1_SPLIT_PROTOCOL.md`)",
        "",
        "> **Two-Vault Split Law (`AGENTS.md` §2.3):** `VAL_DEV` and `VAULT_FINAL` samples remain physically sealed and untouched throughout `Mode A — SANDBOX`. Every Gate 1 parser loop MUST execute `Gate1SplitGuard.allow_sample_key(...)` as its **very first statement**.",
        "",
        "## 1. Wilson et al. (2024) `svCapture` Sample Split Specification",
        "- **Source:** Zenodo `10.5281/zenodo.13921265` (`all_data.svCapture.assemble.mdi.package.zip` -> `all_data.assemble.rds` `samples` metadata ONLY; zero SV outcome data read).",
        "- **Splitting unit:** `sampleKey` (`project::sample`, 153 unique `hg38` samples across `HCT116`, `HF1`, `GM12878`).",
        "- **Stratification:** Exact stratification by `(cell_line, pathway_arm)` (`60% DEV / 20% VAL_DEV / 20% VAULT_FINAL`).",
        f"- **RNG & Seed:** `numpy.random.default_rng({SEED_TUPLE})`.",
        "- **Regenerating script:** `scripts/build_gate1_splits.py`",
        "",
        "### Sample Counts by Perturbation Arm and Vault",
        "",
        "| Pathway Arm | `DEV` (60%) | `VAL_DEV` (20%, SEALED) | `VAULT_FINAL` (20%, SEALED) | Total |",
        "|---|---:|---:|---:|---:|",
    ]
    for arm, r in summary.iterrows():
        lines.append(f"| `{arm}` | {r['DEV']} | {r['VAL_DEV']} | {r['VAULT_FINAL']} | {r['TOTAL']} |")
    lines.append(
        f"| **ALL GATE 1 SAMPLES** | **{totals['DEV']}** | **{totals['VAL_DEV']}** | **{totals['VAULT_FINAL']}** | **{totals['TOTAL']}** |"
    )
    lines.extend(["", "## 2. SHA256 Integrity Ledger", "", "| Artifact | SHA256 |", "|---|---|"])
    for k, v in hashes.items():
        lines.append(f"| `{k}` | `{v}` |")
    lines.append("")

    proto_md = SPLITS_DIR / "GATE1_SPLIT_PROTOCOL.md"
    proto_md.write_text("\n".join(lines), encoding="utf-8", newline="\n")
    print(f"Wrote {out_tsv} ({len(out)} samples) and {proto_md}")
    for k, v in hashes.items():
        print(f"  SHA256 {k}: {v}")


if __name__ == "__main__":
    main()
