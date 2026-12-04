"""Deterministic donor-level DEV / VAL_DEV / VAULT_FINAL split generator for PCAWG.

Reads ONLY donor/sample metadata (pcawg_sample_sheet.tsv — zero mutation,
signature, or clinical outcome data) and writes:
  - splits/pcawg_donor_splits.tsv
  - splits/pcawg_aliquot_splits.tsv
  - splits/SPLIT_PROTOCOL.md (with SHA256 hashes of manifests and this script)
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parent.parent
SAMPLE_SHEET = Path("/home/oliver/data/weft_shared/pcawg/pcawg_sample_sheet.tsv")
SPLITS_DIR = REPO_ROOT / "splits"
SEED_TUPLE = [20261204, 1]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def assign_project_splits(donors: list[str], rng: np.random.Generator) -> list[tuple[str, str]]:
    """Assign sorted donors in one project to DEV (60%), VAL_DEV (20%), VAULT_FINAL (20%)."""
    ordered = sorted(donors)
    n = len(ordered)
    if n < 3:
        raise ValueError(f"Expected >= 3 donors per project, got {n}")
    n_val = max(1, int(round(0.20 * n)))
    n_vault = max(1, int(round(0.20 * n)))
    n_dev = n - n_val - n_vault
    assert n_dev >= 1 and (n_dev + n_val + n_vault == n)

    perm = rng.permutation(n)
    labels = ["DEV"] * n_dev + ["VAL_DEV"] * n_val + ["VAULT_FINAL"] * n_vault
    out: list[tuple[str, str]] = []
    for idx, label in zip(perm, labels):
        out.append((ordered[int(idx)], label))
    out.sort(key=lambda x: x[0])
    return out


def main() -> None:
    SPLITS_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(SAMPLE_SHEET, sep="\t", dtype=str)

    wgs = df[
        (df["library_strategy"] == "WGS")
        & (df["donor_wgs_exclusion_white_gray"] == "Whitelist")
    ].copy()
    tum = wgs[~wgs["dcc_specimen_type"].fillna("").str.startswith("Normal")].copy()

    # Verify strict 1-to-1 donor -> project mapping
    d2p = tum.groupby("icgc_donor_id")["dcc_project_code"].nunique()
    if (d2p > 1).any():
        bad = d2p[d2p > 1].index.tolist()
        raise ValueError(f"Donors spanning multiple projects: {bad[:5]}")

    rng = np.random.default_rng(SEED_TUPLE)
    donor_rows: list[dict[str, object]] = []
    aliquot_rows: list[dict[str, str]] = []

    projects = sorted(tum["dcc_project_code"].unique().tolist())
    for proj in projects:
        sub = tum[tum["dcc_project_code"] == proj]
        donors = sorted(sub["icgc_donor_id"].unique().tolist())
        assignments = assign_project_splits(donors, rng)
        split_map = dict(assignments)
        cohort_group = "TCGA_US" if proj.endswith("-US") else "ICGC_OPEN"

        for donor_id in donors:
            dsub = sub[sub["icgc_donor_id"] == donor_id].sort_values("aliquot_id")
            aliquots = sorted(dsub["aliquot_id"].unique().tolist())
            specimens = sorted(dsub["icgc_specimen_id"].unique().tolist())
            split = split_map[donor_id]
            donor_rows.append(
                {
                    "icgc_donor_id": donor_id,
                    "dcc_project_code": proj,
                    "cohort_group": cohort_group,
                    "split": split,
                    "n_wgs_tumour_aliquots": len(aliquots),
                    "aliquot_ids": ",".join(aliquots),
                    "specimen_ids": ",".join(specimens),
                }
            )
            for _, row in dsub.iterrows():
                aliquot_rows.append(
                    {
                        "aliquot_id": row["aliquot_id"],
                        "icgc_specimen_id": row["icgc_specimen_id"],
                        "icgc_donor_id": donor_id,
                        "dcc_project_code": proj,
                        "cohort_group": cohort_group,
                        "split": split,
                    }
                )

    donor_df = pd.DataFrame(donor_rows).sort_values(["dcc_project_code", "icgc_donor_id"])
    aliquot_df = pd.DataFrame(aliquot_rows).sort_values(["aliquot_id", "icgc_donor_id"])

    # Integrity checks: zero overlap across splits
    sets = {s: set(donor_df.loc[donor_df["split"] == s, "icgc_donor_id"]) for s in ("DEV", "VAL_DEV", "VAULT_FINAL")}
    assert len(sets["DEV"] & sets["VAL_DEV"]) == 0
    assert len(sets["DEV"] & sets["VAULT_FINAL"]) == 0
    assert len(sets["VAL_DEV"] & sets["VAULT_FINAL"]) == 0
    assert sum(len(v) for v in sets.values()) == len(donor_df)

    donor_path = SPLITS_DIR / "pcawg_donor_splits.tsv"
    aliquot_path = SPLITS_DIR / "pcawg_aliquot_splits.tsv"
    donor_df.to_csv(donor_path, sep="\t", index=False, lineterminator="\n")
    aliquot_df.to_csv(aliquot_path, sep="\t", index=False, lineterminator="\n")

    # Compute hashes
    hashes = {
        "scripts/build_splits.py": sha256_file(Path(__file__).resolve()),
        "pcawg_sample_sheet.tsv": sha256_file(SAMPLE_SHEET),
        "splits/pcawg_donor_splits.tsv": sha256_file(donor_path),
        "splits/pcawg_aliquot_splits.tsv": sha256_file(aliquot_path),
    }

    # Build summary table
    summary = (
        donor_df.groupby(["cohort_group", "split"])["icgc_donor_id"]
        .count()
        .unstack(fill_value=0)[["DEV", "VAL_DEV", "VAULT_FINAL"]]
    )
    summary["TOTAL"] = summary.sum(axis=1)
    totals = summary.sum(axis=0)

    protocol_lines = [
        "# Split Protocol & Vault Manifest (`splits/SPLIT_PROTOCOL.md`)",
        "",
        "> **Two-Vault Split Law (`AGENTS.md` §2.3):** `VAL_DEV` and `VAULT_FINAL` remain physically sealed and untouched throughout `Mode A — SANDBOX`. Every data parser loop MUST execute the `SplitGuard` exclusion check as its **very first statement**.",
        "",
        "## 1. PCAWG Donor-Level Split Specification",
        f"- **Input metadata (zero outcome/mutation data read):** `{SAMPLE_SHEET}`",
        "- **Inclusion filter:** `library_strategy == 'WGS'`, `donor_wgs_exclusion_white_gray == 'Whitelist'`, non-Normal `dcc_specimen_type`.",
        "- **Splitting unit:** `icgc_donor_id` (donor-level; all aliquots and specimens of a donor inherit the donor's split so multi-sample donors cannot leak).",
        "- **Stratification:** Exact stratification by `dcc_project_code` (47 projects; 60% `DEV` / 20% `VAL_DEV` / 20% `VAULT_FINAL`, minimum 1 donor per held-out vault per project).",
        f"- **RNG & Seed:** `numpy.random.default_rng({SEED_TUPLE})` over canonically sorted projects and donor IDs.",
        "- **Regenerating script:** `scripts/build_splits.py`",
        "",
        "### Donor Counts by Cohort Group and Vault",
        "",
        "| Cohort Group | `DEV` (60%) | `VAL_DEV` (20%, SEALED) | `VAULT_FINAL` (20%, SEALED) | Total |",
        "|---|---:|---:|---:|---:|",
    ]
    for grp in ["ICGC_OPEN", "TCGA_US"]:
        r = summary.loc[grp]
        protocol_lines.append(f"| `{grp}` | {r['DEV']} | {r['VAL_DEV']} | {r['VAULT_FINAL']} | {r['TOTAL']} |")
    protocol_lines.append(
        f"| **ALL PCAWG WHITELIST** | **{totals['DEV']}** | **{totals['VAL_DEV']}** | **{totals['VAULT_FINAL']}** | **{totals['TOTAL']}** |"
    )

    protocol_lines.extend(
        [
            "",
            "## 2. Orthogonal Genomic Chromosome Split (Locus-Level Null / Sequence Calibration)",
            "- **`DEV` autosomes:** `chr1–chr17`, `chr21`, `chr22`",
            "- **`VAL_DEV` autosomes (SEALED):** `chr18`, `chr19`",
            "- **`VAULT_FINAL` autosomes (SEALED):** `chr20`",
            "- **Sex / decoy / mitochondrial contigs (`chrX`, `chrY`, `chrM`, unplaced):** excluded from autosomal null calibration unless explicitly stratified.",
            "",
            "## 3. SHA256 Integrity Ledger",
            "",
            "| Artifact | SHA256 |",
            "|---|---|",
        ]
    )
    for name, digest in hashes.items():
        protocol_lines.append(f"| `{name}` | `{digest}` |")
    protocol_lines.append("")

    protocol_path = SPLITS_DIR / "SPLIT_PROTOCOL.md"
    protocol_path.write_text("\n".join(protocol_lines), encoding="utf-8", newline="\n")
    print(f"Wrote {donor_path} ({len(donor_df)} donors)")
    print(f"Wrote {aliquot_path} ({len(aliquot_df)} aliquots)")
    print(f"Wrote {protocol_path}")
    for k, v in hashes.items():
        print(f"  SHA256 {k}: {v}")


if __name__ == "__main__":
    main()
