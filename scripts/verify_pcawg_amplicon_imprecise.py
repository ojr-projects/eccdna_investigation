"""Guard-first provenance verification for PCAWG AmpliconRepository SV_summary.tsv (DEV only).

Clears AUDIT 1 Steer B8(b): programmatically verifies on DEV aliquots only that PCAWG
AmpliconRepository SV_summary.tsv carries 100% imprecise ('None') homology_length calls.
"""

from __future__ import annotations

import csv
import hashlib
import json
import tarfile
from collections import Counter
from pathlib import Path

from juncmech.splits import load_pcawg_split_guard

REPO_ROOT = Path(__file__).resolve().parents[1]
PCAWG_AMP_TAR = REPO_ROOT / "data" / "amplicon" / "pcawg_graphs_only.tar.gz"
OUT_JSON = REPO_ROOT / "results" / "pcawg_amplicon_provenance_dev.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    guard = load_pcawg_split_guard(("DEV",))
    # Map PCAWG specimen/aliquot/donor tokens from DEV splits only
    dev_tokens = set(guard.allowed_donors) | set(guard.allowed_aliquots)

    n_files_dev = n_files_skip = n_files_unmapped = 0
    hl_counts: Counter[str] = Counter()
    total_rows_dev = 0

    with tarfile.open(PCAWG_AMP_TAR, "r:gz") as tf:
        for m in tf.getmembers():
            if not m.isfile() or not m.name.endswith("_SV_summary.tsv"):
                continue
            donor_id = Path(m.name).name.split("_amplicon")[0].split("-")[0]
            # FIRST STATEMENT: strict DEV vault exclusion guard (inherits PCAWG donor splits)
            if not guard.allow_donor(donor_id):
                n_files_skip += 1
                continue
            n_files_dev += 1
            fh = tf.extractfile(m)
            assert fh is not None
            for r in csv.DictReader((ln.decode("utf-8") for ln in fh), delimiter="\t"):
                total_rows_dev += 1
                hl = r.get("homology_length", "MISSING")
                hl_counts["imprecise_None" if hl in ("None", "", "NA") else "exact_numeric"] += 1

    assert total_rows_dev > 0, "Expected >0 DEV PCAWG AmpliconRepository SV rows"
    assert hl_counts["exact_numeric"] == 0, f"Found unexpected exact rows: {hl_counts}"

    report = {
        "split": "DEV_ONLY",
        "source_tar": str(PCAWG_AMP_TAR.relative_to(REPO_ROOT)),
        "source_sha256": sha256_file(PCAWG_AMP_TAR),
        "dev_sv_summary_files": n_files_dev,
        "non_dev_or_unmapped_files_skipped": n_files_skip,
        "dev_sv_rows_checked": total_rows_dev,
        "homology_length_breakdown": dict(hl_counts),
        "pct_imprecise": round(100.0 * hl_counts["imprecise_None"] / max(1, total_rows_dev), 4),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
