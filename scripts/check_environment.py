"""Read-only environment and shared local reference cache check (zero data inspection)."""

from __future__ import annotations

import importlib
from pathlib import Path

SHARED = Path("/home/oliver/data/weft_shared")

EXPECTED_SHARED = [
    SHARED / "hg38.fa.gz",
    SHARED / "pcawg" / "hg19.fa.gz",
    SHARED / "annotations" / "hg38_rmsk.txt.gz",
    SHARED / "annotations" / "hg19_rmsk.txt.gz",
    SHARED / "pcawg" / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz",
    SHARED / "pcawg" / "pcawg_sample_sheet.tsv",
    SHARED / "pcawg" / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv",
]

REQUIRED_PKGS = ["numpy", "scipy", "pandas", "pyBigWig"]


def main() -> None:
    print("=== Python Dependencies ===")
    for pkg in REQUIRED_PKGS:
        try:
            mod = importlib.import_module(pkg)
            ver = getattr(mod, "__version__", "installed")
            print(f"  [OK] {pkg}: {ver}")
        except ImportError:
            print(f"  [MISSING] {pkg}")

    print("\n=== Shared Local Cache (/home/oliver/data/weft_shared) ===")
    for p in EXPECTED_SHARED:
        if p.exists():
            sz_mb = p.stat().st_size / 1e6
            print(f"  [OK] {p} ({sz_mb:.1f} MB)")
        else:
            print(f"  [MISSING] {p}")


if __name__ == "__main__":
    main()
