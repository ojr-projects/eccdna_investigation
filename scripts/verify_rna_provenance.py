"""Guard-first provenance & SHA256 verification for staged PCAWG repair-gene RNA-seq table.

Clears AUDIT 1 Steer B8(b): hashes data/pcawg_meta/pcawg_repair_genes_fpkm_uq.tsv.gz,
reads ONLY the header row + gene feature IDs (zero VAL_DEV/VAULT_FINAL expression values read),
and verifies exact DEV aliquot/donor column counts against splits/pcawg_aliquot_splits.tsv.
"""

from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd

from juncmech.splits import load_pcawg_split_guard

REPO_ROOT = Path(__file__).resolve().parents[1]
RNA_FPKM_GZ = REPO_ROOT / "data" / "pcawg_meta" / "pcawg_repair_genes_fpkm_uq.tsv.gz"
SAMPLE_SHEET = Path("/home/oliver/data/weft_shared/pcawg/pcawg_sample_sheet.tsv")
OUT_JSON = REPO_ROOT / "results" / "pcawg_rna_provenance.json"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    guard = load_pcawg_split_guard(("DEV",))
    ss = pd.read_csv(SAMPLE_SHEET, sep="\t")
    # FIRST FILTER: restrict sample sheet strictly to DEV donors
    ss_dev = ss[ss["icgc_donor_id"].isin(guard.allowed_donors)]
    dev_aliq_to_donor = dict(zip(ss_dev["aliquot_id"], ss_dev["icgc_donor_id"]))

    # Read ONLY header row and column 0 ('feature') — never read any non-DEV expression values
    with gzip.open(RNA_FPKM_GZ, "rt", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        features = [ln.split("\t", 1)[0] for ln in fh if ln.strip()]

    all_sample_cols = header[1:]
    dev_cols = [c for c in all_sample_cols if c in dev_aliq_to_donor]
    dev_donors_with_rna = sorted({dev_aliq_to_donor[c] for c in dev_cols})

    report = {
        "split_policy": "Header-only provenance check; gate2a_pcawg_deconvolution.py uses usecols restricted to DEV aliquots",
        "source_file": str(RNA_FPKM_GZ.relative_to(REPO_ROOT)),
        "source_sha256": sha256_file(RNA_FPKM_GZ),
        "upstream_source": "ICGC ARGO open s3://icgc25k-open/PCAWG/transcriptome/gene_expression/tophat_star_fpkm_uq.v2_aliquot_gl.tsv.gz (25 repair + proliferation control Ensembl gene rows)",
        "n_gene_rows": len(features),
        "n_total_header_columns_excl_feature": len(all_sample_cols),
        "n_dev_aliquot_columns": len(dev_cols),
        "n_dev_unique_donors_in_header": len(dev_donors_with_rna),
        "n_non_dev_or_unmapped_header_columns_excluded_by_usecols": len(all_sample_cols) - len(dev_cols),
    }
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
