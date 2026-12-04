# Split Protocol & Vault Manifest (`splits/SPLIT_PROTOCOL.md`)

> **Two-Vault Split Law (`AGENTS.md` §2.3):** `VAL_DEV` and `VAULT_FINAL` remain physically sealed and untouched throughout `Mode A — SANDBOX`. Every data parser loop MUST execute the `SplitGuard` exclusion check as its **very first statement**.

## 1. PCAWG Donor-Level Split Specification
- **Input metadata (zero outcome/mutation data read):** `/home/oliver/data/weft_shared/pcawg/pcawg_sample_sheet.tsv`
- **Inclusion filter:** `library_strategy == 'WGS'`, `donor_wgs_exclusion_white_gray == 'Whitelist'`, non-Normal `dcc_specimen_type`.
- **Splitting unit:** `icgc_donor_id` (donor-level; all aliquots and specimens of a donor inherit the donor's split so multi-sample donors cannot leak).
- **Stratification:** Exact stratification by `dcc_project_code` (47 projects; 60% `DEV` / 20% `VAL_DEV` / 20% `VAULT_FINAL`, minimum 1 donor per held-out vault per project).
- **RNG & Seed:** `numpy.random.default_rng([20261204, 1])` over canonically sorted projects and donor IDs.
- **Regenerating script:** `scripts/build_splits.py`

### Donor Counts by Cohort Group and Vault

| Cohort Group | `DEV` (60%) | `VAL_DEV` (20%, SEALED) | `VAULT_FINAL` (20%, SEALED) | Total |
|---|---:|---:|---:|---:|
| `ICGC_OPEN` | 1070 | 356 | 356 | 1782 |
| `TCGA_US` | 481 | 160 | 160 | 801 |
| **ALL PCAWG WHITELIST** | **1551** | **516** | **516** | **2583** |

## 2. Orthogonal Genomic Chromosome Split (Locus-Level Null / Sequence Calibration)
- **`DEV` autosomes:** `chr1–chr17`, `chr21`, `chr22`
- **`VAL_DEV` autosomes (SEALED):** `chr18`, `chr19`
- **`VAULT_FINAL` autosomes (SEALED):** `chr20`
- **Sex / decoy / mitochondrial contigs (`chrX`, `chrY`, `chrM`, unplaced):** excluded from autosomal null calibration unless explicitly stratified.

## 3. SHA256 Integrity Ledger

| Artifact | SHA256 |
|---|---|
| `scripts/build_splits.py` | `e640a7b1a72c104f7de85dc4f22d2f80faeb2964dc46c9f6f9085a38a59854db` |
| `pcawg_sample_sheet.tsv` | `0dc9871196e5c4587b2b562d94e1c62305adc2daf7f9439a7ad759f17bec7572` |
| `splits/pcawg_donor_splits.tsv` | `9328042397a953fd4028fb359884e335c9d336c8903938d9e4bb0944e9371f2a` |
| `splits/pcawg_aliquot_splits.tsv` | `13d904d2c0a2ea4b64ffd412a718dfa24111420882ce9797405c007d4d194e78` |
