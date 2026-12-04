# Gate 2B Split Protocol & Vault Manifest (`splits/GATE2B_SPLIT_PROTOCOL.md`)

> **Two-Vault Split Law (`AGENTS.md` §2.3):** `VAL_DEV` and `VAULT_FINAL` remain physically sealed and untouched throughout `Mode A — SANDBOX`. PCAWG `AmpliconRepository` samples inherit the exact donor-level splits in `splits/SPLIT_PROTOCOL.md`; Hartwig `AmpliconRepository` samples use the stratified sample-level splits below.

## 1. Hartwig Medical Foundation (`AmpliconRepository` Project `6af0c30870857c346362ae23`, `GRCh37`) Split
- **Splitting unit:** `sample_name` (1 unique sample per patient in HMF AmpliconRepository).
- **Stratification:** Sample top amplicon class (`ecDNA+`, `BFB+`, `Complex-non-cyclic`, `Linear`, `Other_or_NoFSCNA`) at 60% `DEV` / 20% `VAL_DEV` / 20% `VAULT_FINAL`.
- **RNG & Seed:** `numpy.random.default_rng([20261204, 3])`.
- **Regenerating script:** `scripts/build_gate2b_splits.py`

| Top Amplicon Class | `DEV` (60%) | `VAL_DEV` (20%, SEALED) | `VAULT_FINAL` (20%, SEALED) | Total |
|---|---:|---:|---:|---:|
| `BFB+` | 298 | 100 | 100 | 498 |
| `Complex-non-cyclic` | 261 | 87 | 87 | 435 |
| `Linear` | 235 | 79 | 79 | 393 |
| `Other_or_NoFSCNA` | 83 | 27 | 27 | 137 |
| `ecDNA+` | 437 | 146 | 146 | 729 |
| **ALL HMF AMPLICON SAMPLES** | **1314** | **439** | **439** | **2192** |

## 2. SHA256 Integrity Ledger

| Artifact | SHA256 |
|---|---|
| `scripts/build_gate2b_splits.py` | `5292fb42ab8880e5d4dad9222e3c1293323bdc3fc0a8927c32856ef4824e7c50` |
| `data/amplicon/hmf_graphs_only.tar.gz` | `28ce2b1d27588a370262d63a708bd2e524144c6e3af6de1003f6172442a9a5c6` |
| `splits/hmf_amplicon_splits.tsv` | `5c16489d065dff5b797ceb6598c931ab60f2adefda5b6148f7efb4fd87f44253` |
