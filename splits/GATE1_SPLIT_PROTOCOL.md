# Gate 1 Split Protocol & Vault Manifest (`splits/GATE1_SPLIT_PROTOCOL.md`)

> **Two-Vault Split Law (`AGENTS.md` §2.3):** `VAL_DEV` and `VAULT_FINAL` samples remain physically sealed and untouched throughout `Mode A — SANDBOX`. Every Gate 1 parser loop MUST execute `Gate1SplitGuard.allow_sample_key(...)` as its **very first statement**.

## 1. Wilson et al. (2024) `svCapture` Sample Split Specification
- **Source:** Zenodo `10.5281/zenodo.13921265` (`all_data.svCapture.assemble.mdi.package.zip` -> `all_data.assemble.rds` `samples` metadata ONLY; zero SV outcome data read).
- **Splitting unit:** `sampleKey` (`project::sample`, 153 unique `hg38` samples across `HCT116`, `HF1`, `GM12878`).
- **Stratification:** Exact stratification by `(cell_line, pathway_arm)` (`60% DEV / 20% VAL_DEV / 20% VAULT_FINAL`).
- **RNG & Seed:** `numpy.random.default_rng([20261204, 2])`.
- **Regenerating script:** `scripts/build_gate1_splits.py`

### Sample Counts by Perturbation Arm and Vault

| Pathway Arm | `DEV` (60%) | `VAL_DEV` (20%, SEALED) | `VAULT_FINAL` (20%, SEALED) | Total |
|---|---:|---:|---:|---:|
| `DUAL_TMEJ_NHEJ` | 12 | 5 | 4 | 21 |
| `LIG4_KO` | 4 | 1 | 1 | 6 |
| `NHEJi_NU7441` | 4 | 2 | 1 | 7 |
| `POLQ_KO` | 8 | 4 | 4 | 16 |
| `POLQi_ART558` | 9 | 2 | 2 | 13 |
| `POLQi_NVB` | 3 | 1 | 1 | 5 |
| `RAD52_KO` | 2 | 1 | 1 | 4 |
| `WT` | 49 | 16 | 16 | 81 |
| **ALL GATE 1 SAMPLES** | **91** | **32** | **30** | **153** |

## 2. SHA256 Integrity Ledger

| Artifact | SHA256 |
|---|---|
| `scripts/build_gate1_splits.py` | `6014844b7a108da64c6258f6dacf62bd7283fae8078bff4fb7d2f70e5bf17823` |
| `data/gate1_wilson2024/all_data.svCapture.assemble.mdi.package.zip` | `3fc2de8295e582347480fea6647ea7797c41bb42bc1d2a5a98f6738dcc7a1bb8` |
| `splits/gate1_sample_splits.tsv` | `006a1195fb07a6000d2f21319d28c33343c32863cdbab1282914c0421f664b76` |
