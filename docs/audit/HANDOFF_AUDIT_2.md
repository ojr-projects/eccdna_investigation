# Confirmatory Audit Handoff — `AUDIT 2` (Frozen `VAL_DEV` Replication)

- **Audited Pre-Registration & Frozen Model Commit:** `ce2cb2d` (`v0.5.1`, automatic `AUDIT 1` clearance).
- **Changes Since `ce2cb2d`:** ONLY `SEALED_SPLITS = frozenset({"VAULT_FINAL"})` in `src/juncmech/splits.py` (unsealing `VAL_DEV` while keeping `VAULT_FINAL` hard-blocked), updated unit tests in `tests/test_core_invariants.py` (21/21 passing), generated `VAL_DEV` outputs (`results/*val_dev*`), `LAB_NOTEBOOK.md` (Entry 006), `AUDIT_STATE.md`, and this handoff. **Zero changes** to `mixture.py`, `gapped_mh.py`, `tins.py`, `stats.py`, `coords.py`, `tracks.py`, or any `scripts/gate*.py` / `scripts/evaluate_prereg_val_dev.py`.
- **`VAULT_FINAL` Seal Status:** **PHYSICALLY SEALED AND UNTOUCHED** (`516` PCAWG + `30` Gate 1 + `439` HMF; verified by `PermissionError` in `tests/test_core_invariants.py`).

---

## 1. Pre-Registered `VAL_DEV` Replication Results (`results/PREREG_EVAL_VAL_DEV.md`)

**Overall Verdict:** **`PARTIAL PASS (2 / 3 FAMILIES PASSED; FAMILY 3 FAILED)`**

| Family / Endpoint | `DEV` Estimate | `VAL_DEV` Estimate | `VAL_DEV` Adjusted Stat | Pre-Registered Verdict |
|---|---|---|---|---|
| **Family 1 — Gate 1 (`svCapture`, within-batch technical replication, `32` samples)** | — | — | Holm `m=2`, FWER `0.05` | **`PASS`** |
| `G1-P1` (`pi_bio_TMEJ` vs `exact-MH`) | `0.9325` vs `0.5665` (`+0.3661`) | **`0.9429`** vs `0.5857` (**`+0.3571`**, CI `[0.0286, 0.6857]`) | `Holm p = 0.0400` (`AUROC >= 0.80`) | **`PASS`** |
| `G1-P2` (`TINS` active vs blocked + `POLQ_KO <= 0.01`) | `0.0695` vs `0.0153` (`POLQ_KO 0.0`) | **`0.0595`** vs `0.0192` (**`POLQ_KO 0.0000`**) | `Holm p = 0.0400` | **`PASS`** |
| **Family 2 — Gate 2A (`PCAWG`, `356` ICGC donors)** | — | — | Holm `m=2`, FWER `0.05` | **`PASS`** |
| `G2A-P1` (NI vs `id6_count`, margin `-0.01`) | `0.9922` vs `0.9917` (`+0.0005`) | **`0.9847`** vs `0.9842` (**`+0.0005`**, CI `[-0.0059, 0.0069]`) | `Holm p = 0.0015` | **`PASS`** |
| `G2A-P2` (vs 1-line `exact_mh2_frac_all`) | `0.9906` vs `0.9264` (`+0.0642`) | **`0.9790`** vs `0.8918` (**`+0.0873`**, CI `[0.0500, 0.1304]`) | `Holm p = 0.0010` | **`PASS`** |
| **Family 3 — Gate 2B (`HMF`, `439` patients)** | — | — | BH `m=3`, `q < 0.05` | **`FAIL`** |
| `G2B-P1` (`ecDNA vs BFB deletion-like MMBIR-like`) | `+0.0957` (`q=0.0015`) | **`-0.0126`** (CI `[-0.0711, +0.0481]`; pt `+0.0083`, `p=0.668`) | `BH q = 1.0` | **`CONTRADICTED`** (`<=0` & CI excl. `DEV`) |
| `G2B-P2` (`ecDNA vs BFB inversion MMBIR-like`) | `+0.0711` (`q=0.0030`) | `+0.0335` (CI `[-0.0192, +0.0857]`; pt `+0.0092`, `p=0.852`) | `BH q = 0.3435` | **Not replicated (inconclusive, low power)** |
| `G2B-P3` (`ecDNA vs Linear deletion-like MMBIR-like`) | `+0.0607` (`q=0.0015`) | `+0.0428` (CI `[-0.0060, +0.0944]`; pt `+0.0585`, `p=0.0106`) | `BH q = 0.2250` | **Not replicated (inconclusive, low power)** |

---

## 2. Exploratory `VAL_DEV` Context & Pre-Registered Next Step
- **Why Family 3 failed (`results/gate2b/GATE2B_REPORT_VAL_DEV.md`):** `Heavily rearranged` `ecDNA` had `MMBIR-like = 0.035–0.047` on `VAL_DEV` vs `0.201–0.236` on `DEV` (overall `ecDNA` `MMBIR-like` `0.067` vs `DEV 0.156`). Meanwhile, exploratory `VAL_DEV` `TINS` shifted-window calibration (`18.45%` vs `1.26%` strict null, `14.6×`; nuisance explodes to `3.58%`), `Linear` `SSA` (`-0.109, q = 2.67e-03`), `FAN` `cNHEJ` (`-0.087, q = 2.67e-03`), and `BFB__foldback` `alt-EJ/TMEJ` (`0.874`) all held cleanly.
- **Per `docs/PREREG_VAL_DEV.md` Decision Rule:** **Family 1 & Family 2** advance to `VAULT_FINAL` (`AUDIT 3`) confirmatory claims; **Family 3 (`ecDNA` `MMBIR-like` over `BFB`) is retired** (`G2B-P1` contradicted).

---

## 3. Copy-Paste Prompt for Claude Fable (`AUDIT 2` — `VAL_DEV` Verification)

```text
Read CLAUDE.md, AUDIT_STATE.md, docs/PREREG_VAL_DEV.md, LAB_NOTEBOOK.md (Entry 006), and docs/audit/HANDOFF_AUDIT_2.md, then perform read-only Confirmatory AUDIT 2 verifying our frozen VAL_DEV replication in /home/oliver/code/eccdna_investigation.
Confirm that (1) commit ce2cb2d satisfied all AUDIT 1 Pass 3 automatic-clearance conditions, (2) zero analysis logic, model weights, or pre-registered scripts changed between ce2cb2d and the VAL_DEV run (only SEALED_SPLITS in src/juncmech/splits.py unsealed VAL_DEV), and (3) VAULT_FINAL remained strictly sealed and untouched.
Re-verify results/PREREG_EVAL_VAL_DEV.md and results/prereg_eval_val_dev.json (Family 1 PASS, Family 2 PASS, Family 3 FAIL with G2B-P1 contradicted) against the persisted VAL_DEV TSV/JSON outputs and docs/PREREG_VAL_DEV.md decision rules.
Declare every file read and unread, append AUDIT 2 results and any steers to docs/audit/AUDIT_LOG.md, and state clearly whether AUDIT 2 CLEARS us to proceed to VAULT_FINAL confirmation (AUDIT 3) on Families 1 & 2 (or to develop a new DEV-only hypothesis first while keeping VAULT_FINAL sealed).
Do not edit pipeline code or access VAULT_FINAL data.
```
