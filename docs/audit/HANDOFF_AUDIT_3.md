# Confirmatory Audit Handoff — `AUDIT 3` (Single-Shot `VAULT_FINAL` Confirmation + Sense & Equation Audit)

- **Pre-Unseal Clearance Commit:** `a8b351c` (`v0.5.3`, meeting all `AUDIT 2` automatic pre-unseal conditions: per-cohort seal keeping `HMF VAULT_FINAL` hard-blocked, `DEV`/`VAL_DEV` F1 & F2 blocks byte-identical, `21/21` unit tests passing, zero changes to `scripts/gate*.py` or core/stats modules).
- **Changes Since `a8b351c`:** ONLY generated `VAULT_FINAL` outputs for Families 1 & 2 (`results/gate1/*vault_final*`, `results/gate2a/*vault_final*`, `results/prereg_eval_vault_final.json`, `results/PREREG_EVAL_VAULT_FINAL.md`), `LAB_NOTEBOOK.md` (Entry 008), `AUDIT_STATE.md`, and this handoff. **Zero code changes since `a8b351c`; core model (`mixture.py`, `gapped_mh.py`, `tins.py`) remains byte-identical to `86f215c`.**
- **`HMF VAULT_FINAL` Seal Status:** **100% PHYSICALLY SEALED AND UNTOUCHED** (`439` HMF patients; zero `gate2b` `VAULT_FINAL` outputs generated; `PermissionError` enforced by `tests/test_core_invariants.py`).

---

## 1. Three-Split Confirmatory Trajectory (`DEV` → `VAL_DEV` → `VAULT_FINAL`)

**`VAULT_FINAL` Overall Verdict (`results/PREREG_EVAL_VAULT_FINAL.md`):** **`PASS (ALL EVALUATED FAMILIES)`**

| Family / Endpoint | `DEV` | `VAL_DEV` (`AUDIT 2`) | **`VAULT_FINAL` (`AUDIT 3`)** | `VAULT_FINAL` Verdict |
|---|---|---|---|---|
| **Family 1 — Gate 1 (`svCapture`, within-batch technical replication)** | `36` vs `14` | `10` vs `7` | **`15` vs `4`** | **`PASS`** |
| `G1-P1` (`pi_bio_TMEJ` vs `exact-MH`) | `0.9325` vs `0.5665` (`+0.3661`) | `0.9429` vs `0.5857` (`+0.3571`, `Holm p=0.040`) | **`0.9167` vs `0.4667` (`+0.4500`, CI `[0.050, 0.833]`, `Holm p=0.0280`)** | **`PASS`** |
| `G1-P2` (`TINS` active vs blocked; `POLQ_KO <= 0.01`) | `0.0695` vs `0.0153` (`0.0000`) | `0.0595` vs `0.0192` (`0.0000`, `Holm p=0.040`) | **`0.0682` vs `0.0198` (`POLQ_KO 0.0016`, `Holm p=0.0280`)** | **`PASS`** |
| **Family 2 — Gate 2A (`PCAWG` ICGC)** | `29` vs `1,031` | `12` vs `338` | **`356` donors (`VAULT_FINAL`)** | **`PASS`** |
| `G2A-P1` (NI vs `id6_count`, margin `-0.01`) | `0.9922` vs `0.9917` (`+0.0005`) | `0.9847` vs `0.9842` (`+0.0005`, `Holm p=0.0015`) | **`0.9843` vs `0.9825` (`+0.0018`, CI `[-0.0036, 0.0073]`, `Holm p=0.0010`)** | **`PASS`** |
| `G2A-P2` (vs 1-line `exact_mh2_frac_all`) | `0.9906` vs `0.9264` (`+0.0642`) | `0.9790` vs `0.8918` (`+0.0873`, `Holm p=0.0010`) | **`0.9741` vs `0.9085` (`+0.0656`, CI `[0.0279, 0.1101]`, `Holm p=0.0010`)** | **`PASS`** |

- **Family 2 `VAULT_FINAL` Secondary Diagnostics (honest boundary confirmed across all 3 splits):** Unpenalized LRT over `log1p(n_jxn_all)`: `chi2=4.271, p=0.0388`; over `log1p(n_jxn)+log1p(id6)`: `chi2=0.015, p=0.9014`; over `histology + log1p(id6)`: `chi2=0.504, p=0.4777`; `pi_bio_TMEJ` NI vs `id6_frac` (`-0.01`): `Δ=-0.0044, p=0.1214` (fails NI vs `id6_frac`).
- **Licensed Claim Boundaries (`docs/PREREG_VAULT_FINAL.md`):**
  - *Family 1:* Within-batch technical confirmation that `pi_bio_TMEJ` ranks `POLQ`-active above `POLQ`-blocked `svCapture` samples better than exact-MH and that `TINS` collapses in `POLQ_KO` (absolute `pi_bio_TMEJ` collapse toward zero remains failed; not independent-batch generalization).
  - *Family 2:* Junction-based TMEJ activity matches `ID6` count (non-inferior within `0.01` AUROC) and beats 1-line exact-MH fraction; no claim of mechanistic superiority over `ID6` on short-read PCAWG MAFs is licensed.
  - *Family 3:* Retired after `VAL_DEV` (`G2B-P1` contradicted); `HMF VAULT_FINAL` stays sealed for future Option B `ecDNA` work.

---

## 2. Copy-Paste Prompt for Claude Fable (`AUDIT 3` — Final Confirmation + Sense & Equation Audit)

```text
Read CLAUDE.md, AUDIT_STATE.md, docs/PREREG_VAULT_FINAL.md, LAB_NOTEBOOK.md (Entries 007-008), and docs/audit/HANDOFF_AUDIT_3.md, then perform read-only Confirmatory AUDIT 3 (VAULT_FINAL confirmation + Sense & Equation audit) in /home/oliver/code/eccdna_investigation.
Confirm that (1) commit a8b351c met all AUDIT 2 automatic pre-unseal conditions, (2) zero code changed between a8b351c and the VAULT_FINAL run (core model byte-identical to 86f215c), and (3) HMF VAULT_FINAL (439 patients) remained strictly sealed with zero HMF VAULT_FINAL IDs anywhere under results/.
Re-verify results/PREREG_EVAL_VAULT_FINAL.md and results/prereg_eval_vault_final.json (Family 1 PASS, Family 2 PASS) against the persisted VAULT_FINAL outputs, and conduct a final Sense & Equation audit of src/juncmech/{mixture,gapped_mh,tins,stats}.py against our licensed claim boundaries.
Declare every file read and unread, append AUDIT 3 results and any final steers to docs/audit/AUDIT_LOG.md, and state clearly whether AUDIT 3 CLEARS v0.5.4 for release / preprint / Hartwig DAR (with HMF VAULT_FINAL preserved for future Option B).
Do not edit pipeline code or access HMF VAULT_FINAL data.
```
