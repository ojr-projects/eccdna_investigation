# Audit State & Mode Ledger (`AUDIT_STATE.md`) — `eccdna_investigation` (`juncmech`)

> **Governance Mode:** Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` (`AGENTS.md` §3 — Zero Mechanical `500-LOC` `AUDIT_DEBT` Halts).
> **Last Updated:** 2026-12-04 (**`AUDIT 4` AUTOMATICALLY CLEARED** `HMF VAULT_FINAL` unseal per Steers `32–34`; executing byte-identical `DEV` check + single-shot `HMF VAULT_FINAL` run at frozen `v0.6.0`.)

---

## Current Status
- **Project:** `eccdna_investigation` (`juncmech`) — Probabilistic Per-Junction DNA Repair-Pathway Deconvolution (`v0.5.4` `AUDIT 3` CLEARED; `v0.6.0` Option B `AUDIT 4` Automatically Cleared for Single-Shot `HMF VAULT_FINAL`)
- **Active Governance Mode:** **`CONFIRMATORY — EXECUTING SINGLE-SHOT HMF VAULT_FINAL (AUDIT 4 Automatic Clearance, Steers 32–34)`**
- **Cleared Release Tag:** `v0.5.4` (code commit `c966359`, model card & errata in `docs/MODEL_CARD.md`; `mixture.py`, `gapped_mh.py`, `tins.py` byte-identical since `86f215c`)
- **Held-Out Vaults (Per-Cohort Sealing, Steer 24):**
  - `VAL_DEV` = SPENT & VERIFIED (`AUDIT 2` CLEARED)
  - `Gate 1` (`30` samples) & `PCAWG` (`516` donors) `VAULT_FINAL` = SPENT & CONFIRMED (`AUDIT 3` CLEARED)
  - **`HMF AmpliconRepository` `VAULT_FINAL` (`439` patients) = UNSEALED FOR SINGLE-SHOT OPTION B EXECUTION (`AUDIT 4` Steer 34)** (no sealed HMF holdout remains after this run; Steer 31 crosswalk remains mandatory pre-DAR)
- **Compute Target:** Local WSL2 (`<= 12T × 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch).
- **Open Claude Fable Steers:** `Steer 31 [BLOCKING — PRE-DAR]` (must carry 439-patient `HMF VAULT_FINAL` seal into any future Hartwig DAR ingestion via ID crosswalk); Steers `27–30` documented in `docs/MODEL_CARD.md`.

---

## Scientific Gate & Confirmatory Audit Progress

| Milestone | Scope (`docs/SCIENTIFIC_BLUEPRINT.md` §5) | Status | Commit | Handoff / Artifact |
|---|---|---|---|---|
| **`Gate 0` (`SANDBOX`)** | 1-Hour Local Feasibility (`PCAWG DEV`) | `PASSED (DEV)` | `1c31da2` | `results/gate0/GATE0_REPORT.md` |
| **`Gate 1` (`SANDBOX`)** | Mechanistic Ground Truth (`svCapture DEV`) | `RANKING PASSED / COLLAPSE FAILED (DEV)` | `21d8b70` | `results/gate1/GATE1_REPORT.md` |
| **`Gate 2` (`SANDBOX` `DEV`)** | Open Pan-Cancer PCAWG (`DEV`) + HMF `AmpliconRepository` (`DEV`) | `CALIBRATED & PREREGISTERED (DEV)` | `ce2cb2d` | `results/gate2a/GATE2A_REPORT.md`, `results/gate2b/GATE2B_REPORT.md` |
| **`AUDIT 1` (`CONFIRMATORY`)** | Frozen `DEV` candidate deep audit by Claude Fable | `CLEARED` | `ce2cb2d` | `docs/audit/HANDOFF_AUDIT_1_PASS3.md`, `results/PREREG_EVAL_DEV.md` |
| **`AUDIT 2` (`CONFIRMATORY`)** | Frozen `VAL_DEV` replication verification (`Family 1 PASS, Family 2 PASS, Family 3 FAIL / retired`) | `CLEARED` | `fc6ccfc` | `docs/audit/HANDOFF_AUDIT_2.md`, `results/PREREG_EVAL_VAL_DEV.md` |
| **`AUDIT 3` (`CONFIRMATORY`)** | Single-shot `VAULT_FINAL` confirmation on **Families 1 & 2 (`PASS` on both)** (`HMF VAULT_FINAL` kept sealed) + Sense & Equation audit | **`CLEARED`** | `c966359` (`v0.5.4`) | `docs/MODEL_CARD.md`, `docs/audit/HANDOFF_AUDIT_3.md`, `results/PREREG_EVAL_VAULT_FINAL.md` |
| **`Option B` (`Family 4` Pre-Unseal)** | Direct Intra-Amplicon Distant-Template `MMBIR` (`HMF DEV` frozen -> `HMF VAULT_FINAL` pre-registered) | **`CLEARED (AUTOMATIC, Steers 32–34)`** | `edc1faf` (`v0.6.0`) | `docs/PREREG_OPTIONB_HMF_VAULT_FINAL.md`, `docs/audit/HANDOFF_OPTIONB_PREUNSEAL.md`, `docs/audit/AUDIT_LOG.md` |

---

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; tags bind the builder as written unless O.J.R. overrides or marks `[WAIVED — O.J.R.]` here.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| 1 | 1 | `[BLOCKING]` | Pre-register `VAL_DEV` analysis plan (`docs/PREREG_VAL_DEV.md`) + unchanged `VAL_DEV`-ready scripts | `SUPERSEDED BY #15` | `5736167` |
| 2 | 1 | `[BLOCKING]` | Gate 2A BRCA benchmark: ceiling tie with `ID6` & `n_jxn_all`; add burden-matched baselines, paired CIs, burden-adjusted test, drop `#1/PASSED` | `SUPERSEDED BY #16` | `5736167` |
| 3 | 1 | `[BLOCKING]` | Gate 2A RNA: withdraw histology-confounded `MAD2L2`/`SHLD1`/`REV7`, add histology-adjusted RNA tests, state orthogonal `POLQ` criterion not met | `VERIFIED CLOSED (PASS 2)` | `21d8b70` |
| 4 | 1 | `[BLOCKING]` | `Δ_TMEJ`: uncalibrated (`70.4% < 0`), remove from `VAL_DEV` primary endpoints, drop shrinkage cause #3 & "positive Δ conservative", keep bias warning | `VERIFIED CLOSED (PASS 2)` | `21d8b70` |
| 5 | 1 | `[BLOCKING]` | Gate 2B: `n`-confounded Dirichlet shrinkage & unclustered CIs; add patient-clustered inference, `n`-matched bands, patient bootstrap CIs, patient-level SV-type tests | `SUPERSEDED BY #17` | `5736167` |
| 6 | 1 | `[BLOCKING]` | Absolute `π_TMEJ` floor (`0.658` in `POLQ_KO`); reframe as alt-EJ/MH-mediated, separate Polθ `TINS`, restate Gate 1 collapse failed, commit mixture chance null | `VERIFIED CLOSED (PASS 2; wording #18)` | `21d8b70` |
| 7 | 1 | `[BLOCKING]` | Gate 1 batch/clone overlap; pre-register `VAL_DEV` as within-batch technical replication + MDE, add `DEV` LOPO & LOCO sample AUROCs | `VERIFIED CLOSED (PASS 2)` | `21d8b70` |
| 8 | 1 | `[BLOCKING]` | Verify 4,725 interchromosomal HMF coords; commit guard-first PCAWG amplicon & RNA provenance scripts; fix `DATA_INVENTORY.md` (`790 DEV` RNA cols) | `VERIFIED CLOSED (PASS 2)` | `21d8b70` |
| 9–14 | 1 | `[WORDING]` | Pass 1 wording steers (`W9–W14`) | `VERIFIED CLOSED (PASS 2; #18)` | `21d8b70` |
| 15–20 | 2 | `[BLOCKING]` / `[WORDING]` | Pass 2 steers (`15–20`: executable evaluator, Gate 2A/2B pivots, chance-null/estimand/margin wording) | `VERIFIED CLOSED (PASS 3)` | `5736167` |
| 21 | 3 | `[BLOCKING]` | Add expected `VAL_DEV` power per family in `PREREG_VAL_DEV.md` & replace "falsified" with "not replicated (inconclusive at expected power X)" / "contradicted" rule | `VERIFIED CLOSED (AUDIT 2)` | `ce2cb2d` |
| 22 | 3 | `[BLOCKING]` | Delete hard-coded penalised LRT significance sentence in `gate2a_pcawg_deconvolution.py` & `GATE2A_REPORT.md`; retitle `GATE2B_REPORT.md` §2 exploratory 16-test BH | `VERIFIED CLOSED (AUDIT 2)` | `ce2cb2d` |
| 23–26 | A2 | `[BLOCKING]` / `[WORDING]` | `PREREG_VAULT_FINAL.md`, per-cohort seal keeping `HMF VAULT_FINAL` sealed, `--families 1,2`, Entry 007 corrections | `VERIFIED CLOSED (AUDIT 3)` | `a8b351c` |
| 27–30 | A3 | `[WORDING]` | `docs/MODEL_CARD.md` (docstring errata `E1–E4` preserving `v0.5.4` code bytes, 3-split trajectory, licensed claim boundaries, data-use notice) | `ADDRESSED` | `v0.5.4` |
| 31 | A3 | `[BLOCKING — PRE-DAR]` | Carry 439-patient `HMF VAULT_FINAL` seal into any future Hartwig DAR ingestion via ID crosswalk + `PermissionError` unit test | `OPEN (PRE-DAR GATE)` | — |
| 32 | A4 | `[BLOCKING — PRE-UNSEAL]` | Add licensed claim boundary + 5 non-licensed exclusions to `PREREG_OPTIONB_HMF_VAULT_FINAL.md` + Entry 009 erratum as Entry 011 | `SATISFIED (UNSEAL COMMIT)` | `v0.6.0-unseal` |
| 33 | A4 | `[WORDING — PRE-UNSEAL]` | Align `PREREG_OPTIONB_HMF_VAULT_FINAL.md` verbatim with frozen code (`(a)-(h)`: `bg_sample`, no fallback, 5 Mb lexicographic cap, `1,314` DEV, manual §5.4, 2-dp ratio, VAL_DEV director's choice, 77.4% shrinkage power) | `SATISFIED (UNSEAL COMMIT)` | `v0.6.0-unseal` |
| 34 | A4 | `[WORDING — UNSEAL]` | Automatic clearance conditions `(i)-(iv)`: diff limited to seal tuple + test + Steers 32–33 + notebook/state; byte-identical `DEV` rerun; single-shot `VAULT_FINAL` unedited commit + mandatory handoff fields | `IN PROGRESS` | `v0.6.0-unseal` |
