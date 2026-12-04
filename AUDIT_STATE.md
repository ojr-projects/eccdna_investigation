# Audit State & Mode Ledger (`AUDIT_STATE.md`) — `eccdna_investigation` (`juncmech`)

> **Governance Mode:** Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` (`AGENTS.md` §3 — Zero Mechanical `500-LOC` `AUDIT_DEBT` Halts).
> **Last Updated:** 2026-12-04 (`AUDIT 2` **CLEARED**; O.J.R. recorded **Option 1** under Steer 24: keep `HMF VAULT_FINAL` physically sealed via per-cohort seal and execute `AUDIT 3` (`VAULT_FINAL`) on Families 1 & 2 under `docs/PREREG_VAULT_FINAL.md`.)

---

## Current Status
- **Project:** `eccdna_investigation` (`juncmech`) — Probabilistic Per-Junction DNA Repair-Pathway Deconvolution (Pol$\theta$/TMEJ active-right-now readout + cancer `ecDNA` amplicon SVs + long-read `eccDNA` biogenesis)
- **Active Governance Mode:** **`Mode B — CONFIRMATORY — AUDIT 2 CLEARED → EXECUTING VAULT_FINAL CONFIRMATION (AUDIT 3, FAMILIES 1 & 2)`**
- **Frozen Model Commit:** `ce2cb2d` (`mixture.py`, `gapped_mh.py`, `tins.py` byte-identical to `86f215c`; `gate1`/`gate2a` scripts unchanged since `ce2cb2d`)
- **Held-Out Vaults (Per-Cohort Sealing, Steer 24):**
  - `VAL_DEV` = SPENT & VERIFIED (`AUDIT 2` CLEARED)
  - `Gate 1` (`30` samples) & `PCAWG` (`516` donors) `VAULT_FINAL` = CLEARED FOR SINGLE-SHOT `AUDIT 3` CONFIRMATION (O.J.R. Option 1)
  - **`HMF AmpliconRepository` `VAULT_FINAL` (`439` patients) = PHYSICALLY SEALED & UNTOUCHED** (reserved for future Option B `ecDNA` work)
- **Compute Target:** Local WSL2 (`<= 12T × 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch).
- **Open Claude Fable Steers:** `NONE` (Steers `23–26` resolved for automatic `AUDIT 3` pre-unseal clearance)

---

## Scientific Gate & Confirmatory Audit Progress

| Milestone | Scope (`docs/SCIENTIFIC_BLUEPRINT.md` §5) | Status | Commit | Handoff / Artifact |
|---|---|---|---|---|
| **`Gate 0` (`SANDBOX`)** | 1-Hour Local Feasibility (`PCAWG DEV`) | `PASSED (DEV)` | `1c31da2` | `results/gate0/GATE0_REPORT.md` |
| **`Gate 1` (`SANDBOX`)** | Mechanistic Ground Truth (`svCapture DEV`) | `RANKING PASSED / COLLAPSE FAILED (DEV)` | `21d8b70` | `results/gate1/GATE1_REPORT.md` |
| **`Gate 2` (`SANDBOX` `DEV`)** | Open Pan-Cancer PCAWG (`DEV`) + HMF `AmpliconRepository` (`DEV`) | `CALIBRATED & PREREGISTERED (DEV)` | `ce2cb2d` | `results/gate2a/GATE2A_REPORT.md`, `results/gate2b/GATE2B_REPORT.md` |
| **`AUDIT 1` (`CONFIRMATORY`)** | Frozen `DEV` candidate deep audit by Claude Fable | `CLEARED` | `ce2cb2d` | `docs/audit/HANDOFF_AUDIT_1_PASS3.md`, `results/PREREG_EVAL_DEV.md` |
| **`AUDIT 2` (`CONFIRMATORY`)** | Frozen `VAL_DEV` replication verification (`Family 1 PASS, Family 2 PASS, Family 3 FAIL / retired`) | `CLEARED` | `fc6ccfc` | `docs/audit/HANDOFF_AUDIT_2.md`, `results/PREREG_EVAL_VAL_DEV.md` |
| **`AUDIT 3` (`CONFIRMATORY`)** | Single-shot `VAULT_FINAL` confirmation on **Families 1 & 2** (`HMF VAULT_FINAL` kept sealed) + Sense & Equation audit | `IN_PROGRESS` | — | `docs/PREREG_VAULT_FINAL.md` |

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
| 21 | 3 | `[BLOCKING]` | Add expected `VAL_DEV` power per family in `PREREG_VAL_DEV.md` & replace "falsified" with "not replicated (inconclusive at expected power X)" / "contradicted" rule | `CLOSED (AUTO-CLEARANCE)` | `v0.5.1` |
| 22 | 3 | `[BLOCKING]` | Delete hard-coded penalised LRT significance sentence in `gate2a_pcawg_deconvolution.py` & `GATE2A_REPORT.md`; retitle `GATE2B_REPORT.md` §2 exploratory 16-test BH | `CLOSED (AUTO-CLEARANCE)` | `v0.5.1` |
