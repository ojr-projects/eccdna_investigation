# Audit State & Mode Ledger (`AUDIT_STATE.md`) — `eccdna_investigation` (`juncmech`)

> **Governance Mode:** Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` (`AGENTS.md` §3 — Zero Mechanical `500-LOC` `AUDIT_DEBT` Halts).
> **Last Updated:** 2026-12-04 (Frozen `VAL_DEV` replication executed on `v0.5.1` (`ce2cb2d`): **Family 1 (Gate 1) = `PASS`**, **Family 2 (Gate 2A) = `PASS`**, **Family 3 (Gate 2B) = `FAIL` (`G2B-P1` contradicted)**; submitted for `AUDIT 2` via `docs/audit/HANDOFF_AUDIT_2.md`. `VAULT_FINAL` remains physically sealed.)

---

## Current Status
- **Project:** `eccdna_investigation` (`juncmech`) — Probabilistic Per-Junction DNA Repair-Pathway Deconvolution (Pol$\theta$/TMEJ active-right-now readout + cancer `ecDNA` amplicon SVs + long-read `eccDNA` biogenesis)
- **Active Governance Mode:** **`Mode B — CONFIRMATORY — AWAITING AUDIT (AUDIT 2 — VAL_DEV Replication)`**
- **Frozen Candidate Commit (`v0.5.1` audited on `VAL_DEV`):** `ce2cb2d` (only `SEALED_SPLITS` in `src/juncmech/splits.py` changed to unseal `VAL_DEV` while keeping `VAULT_FINAL` sealed; `mixture.py`, `gapped_mh.py`, `tins.py` remain byte-identical to `86f215c`)
- **Held-Out Vaults:** **`VAL_DEV` = SPENT (`AUDIT 2` submitted)** | **`VAULT_FINAL` = PHYSICALLY SEALED (UNTOUCHED: 516 PCAWG donors + 30 Gate 1 samples + 439 HMF AmpliconRepository patients)**
- **Compute Target:** Local WSL2 (`<= 12T × 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch).
- **Last Fresh Internal Code/Data Review:** `2026-12-04` (`ce2cb2d`; 21/21 unit tests passing confirming `VAULT_FINAL` seal)
- **Open Claude Fable Steers:** `NONE` (`AUDIT 2` submitted)

---

## Scientific Gate & Confirmatory Audit Progress

| Milestone | Scope (`docs/SCIENTIFIC_BLUEPRINT.md` §5) | Status | Commit | Handoff / Artifact |
|---|---|---|---|---|
| **`Gate 0` (`SANDBOX`)** | 1-Hour Local Feasibility: per-tumor `INS >= 3 bp`, `TINS`, unique-map non-repeat, and binomially tested subclonal junction counts (`56.0`, `83% >= 15`) in open PCAWG (`DEV` only) | `PASSED (DEV)` | `1c31da2` | `results/gate0/GATE0_REPORT.md`, `results/coordinate_verification_pcawg.json`, `splits/SPLIT_PROTOCOL.md` |
| **`Gate 1` (`SANDBOX`)** | Mechanistic Ground Truth: `svCapture` (Wilson et al. 2024) — sample-level ranking passed (in-sample `0.9325`, LOPO macro `0.8519`, clone-dedup `0.9643`); absolute `pi_TMEJ` collapse failed (`0.658` alt-EJ floor; `TINS` collapses to `0.000`) | `RANKING PASSED / COLLAPSE FAILED (DEV)` | `21d8b70` | `results/gate1/GATE1_REPORT.md`, `results/mixture_chance_null_dev.json`, `results/coordinate_verification_svcapture.json` |
| **`Gate 2` (`SANDBOX` `DEV`)** | Open Pan-Cancer PCAWG (`DEV`) + `HMF AmpliconRepository` (`DEV`) | `CALIBRATED & PREREGISTERED (DEV)` | `ce2cb2d` | `results/gate2a/GATE2A_REPORT.md`, `results/gate2b/GATE2B_REPORT.md`, `docs/PREREG_VAL_DEV.md` |
| **`AUDIT 1` (`CONFIRMATORY`)** | Builder self-submitted frozen `DEV` candidate deep audit by Claude Fable (Pass 3 cleared automatically upon landing text-only Steers `21–22`) | `CLEARED` | `ce2cb2d` | `docs/audit/HANDOFF_AUDIT_1_PASS3.md`, `results/PREREG_EVAL_DEV.md` |
| **`AUDIT 2` (`CONFIRMATORY`)** | Frozen `VAL_DEV` replication verification by Claude Fable (**Family 1 PASS, Family 2 PASS, Family 3 FAIL / G2B-P1 contradicted**) | `AWAITING AUDIT` | `v0.5.2` (pending hash) | `docs/audit/HANDOFF_AUDIT_2.md`, `results/PREREG_EVAL_VAL_DEV.md` |
| **`AUDIT 3` (`CONFIRMATORY`)** | Single-shot `VAULT_FINAL` confirmation (passing families only) + Sense & Equation audit | `LOCKED` | — | — |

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
