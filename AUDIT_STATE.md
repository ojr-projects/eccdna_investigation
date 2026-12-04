# Audit State & Mode Ledger (`AUDIT_STATE.md`) — `eccdna_investigation` (`juncmech`)

> **Governance Mode:** Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` (`AGENTS.md` §3 — Zero Mechanical `500-LOC` `AUDIT_DEBT` Halts).
> **Last Updated:** 2026-12-04 (All 6 `AUDIT 1` Pass 2 steers `15–20` resolved on `DEV` at frozen commit `5736167` (`v0.5`), with executable `scripts/evaluate_prereg_val_dev.py` & updated `docs/PREREG_VAL_DEV.md`; submitted for `AUDIT 1` Pass 3 via `docs/audit/HANDOFF_AUDIT_1_PASS3.md`.)

---

## Current Status
- **Project:** `eccdna_investigation` (`juncmech`) — Probabilistic Per-Junction DNA Repair-Pathway Deconvolution (Pol$\theta$/TMEJ active-right-now readout + cancer `ecDNA` amplicon SVs + long-read `eccDNA` biogenesis)
- **Active Governance Mode:** **`Mode B — CONFIRMATORY — AWAITING AUDIT (AUDIT 1 Pass 3 — Steers 15–20 Only)`**
- **Frozen Candidate Commit (`v0.5` executable `PREREG_VAL_DEV` & `DEV` results):** `5736167` (`mixture.py`, `gapped_mh.py`, `tins.py` byte-identical to `86f215c`; 21/21 unit tests passing)
- **Held-Out Vaults:** **`VAL_DEV` = SEALED (UNTOUCHED: 516 PCAWG donors + 32 Gate 1 samples + 439 HMF AmpliconRepository patients)** | **`VAULT_FINAL` = SEALED (UNTOUCHED: 516 PCAWG donors + 30 Gate 1 samples + 439 HMF AmpliconRepository patients)** *(Locked in `splits/SPLIT_PROTOCOL.md`, `splits/GATE1_SPLIT_PROTOCOL.md`, & `splits/GATE2B_SPLIT_PROTOCOL.md` with 10/10 verified SHA256 hashes. FORBIDDEN while awaiting `AUDIT 1` Pass 3: touching `VAL_DEV`/`VAULT_FINAL` or launching heavy paid AWS sweeps.)*
- **Compute Target:** Local WSL2 (`<= 12T × 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch) for `Gate 0–2` & open `DEV`; EC2 Spot box used strictly for compact public data staging (zero heavy paid sweeps before `AUDIT 1` clears).
- **Last Fresh Internal Code/Data Review:** `2026-12-04` (`5736167` verified `py_compile`, 21/21 `unittest`, 0-line diff on core model modules, executable `evaluate_prereg_val_dev.py --split DEV` passing all 3 families)
- **Open Claude Fable Steers:** Pass 2 steers `15–20` addressed at `5736167` — awaiting Pass 3 verification (`B3/B4/B6/B7/B8/W9–W14` verified closed in Pass 2)

---

## Scientific Gate & Confirmatory Audit Progress

| Milestone | Scope (`docs/SCIENTIFIC_BLUEPRINT.md` §5) | Status | Commit | Handoff / Artifact |
|---|---|---|---|---|
| **`Gate 0` (`SANDBOX`)** | 1-Hour Local Feasibility: per-tumor `INS >= 3 bp`, `TINS`, unique-map non-repeat, and binomially tested subclonal junction counts (`56.0`, `83% >= 15`) in open PCAWG (`DEV` only) | `PASSED (DEV)` | `1c31da2` | `results/gate0/GATE0_REPORT.md`, `results/coordinate_verification_pcawg.json`, `splits/SPLIT_PROTOCOL.md` |
| **`Gate 1` (`SANDBOX`)** | Mechanistic Ground Truth: `svCapture` (Wilson et al. 2024) — sample-level ranking passed (in-sample `0.9325`, LOPO macro `0.8519`, clone-dedup `0.9643`); absolute `pi_TMEJ` collapse failed (`0.658` alt-EJ floor; `TINS` collapses to `0.000`) | `RANKING PASSED / COLLAPSE FAILED (DEV)` | `21d8b70` | `results/gate1/GATE1_REPORT.md`, `results/mixture_chance_null_dev.json`, `results/coordinate_verification_svcapture.json` |
| **`Gate 2` (`SANDBOX` `DEV`)** | Open Pan-Cancer PCAWG (`DEV`: burden-adjusted LRT `p=4.76e-11`, `ID6` ceiling tie, histology-adj RNA `POLQ` null, `Δ_TMEJ` bias warning) + `HMF AmpliconRepository` (`DEV`: zero-shrinkage patient-clustered `ecDNA vs BFB` & `Linear` + SV-type `MMBIR-like`) | `CALIBRATED & PREREGISTERED (DEV)` | `21d8b70` | `results/gate2a/GATE2A_REPORT.md`, `results/gate2b/GATE2B_REPORT.md`, `docs/PREREG_VAL_DEV.md`, `results/coordinate_verification_amplicon_hmf.json` |
| **`AUDIT 1` (`CONFIRMATORY`)** | Builder self-submitted frozen `DEV` candidate deep audit by Claude Fable (Pass 3 scoped strictly to Steers `15–20`) | `AWAITING AUDIT (PASS 3)` | `5736167` | `docs/audit/HANDOFF_AUDIT_1_PASS3.md`, `results/PREREG_EVAL_DEV.md` |
| **`AUDIT 2` (`CONFIRMATORY`)** | Frozen `VAL_DEV` replication verification by Claude Fable (required before unsealing `VAULT_FINAL`) | `LOCKED` | — | — |
| **`AUDIT 3` (`CONFIRMATORY`)** | Single-shot `VAULT_FINAL` confirmation + Sense & Equation audit → Preprint / `Gate 3` Hartwig DAR | `LOCKED` | — | — |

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
| 15 | 2 | `[BLOCKING]` | Executable `scripts/evaluate_prereg_val_dev.py` implementing exact Holm/BH multiplicity, `G1-P2`, decision rules & discordance rule; DEV-tested | `FIXED — AWAITING PASS 3` | `5736167` |
| 16 | 2 | `[BLOCKING]` | Gate 2A honest pivot: value beyond `ID6` within histology not established (`unpenalized LRT p=0.25`); Family 2 = NI vs `id6_count` (`0.01`) + superiority vs exact-MH only | `FIXED — AWAITING PASS 3` | `5736167` |
| 17 | 2 | `[BLOCKING]` | Gate 2B honest pivot: demote compositional pooled `alt-EJ/TMEJ`; Family 3 (`m=3`, BH-FDR) = 3 topology-controlled `MMBIR-like` contrasts concordant in both lenses | `FIXED — AWAITING PASS 3` | `5736167` |
| 18 | 2 | `[WORDING]` | Fix mixture chance-null reporting to `≈ 0.05–0.09 depending on regime` (`0.078–0.086` strict / `0.91–0.92` `cNHEJ`; `0.047–0.060` nuisance) | `FIXED — AWAITING PASS 3` | `5736167` |
| 19 | 2 | `[WORDING]` | Name Gate 2B estimand (`fixed-uniform-prior (1/5) junction-weighted posterior mean, no per-patient Dirichlet shrinkage`) + mandatory patient-weighted discordance rule | `FIXED — AWAITING PASS 3` | `5736167` |
| 20 | 2 | `[WORDING]` | Tighten `G2A-P1` NI margin to `0.01`; clarify Gate 1 binormal MWU MDE (`≈ 0.80` at `α=0.05`, `≈ 0.84` at `α=0.025`; paired superiority power not analytically derived) | `FIXED — AWAITING PASS 3` | `5736167` |
