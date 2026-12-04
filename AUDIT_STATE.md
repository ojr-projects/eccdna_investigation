# Audit State & Mode Ledger (`AUDIT_STATE.md`) — `eccdna_investigation` (`juncmech`)

> **Governance Mode:** Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` (`AGENTS.md` §3 — Zero Mechanical `500-LOC` `AUDIT_DEBT` Halts).
> **Last Updated:** 2026-12-04 (All 14 `AUDIT 1` Pass 1 steers `B1–B8` & `W9–W14` resolved on `DEV` at frozen commit `21d8b70` (`v0.4`), with `docs/PREREG_VAL_DEV.md` locked; submitted for `AUDIT 1` Pass 2 via `docs/audit/HANDOFF_AUDIT_1_PASS2.md`.)

---

## Current Status
- **Project:** `eccdna_investigation` (`juncmech`) — Probabilistic Per-Junction DNA Repair-Pathway Deconvolution (Pol$\theta$/TMEJ active-right-now readout + cancer `ecDNA` amplicon SVs + long-read `eccDNA` biogenesis)
- **Active Governance Mode:** **`Mode B — CONFIRMATORY — AWAITING AUDIT (AUDIT 1 Pass 2)`**
- **Frozen Candidate Commit (`v0.4` code, `PREREG_VAL_DEV`, & `DEV` results):** `21d8b70` (`mixture.py`, `gapped_mh.py`, `tins.py` byte-identical to `86f215c`; 21/21 unit tests passing; 100% intra+inter coordinate verification)
- **Held-Out Vaults:** **`VAL_DEV` = SEALED (UNTOUCHED: 516 PCAWG donors + 32 Gate 1 samples + 439 HMF AmpliconRepository patients)** | **`VAULT_FINAL` = SEALED (UNTOUCHED: 516 PCAWG donors + 30 Gate 1 samples + 439 HMF AmpliconRepository patients)** *(Locked in `splits/SPLIT_PROTOCOL.md`, `splits/GATE1_SPLIT_PROTOCOL.md`, & `splits/GATE2B_SPLIT_PROTOCOL.md` with 10/10 verified SHA256 hashes. FORBIDDEN while awaiting `AUDIT 1` Pass 2: touching `VAL_DEV`/`VAULT_FINAL` or launching heavy paid AWS sweeps.)*
- **Compute Target:** Local WSL2 (`<= 12T × 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch) for `Gate 0–2` & open `DEV`; EC2 Spot box used strictly for compact public data staging (zero heavy paid sweeps before `AUDIT 1` clears).
- **Last Fresh Internal Code/Data Review:** `2026-12-04` (`4b91eea4-f8fc-43a9-88e2-31f30e34fdd0` pre-Pass-1 sweep; `21d8b70` verified `py_compile`, 21/21 `unittest`, 0-line diff on core model modules, 0 secret hits)
- **Open Claude Fable Steers:** `B1–B8` & `W9–W14` addressed at `21d8b70` — awaiting Pass 2 verification

---

## Scientific Gate & Confirmatory Audit Progress

| Milestone | Scope (`docs/SCIENTIFIC_BLUEPRINT.md` §5) | Status | Commit | Handoff / Artifact |
|---|---|---|---|---|
| **`Gate 0` (`SANDBOX`)** | 1-Hour Local Feasibility: per-tumor `INS >= 3 bp`, `TINS`, unique-map non-repeat, and binomially tested subclonal junction counts (`56.0`, `83% >= 15`) in open PCAWG (`DEV` only) | `PASSED (DEV)` | `1c31da2` | `results/gate0/GATE0_REPORT.md`, `results/coordinate_verification_pcawg.json`, `splits/SPLIT_PROTOCOL.md` |
| **`Gate 1` (`SANDBOX`)** | Mechanistic Ground Truth: `svCapture` (Wilson et al. 2024) — sample-level ranking passed (in-sample `0.9325`, LOPO macro `0.8519`, clone-dedup `0.9643`); absolute `pi_TMEJ` collapse failed (`0.658` alt-EJ floor; `TINS` collapses to `0.000`) | `RANKING PASSED / COLLAPSE FAILED (DEV)` | `21d8b70` | `results/gate1/GATE1_REPORT.md`, `results/mixture_chance_null_dev.json`, `results/coordinate_verification_svcapture.json` |
| **`Gate 2` (`SANDBOX` `DEV`)** | Open Pan-Cancer PCAWG (`DEV`: burden-adjusted LRT `p=4.76e-11`, `ID6` ceiling tie, histology-adj RNA `POLQ` null, `Δ_TMEJ` bias warning) + `HMF AmpliconRepository` (`DEV`: zero-shrinkage patient-clustered `ecDNA vs BFB` & `Linear` + SV-type `MMBIR-like`) | `CALIBRATED & PREREGISTERED (DEV)` | `21d8b70` | `results/gate2a/GATE2A_REPORT.md`, `results/gate2b/GATE2B_REPORT.md`, `docs/PREREG_VAL_DEV.md`, `results/coordinate_verification_amplicon_hmf.json` |
| **`AUDIT 1` (`CONFIRMATORY`)** | Builder self-submitted frozen `DEV` candidate deep audit by Claude Fable (Pass 2 verifying `B1–B8` & `W9–W14`) | `AWAITING AUDIT (PASS 2)` | `21d8b70` | `docs/audit/HANDOFF_AUDIT_1_PASS2.md` |
| **`AUDIT 2` (`CONFIRMATORY`)** | Frozen `VAL_DEV` replication verification by Claude Fable (required before unsealing `VAULT_FINAL`) | `LOCKED` | — | — |
| **`AUDIT 3` (`CONFIRMATORY`)** | Single-shot `VAULT_FINAL` confirmation + Sense & Equation audit → Preprint / `Gate 3` Hartwig DAR | `LOCKED` | — | — |

---

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; tags bind the builder as written unless O.J.R. overrides or marks `[WAIVED — O.J.R.]` here.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| 1 | 1 | `[BLOCKING]` | Pre-register `VAL_DEV` analysis plan (`docs/PREREG_VAL_DEV.md`) + unchanged `VAL_DEV`-ready scripts | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 2 | 1 | `[BLOCKING]` | Gate 2A BRCA benchmark: ceiling tie with `ID6` & `n_jxn_all`; add burden-matched baselines, paired CIs, burden-adjusted test, drop `#1/PASSED` | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 3 | 1 | `[BLOCKING]` | Gate 2A RNA: withdraw histology-confounded `MAD2L2`/`SHLD1`/`REV7`, add histology-adjusted RNA tests, state orthogonal `POLQ` criterion not met | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 4 | 1 | `[BLOCKING]` | `Δ_TMEJ`: uncalibrated (`70.4% < 0`), remove from `VAL_DEV` primary endpoints, drop shrinkage cause #3 & "positive Δ conservative", keep bias warning | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 5 | 1 | `[BLOCKING]` | Gate 2B: `n`-confounded Dirichlet shrinkage & unclustered CIs; add patient-clustered inference, `n`-matched bands, patient bootstrap CIs, patient-level SV-type tests | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 6 | 1 | `[BLOCKING]` | Absolute `π_TMEJ` floor (`0.658` in `POLQ_KO`); reframe as alt-EJ/MH-mediated, separate Polθ `TINS`, restate Gate 1 collapse failed, commit mixture chance null | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 7 | 1 | `[BLOCKING]` | Gate 1 batch/clone overlap; pre-register `VAL_DEV` as within-batch technical replication + MDE, add `DEV` LOPO & LOCO sample AUROCs | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 8 | 1 | `[BLOCKING]` | Verify 4,725 interchromosomal HMF coords; commit guard-first PCAWG amplicon & RNA provenance scripts; fix `DATA_INVENTORY.md` (`790 DEV` RNA cols) | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 9 | 1 | `[WORDING]` | Gate 1 baseline fairness: DEV-fixed directions, drop 0.500-by-construction comparisons, add `ins_frac` & 2-feature logistic baseline, label `0.9325` in-sample | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 10 | 1 | `[WORDING]` | CI language: plug-in conditional intervals on fixed emissions/soft counts + note double `α` | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 11 | 1 | `[WORDING]` | Labels: `MMBIR-like`, amplicon SVs (not "ecDNA closure"), tandem-dup 60% Artifact assumption, "no TableS3 HRR driver" | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 12 | 1 | `[WORDING]` | Gate 0 power headline: binomial `56.0, 83% >= 15` + note `19/29` (`117/1,070`) len20 powered | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 13 | 1 | `[WORDING]` | Null scope: add `interrupted_llr_gain_dinuc >= 1.4` hurdle null, report nuisance dinuc over-call, Wilson CIs on persisted enrichment ratios, small-n & Gate 0 notes | `FIXED — AWAITING PASS 2` | `21d8b70` |
| 14 | 1 | `[WORDING]` | Move `allow_sample` strictly first in `gate1`/`verify_svcapture`/`gate2b`; document `chr18–20` split scope & amplicon-negative HMF count | `FIXED — AWAITING PASS 2` | `21d8b70` |
