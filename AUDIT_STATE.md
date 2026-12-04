# Audit State & Mode Ledger (`AUDIT_STATE.md`) — `eccdna_investigation` (`juncmech`)

> **Governance Mode:** Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` (`AGENTS.md` §3 — Zero Mechanical `500-LOC` `AUDIT_DEBT` Halts).
> **Last Updated:** 2026-12-04 (`Gate 2A` + `Gate 2B` PASSED on `DEV` after fresh internal code/data review: PCAWG `BRCA_biallelic` `AUROC = 0.9922` #1, HMF `AmpliconRepository` `BFB` `pi_TMEJ = 0.803` / `ecDNA` `pi_MMBIR = 0.156` verified across SV topologies & within-patient paired tests, `59.7×` calibrated `TINS` enrichment; ready for Stone's Throw pause & `AUDIT 1` candidate freeze.)

---

## Current Status
- **Project:** `eccdna_investigation` (`juncmech`) — Probabilistic Per-Junction DNA Repair-Pathway Deconvolution (Pol$\theta$/TMEJ active-right-now readout + cancer `ecDNA` closure + long-read `eccDNA` biogenesis)
- **Active Governance Mode:** **`Mode A — SANDBOX (Open Methodological Hillclimbing on DEV Only)`**
- **Current Version:** `v0.3` (`Gate 0` + `Gate 1` + `Gate 2A` + `Gate 2B` passed on `DEV`; 20/20 unit tests passing; 100% coordinate verification for PCAWG, `svCapture`, and HMF `AmpliconRepository`)
- **Held-Out Vaults:** **`VAL_DEV` = SEALED (UNTOUCHED: 516 PCAWG donors + 32 Gate 1 samples + 439 HMF AmpliconRepository patients)** | **`VAULT_FINAL` = SEALED (UNTOUCHED: 516 PCAWG donors + 30 Gate 1 samples + 439 HMF AmpliconRepository patients)** *(Locked in `splits/SPLIT_PROTOCOL.md`, `splits/GATE1_SPLIT_PROTOCOL.md`, & `splits/GATE2B_SPLIT_PROTOCOL.md` with SHA256 ledgers.)*
- **Compute Target:** Local WSL2 (`<= 12T × 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch) for `Gate 0–2` & open `DEV`; EC2 Spot box used strictly for compact public data staging (zero heavy paid sweeps before `AUDIT 1` clears).
- **Last Fresh Internal Code/Data Review:** `2026-12-04` (`c53fd784-67a6-475b-bab9-01aadaed341c` — fixed 6 real bugs across `coords.py`, `gate2a_pcawg_deconvolution.py`, `gate2b_ecdna_deconvolution.py`, `verify_amplicon_coordinates.py`, `test_core_invariants.py`, including `AmpliconRepository` `ins_seq` reverse-complement strand bug on `+-`/`-+`; 20/20 unit tests + post-review Gate 2A/2B reruns verified)
- **Open Claude Fable Steers:** `NONE`

---

## Scientific Gate & Confirmatory Audit Progress

| Milestone | Scope (`docs/SCIENTIFIC_BLUEPRINT.md` §5) | Status | Commit | Handoff / Artifact |
|---|---|---|---|---|
| **`Gate 0` (`SANDBOX`)** | 1-Hour Local Feasibility: per-tumor `INS >= 3 bp`, `TINS`, unique-map non-repeat, and subclonal junction counts in open PCAWG (`DEV` only) | `PASSED (DEV)` | `1c31da2` | `results/gate0/GATE0_REPORT.md`, `results/coordinate_verification_pcawg.json`, `splits/SPLIT_PROTOCOL.md` |
| **`Gate 1` (`SANDBOX`)** | Mechanistic Ground Truth: `POLQ`-KO / `ART558` / `LIG4`-KO / `NU7441` / `RAD52`-KO `svCapture` (Wilson et al. 2024, Zenodo `13921265`, 54,777 `hg38` SVs) | `PASSED (DEV)` | `86f215c` | `results/gate1/GATE1_REPORT.md`, `results/coordinate_verification_svcapture.json`, `splits/GATE1_SPLIT_PROTOCOL.md` |
| **`Gate 2` (`SANDBOX` `DEV`)** | Open Pan-Cancer PCAWG (`DEV`, `N = 1,070`) + `POLQ` mRNA & Shieldin orthogonal check + $\Delta_{\text{TMEJ}}$ bias diagnosis + `HMF AmpliconRepository` (`DEV`, `23,329` exact junctions, `ecDNA` vs `BFB`/`Linear`/`Complex`/`FAN`); long-read `CReSIL` raw ONT re-calling deferred post-`AUDIT 1` | `PASSED (DEV)` | `v0.3` (pending hash) | `results/gate2a/GATE2A_REPORT.md`, `results/gate2b/GATE2B_REPORT.md`, `results/coordinate_verification_amplicon_hmf.json`, `splits/GATE2B_SPLIT_PROTOCOL.md` |
| **`AUDIT 1` (`CONFIRMATORY`)** | Builder self-submitted frozen `DEV` candidate deep audit by Claude Fable (required before touching `VAL_DEV` or launching heavy AWS sweeps) | `READY TO FREEZE` | — | — |
| **`AUDIT 2` (`CONFIRMATORY`)** | Frozen `VAL_DEV` replication verification by Claude Fable (required before unsealing `VAULT_FINAL`) | `LOCKED` | — | — |
| **`AUDIT 3` (`CONFIRMATORY`)** | Single-shot `VAULT_FINAL` confirmation + Sense & Equation audit → Preprint / `Gate 3` Hartwig DAR | `LOCKED` | — | — |

---

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; tags bind the builder as written unless O.J.R. overrides or marks `[WAIVED — O.J.R.]` here.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| — | — | — | *No confirmatory audits submitted yet.* | — | — |
