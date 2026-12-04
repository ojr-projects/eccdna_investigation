# Audit State & Mode Ledger (`AUDIT_STATE.md`) — `eccdna_investigation` (`juncmech`)

> **Governance Mode:** Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` (`AGENTS.md` §3 — Zero Mechanical `500-LOC` `AUDIT_DEBT` Halts).
> **Last Updated:** 2026-12-04 (`Gate 1` PASSED on `DEV` after fresh internal code/data review: sample-level `POLQ`-active vs. blocked `AUROC = 0.9325` vs `0.5665` exact-MH-only; ready for `Gate 2` on `DEV`.)

---

## Current Status
- **Project:** `eccdna_investigation` (`juncmech`) — Probabilistic Per-Junction DNA Repair-Pathway Deconvolution (Pol$\theta$/TMEJ active-right-now readout + cancer `ecDNA` closure + long-read `eccDNA` biogenesis)
- **Active Governance Mode:** **`Mode A — SANDBOX (Open Methodological Hillclimbing on DEV Only)`**
- **Current Version:** `v0.2` (`Gate 0` + `Gate 1` passed on `DEV`; 18/18 unit tests passing; 100% coordinate verification for PCAWG + `svCapture`)
- **Held-Out Vaults:** **`VAL_DEV` = SEALED (UNTOUCHED: 516 PCAWG donors + 32 Gate 1 samples)** | **`VAULT_FINAL` = SEALED (UNTOUCHED: 516 PCAWG donors + 30 Gate 1 samples)** *(Locked in `splits/SPLIT_PROTOCOL.md` & `splits/GATE1_SPLIT_PROTOCOL.md` with SHA256 ledgers.)*
- **Compute Target:** Local WSL2 (`<= 12T × 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch) for `Gate 0–1` & open `DEV`; EC2 Spot box used strictly for compact public data staging (zero heavy paid sweeps before `AUDIT 1` clears).
- **Last Fresh Internal Code/Data Review:** `2026-12-04` (`ca80d123-d23e-448c-810f-bc1e44645ed2` — fixed 4 real math/code defects across `mixture.py`, `gapped_mh.py`, `tins.py`, `tracks.py`, `gate1_polq_benchmark.py`; 18/18 unit tests + post-review `Gate 1` rerun verified)
- **Open Claude Fable Steers:** `NONE`

---

## Scientific Gate & Confirmatory Audit Progress

| Milestone | Scope (`docs/SCIENTIFIC_BLUEPRINT.md` §5) | Status | Commit | Handoff / Artifact |
|---|---|---|---|---|
| **`Gate 0` (`SANDBOX`)** | 1-Hour Local Feasibility: per-tumor `INS >= 3 bp`, `TINS`, unique-map non-repeat, and subclonal junction counts in open PCAWG (`DEV` only) | `PASSED (DEV)` | `1c31da2` | `results/gate0/GATE0_REPORT.md`, `results/coordinate_verification_pcawg.json`, `splits/SPLIT_PROTOCOL.md` |
| **`Gate 1` (`SANDBOX`)** | Mechanistic Ground Truth: `POLQ`-KO / `ART558` / `LIG4`-KO / `NU7441` / `RAD52`-KO `svCapture` (Wilson et al. 2024, Zenodo `13921265`, 54,777 `hg38` SVs) | `PASSED (DEV)` | `v0.2` (pending hash) | `results/gate1/GATE1_REPORT.md`, `results/coordinate_verification_svcapture.json`, `splits/GATE1_SPLIT_PROTOCOL.md` |
| **`Gate 2` (`SANDBOX` `DEV`)** | Open Pan-Cancer PCAWG (`DEV`) + `POLQ` mRNA orthogonal check + `AmpliconRepository` (`ecDNA` vs `BFB`/linear) + long-read `CReSIL` `eccDNA` | `READY` | — | — |
| **`AUDIT 1` (`CONFIRMATORY`)** | Builder self-submitted frozen `DEV` candidate deep audit by Claude Fable (required before touching `VAL_DEV` or launching heavy AWS sweeps) | `NOT YET SUBMITTED` | — | — |
| **`AUDIT 2` (`CONFIRMATORY`)** | Frozen `VAL_DEV` replication verification by Claude Fable (required before unsealing `VAULT_FINAL`) | `LOCKED` | — | — |
| **`AUDIT 3` (`CONFIRMATORY`)** | Single-shot `VAULT_FINAL` confirmation + Sense & Equation audit → Preprint / `Gate 3` Hartwig DAR | `LOCKED` | — | — |

---

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; tags bind the builder as written unless O.J.R. overrides or marks `[WAIVED — O.J.R.]` here.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| — | — | — | *No confirmatory audits submitted yet.* | — | — |
