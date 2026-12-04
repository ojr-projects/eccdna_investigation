# Audit State & Mode Ledger (`AUDIT_STATE.md`) — `eccdna_investigation` (`juncmech`)

> **Governance Mode:** Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` (`AGENTS.md` §3 — Zero Mechanical `500-LOC` `AUDIT_DEBT` Halts).
> **Last Updated:** 2026-12-04 (Candidate `v0.3` frozen at code/results commit `16e75f1`; final pre-`AUDIT 1` integrity sweep passed; self-submitted to Claude Fable via `docs/audit/HANDOFF_AUDIT_1.md`.)

---

## Current Status
- **Project:** `eccdna_investigation` (`juncmech`) — Probabilistic Per-Junction DNA Repair-Pathway Deconvolution (Pol$\theta$/TMEJ active-right-now readout + cancer `ecDNA` closure + long-read `eccDNA` biogenesis)
- **Active Governance Mode:** **`Mode B — CONFIRMATORY — AWAITING AUDIT (AUDIT 1)`**
- **Frozen Candidate Commit (`v0.3` code & results):** `16e75f1` (`Gate 0` + `Gate 1` + `Gate 2A` + `Gate 2B` passed on `DEV`; 20/20 unit tests passing; 100% coordinate verification for PCAWG, `svCapture`, and HMF `AmpliconRepository`)
- **Held-Out Vaults:** **`VAL_DEV` = SEALED (UNTOUCHED: 516 PCAWG donors + 32 Gate 1 samples + 439 HMF AmpliconRepository patients)** | **`VAULT_FINAL` = SEALED (UNTOUCHED: 516 PCAWG donors + 30 Gate 1 samples + 439 HMF AmpliconRepository patients)** *(Locked in `splits/SPLIT_PROTOCOL.md`, `splits/GATE1_SPLIT_PROTOCOL.md`, & `splits/GATE2B_SPLIT_PROTOCOL.md` with 10/10 verified SHA256 hashes. FORBIDDEN while awaiting/resolving `AUDIT 1`: touching `VAL_DEV`/`VAULT_FINAL` or launching heavy paid AWS sweeps.)*
- **Compute Target:** Local WSL2 (`<= 12T × 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch) for `Gate 0–2` & open `DEV`; EC2 Spot box used strictly for compact public data staging (zero heavy paid sweeps before `AUDIT 1` clears).
- **Last Fresh Internal Code/Data Review:** `2026-12-04` (`c53fd784-67a6-475b-bab9-01aadaed341c` fixed 6 Gate 2 defects; final pre-`AUDIT 1` sweep `4b91eea4-f8fc-43a9-88e2-31f30e34fdd0` verified 10/10 SHA256 split ledgers, 7/7 first-line `DEV` guards, 20/20 unit tests, zero CRISPR/secret leaks, and claims-to-artifact consistency)
- **Open Claude Fable Steers:** `NONE` (`AUDIT 1` submitted)

---

## Scientific Gate & Confirmatory Audit Progress

| Milestone | Scope (`docs/SCIENTIFIC_BLUEPRINT.md` §5) | Status | Commit | Handoff / Artifact |
|---|---|---|---|---|
| **`Gate 0` (`SANDBOX`)** | 1-Hour Local Feasibility: per-tumor `INS >= 3 bp`, `TINS`, unique-map non-repeat, and subclonal junction counts in open PCAWG (`DEV` only) | `PASSED (DEV)` | `1c31da2` | `results/gate0/GATE0_REPORT.md`, `results/coordinate_verification_pcawg.json`, `splits/SPLIT_PROTOCOL.md` |
| **`Gate 1` (`SANDBOX`)** | Mechanistic Ground Truth: `POLQ`-KO / `ART558` / `LIG4`-KO / `NU7441` / `RAD52`-KO `svCapture` (Wilson et al. 2024, Zenodo `13921265`, 54,777 `hg38` SVs) | `PASSED (DEV)` | `86f215c` | `results/gate1/GATE1_REPORT.md`, `results/coordinate_verification_svcapture.json`, `splits/GATE1_SPLIT_PROTOCOL.md` |
| **`Gate 2` (`SANDBOX` `DEV`)** | Open Pan-Cancer PCAWG (`DEV`, `N = 1,070`) + `POLQ` mRNA & Shieldin orthogonal check + $\Delta_{\text{TMEJ}}$ bias diagnosis + `HMF AmpliconRepository` (`DEV`, `23,329` exact junctions, `ecDNA` vs `BFB`/`Linear`/`Complex`/`FAN`); long-read `CReSIL` raw ONT re-calling deferred post-`AUDIT 1` | `PASSED (DEV)` | `16e75f1` | `results/gate2a/GATE2A_REPORT.md`, `results/gate2b/GATE2B_REPORT.md`, `results/coordinate_verification_amplicon_hmf.json`, `splits/GATE2B_SPLIT_PROTOCOL.md` |
| **`AUDIT 1` (`CONFIRMATORY`)** | Builder self-submitted frozen `DEV` candidate deep audit by Claude Fable (required before touching `VAL_DEV` or launching heavy AWS sweeps) | `AWAITING AUDIT` | `16e75f1` | `docs/audit/HANDOFF_AUDIT_1.md` |
| **`AUDIT 2` (`CONFIRMATORY`)** | Frozen `VAL_DEV` replication verification by Claude Fable (required before unsealing `VAULT_FINAL`) | `LOCKED` | — | — |
| **`AUDIT 3` (`CONFIRMATORY`)** | Single-shot `VAULT_FINAL` confirmation + Sense & Equation audit → Preprint / `Gate 3` Hartwig DAR | `LOCKED` | — | — |

---

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; tags bind the builder as written unless O.J.R. overrides or marks `[WAIVED — O.J.R.]` here.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| — | — | — | *No confirmatory audits submitted yet.* | — | — |
