# Audit State & Mode Ledger (`AUDIT_STATE.md`) — `eccdna_investigation` (`juncmech`)

> **Governance Mode:** Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` (`AGENTS.md` §3 — Zero Mechanical `500-LOC` `AUDIT_DEBT` Halts).
> **Last Updated:** 2026-12-04 (Governance structure transferred; ready for `Gate 0` local feasibility check in `SANDBOX` mode.)

---

## Current Status
- **Project:** `eccdna_investigation` (`juncmech`) — Probabilistic Per-Junction DNA Repair-Pathway Deconvolution (Pol$\theta$/TMEJ active-right-now readout + cancer `ecDNA` closure + long-read `eccDNA` biogenesis)
- **Active Governance Mode:** **`Mode A — SANDBOX (Open Methodological Hillclimbing on DEV Only)`**
- **Current Version:** `v0.0` (Blueprint & package skeleton at `df7efac`)
- **Held-Out Vaults:** **`VAL_DEV` = SEALED (UNTOUCHED)** | **`VAULT_FINAL` = SEALED (UNTOUCHED)** *(Lock `splits/SPLIT_PROTOCOL.md` with SHA256 hashes before real-data model evaluation beyond `Gate 0` counts; first-line parser guard mandatory in every script.)*
- **Compute Target:** Local WSL2 (`<= 12T × 1h`, `< 10 GB` VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch) for `Gate 0–1` & open `DEV`; escalate heavier `Gate 2+` sweeps to AWS EC2 Spot (`~/.ssh/motif-claude.pem`, untracked outside repo; zero heavy paid sweeps before `AUDIT 1` clears).
- **Last Fresh Internal Code/Data Review:** `—`
- **Open Claude Fable Steers:** `NONE`

---

## Scientific Gate & Confirmatory Audit Progress

| Milestone | Scope (`docs/SCIENTIFIC_BLUEPRINT.md` §5) | Status | Commit | Handoff / Artifact |
|---|---|---|---|---|
| **`Gate 0` (`SANDBOX`)** | 1-Hour Local Feasibility: per-tumor `INS >= 3 bp`, `TINS`, unique-map non-repeat, and subclonal junction counts in open PCAWG | `READY` | — | — |
| **`Gate 1` (`SANDBOX`)** | Mechanistic Ground Truth: `POLQ`-KO vs. WT isogenic WGS / `svCapture` (`AUROC >= 0.85` on `TINS` + interrupted MH, beating exact-MH-only) | `QUEUED` | — | — |
| **`Gate 2` (`SANDBOX` `DEV`)** | Open Pan-Cancer PCAWG (`DEV`) + `AmpliconRepository` (`ecDNA` vs `BFB`/linear) + long-read `CReSIL` `eccDNA` | `QUEUED` | — | — |
| **`AUDIT 1` (`CONFIRMATORY`)** | Builder self-submitted frozen `DEV` candidate deep audit by Claude Fable (required before touching `VAL_DEV` or launching heavy AWS sweeps) | `NOT YET SUBMITTED` | — | — |
| **`AUDIT 2` (`CONFIRMATORY`)** | Frozen `VAL_DEV` replication verification by Claude Fable (required before unsealing `VAULT_FINAL`) | `LOCKED` | — | — |
| **`AUDIT 3` (`CONFIRMATORY`)** | Single-shot `VAULT_FINAL` confirmation + Sense & Equation audit → Preprint / `Gate 3` Hartwig DAR | `LOCKED` | — | — |

---

## Active & Historical Steer Triage
*(Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; tags bind the builder as written unless O.J.R. overrides or marks `[WAIVED — O.J.R.]` here.)*

| Steer # | Pass | Triage Tag | Summary | Status | Verified Commit |
|---:|---:|---|---|---|---|
| — | — | — | *No confirmatory audits submitted yet.* | — | — |
