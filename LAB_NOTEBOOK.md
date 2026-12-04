# `SANDBOX` Lab Notebook (`LAB_NOTEBOOK.md`) — `eccdna_investigation` (`juncmech`)

> **Purpose (`AGENTS.md` §3):** Concise, honest engineering & scientific log of every `SANDBOX` iteration (`v0.0 → v0.1 → ...`) on synthetic benchmarks and **`DEV` ONLY**.
> Every quantitative iteration MUST record: (1) hypothesis / mathematical change, (2) script path & commit, (3) real-genome null & oracle-fail calibration, (4) signal vs. trivial baselines (`ID6`, 3-mer diversity, `SBS3`/`BRCA1/2`), (5) fresh internal code/data integrity review findings & fixes, and (6) decision / "Stone's Throw" check.
> **`VAL_DEV` and `VAULT_FINAL` remain strictly sealed throughout `SANDBOX`.**

---

## Entry 000 — 2026-12-04 — Initial Blueprint (`df7efac`) & Two-Speed `SANDBOX` Governance Setup
- **Baseline:** Scientific blueprint ([`docs/SCIENTIFIC_BLUEPRINT.md`](docs/SCIENTIFIC_BLUEPRINT.md)), data inventory ([`docs/DATA_INVENTORY.md`](docs/DATA_INVENTORY.md)), environment check (`scripts/check_environment.py`), and `src/juncmech/` package skeleton established at `df7efac`.
- **Governance Transferred:** Monotrack Two-Speed `SANDBOX` → Builder-Submitted `CONFIRMATORY` governance (`AGENTS.md`, `CLAUDE.md`, `AUDIT_STATE.md`, `docs/DEV_INSIGHTS.md`, `docs/audit/AUDIT_LOG.md`, `splits/`, `results/`), including untracked AWS EC2 Spot access conventions (`~/.ssh/motif-claude.pem`, env-var host/IP hygiene).
- **Next Concrete Action:** Run `scripts/check_environment.py`, lock donor/chromosome split manifests (`splits/SPLIT_PROTOCOL.md`), and execute **`Gate 0`** (1-hour local PCAWG per-tumor `INS`/`TINS`/subclonal junction power check).

---

*(Template for future entries)*
```markdown
## Entry NNN — YYYY-MM-DD — v0.X — Short Descriptive Title
- **Hypothesis / Math Change:** ...
- **Script & Commit:** `scripts/<script>.py` (`<hash>`)
- **Null & Oracle-Fail Check:** ...
- **Signal vs. Trivial Baselines (`ID6` / 3-mer / `BRCA`):** ...
- **Fresh Internal Code/Data Integrity Review:** (Agent ID + bugs found & fixed + re-run confirmation)
- **Decision / Stone's Throw Check:** (Continue / Upgrade / Freeze for AUDIT 1 / Pivot / Kill)
```
