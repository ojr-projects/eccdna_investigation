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

## Entry 001 — 2026-12-04 — v0.1 — Split Lock, Programmatic Coordinate Verification & `Gate 0` Feasibility (`DEV` Only)
- **Hypothesis / Math Change:** Before building the 5-component per-junction mixture model, (1) lock donor-level `DEV` (60%, 1,551 donors) / `VAL_DEV` (20%, 516 sealed) / `VAULT_FINAL` (20%, 516 sealed) splits with SHA256 ledger (`splits/SPLIT_PROTOCOL.md`) and first-line `SplitGuard`; (2) programmatically verify PCAWG MAF & SV BEDPE coordinate conventions against `hg19.fa.gz`; and (3) run `Gate 0` on `DEV` ICGC PCAWG (`N = 1,070` donors) with strict `Umap M50 == 1.0` + RepeatMasker controls, exact local-CNA `CCF_1` + binomial subclonal testing, and exact non-tandem local `±100 bp` `TINS` scanning vs. real-genome shifted-window nulls.
- **Scripts & Artifacts:** `scripts/build_splits.py`, `src/juncmech/{splits,coords,tracks,tins}.py`, `scripts/verify_pcawg_coordinates.py` (`results/coordinate_verification_pcawg.json`), `scripts/gate0_pcawg_feasibility.py` (`results/gate0/{GATE0_REPORT.md,gate0_summary.json,gate0_per_tumor_dev.tsv}`), `tests/test_core_invariants.py` (10/10 unit tests passing).
- **Coordinate Verification (`DEV`):** 100.0% exact `hg19` reference & `ref_context` alignment across `SNP` (5,000/5,000), `DEL` (5,000/5,000; 4,028/4,028 shift-invariant non-blunt; 972/972 zero-shift blunt), `DNP` (3,994/3,994), `TNP` (38/38), `ONP` (1/1), and `INS` (5,000/5,000 `ref='-'`, `End=Start+1`, `ref_context` centered on junction after `Start_position` confirming `break_pos0 = Start_position`). PCAWG SV BEDPEs (`1,124` `DEV` aliquots, `106,451` SVs): 100.0% width-1 breakends and canonical strand pairs.
- **Null & Oracle-Fail Check:**
  - `DEL >= 5 bp` attrition proves `Umap S50` alone removes only `3.0%` (`70,701 -> 68,610`), whereas strict `Umap M50 == 1.0` + non-RepeatMasker removes `54.7%` (`70,701 -> 32,023`, `31,240` non-repeat-unit).
  - On `INS >= 5 bp`, unmasked `nuisance_lowmap_or_lc` loci inflate real-genome shifted-window null false-positive rates (`13.94%` vs `8.41%` strict for pure `TINS`; `7.83%` vs `4.70%` strict for snap-back) and collapse snap-back enrichment to noise (`1.05x` vs `2.30x` strict).
  - After strict masking and conditioning on non-tandem insertions, `INS >= 6 bp` in `HRD` (`N = 75` non-tandem) shows **`10.6x`** enrichment of pure non-tandem `TINS` (`25.33%` vs `2.39%` real-genome null) and **`5.86x`** enrichment of palindrome-clean snap-back `TINS` (`4.00%` vs `0.68%` null), vs `3.62x` (`12.19%` vs `3.37%`) in `HRP`.
- **Gate 0 Power & Signal vs. Trivial Baselines (`DEV`):**
  - **Subclonal power PASSES Kill/Pivot Trigger (`median >= 15`):** `BRCA_biallelic` (`N = 29`) carries median `175.0` strict `DEL >= 5 bp`, **`67.0`** subclonal (`CCF < 0.7`, `97% >= 15`), and **`56.0`** statistically subclonal (`p_binom < 0.05`, `83% >= 15`); broader `HRD_any` (`N = 72`) carries median **`36.0`** (`74% >= 15`) / **`20.5`** (`58% >= 15`). `HRP_clean` (`N = 867`) carries median `3.0` (`9% >= 15`), confirming finite-sample CIs are mandatory.
  - **PCAWG MAF `TINS` sparsity caveat:** PCAWG MAF has only median `5.0` strict `INS >= 5 bp` per `BRCA_biallelic` tumor (`~75–88%` tandem dups), so MAF `TINS` count alone has modest per-patient sensitivity (`AUROC = 0.606` on `BRCA_biallelic` vs `HRP_clean`) compared to 1-line `del_ge5_mh2_frac` (`AUROC = 0.9285`), while trivial `flank_kmer_diversity` is null (`AUROC = 0.5119`, `p = 0.83`). (Note: `id6_frac` `1.000` vs `HRP_clean` is by construction because `HRP_clean` requires `ID6 == 0`; `Gate 2` benchmarks must use all non-HRR-driver tumors.)
- **Fresh Internal Code/Data Integrity Review:** Subagent `5c894926-f2d8-4de6-88c3-33bd2c49da89` audited all new scripts/modules and directly fixed 6 defects: (1) `TableS3` `biallelic` encoding (`!= 'no'` instead of `== 'yes'`, recovering 29 `DEV` biallelic `BRCA1/2` donors); (2) palindromic & `(AT)_n` tandem-slippage inflation in `scan_exact_tins` / `snapback_inv`; (3) `exact_deletion_mh` scan-cap shift-invariance when `del_len > max_scan` and `'N' == 'N'` matching; (4) `IntervalIndex` degenerate `e <= s` BED and empty/inverted query handling; (5) cross-junction 3-mer artifact in `flank_kmer_diversity`; (6) 0-indel MAF donor retention & defensive CCF/null bounds. Re-ran `unittest` (10/10), `verify_pcawg_coordinates.py`, and `gate0_pcawg_feasibility.py` (`2m 45s`, `1.46 GB` peak RSS) after all fixes.
- **Decision:** **`Gate 0` PASSED — KEEP SUBCLONAL TIMING ($\Delta_{\text{TMEJ}}$) ALIVE.** Proceed immediately to **`Gate 1`** on open Wilson et al. 2024 `svCapture` (`10.5281/zenodo.13921265`, 153 `hg38` samples / 54,777 assembly-exact endogenous replication-stress SVs with `POLQ`-KO + `ART558` + `NVB` + `LIG4`-KO + `NU7441` + `RAD52`-KO) to build and validate the interrupted-MH + `TINS` + 5-component EM likelihood model.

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
