# Model Card, Errata & Claim Boundaries — `juncmech` `v0.5.4`

> **Release Status:** **`AUDIT 3 CLEARED`** by external read-only auditor (Claude Fable, `docs/audit/AUDIT_LOG.md`, 2026-12-04) for release, preprint, and Hartwig DAR, strictly within the licensed claim boundaries below.
> **Frozen Code Tag:** `v0.5.4` (core modules `src/juncmech/{mixture,gapped_mh,tins}.py` byte-identical since `86f215c`; zero code edits after `a8b351c`).
> **Governance:** Two-Speed `SANDBOX` → `CONFIRMATORY` (`DEV` → `VAL_DEV` → `VAULT_FINAL`) with pre-registered endpoints (`docs/PREREG_VAL_DEV.md`, `docs/PREREG_VAULT_FINAL.md`) and external read-only audits (`AUDIT 1–3`). **`HMF AmpliconRepository` `VAULT_FINAL` (`439` patients) remains physically sealed.**

---

## 1. Three-Split Confirmatory Trajectory (`DEV` → `VAL_DEV` → `VAULT_FINAL`)
*(Per `AUDIT 3` Steer 28: all pre-registered endpoints reported across all 3 splits with realised sample counts; splits are NOT pooled; bootstrap floor p-values reported as bounds `p ≤ 0.001` after Holm.)*

| Family / Pre-Registered Endpoint | `DEV` | `VAL_DEV` (`AUDIT 2`) | `VAULT_FINAL` (`AUDIT 3`) | Verdict |
|---|---|---|---|---|
| **Family 1 — `svCapture` Within-Batch Technical Replication** (`POLQ`-active vs `POLQ`-blocked, `LOW_APH`, `n >= 20`) | `36` vs `14` | `10` vs `7` | `15` vs `4` (`2 POLQ_KO`, `2 ART558`) | **`PASS` (3/3 splits)** |
| `G1-P1`: `pi_bio_TMEJ` vs `exact-MH` AUROC (`Holm m=2`) | `0.9325` vs `0.5665` (`Δ = +0.3661`, `p ≤ 0.001`) | `0.9429` vs `0.5857` (`Δ = +0.3571`, `Holm p = 0.040`) | `0.9167` vs `0.4667` (`Δ = +0.4500`, CI `[0.050, 0.833]`, `Holm p = 0.028`) | **`PASS`** |
| `G1-P2`: `tins_ge15_frac` active > blocked (`MWU`) + `POLQ_KO <= 0.01` | `0.0695` vs `0.0153`, `POLQ_KO 0.0000` (`p ≤ 0.001`) | `0.0595` vs `0.0192`, `POLQ_KO 0.0000` (`Holm p = 0.040`) | `0.0682` vs `0.0198`, `POLQ_KO 0.0016` (`Holm p = 0.028`) | **`PASS`** |
| **Family 2 — `PCAWG` Short-Read MAF** (`BRCA_biallelic` vs no-TableS3-HRR-driver) | `29` vs `1,031` | `12` vs `338` | `8` vs `343` *(note: `8` positives may understate bootstrap CI width near ceiling)* | **`PASS` (3/3 splits)** |
| `G2A-P1`: `tmej_activity` NI vs `id6_count` (margin `-0.01`, `Holm m=2`) | `0.9922` vs `0.9917` (`Δ = +0.0005`, `p ≤ 0.001`) | `0.9847` vs `0.9842` (`Δ = +0.0005`, `Holm p = 0.0015`) | `0.9843` vs `0.9825` (`Δ = +0.0018`, CI `[-0.0036, 0.0073]`, `Holm p ≤ 0.001`) | **`PASS`** |
| `G2A-P2`: `pi_bio_TMEJ` vs 1-line `exact_mh2_frac_all` (`Holm m=2`) | `0.9906` vs `0.9264` (`Δ = +0.0642`, `p ≤ 0.001`) | `0.9790` vs `0.8918` (`Δ = +0.0873`, `Holm p ≤ 0.001`) | `0.9741` vs `0.9085` (`Δ = +0.0656`, CI `[0.0279, 0.1101]`, `Holm p ≤ 0.001`) | **`PASS`** |
| **Family 3 — `HMF AmpliconRepository` Topology-Controlled `MMBIR-like`** | `1,314` pts (`PASS` on `DEV`) | `439` pts (`G2B-P1`: `-0.0126`, CI `[-0.071, 0.048]`, `CONTRADICTED`; `P2/P3` inconclusive) | **RETIRED (`HMF VAULT_FINAL` kept sealed)** | **`FAIL / RETIRED`** |

---

## 2. Licensed Claim Boundaries (`AUDIT 3` Steer 29)
- **Family 1 (Licensed):** Within-batch technical confirmation, across three splits, that `pi_bio_TMEJ` ranks `POLQ`-active above `POLQ`-blocked `svCapture` samples better than exact-MH fraction, and that local `TINS` collapses with `POLQ` loss. **Not licensed:** batch, clone, or cell-line generalization (`100%` of `VAL_DEV` and `VAULT_FINAL` projects occur in `DEV`); absolute collapse of `pi_bio_TMEJ` toward zero (`POLQ`-blocked samples score `0.64–0.73` on `VAULT_FINAL`).
- **Family 2 (Licensed):** On short-read PCAWG MAFs, the burden-weighted TMEJ activity score (`pi_bio_TMEJ * log1p(eff_TMEJ)`) is non-inferior to `ID6` count (margin `0.01` AUROC) for `BRCA_biallelic` status, and `pi_bio_TMEJ` beats 1-line exact-MH fraction. **Not licensed:** superiority or added value beyond `ID6` (unpenalized burden + `ID6` LRT: `p = 0.016 / 0.48 / 0.90`; histology + `ID6` LRT: `p = 0.25 / 0.31 / 0.48`); non-inferiority of `pi_bio_TMEJ` to `id6_frac` (failed on `VAL_DEV` `p = 0.137` & `VAULT_FINAL` `p = 0.121`).
- **Explicitly Unmet, Retired, or Untested (must be reported with equal prominence):**
  1. Blueprint Gate 1 absolute `pi_bio_TMEJ` collapse toward zero (**failed**; only `TINS` collapses).
  2. Blueprint Gate 2(a) *"outperforms `ID6` alone"* (**not met**).
  3. Blueprint orthogonal bulk `POLQ` mRNA validation (**not met** after histology adjustment, `p = 0.27`).
  4. Short-read MAF clonal-vs-subclonal `Δ_TMEJ` (**uncalibrated** `-0.11` to `-0.14` negative bias; must not be used for reversion calling).
  5. Family 3 `ecDNA` `MMBIR-like` enrichment over `BFB` (**retired**; `G2B-P1` contradicted on `VAL_DEV`).
  6. Pooled `ecDNA` vs `BFB` `alt-EJ/TMEJ` (**compositional** foldback artifact, non-mechanistic).
  7. Long-read `CReSIL` `eccDNA` biogenesis (**not tested** in `v0.5.4`).

---

## 3. Code Docstring Errata (`E1–E4`, `AUDIT 3` Steer 27 — `v0.5.4` Code Bytes Preserved)
To keep tagged `v0.5.4` code byte-frozen, the following docstring inaccuracies are formally corrected here:
- **E1 (`src/juncmech/mixture.py:5`):** Component 1 labelled `"TMEJ — Pol-theta"` actually measures **alt-EJ / MH-mediated (TMEJ-compatible)** joining (not a pure Polθ fraction; `POLQ_KO` cells retain a `~0.64–0.73` floor vs `≈ 0.05–0.09` chance null).
- **E2 (`src/juncmech/mixture.py:10–11`):** Emission tables (`_LOG_PM_NO_INS`, `_LOG_PL_HAS_INS`, hurdle/Bernoulli weights) are **hand-specified**, not empirically fit; only the upstream MH and `TINS` surprise features are empirically calibrated against real-genome dinucleotide nulls.
- **E3 (`src/juncmech/mixture.py` `fit_sample_mixture` & `compute_delta_tmej`):** The M-step uses posterior-mean updates `(n_k + α)/(n + Kα)` with `α` entering a second time in `pi_bio` (fixed-point ranking score, not MAP or exact posterior). Intervals are **approximate plug-in Beta intervals** conditional on fixed emissions and naive-Bayes soft counts (not exact finite-sample credible intervals); `Δ_TMEJ` is uncalibrated on short-read MAFs.
- **E4 (`src/juncmech/gapped_mh.py`):** `neg_log10_p_interrupted = max(exact, Fisher χ²₄)` is an **empirically calibrated surprise score** on real-genome decoys (`strict 2.75%` vs `3.16%` nominal; `nuisance 3.37%`), NOT a mathematically super-uniform calibrated p-value (taking `max` of two statistics is anti-conservative and Fisher assumes independence; `mixture.py` consumes `interrupted_llr_gain_dinuc`, not this score).

---

## 4. Data Redistribution & Future Hartwig DAR Hygiene (`AUDIT 3` Steers 30 & 31)
- **Redistribution Check (`Steer 30`):** `results/` contains per-donor PCAWG rows and per-patient HMF (`AmpliconRepository`-derived) rows with pseudonymous IDs. Verify PCAWG open-tier and `AmpliconRepository` redistribution terms before publishing per-sample supplementary tables publicly (otherwise release aggregate tables only).
- **Pre-DAR Blocking Gate (`Steer 31`):** Before ingesting ANY Hartwig DAR WGS data, commit an ID crosswalk (`DAR ID ↔ AmpliconRepository sample_name`), extend `SEALED_COHORT_SPLITS` in `src/juncmech/splits.py` so DAR cohorts inherit `VAULT_FINAL` protection for the 439 sealed HMF patients, and add a unit test asserting `PermissionError` on them.
