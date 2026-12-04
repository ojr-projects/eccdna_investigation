# Pre-Registered `VAL_DEV` Replication Analysis Plan (`docs/PREREG_VAL_DEV.md`)

> **Governance (`AUDIT 1` Steer `B1`):** This document freezes ALL primary endpoints, score definitions, thresholds, `DEV`-fixed comparator directions, statistical tests, multiplicity controls, minimum detectable effects (MDEs), and exact unchanged script invocations **prior to unsealing `VAL_DEV`**.
> **Execution Rule:** `VAL_DEV` may be unsealed **only after Claude Fable clears `AUDIT 1`**. When `AUDIT 1` clears, the exact frozen scripts below are executed with `--split VAL_DEV` with **zero code or parameter modifications**. Any metric not listed in Section 2 is strictly **exploratory**.

---

## 1. Frozen Scripts & Immutable Emission Parameters
- **Model code (unchanged since `v0.2` / `86f215c`):** `src/juncmech/{mixture,gapped_mh,tins}.py` (zero emission retuning).
- **Exact `VAL_DEV` commands (run once after `AUDIT 1` clears):**
  1. `python scripts/gate1_polq_benchmark.py --split VAL_DEV` (`32` held-out `svCapture` samples; `splits/gate1_sample_splits.tsv`)
  2. `python scripts/gate2a_pcawg_deconvolution.py --split VAL_DEV` (`516` held-out PCAWG donors; `splits/pcawg_donor_splits.tsv`)
  3. `python scripts/gate2b_ecdna_deconvolution.py --split VAL_DEV` (`439` held-out HMF `AmpliconRepository` patients; `splits/hmf_amplicon_splits.tsv`)

---

## 2. Pre-Registered Primary Endpoints, Thresholds, Directions & Success Criteria

All score directions are **fixed from `DEV` (`+` = higher score predicts positive class)**; no sign-flipping is permitted on `VAL_DEV`. All confidence intervals for AUROC differences use **stratified paired bootstrap (`B = 2,000`, `seed = 42`)** (`src/juncmech/stats.py:paired_bootstrap_delta_auroc`).

### Family 1 — Gate 1 (`svCapture`, `VAL_DEV` = **Within-Batch Technical Replication**, `B7`)
*Note on split structure (`B7`):* Because `VAL_DEV` shares experimental projects and constitutive KO clones with `DEV`, Gate 1 `VAL_DEV` is pre-registered explicitly as **within-batch technical replication**, not independent batch generalization (which was evaluated on `DEV` via LOPO macro AUROC and clone-deduplicated AUROC).
- **Inclusion threshold (frozen from `DEV`):** `aph_status == "LOW_APH"`, `n_junctions >= 20`, `pathway_arm` in `POLQ`-active (`WT`, `LIG4_KO`, `NHEJi_NU7441`) vs. `POLQ`-blocked (`POLQ_KO`, `POLQi_ART558`, `POLQi_NVB`).
- **Expected `VAL_DEV` arm power & MDE (`B7`):** `VAL_DEV` holds `7` `POLQ`-blocked samples (`4 POLQ_KO`, `2 ART558`, `1 NVB`) vs. `~18` `POLQ`-active samples. At `n_pos = 18, n_neg = 7` (one-sided MWU `alpha = 0.05`, 80% power), the minimum detectable AUROC is **`~0.83`** (two-sided `~0.86`); subgroup contrasts on `ART558` (`n=2`) or `NVB` (`n=1`) are underpowered and exploratory only.
- **Primary Endpoints (Family 1; Holm-Bonferroni across `m = 2` primary tests, family-wise `alpha = 0.05`):**
  1. **`G1-P1` (Sample-level `POLQ`-active vs `POLQ`-blocked ranking):** `pi_bio_TMEJ` (direction `+`) **non-inferiority / superiority vs. `baseline_exact_mh2_frac` (`+`)** via paired stratified bootstrap `ΔAUROC > 0` (lower 95% CI `> 0.00`) AND absolute `AUROC(pi_bio_TMEJ) >= 0.80`.
  2. **`G1-P2` (Polθ-specific `TINS` collapse):** `tins_ge15_frac` (direction `+`) strictly higher in `POLQ`-active vs. `POLQ`-blocked (one-sided MWU `p < 0.025`, and `POLQ_KO` median `tins_ge15_frac <= 0.01`).
- **Secondary comparators (reported side-by-side with paired bootstrap 95% CIs, `DEV`-fixed direction `+`):** `baseline_ins_frac`, `tins_ge15_frac`, 2-feature standardized (`MH>=2 + TINS>=1.5`) LOPO logistic, `baseline_3mer_div`.
- **Explicitly excluded from Gate 1 `VAL_DEV` pass claims:** Absolute collapse of `pi_bio_TMEJ` toward zero in `POLQ_KO` (failed on `DEV`, `~0.66` alt-EJ floor); constant-0 exact-MH on insertion-only per-junction subsets.

### Family 2 — Gate 2A (`PCAWG` ICGC `VAL_DEV`, `516` Donors)
- **Score definitions (frozen from `DEV`):**
  - `pi_bio_TMEJ`: biological normalized alt-EJ/TMEJ-compatible proportion from `fit_sample_mixture(evs, alpha=0.5)`.
  - `eff_TMEJ`: posterior effective count `fit.eff_counts["TMEJ"]`.
  - `tmej_activity_score = pi_bio_TMEJ * log1p(eff_TMEJ)` (direction `+`).
  - Negative control cohort: all `VAL_DEV` ICGC donors with `~hrr_driver` (no `TableS3` HRR driver; positive class = `brca_biallelic`).
- **Primary Endpoints (Family 2; Holm-Bonferroni across `m = 3` primary tests, family-wise `alpha = 0.05`):**
  1. **`G2A-P1` (Burden-independent model value, Pan-Cancer):** Logistic LRT adding `pi_bio_TMEJ` (`+`) on top of `log1p(n_jxn_all)` for `brca_biallelic` vs. `~hrr_driver`: two-sided `LRT p < 0.0167` and `beta(pi_bio_TMEJ) > 0`.
  2. **`G2A-P2` (Proportion superiority over 1-line exact MH fraction, Pan-Cancer):** Paired bootstrap `AUROC(pi_bio_TMEJ) - AUROC(baseline_exact_mh2_frac_all) > 0` (lower 95% CI `> 0.00`, `DEV`-fixed direction `+`, zero NaN drops).
  3. **`G2A-P3` (Non-inferiority to `ID6` count at ceiling, Pan-Cancer):** Paired bootstrap `AUROC(tmej_activity_score) - AUROC(baseline_id6_count)` lower 95% CI `>= -0.02` (non-inferiority margin `0.02`; superiority vs `ID6` is **not** claimed, per `AUDIT 1` `B2`).
- **Explicitly EXCLUDED from Gate 2A `VAL_DEV` primary endpoints (retained as exploratory only):**
  - Short-read MAF `Δ_TMEJ` (`B4`: uncalibrated negative baseline on `DEV`).
  - Bulk RNA-seq `POLQ`, `POLQ_prolif_resid`, `MAD2L2`, `SHLD1`, `TP53BP1` (`B3`: null after histology adjustment on `DEV`; histology-adjusted `BRCA1`/`BRCA2` downregulation in no-HRR-driver alt-EJ-high tumors may be reported as a secondary exploratory check with BH-FDR).

### Family 3 — Gate 2B (`HMF AmpliconRepository`, `VAL_DEV`, `439` Patients)
- **Inference method (frozen from `DEV`, `B5`):** Zero-shrinkage patient-clustered count-level contrasts (`patient_clustered_pathway_contrast` on fixed-prior per-junction posteriors `q5_fixed`, disjoint patients only, `B = 2,000` patient-cluster bootstrap, `seed = 42`), supplemented by `n`-matched bands (`[5,10]`, `[11,25]`, `[26,+)`) and within-patient paired Wilcoxon where `n_overlap >= 6`. Pooled tables use patient-clustered bootstrap 95% CIs (`B = 1,000`).
- **Primary Endpoints (Family 3; BH-FDR `q < 0.05` across `m = 4` pre-registered directional contrasts):**
  1. **`G2B-P1` (`ecDNA` vs `BFB` — `alt-EJ/TMEJ`):** `cluster_diff < 0` (`BFB` higher than `ecDNA`, `DEV` `-0.057`), patient-cluster bootstrap `q < 0.05`.
  2. **`G2B-P2` (`ecDNA` vs `BFB` — `MMBIR-like`):** `cluster_diff > 0` (`ecDNA` higher than `BFB`, `DEV` `+0.036`), patient-cluster bootstrap `q < 0.05`.
  3. **`G2B-P3` (`ecDNA` vs `Linear` — `SSA`):** `cluster_diff < 0` (`Linear` higher than `ecDNA`, `DEV` `-0.103`), patient-cluster bootstrap `q < 0.05`.
  4. **`G2B-P4` (Topology-controlled `ecDNA` vs `BFB` inside `deletion-like` SVs — `MMBIR-like`):** `cluster_diff > 0` (`DEV` `+0.096`), patient-cluster bootstrap `q < 0.05`.
- **Exploratory Gate 2B checks (clearly labelled exploratory, BH-FDR reported):** `ecDNA` vs `FAN`, `ecDNA` vs `Complex-non-cyclic`, `ecDNA` biogenesis sub-contexts (`Simple circular simple background` vs `Heavily rearranged`), `duplication-like`/`inversion` SV-type contrasts, and per-class shifted-window `TINS` nulls.

---

## 3. Orthogonal Chromosome Split Accounting (`W14b`)
- Donor-free reference decoy calibration (`scripts/mixture_chance_null.py`, `gate1` CFS decoys, `gate2a` autosomal decoys) strictly excludes `chr18`, `chr19` (`VAL_DEV`), and `chr20` (`VAULT_FINAL`) per `splits/SPLIT_PROTOCOL.md` §2.
- Shifted-window `TINS` nulls (`gate0`, `gate1`, `gate2b`) are paired locally (`±1–5 kb`) to each `DEV` sample's own somatic junctions across whatever chromosomes those junctions occur on, and are therefore governed by the **donor/sample split** (never evaluated on `VAL_DEV`/`VAULT_FINAL` samples during `SANDBOX`). Held-out locus-level decoy replication on `VAL_DEV` uses `chr18`/`chr19`.
