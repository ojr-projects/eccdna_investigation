# Pre-Registered `VAL_DEV` Replication Analysis Plan (`docs/PREREG_VAL_DEV.md`)

> **Governance (`AUDIT 1` Steers `B1`, `15–20`):** This document freezes ALL primary endpoints, estimands, score definitions, thresholds, `DEV`-fixed directions, exact multiplicity rules, decision rules, and unchanged executable scripts **prior to unsealing `VAL_DEV`**.
> **Execution Rule:** `VAL_DEV` may be unsealed **only after Claude Fable clears `AUDIT 1`**. When `AUDIT 1` clears, the exact frozen commands below run once with **zero code or parameter modifications**, and `scripts/evaluate_prereg_val_dev.py --split VAL_DEV` emits the authoritative PASS/FAIL table automatically. Any metric not listed in Section 2 is strictly **exploratory**.

---

## 1. Frozen Scripts & Immutable Emission Parameters
- **Core model code (unchanged since `v0.2` / `86f215c`):** `src/juncmech/{mixture,gapped_mh,tins}.py` (0-line diff; zero emission retuning).
- **Exact `VAL_DEV` commands (run once after `AUDIT 1` clears):**
  1. `python scripts/gate1_polq_benchmark.py --split VAL_DEV` (`32` held-out `svCapture` samples; `splits/gate1_sample_splits.tsv`)
  2. `python scripts/gate2a_pcawg_deconvolution.py --split VAL_DEV` (`516` held-out PCAWG donors; `splits/pcawg_donor_splits.tsv`)
  3. `python scripts/gate2b_ecdna_deconvolution.py --split VAL_DEV` (`439` held-out HMF `AmpliconRepository` patients; `splits/hmf_amplicon_splits.tsv`)
  4. `python scripts/evaluate_prereg_val_dev.py --split VAL_DEV` (automated multiplicity & decision-rule evaluator; DEV output committed at `results/PREREG_EVAL_DEV.md` & `results/prereg_eval_dev.json`)

---

## 2. Pre-Registered Primary Endpoints, Multiplicity & Decision Rules

All score directions are **fixed from `DEV`**; no sign-flipping is permitted on `VAL_DEV`.

### Family 1 — Gate 1 (`svCapture`, `VAL_DEV` = **Within-Batch Technical Replication**, `B7`, `W20`)
- **Scope:** Because `VAL_DEV` shares experimental projects and constitutive KO clones with `DEV`, Gate 1 `VAL_DEV` is pre-registered explicitly as **within-batch technical replication** (batch/clone generalization was evaluated on `DEV` via LOPO macro AUROC `0.8519` and clone-deduplicated AUROC `0.9643`).
- **Inclusion threshold (frozen from `DEV`):** `aph_status == "LOW_APH"`, `n_junctions >= 20`, `pathway_arm` in `POLQ`-active (`WT`, `LIG4_KO`, `NHEJi_NU7441`) vs. `POLQ`-blocked (`POLQ_KO`, `POLQi_ART558`, `POLQi_NVB`).
- **Power / MDE statement (`W20`):** `VAL_DEV` holds `7` `POLQ`-blocked samples (`4 POLQ_KO`, `2 ART558`, `1 NVB`) vs. `~18` `POLQ`-active samples. For an MWU test against `AUROC = 0.50` (binormal approximation), 80% power corresponds to `AUROC ≈ 0.80` at one-sided `α = 0.05` (`≈ 0.84` at `α = 0.025`). The analytical power of `G1-P1`'s paired bootstrap superiority test against `baseline_exact_mh2_frac` is not analytically derived (depends on the unknown between-score correlation on `VAL_DEV`). Individual inhibitor arms (`ART558 n=2`, `NVB n=1`) are underpowered and exploratory.
- **Primary Endpoints (`m = 2`, exact Holm-Bonferroni at FWER `α = 0.05`, evaluated by `scripts/evaluate_prereg_val_dev.py`):**
  1. **`G1-P1` (Sample-level superiority over exact-MH):** One-sided paired stratified bootstrap (`B = 2,000, seed = 42`) testing `H0: AUROC(pi_bio_TMEJ) - AUROC(baseline_exact_mh2_frac) <= 0`, PLUS point `AUROC(pi_bio_TMEJ) >= 0.80`.
  2. **`G1-P2` (Polθ-specific `TINS` collapse):** One-sided MWU (`alternative="greater"`) on `tins_ge15_frac` across ALL `LOW_APH` cell lines (`POLQ`-active > `POLQ`-blocked), PLUS `POLQ_KO` median `tins_ge15_frac <= 0.01`.
- **Family 1 PASS Rule:** **BOTH** `G1-P1` and `G1-P2` pass Holm-adjusted `p < 0.05` AND their point constraints.
- **Explicitly excluded from Gate 1 pass claims:** Absolute collapse of `pi_bio_TMEJ` toward zero (`POLQ_KO` floor `0.658` vs `≈ 0.05–0.09` chance null depending on regime); constant-0 exact-MH on insertion-only per-junction subsets.

### Family 2 — Gate 2A (`PCAWG` ICGC `VAL_DEV`, `516` Donors; Honest Pivot per Steer `16` & `20`)
- **Explicit `DEV` Pivot (`Steer 16`):** On `30×` short-read PCAWG MAFs, value beyond `ID6` within histology is **NOT established on `DEV`** (unpenalized logistic LRT adding `pi_bio_TMEJ` over histology fixed effects + `log1p(id6_count)` gives `chi2 = 1.342, p = 0.2467` in `results/prereg_eval_dev.json`). Family 2 therefore tests **non-inferiority to `ID6` count at a tightened `0.01` margin (`Steer 20`)** and **superiority over 1-line exact-MH fraction** (explicitly labelled vs exact-MH only)—NOT superiority over `ID6`.
- **Cohort & Scores (frozen from `DEV`):** `brca_biallelic` vs. all `~hrr_driver` (no `TableS3` HRR driver); `tmej_activity_score = pi_bio_TMEJ * log1p(eff_TMEJ)` (`+`); `pi_bio_TMEJ` (`+`); `baseline_del_mh2_frac_zero` (`+`, NaN-free).
- **Primary Endpoints (`m = 2`, exact Holm-Bonferroni at FWER `α = 0.05`, evaluated by `scripts/evaluate_prereg_val_dev.py`):**
  1. **`G2A-P1` (Non-inferiority vs `ID6` count, tightened margin `0.01`):** One-sided paired stratified bootstrap (`B = 2,000, seed = 42`) testing `H0: AUROC(tmej_activity_score) - AUROC(baseline_id6_count) <= -0.01`.
  2. **`G2A-P2` (Superiority vs 1-line exact-MH fraction only):** One-sided paired stratified bootstrap (`B = 2,000, seed = 42`) testing `H0: AUROC(pi_bio_TMEJ) - AUROC(baseline_del_mh2_frac_zero) <= 0`.
- **Family 2 Expected Power (`Steer 21`):** With ~one-third of `DEV` positives expected on `VAL_DEV` (`~10` `BRCA_biallelic` vs `~344` no-HRR-driver donors), scaling `DEV` SEs (`~0.001` for `G2A-P1`, `~0.013` for `G2A-P2`) by `√3 ≈ 1.73` yields `> 99%` expected power for `G2A-P1` (NI margin `-0.01`) and `~99%` for `G2A-P2` (superiority vs exact-MH).
- **Family 2 PASS Rule:** **BOTH** `G2A-P1` and `G2A-P2` pass Holm-adjusted `p < 0.05`.
- **Secondary diagnostics (reported automatically, not primary pass gates):** Unpenalized logistic LRTs of `pi_bio_TMEJ` over `log1p(n_jxn_all)`, over `log1p(n_jxn_all) + log1p(id6_count)`, and over `histology + log1p(id6_count)`, plus non-inferiority of `pi_bio_TMEJ` vs `id6_frac` (`margin = -0.01`).
- **Explicitly EXCLUDED from Gate 2A `VAL_DEV` primary endpoints:** Short-read MAF `Δ_TMEJ` (`B4`) and bulk RNA-seq `POLQ`/`MAD2L2`/`SHLD1`/`TP53BP1` (`B3`).

### Family 3 — Gate 2B (`HMF AmpliconRepository`, `VAL_DEV`, `439` Patients; Topology-Controlled per Steers `17` & `19`)
- **Explicit `DEV` Pivot (`Steers 17 & 19`):** Pooled `ecDNA` vs `BFB` `alt-EJ/TMEJ` (`-0.057`) is **compositional** (driven by `63%` foldbacks in `BFB` vs `15%` in `ecDNA`; null inside every individual SV type) and is **demoted to a non-mechanistic descriptive summary**. Pooled `ecDNA` vs `BFB` `MMBIR-like` (`+0.036`) is discordant under patient weighting (`MWU p = 0.37`). Family 3 therefore tests ONLY **SV-type-controlled, disjoint-patient `MMBIR-like` contrasts** that hold across both junction-weighted and patient-weighted lenses on `DEV`.
- **Named Estimand (`Steer 19`):** Primary estimand = **fixed-uniform-prior (1/5) junction-weighted posterior mean (no per-patient Dirichlet shrinkage)**, tested via two-sided patient-cluster bootstrap (`B = 2,000, seed = 42`, directional wrong-sign p set to `1.0`). Mandatory sensitivity = **unweighted per-patient mean MWU** (`patient_unshrunk_mwu_p`).
- **Discordance Reporting Rule (`Steers 15d & 19`):** If a primary endpoint passes BH `q < 0.05` under junction weighting AND has `patient_weighted_mean_diff > 0` with `MWU p < 0.05`, it is reported as `PASS (concordant junction- & patient-weighted)`. If junction-weighted passes `q < 0.05` but patient-weighted has `p >= 0.05` or opposite sign, it is reported explicitly as `PASS (junction-weighted only; patient-weighted discordant)` rather than unqualified replication.
- **Primary Endpoints (`m = 3`, exact BH-FDR across ONLY these `m = 3` tests at `q < 0.05`, evaluated by `scripts/evaluate_prereg_val_dev.py`):**
  1. **`G2B-P1` (`ecDNA` vs `BFB` within `deletion-like` SVs — `MMBIR-like`, direction `+`):** `DEV` `+0.0957` (`boot p = 5.00e-4`, `patient MWU p = 2.31e-4`).
  2. **`G2B-P2` (`ecDNA` vs `BFB` within `inversion` SVs — `MMBIR-like`, direction `+`):** `DEV` `+0.0711` (`boot p = 3.00e-3`, `patient MWU p = 1.57e-2`).
  3. **`G2B-P3` (`ecDNA` vs `Linear` within `deletion-like` SVs — `MMBIR-like`, direction `+`):** `DEV` `+0.0607` (`boot p = 1.00e-3`, `patient MWU p = 2.38e-2`).
- **Family 3 Expected Power (`Steer 21`):** Scaling `DEV` SEs by `√(1,314 / 439) ≈ 1.73` for `VAL_DEV` yields expected `z`: `G2B-P1 ≈ 3.1` (`~84%` power at `q < 0.05`), `G2B-P2 ≈ 1.7`, `G2B-P3 ≈ 2.0`. Under the joint `P1 + >= 2/3` gate, expected power is **`~0.54`** if `DEV` effects are exact and **`~0.24`** under 75% winner's-curse shrinkage; a Family 3 non-pass is therefore low-power inconclusive unless contradicted (rule below).
- **Family 3 PASS Rule:** `G2B-P1` passes BH `q < 0.05` **AND** at least `2 / 3` Family 3 primaries pass BH `q < 0.05` in the pre-registered direction.

### Overall `AUDIT 2` (`VAL_DEV`) Decision & Non-Pass Interpretation Rule (`Steers 15d & 21`)
- **Overall PASS:** All 3 families (`Family 1`, `Family 2`, `Family 3`) pass their respective family-level rules.
- **Partial PASS & Non-Pass Interpretation Rule (`Steer 21`):** Only passing families advance to `VAULT_FINAL` (`AUDIT 3`) confirmatory claims. Any family that fails on `VAL_DEV` is reported as **`not replicated (inconclusive at expected power X)`** unless its primary point estimate is `<= 0` (wrong direction) or its 95% CI excludes the `DEV` effect, in which case it is reported as **`contradicted`**.

---

## 3. Orthogonal Chromosome Split Accounting (`W14b`)
- Donor-free reference decoy calibration (`scripts/mixture_chance_null.py`, `gate1` CFS decoys, `gate2a` autosomal decoys) strictly excludes `chr18`, `chr19` (`VAL_DEV`), and `chr20` (`VAULT_FINAL`) per `splits/SPLIT_PROTOCOL.md` §2.
- Shifted-window `TINS` nulls (`gate0`, `gate1`, `gate2b`) are paired locally (`±1–5 kb`) to each `DEV` sample's own somatic junctions and are governed by the donor/sample split.
