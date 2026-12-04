# Gate 2A Report — Open Pan-Cancer PCAWG Deconvolution, Histology-Adjusted RNA & Exploratory $\Delta_{\text{TMEJ}}$ Bias Check (`VAL_DEV` Only)

- **Split:** `VAL_DEV_ONLY` (`356` ICGC donors, `87` with matched RNA-seq; `18,535,194` other-split MAF rows skipped at first-line guard)
- **Honest Gate 2A Status (AUDIT 1 B2/B3/B4):**
  - **Blueprint Gate 2(a) (`outperforms ID6 alone`):** **NOT MET on `DEV`** — `juncmech_tmej_activity_score` vs `id6_count` is a statistical tie at ceiling (`ΔAUROC = 0.0005`, 95% CI `[-0.0059, 0.0069]`), and raw `n_jxn_all` alone reaches `0.9594` pan-cancer / `0.9527` in HRD histologies. Value beyond `ID6` within histology is not established on `DEV`; see `scripts/evaluate_prereg_val_dev.py` (`results/PREREG_EVAL_VAL_DEV.md`) for unpenalized logistic LRTs.
  - **Blueprint Orthogonal `POLQ` mRNA validation:** **NOT MET on `DEV`** — after histology adjustment, `POLQ`, `POLQ_prolif_resid`, `MAD2L2`, and `SHLD1` are null (prior `MAD2L2`/`SHLD1` signals were Ovary tissue confounding); only lower `BRCA1`/`BRCA2` survive.
  - **Short-read MAF $\Delta_{\text{TMEJ}}$:** Uncalibrated negative baseline (`70.4%` of all donors `< 0`) -> **removed from `VAL_DEV` primary endpoints** and retained solely as an exploratory methodological warning.

## 1. Non-Circular Genetic `BRCA_biallelic` vs. ALL No-TableS3-HRR-Driver Tumors (AUROC + Burden-Matched Baselines)

| Score | Pan-Cancer (`12` vs `338`) | HRD Histologies (`12` vs `104`) |
|---|---:|---:|
| `juncmech_tmej_activity_score` | **0.9847** | **0.9615** |
| `juncmech_eff_TMEJ` | **0.9827** | **0.9615** |
| `juncmech_pi_bio_TMEJ` | **0.979** | **0.9519** |
| `baseline_id6_count` | **0.9842** | **0.9623** |
| `baseline_id6_frac` | **0.9825** | **0.9575** |
| `baseline_n_jxn_all` | **0.9594** | **0.9527** |
| `baseline_del_mh2_count` | **0.9813** | **0.9623** |
| `baseline_exact_mh2_frac_all` | **0.8918** | **0.8045** |
| `baseline_sbs3_frac` | **0.9202** | **0.8678** |
| `baseline_3mer_div` | **0.4749** | **0.4648** |

- **Paired stratified bootstrap $\Delta$AUROC (Pan-Cancer):** `tmej_activity - id6_count` = `0.0005` (95% CI `[-0.0059, 0.0069]`); `tmej_activity - n_jxn_all` = `0.0253` (95% CI `[0.0057, 0.0545]`); `pi_bio_TMEJ - exact_mh2_frac_all` = `0.0873` (95% CI `[0.05, 0.1304]`).
- **Burden-adjusted `pi_bio_TMEJ` (logistic LRT controlling for `log1p(n_jxn_all)`):** Pan-Cancer `beta = 5.6316`, `chi2 = 15.006`, `p = 1.07e-04` (`AUROC 0.9594 -> 0.9845`); HRD histologies `beta = 3.342`, `chi2 = 3.812`, `p = 5.09e-02`.

## 2. Exploratory Histology-Adjusted RNA-seq Check (No-TableS3-HRR-Driver Tumors)

### 2A. No-HRR-Driver / Alt-EJ-High (`N = 14`, `pi>=0.65 & eff>=25`) vs. Alt-EJ-Low (`N = 197`, `pi<0.50`)
- Top histologies: `{'Breast-AdenoCA': 6, 'Ovary-AdenoCA': 4, 'Eso-AdenoCA': 2, 'Lymph-BNHL': 1, 'Liver-HCC': 1}` | `ID6 == 0`: `1` | `SBS3 == 0`: `4`

| Biomarker | N high / low | High med / Low med | Unadj AUROC (`p`) | **Histology-Adjusted `beta` (`p`, BH `q`)** |
|---|---:|---:|---:|---:|
| `POLQ` | 5 / 45 | 2.1695 / 0.9202 | 0.8622 (`5.73e-03`) | `+0.644` (`p=9.02e-02`, `q=2.92e-01`) |
| `POLQ_prolif_resid` | 5 / 45 | 0.3209 / 0.0113 | 0.7467 (`7.48e-02`) | `+0.300` (`p=2.94e-01`, `q=4.40e-01`) |
| `prolif_score` | 5 / 45 | 5.0064 / 3.7895 | 0.8533 (`7.39e-03`) | `+0.570` (`p=9.74e-02`, `q=2.92e-01`) |
| `BRCA1` | 5 / 45 | 2.6976 / 1.579 | 0.7244 (`1.07e-01`) | `+0.690` (`p=1.67e-02`, `q=1.50e-01`) |
| `BRCA2` | 5 / 45 | 1.0862 / 1.089 | 0.5511 (`7.30e-01`) | `+0.329` (`p=1.31e-01`, `q=2.95e-01`) |
| `TP53BP1` | 5 / 45 | 2.8928 / 2.9457 | 0.48 (`9.00e-01`) | `-0.093` (`p=7.18e-01`, `q=7.18e-01`) |
| `MAD2L2` | 5 / 45 | 3.5676 / 3.0461 | 0.72 (`1.15e-01`) | `-0.205` (`p=5.17e-01`, `q=5.82e-01`) |
| `SHLD1` | 5 / 45 | 5.0775 / 1.6608 | 0.84 (`1.06e-02`) | `+0.676` (`p=1.96e-01`, `q=3.53e-01`) |
| `SHLD2` | 5 / 45 | 3.1851 / 3.4917 | 0.2933 (`1.41e-01`) | `-0.253` (`p=3.75e-01`, `q=4.82e-01`) |
| `id6_frac` | 14 / 197 | 0.3326 / 0.0 | 0.9588 (`8.15e-31`) | — |
| `sbs3_frac` | 14 / 197 | 0.423 / 0.0 | 0.8387 (`1.29e-13`) | — |

### 2B. Exploratory Spearman Correlation Grid (20 tests with BH-FDR; Powered No-HRR-Driver, `n_eff_bio >= 15`)

| Score | vs `POLQ` (`rho`, `p`, `q`) | vs `POLQ_prolif_resid` (`rho`, `p`, `q`) | vs `TP53BP1` (`rho`, `p`, `q`) |
|---|---|---|---|
| `pi_bio_TMEJ` | `+0.2640` (`p=4.93e-02`, `q=2.24e-01`) | `+0.1932` (`p=1.54e-01`, `q=3.07e-01`) | `+0.1811` (`p=1.82e-01`, `q=3.30e-01`) |
| `tmej_activity_score` | `+0.2213` (`p=1.01e-01`, `q=2.53e-01`) | `+0.0183` (`p=8.93e-01`, `q=9.78e-01`) | `-0.0492` (`p=7.19e-01`, `q=8.99e-01`) |
| `id6_frac` | `+0.3089` (`p=2.05e-02`, `q=1.37e-01`) | `+0.0707` (`p=6.05e-01`, `q=8.06e-01`) | `+0.0038` (`p=9.78e-01`, `q=9.78e-01`) |
| `sbs3_frac` | `+0.2569` (`p=5.60e-02`, `q=2.24e-01`) | `+0.0138` (`p=9.20e-01`, `q=9.78e-01`) | `+0.1452` (`p=2.86e-01`, `q=4.40e-01`) |
| `baseline_del_mh2_frac` | `+0.4146` (`p=1.65e-03`, `q=2.27e-02`) | `+0.1231` (`p=3.71e-01`, `q=5.29e-01`) | `+0.2470` (`p=6.91e-02`, `q=2.30e-01`) |

## 3. Exploratory Clonal vs. Subclonal Timing ($\Delta_{\text{TMEJ}}$) — Uncalibrated Short-Read Bias Warning (Excluded from `VAL_DEV` Primary Endpoints)

- **Systematic negative offset:** `72.5%` of all `356` donors (median `-0.1092`) and `90.7%` of powered `DEL 5–20 bp + INS >= 3 bp` (`>= 3 callers`, `N = 43`) donors have `delta_tmej_len20 < 0` (`46.5%` have plug-in 95% CIs excluding 0; `rho(delta, pi_clonal) = -0.0645`).
- **Raw unmatched-length $\Delta_{\text{TMEJ}}$ (median `18.0 bp` subclonal vs `12.0 bp` clonal DEL):** All powered (`N = 90`) median `-0.1122`; `BRCA_biallelic` (`N = 11`) median `-0.0576`.
- **Length- and caller-controlled (`DEL 5–20 bp + INS >= 3 bp, >= 3 callers`):** All powered (`N = 43`) median `-0.1639` (IQR `[-0.2756, -0.0622]`); `BRCA_biallelic` (`N = 9`) median `-0.096` (IQR `[-0.1639, -0.0571]`).
- **Methodological conclusion:** Naive `Δ_TMEJ < 0` on short-read bulk MAF VAFs MUST NOT be used to call clinical reversions (requires empirical calibration or longitudinal/assembly-exact `Gate 3` biopsies).

## 4. Real-Genome `hg19` Autosomal Decoy Null Calibration (`DEV` Autosomes excl. `chr18–20`, Nominal `3.16%` / `1.00%`)

| Regime | N decoys | Interr Unif / Dinuc `>=1.5` | Interr Unif / Dinuc `>=2.0` | Hurdle `llr_gain>=1.4` |
|---|---:|---:|---:|---:|
| `strict_m50_nonrmsk` | 4,180 | 3.9% / **2.75%** | 1.2% / **0.62%** | 1.65% |
| `nuisance_lowmap_or_lc` | 4,180 | 4.98% / **3.37%** | 2.27% / **1.29%** | 2.44% |
