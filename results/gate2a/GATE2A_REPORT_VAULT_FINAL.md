# Gate 2A Report — Open Pan-Cancer PCAWG Deconvolution, Histology-Adjusted RNA & Exploratory $\Delta_{\text{TMEJ}}$ Bias Check (`VAULT_FINAL` Only)

- **Split:** `VAULT_FINAL_ONLY` (`356` ICGC donors, `100` with matched RNA-seq; `19,114,376` other-split MAF rows skipped at first-line guard)
- **Honest Gate 2A Status (AUDIT 1 B2/B3/B4):**
  - **Blueprint Gate 2(a) (`outperforms ID6 alone`):** **NOT MET on `DEV`** — `juncmech_tmej_activity_score` vs `id6_count` is a statistical tie at ceiling (`ΔAUROC = 0.0018`, 95% CI `[-0.0036, 0.0073]`), and raw `n_jxn_all` alone reaches `0.9789` pan-cancer / `0.9745` in HRD histologies. Value beyond `ID6` within histology is not established on `DEV`; see `scripts/evaluate_prereg_val_dev.py` (`results/PREREG_EVAL_VAULT_FINAL.md`) for unpenalized logistic LRTs.
  - **Blueprint Orthogonal `POLQ` mRNA validation:** **NOT MET on `DEV`** — after histology adjustment, `POLQ`, `POLQ_prolif_resid`, `MAD2L2`, and `SHLD1` are null (prior `MAD2L2`/`SHLD1` signals were Ovary tissue confounding); only lower `BRCA1`/`BRCA2` survive.
  - **Short-read MAF $\Delta_{\text{TMEJ}}$:** Uncalibrated negative baseline (`70.4%` of all donors `< 0`) -> **removed from `VAL_DEV` primary endpoints** and retained solely as an exploratory methodological warning.

## 1. Non-Circular Genetic `BRCA_biallelic` vs. ALL No-TableS3-HRR-Driver Tumors (AUROC + Burden-Matched Baselines)

| Score | Pan-Cancer (`8` vs `343`) | HRD Histologies (`6` vs `111`) |
|---|---:|---:|
| `juncmech_tmej_activity_score` | **0.9843** | **0.9745** |
| `juncmech_eff_TMEJ` | **0.9858** | **0.9775** |
| `juncmech_pi_bio_TMEJ` | **0.9741** | **0.9535** |
| `baseline_id6_count` | **0.9825** | **0.976** |
| `baseline_id6_frac` | **0.9785** | **0.9715** |
| `baseline_n_jxn_all` | **0.9789** | **0.9745** |
| `baseline_del_mh2_count` | **0.9876** | **0.9805** |
| `baseline_exact_mh2_frac_all` | **0.9085** | **0.8911** |
| `baseline_sbs3_frac` | **0.8397** | **0.9429** |
| `baseline_3mer_div` | **0.465** | **0.4885** |

- **Paired stratified bootstrap $\Delta$AUROC (Pan-Cancer):** `tmej_activity - id6_count` = `0.0018` (95% CI `[-0.0036, 0.0073]`); `tmej_activity - n_jxn_all` = `0.0055` (95% CI `[-0.0044, 0.0175]`); `pi_bio_TMEJ - exact_mh2_frac_all` = `0.0656` (95% CI `[0.0279, 0.1101]`).
- **Burden-adjusted `pi_bio_TMEJ` (logistic LRT controlling for `log1p(n_jxn_all)`):** Pan-Cancer `beta = 3.29`, `chi2 = 3.575`, `p = 5.86e-02` (`AUROC 0.9789 -> 0.9851`); HRD histologies `beta = 1.4085`, `chi2 = 0.399`, `p = 5.27e-01`.

## 2. Exploratory Histology-Adjusted RNA-seq Check (No-TableS3-HRR-Driver Tumors)

### 2A. No-HRR-Driver / Alt-EJ-High (`N = 21`, `pi>=0.65 & eff>=25`) vs. Alt-EJ-Low (`N = 203`, `pi<0.50`)
- Top histologies: `{'Ovary-AdenoCA': 8, 'Breast-AdenoCA': 4, 'Prost-AdenoCA': 2, 'Panc-AdenoCA': 2, 'Liver-HCC': 2, 'Head-SCC': 1, 'Stomach-AdenoCA': 1, 'Eso-AdenoCA': 1}` | `ID6 == 0`: `0` | `SBS3 == 0`: `6`

| Biomarker | N high / low | High med / Low med | Unadj AUROC (`p`) | **Histology-Adjusted `beta` (`p`, BH `q`)** |
|---|---:|---:|---:|---:|
| `POLQ` | 9 / 63 | 1.4706 / 0.9005 | 0.7654 (`1.06e-02`) | `+0.205` (`p=6.26e-01`, `q=8.84e-01`) |
| `POLQ_prolif_resid` | 9 / 63 | 0.1209 / 0.0058 | 0.6279 (`2.20e-01`) | `-0.196` (`p=4.39e-01`, `q=8.53e-01`) |
| `prolif_score` | 9 / 63 | 4.677 / 3.8337 | 0.7884 (`5.51e-03`) | `+0.785` (`p=1.39e-01`, `q=6.25e-01`) |
| `BRCA1` | 9 / 63 | 1.1359 / 1.6382 | 0.3316 (`1.06e-01`) | `-0.036` (`p=9.36e-01`, `q=9.73e-01`) |
| `BRCA2` | 9 / 63 | 1.1644 / 0.9369 | 0.5238 (`8.25e-01`) | `+0.428` (`p=1.32e-01`, `q=6.25e-01`) |
| `TP53BP1` | 9 / 63 | 3.269 / 3.0046 | 0.6455 (`1.63e-01`) | `+0.011` (`p=9.73e-01`, `q=9.73e-01`) |
| `MAD2L2` | 9 / 63 | 3.0289 / 3.0192 | 0.5767 (`4.64e-01`) | `+0.346` (`p=4.74e-01`, `q=8.53e-01`) |
| `SHLD1` | 9 / 63 | 4.5868 / 1.2469 | 0.8607 (`5.14e-04`) | `-0.565` (`p=4.19e-01`, `q=8.53e-01`) |
| `SHLD2` | 9 / 63 | 3.4013 / 3.6032 | 0.3598 (`1.79e-01`) | `-0.162` (`p=6.87e-01`, `q=8.84e-01`) |
| `id6_frac` | 21 / 203 | 0.2636 / 0.0 | 0.9944 (`2.24e-37`) | — |
| `sbs3_frac` | 21 / 203 | 0.369 / 0.0 | 0.8311 (`5.70e-16`) | — |

### 2B. Exploratory Spearman Correlation Grid (20 tests with BH-FDR; Powered No-HRR-Driver, `n_eff_bio >= 15`)

| Score | vs `POLQ` (`rho`, `p`, `q`) | vs `POLQ_prolif_resid` (`rho`, `p`, `q`) | vs `TP53BP1` (`rho`, `p`, `q`) |
|---|---|---|---|
| `pi_bio_TMEJ` | `+0.3007` (`p=7.09e-03`, `q=2.84e-02`) | `+0.2009` (`p=7.59e-02`, `q=1.38e-01`) | `-0.0038` (`p=9.74e-01`, `q=9.74e-01`) |
| `tmej_activity_score` | `+0.2342` (`p=3.77e-02`, `q=1.08e-01`) | `+0.1903` (`p=9.30e-02`, `q=1.48e-01`) | `-0.1388` (`p=2.22e-01`, `q=3.18e-01`) |
| `id6_frac` | `+0.3219` (`p=3.81e-03`, `q=1.91e-02`) | `+0.2129` (`p=5.96e-02`, `q=1.32e-01`) | `+0.1219` (`p=2.84e-01`, `q=3.79e-01`) |
| `sbs3_frac` | `+0.4547` (`p=2.55e-05`, `q=5.10e-04`) | `+0.2835` (`p=1.13e-02`, `q=3.78e-02`) | `+0.2120` (`p=6.07e-02`, `q=1.32e-01`) |
| `baseline_del_mh2_frac` | `+0.3944` (`p=3.53e-04`, `q=3.53e-03`) | `+0.0870` (`p=4.49e-01`, `q=5.28e-01`) | `+0.3596` (`p=1.22e-03`, `q=8.14e-03`) |

## 3. Exploratory Clonal vs. Subclonal Timing ($\Delta_{\text{TMEJ}}$) — Uncalibrated Short-Read Bias Warning (Excluded from `VAL_DEV` Primary Endpoints)

- **Systematic negative offset:** `72.5%` of all `356` donors (median `-0.128`) and `93.8%` of powered `DEL 5–20 bp + INS >= 3 bp` (`>= 3 callers`, `N = 48`) donors have `delta_tmej_len20 < 0` (`60.4%` have plug-in 95% CIs excluding 0; `rho(delta, pi_clonal) = -0.2404`).
- **Raw unmatched-length $\Delta_{\text{TMEJ}}$ (median `18.0 bp` subclonal vs `11.0 bp` clonal DEL):** All powered (`N = 107`) median `-0.1168`; `BRCA_biallelic` (`N = 8`) median `-0.1706`.
- **Length- and caller-controlled (`DEL 5–20 bp + INS >= 3 bp, >= 3 callers`):** All powered (`N = 48`) median `-0.2087` (IQR `[-0.373, -0.1155]`); `BRCA_biallelic` (`N = 4`) median `-0.1527` (IQR `[-0.2263, -0.1142]`).
- **Methodological conclusion:** Naive `Δ_TMEJ < 0` on short-read bulk MAF VAFs MUST NOT be used to call clinical reversions (requires empirical calibration or longitudinal/assembly-exact `Gate 3` biopsies).

## 4. Real-Genome `hg19` Autosomal Decoy Null Calibration (`DEV` Autosomes excl. `chr18–20`, Nominal `3.16%` / `1.00%`)

| Regime | N decoys | Interr Unif / Dinuc `>=1.5` | Interr Unif / Dinuc `>=2.0` | Hurdle `llr_gain>=1.4` |
|---|---:|---:|---:|---:|
| `strict_m50_nonrmsk` | 4,180 | 3.9% / **2.75%** | 1.2% / **0.62%** | 1.65% |
| `nuisance_lowmap_or_lc` | 4,180 | 4.98% / **3.37%** | 2.27% / **1.29%** | 2.44% |
