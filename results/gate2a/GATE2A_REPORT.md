# Gate 2A Report — Open Pan-Cancer PCAWG Deconvolution, Histology-Adjusted RNA & Exploratory $\Delta_{\text{TMEJ}}$ Bias Check (`DEV` Only)

- **Split:** `DEV_ONLY` (`1070` ICGC donors, `246` with matched RNA-seq; `9,232,427` other-split MAF rows skipped at first-line guard)
- **Honest Gate 2A Status (AUDIT 1 B2/B3/B4):**
  - **Blueprint Gate 2(a) (`outperforms ID6 alone`):** **NOT MET on `DEV`** — `juncmech_tmej_activity_score` vs `id6_count` is a statistical tie at ceiling (`ΔAUROC = 0.0005`, 95% CI `[-0.0017, 0.0024]`), and raw `n_jxn_all` alone reaches `0.9843` pan-cancer / `0.9782` in HRD histologies. Value beyond `ID6` within histology is not established on `DEV`; see `scripts/evaluate_prereg_val_dev.py` (`results/PREREG_EVAL_DEV.md`) for unpenalized logistic LRTs.
  - **Blueprint Orthogonal `POLQ` mRNA validation:** **NOT MET on `DEV`** — after histology adjustment, `POLQ`, `POLQ_prolif_resid`, `MAD2L2`, and `SHLD1` are null (prior `MAD2L2`/`SHLD1` signals were Ovary tissue confounding); only lower `BRCA1`/`BRCA2` survive.
  - **Short-read MAF $\Delta_{\text{TMEJ}}$:** Uncalibrated negative baseline (`70.4%` of all donors `< 0`) -> **removed from `VAL_DEV` primary endpoints** and retained solely as an exploratory methodological warning.

## 1. Non-Circular Genetic `BRCA_biallelic` vs. ALL No-TableS3-HRR-Driver Tumors (AUROC + Burden-Matched Baselines)

| Score | Pan-Cancer (`29` vs `1031`) | HRD Histologies (`28` vs `326`) |
|---|---:|---:|
| `juncmech_tmej_activity_score` | **0.9922** | **0.9781** |
| `juncmech_eff_TMEJ` | **0.9901** | **0.9784** |
| `juncmech_pi_bio_TMEJ` | **0.9906** | **0.9745** |
| `baseline_id6_count` | **0.9917** | **0.9772** |
| `baseline_id6_frac` | **0.991** | **0.9747** |
| `baseline_n_jxn_all` | **0.9843** | **0.9782** |
| `baseline_del_mh2_count` | **0.9882** | **0.9767** |
| `baseline_exact_mh2_frac_all` | **0.9264** | **0.8825** |
| `baseline_sbs3_frac` | **0.9577** | **0.9197** |
| `baseline_3mer_div` | **0.4888** | **0.4934** |

- **Paired stratified bootstrap $\Delta$AUROC (Pan-Cancer):** `tmej_activity - id6_count` = `0.0005` (95% CI `[-0.0017, 0.0024]`); `tmej_activity - n_jxn_all` = `0.0079` (95% CI `[0.0032, 0.0134]`); `pi_bio_TMEJ - exact_mh2_frac_all` = `0.0642` (95% CI `[0.041, 0.0906]`).
- **Burden-adjusted `pi_bio_TMEJ` (logistic LRT controlling for `log1p(n_jxn_all)`):** Pan-Cancer `beta = 7.7941`, `chi2 = 43.273`, `p = 4.76e-11` (`AUROC 0.9843 -> 0.9921`); HRD histologies `beta = 4.2784`, `chi2 = 6.454`, `p = 1.11e-02`.

## 2. Exploratory Histology-Adjusted RNA-seq Check (No-TableS3-HRR-Driver Tumors)

### 2A. No-HRR-Driver / Alt-EJ-High (`N = 35`, `pi>=0.65 & eff>=25`) vs. Alt-EJ-Low (`N = 648`, `pi<0.50`)
- Top histologies: `{'Ovary-AdenoCA': 15, 'Breast-AdenoCA': 6, 'Lymph-BNHL': 4, 'Panc-AdenoCA': 4, 'Stomach-AdenoCA': 2, 'Eso-AdenoCA': 1, 'Liver-HCC': 1, 'Prost-AdenoCA': 1}` | `ID6 == 0`: `4` | `SBS3 == 0`: `13`

| Biomarker | N high / low | High med / Low med | Unadj AUROC (`p`) | **Histology-Adjusted `beta` (`p`, BH `q`)** |
|---|---:|---:|---:|---:|
| `POLQ` | 21 / 146 | 1.5467 / 1.0311 | 0.6308 (`5.32e-02`) | `-0.178` (`p=2.73e-01`, `q=4.15e-01`) |
| `POLQ_prolif_resid` | 21 / 146 | 0.0857 / 0.0859 | 0.4768 (`7.34e-01`) | `+0.002` (`p=9.81e-01`, `q=9.81e-01`) |
| `prolif_score` | 21 / 146 | 4.4708 / 4.0906 | 0.6337 (`4.81e-02`) | `-0.359` (`p=9.93e-02`, `q=2.24e-01`) |
| `BRCA1` | 21 / 146 | 1.5401 / 1.807 | 0.4067 (`1.68e-01`) | `-0.415` (`p=1.05e-02`, `q=4.73e-02`) |
| `BRCA2` | 21 / 146 | 0.8574 / 1.4522 | 0.3568 (`3.43e-02`) | `-0.349` (`p=4.21e-03`, `q=3.79e-02`) |
| `TP53BP1` | 21 / 146 | 3.1923 / 3.2676 | 0.4527 (`4.85e-01`) | `-0.253` (`p=3.67e-02`, `q=1.10e-01`) |
| `MAD2L2` | 21 / 146 | 3.5808 / 2.8576 | 0.7678 (`7.49e-05`) | `+0.167` (`p=2.77e-01`, `q=4.15e-01`) |
| `SHLD1` | 21 / 146 | 3.786 / 1.5599 | 0.7257 (`8.45e-04`) | `+0.023` (`p=9.16e-01`, `q=9.81e-01`) |
| `SHLD2` | 21 / 146 | 3.6071 / 3.4871 | 0.5049 (`9.44e-01`) | `+0.036` (`p=7.75e-01`, `q=9.81e-01`) |
| `id6_frac` | 35 / 648 | 0.3068 / 0.0 | 0.9391 (`1.24e-88`) | — |
| `sbs3_frac` | 35 / 648 | 0.437 / 0.0 | 0.792 (`3.05e-24`) | — |

### 2B. Exploratory Spearman Correlation Grid (20 tests with BH-FDR; Powered No-HRR-Driver, `n_eff_bio >= 15`)

| Score | vs `POLQ` (`rho`, `p`, `q`) | vs `POLQ_prolif_resid` (`rho`, `p`, `q`) | vs `TP53BP1` (`rho`, `p`, `q`) |
|---|---|---|---|
| `pi_bio_TMEJ` | `+0.1421` (`p=5.43e-02`, `q=1.36e-01`) | `-0.0195` (`p=7.93e-01`, `q=8.35e-01`) | `-0.0712` (`p=3.37e-01`, `q=4.49e-01`) |
| `tmej_activity_score` | `+0.0649` (`p=3.82e-01`, `q=4.77e-01`) | `-0.0492` (`p=5.07e-01`, `q=5.97e-01`) | `-0.2165` (`p=3.16e-03`, `q=2.11e-02`) |
| `id6_frac` | `+0.1711` (`p=2.02e-02`, `q=6.73e-02`) | `+0.0021` (`p=9.77e-01`, `q=9.77e-01`) | `-0.0977` (`p=1.87e-01`, `q=3.40e-01`) |
| `sbs3_frac` | `+0.0905` (`p=2.22e-01`, `q=3.70e-01`) | `-0.1528` (`p=3.84e-02`, `q=1.10e-01`) | `+0.0392` (`p=5.97e-01`, `q=6.63e-01`) |
| `baseline_del_mh2_frac` | `+0.4813` (`p=9.13e-12`, `q=1.83e-10`) | `+0.1245` (`p=9.68e-02`, `q=2.15e-01`) | `+0.2056` (`p=5.76e-03`, `q=2.88e-02`) |

## 3. Exploratory Clonal vs. Subclonal Timing ($\Delta_{\text{TMEJ}}$) — Uncalibrated Short-Read Bias Warning (Excluded from `VAL_DEV` Primary Endpoints)

- **Systematic negative offset:** `70.4%` of all `1070` donors (median `-0.1094`) and `91.5%` of powered `DEL 5–20 bp + INS >= 3 bp` (`>= 3 callers`, `N = 117`) donors have `delta_tmej_len20 < 0` (`55.6%` have plug-in 95% CIs excluding 0; `rho(delta, pi_clonal) = -0.3124`).
- **Raw unmatched-length $\Delta_{\text{TMEJ}}$ (median `19.0 bp` subclonal vs `11.0 bp` clonal DEL):** All powered (`N = 273`) median `-0.1454`; `BRCA_biallelic` (`N = 27`) median `-0.1134`.
- **Length- and caller-controlled (`DEL 5–20 bp + INS >= 3 bp, >= 3 callers`):** All powered (`N = 117`) median `-0.1866` (IQR `[-0.2707, -0.0836]`); `BRCA_biallelic` (`N = 19`) median `-0.1409` (IQR `[-0.2108, -0.1232]`).
- **Methodological conclusion:** Naive `Δ_TMEJ < 0` on short-read bulk MAF VAFs MUST NOT be used to call clinical reversions (requires empirical calibration or longitudinal/assembly-exact `Gate 3` biopsies).

## 4. Real-Genome `hg19` Autosomal Decoy Null Calibration (`DEV` Autosomes excl. `chr18–20`, Nominal `3.16%` / `1.00%`)

| Regime | N decoys | Interr Unif / Dinuc `>=1.5` | Interr Unif / Dinuc `>=2.0` | Hurdle `llr_gain>=1.4` |
|---|---:|---:|---:|---:|
| `strict_m50_nonrmsk` | 4,180 | 3.9% / **2.75%** | 1.2% / **0.62%** | 1.65% |
| `nuisance_lowmap_or_lc` | 4,180 | 4.98% / **3.37%** | 2.27% / **1.29%** | 2.44% |
