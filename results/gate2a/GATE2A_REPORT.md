# Gate 2A Report — Open Pan-Cancer PCAWG Deconvolution, $\Delta_{\text{TMEJ}}$ & Orthogonal `POLQ` mRNA Validation (`DEV` Only)

- **Split:** `DEV_ONLY` (`1070` ICGC donors, `246` with matched RNA-seq; `9,232,427` non-`DEV` MAF rows skipped at first-line guard)

## 1. Non-Circular Genetic `BRCA_biallelic` vs. ALL Non-HRR-Driver Tumors (AUROC)

| Score | Pan-Cancer (`29` vs `1031`) | HRD Histologies (`28` vs `326`) |
|---|---:|---:|
| `juncmech_tmej_activity_score` | **0.9922** | **0.9781** |
| `juncmech_eff_TMEJ` | **0.9901** | **0.9784** |
| `juncmech_pi_bio_TMEJ` | **0.9906** | **0.9745** |
| `baseline_id6_count` | **0.9917** | **0.9772** |
| `baseline_id6_frac` | **0.991** | **0.9747** |
| `baseline_sbs3_frac` | **0.9577** | **0.9197** |
| `baseline_exact_mh2_frac` | **0.8977** | **0.8637** |
| `baseline_3mer_div` | **0.4888** | **0.4934** |

## 2. Orthogonal `POLQ` mRNA & Proliferation-Adjusted Validation (`DEV` RNA-seq)

### 2A. `BRCA`-WT / TMEJ-High (`N = 35`, `pi_TMEJ>=0.65 & eff_TMEJ>=25`) vs. `BRCA`-WT / TMEJ-Low (`N = 648`, `pi_TMEJ<0.50`)
- `BRCA`-WT / TMEJ-high top histologies: `{'Ovary-AdenoCA': 15, 'Breast-AdenoCA': 6, 'Lymph-BNHL': 4, 'Panc-AdenoCA': 4, 'Stomach-AdenoCA': 2, 'Eso-AdenoCA': 1, 'Liver-HCC': 1, 'Prost-AdenoCA': 1}`
- `BRCA`-WT / TMEJ-high with `ID6 == 0`: `4` | with `SBS3 == 0`: `13`

| Orthogonal Biomarker | N high / low | TMEJ-High med | TMEJ-Low med | AUROC | MWU p |
|---|---:|---:|---:|---:|---:|
| `POLQ` | 21 / 146 | 1.5467 | 1.0311 | **0.6308** | 5.322e-02 |
| `POLQ_prolif_resid` | 21 / 146 | 0.0857 | 0.0859 | **0.4768** | 7.336e-01 |
| `prolif_score` | 21 / 146 | 4.4708 | 4.0906 | **0.6337** | 4.809e-02 |
| `BRCA1` | 21 / 146 | 1.5401 | 1.807 | **0.4067** | 1.682e-01 |
| `BRCA2` | 21 / 146 | 0.8574 | 1.4522 | **0.3568** | 3.430e-02 |
| `TP53BP1` | 21 / 146 | 3.1923 | 3.2676 | **0.4527** | 4.855e-01 |
| `MAD2L2` | 21 / 146 | 3.5808 | 2.8576 | **0.7678** | 7.485e-05 |
| `SHLD1` | 21 / 146 | 3.786 | 1.5599 | **0.7257** | 8.449e-04 |
| `SHLD2` | 21 / 146 | 3.6071 | 3.4871 | **0.5049** | 9.442e-01 |
| `id6_frac` | 35 / 648 | 0.3068 | 0.0 | **0.9391** | 1.240e-88 |
| `sbs3_frac` | 35 / 648 | 0.437 | 0.0 | **0.792** | 3.045e-24 |

### 2B. Spearman Correlations with `POLQ` & Proliferation-Adjusted `POLQ_prolif_resid` (Powered `BRCA`-WT `DEV`, `n_eff_bio >= 15`)

| Score | vs `POLQ` (`rho`, `p`) | vs `POLQ_prolif_resid` (`rho`, `p`) |
|---|---|---|
| `pi_bio_TMEJ` | `+0.1421` (`p=5.43e-02`, N=184) | `-0.0195` (`p=7.93e-01`, N=184) |
| `tmej_activity_score` | `+0.0649` (`p=3.82e-01`, N=184) | `-0.0492` (`p=5.07e-01`, N=184) |
| `id6_frac` | `+0.1711` (`p=2.02e-02`, N=184) | `+0.0021` (`p=9.77e-01`, N=184) |
| `sbs3_frac` | `+0.0905` (`p=2.22e-01`, N=184) | `-0.1528` (`p=3.84e-02`, N=184) |
| `baseline_del_mh2_frac` | `+0.4813` (`p=9.13e-12`, N=179) | `+0.1245` (`p=9.68e-02`, N=179) |

## 3. Clonal vs. Subclonal Timing ($\Delta_{\text{TMEJ}}$) Survey & Reference-Bias Control (`DEV` Powered: `>=15` clonal & `>=15` subclonal)

- **Unmatched-length raw $\Delta_{\text{TMEJ}}$ (confounded by short-read long-DEL ref-mapping bias: median `19.0 bp` subclonal vs `11.0 bp` clonal DEL):** All powered (`N = 273`) median `-0.1454`; `BRCA_biallelic` (`N = 27`) median `-0.1134`
- **Length- and caller-controlled `DEL 5–20 bp + INS >= 3 bp` (`>= 3 callers`) $\Delta_{\text{TMEJ}}$:** All powered (`N = 117`) median `-0.1866` (IQR `[-0.2707, -0.0836]`); `BRCA_biallelic` (`N = 19`) median **`-0.1409`** (IQR `[-0.2108, -0.1232]`)
- **Length- and caller-controlled credible reversion-like collapse (`clonal>=0.65, CI95_hi < 0`):** `21` donors
- **Length- and caller-controlled credible rising subclonal TMEJ (`clonal<0.55, CI95_lo > 0`):** `2` donors

## 4. Real-Genome `hg19` Autosomal Decoy Null Calibration (`DEV` Autosomes, Nominal `3.16%` / `1.00%`)

| Regime | N decoys | Interr Unif `>=1.5` / Dinuc `>=1.5` | Interr Unif `>=2.0` / Dinuc `>=2.0` |
|---|---:|---:|---:|
| `strict_m50_nonrmsk` | 4,180 | 3.9% / **2.75%** | 1.2% / **0.62%** |
| `nuisance_lowmap_or_lc` | 4,180 | 4.98% / **3.37%** | 2.27% / **1.29%** |
