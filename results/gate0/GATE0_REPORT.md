# Gate 0 Feasibility Report — Open PCAWG (`DEV` Split Only)

- **Split:** `DEV_ONLY` (`1070` ICGC donors with MAF + annotations; `9,232,427` non-`DEV` MAF rows skipped at first-line guard)
- **DEL >= 5 bp attrition:** Total `70,701` -> S50 `68,610` -> M50==1.0 `58,001` -> M50 + non-LC `56,148` -> M50 + non-RepeatMasker `32,023` -> non-repeat-unit `31,240`

## 1. Per-Tumor Junction & Subclonal Power (Medians & % >= 15)

| Stratum | N | `DEL>=5` strict | `DEL>=12` strict | `INS>=5` strict | Pure `TINS>=5` | Subclonal `CCF<0.7` (`DEL5+INS5`) | Subclonal `p<0.05` (`DEL5+INS5`) | PCAWG subclonal indels |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `ALL_DEV_MAF` | 1070 | 12.5 [4–29] | 6.0 [2–15] | 2.0 [1–4] | 0.0 [0–0] | 5.0 (18% >=15) | 3.0 (12% >=15) | 51.3 (67% >=15) |
| `HRP_clean` | 867 | 12.0 [3–26] | 6.0 [1–13] | 2.0 [1–4] | 0.0 [0–0] | 4.0 (14% >=15) | 3.0 (9% >=15) | 46.9 (66% >=15) |
| `HRD_any` | 72 | 138.0 [39–222] | 91.0 [22–149] | 4.0 [2–6] | 0.0 [0–0] | 36.0 (74% >=15) | 20.5 (58% >=15) | 179.6 (75% >=15) |
| `BRCA_driver` | 36 | 165.0 [108–287] | 123.0 [75–173] | 4.0 [3–7] | 0.0 [0–1] | 61.0 (83% >=15) | 41.5 (72% >=15) | 224.5 (75% >=15) |
| `BRCA_biallelic` | 29 | 175.0 [135–286] | 132.0 [82–181] | 5.0 [3–7] | 0.0 [0–1] | 67.0 (97% >=15) | 56.0 (83% >=15) | 244.7 (79% >=15) |
| `ID6_high` | 66 | 143.5 [60–234] | 96.5 [35–154] | 4.0 [2–7] | 0.0 [0–0] | 43.0 (79% >=15) | 22.0 (62% >=15) | 183.4 (77% >=15) |
| `HRD_deep_cov45` | 49 | 146.0 [51–247] | 106.0 [34–167] | 4.0 [2–7] | 0.0 [0–0] | 51.0 (76% >=15) | 22.0 (65% >=15) | 221.0 (84% >=15) |
| `HRD_has_subclone` | 55 | 143.0 [44–228] | 95.0 [26–152] | 4.0 [2–7] | 0.0 [0–0] | 50.0 (80% >=15) | 33.0 (69% >=15) | 231.2 (98% >=15) |

## 2. `TINS` Local Template Signal (Non-Tandem Conditioned) vs. Real-Genome Shifted Null & Oracle-Fail

| Regime / Length / Cohort | N all / N non-tandem | Tandem dup obs / null | Pure `TINS` given non-tandem (obs / null) | Enrichment | Snap-back inv given non-tandem (obs / null) | Enrichment |
|---|---:|---:|---:|---:|---:|---:|
| `naive_all__ge5__ALL` | 7,964 / 1,358 | 83.0% / 0.13% | 25.85% (351) / 10.59% (842) | 2.44x | 9.65% (131) / 5.63% (448) | 1.71x |
| `nuisance_lowmap_or_lc__ge5__ALL` | 2,035 / 533 | 73.8% / 0.25% | 30.21% (161) / 13.94% (283) | 2.17x | 8.26% (44) / 7.83% (159) | 1.05x |
| `strict_m50_nonrmsk__ge5__ALL` | 3,440 / 471 | 86.3% / 0.15% | 21.44% (101) / 8.41% (288) | 2.55x | 10.83% (51) / 4.70% (161) | 2.3x |
| `strict_m50_nonrmsk__ge5__HRD` | 350 / 84 | 76.0% / 0.00% | 29.76% (25) / 7.18% (25) | 4.14x | 8.33% (7) / 3.74% (13) | 2.23x |
| `strict_m50_nonrmsk__ge5__HRP` | 2,830 / 357 | 87.4% / 0.14% | 20.17% (72) / 8.69% (245) | 2.32x | 12.04% (43) / 4.90% (138) | 2.46x |
| `strict_m50_nonrmsk__ge6__ALL` | 2,906 / 381 | 86.9% / 0.03% | 14.70% (56) / 3.18% (92) | 4.62x | 4.99% (19) / 1.38% (40) | 3.61x |
| `strict_m50_nonrmsk__ge6__HRD` | 295 / 75 | 74.6% / 0.00% | 25.33% (19) / 2.39% (7) | 10.6x | 4.00% (3) / 0.68% (2) | 5.86x |
| `strict_m50_nonrmsk__ge6__HRP` | 2,384 / 279 | 88.3% / 0.04% | 12.19% (34) / 3.37% (80) | 3.62x | 5.38% (15) / 1.52% (36) | 3.55x |

## 3. Within-Cohort `BRCA_biallelic` vs. `HRP_clean` Contrasts (Independent Genetic Truth, Zero `ID6` Circularity)

| Metric | N BRCA_bi / HRP | BRCA_bi median | HRP median | AUROC | MWU p |
|---|---:|---:|---:|---:|---:|
| `del_ge5_mh2_frac` | 29 / 609 | 0.7037 | 0.4156 | 0.9285 | 5.985e-15 |
| `id6_frac` | 29 / 867 | 0.466 | 0.0 | 1.0 | 1.460e-196 |
| `sbs3_frac` | 29 / 867 | 0.5482 | 0.0 | 0.9828 | 1.210e-189 |
| `mean_flank_3mer_div` | 29 / 776 | 0.6289 | 0.6285 | 0.5119 | 8.278e-01 |
| `ins_ge5_strict_pure_tins` | 29 / 867 | 0.0 | 0.0 | 0.6063 | 1.457e-05 |
| `ins_ge5_strict_snapback` | 29 / 867 | 0.0 | 0.0 | 0.5285 | 1.587e-01 |
