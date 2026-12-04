# Gate 1 Mechanistic Ground-Truth Report — Wilson et al. 2024 `svCapture` (`DEV` Only)

- **Split:** `DEV_ONLY` (`91` DEV samples, `21,167` split-read-exact `hg38` junctions; skipped `23,493` non-DEV and `10,117` imprecise `N_SPLITS == 0` calls)

## 1. Per-Sample 5-Component EM Deconvolution Across Causal Perturbations (`HCT116 + low_APH`, `DEV`)

| Perturbation Arm | N | Med Jxns | `pi_bio[TMEJ]` (IQR) | `pi_bio[cNHEJ]` | `pi_bio[SSA]` | `pi_bio[MMBIR]` | `pi_5[Artifact]` | Baseline `MH>=2` | `TINS>=1.5` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `LIG4_KO` | 4 | 212 | **0.820** [0.774–0.856] | 0.092 | 0.063 | 0.038 | 0.005 | 0.521 | 0.084 |
| `NHEJi_NU7441` | 2 | 780 | **0.887** [0.872–0.902] | 0.085 | 0.009 | 0.018 | 0.001 | 0.501 | 0.083 |
| `WT` | 23 | 311 | **0.842** [0.808–0.876] | 0.077 | 0.033 | 0.032 | 0.003 | 0.535 | 0.068 |
| `POLQi_NVB` | 2 | 211 | **0.743** [0.711–0.774] | 0.082 | 0.143 | 0.033 | 0.003 | 0.598 | 0.039 |
| `POLQi_ART558` | 4 | 312 | **0.624** [0.581–0.677] | 0.144 | 0.020 | 0.182 | 0.002 | 0.446 | 0.060 |
| `POLQ_KO` | 4 | 139 | **0.658** [0.635–0.675] | 0.233 | 0.110 | 0.011 | 0.005 | 0.595 | 0.000 |
| `DUAL_TMEJ_NHEJ` | 10 | 76 | **0.640** [0.629–0.762] | 0.170 | 0.152 | 0.020 | 0.007 | 0.655 | 0.000 |

## 2. Sample-Level `POLQ`-Active vs. `POLQ`-Blocked AUROC (`DEV`, `LOW_APH`)

- **All cell lines (`N = 36` active vs `14` blocked):** `juncmech pi_bio[TMEJ]` = **0.9325** | Exact-MH-only = `0.5665` | `TINS>=1.5` frac = `0.8472` | 3-mer div = `0.5982`
- **`HCT116` only (`N = 29` vs `10`):** `juncmech pi_bio[TMEJ]` = **0.9207** (`p = 4.66e-05`) | Exact-MH-only = `0.4879` | 3-mer div = `0.519`

## 3. Per-Junction Causal AUROC Benchmarks & Ablations (`DEV` Clean `M50==1.0`, non-LC)

| Contrast / Subset | N pos / neg | `juncmech` Full | No Interr-MH | No TINS | Baseline Exact MH | Baseline 3-mer Div |
|---|---:|---:|---:|---:|---:|---:|
| `HCT116_APH__LIG4_KO_vs_POLQ_KO` / `all_clean` | 1,242 / 460 | **0.5959** | 0.5969 | 0.5097 | 0.3947 | 0.4843 |
| `HCT116_APH__LIG4_KO_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 610 / 184 | **0.658** | 0.6684 | 0.4722 | 0.3183 | 0.4885 |
| `HCT116_APH__LIG4_KO_vs_POLQ_KO` / `insertions_ge3_nontandem` | 264 / 6 | **0.6237** | 0.6237 | 0.3384 | 0.5 | 0.3232 |
| `HCT116_APH__LIG4_KO_vs_ART558` / `all_clean` | 1,242 / 1,147 | **0.6061** | 0.6102 | 0.5696 | 0.5413 | 0.5002 |
| `HCT116_APH__LIG4_KO_vs_ART558` / `exact_mh_blind_m_le_1` | 610 / 679 | **0.6038** | 0.6045 | 0.5209 | 0.4919 | 0.4942 |
| `HCT116_APH__LIG4_KO_vs_ART558` / `insertions_ge3_nontandem` | 264 / 286 | **0.6875** | 0.6875 | 0.5246 | 0.5 | 0.512 |
| `HCT116_APH__NU7441_vs_POLQ_KO` / `all_clean` | 1,345 / 460 | **0.6016** | 0.5998 | 0.523 | 0.3879 | 0.4932 |
| `HCT116_APH__NU7441_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 673 / 184 | **0.6569** | 0.6689 | 0.493 | 0.3311 | 0.49 |
| `HCT116_APH__NU7441_vs_POLQ_KO` / `insertions_ge3_nontandem` | 270 / 6 | **0.6093** | 0.6093 | 0.3302 | 0.5 | 0.3009 |
| `HCT116_APH__WT_vs_POLQ_KO` / `all_clean` | 7,818 / 460 | **0.5866** | 0.5856 | 0.5153 | 0.4054 | 0.4908 |
| `HCT116_APH__WT_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 3,707 / 184 | **0.6385** | 0.6473 | 0.4786 | 0.3308 | 0.4994 |
| `HCT116_APH__WT_vs_POLQ_KO` / `insertions_ge3_nontandem` | 1,519 / 6 | **0.5894** | 0.5894 | 0.3304 | 0.5 | 0.3168 |
| `HCT116_APH__WT_vs_ART558` / `all_clean` | 7,818 / 1,147 | **0.5976** | 0.5998 | 0.5751 | 0.5525 | 0.5068 |
| `HCT116_APH__WT_vs_ART558` / `exact_mh_blind_m_le_1` | 3,707 / 679 | **0.5861** | 0.5854 | 0.5264 | 0.5044 | 0.5048 |
| `HCT116_APH__WT_vs_ART558` / `insertions_ge3_nontandem` | 1,519 / 286 | **0.6547** | 0.6547 | 0.515 | 0.5 | 0.5103 |
| `HF1_APH__WT_vs_POLQ_KO` / `all_clean` | 506 / 612 | **0.5285** | 0.5364 | 0.4894 | 0.4392 | 0.4791 |
| `HF1_APH__WT_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 267 / 285 | **0.5811** | 0.5912 | 0.5036 | 0.3951 | 0.4887 |
| `HF1_APH__WT_vs_POLQ_KO` / `insertions_ge3_nontandem` | 57 / 6 | **0.8421** | 0.8421 | 0.5439 | 0.5 | 0.6871 |

## 4. Real-Genome CFS Decoy Null Calibration & Oracle-Fail Proof

### 4A. Exact & 1-bp-Interrupted MH on 4,000 Real-Genome CFS Decoy Breakend Pairs (Nominal `p<=0.0316` / `1.00%`)

| Regime | Mean `p_match` | Exact Unif `>=1.5` / Dinuc `>=1.5` | Interr Unif `>=1.5` / Dinuc `>=1.5` | Interr Unif `>=2.0` / Dinuc `>=2.0` |
|---|---:|---:|---:|---:|
| `strict_m50_nonrmsk` | 0.2689 | 2.25% / 2.02% | 3.3% / 2.65% | 1.07% / 0.88% |
| `unmasked_all_cfs` | 0.2644 | 2.25% / 2.1% | 2.95% / 2.5% | 1.12% / 1.05% |
| `nuisance_lowmap_or_lc` | 0.2595 | 2.1% / 2.02% | 3.33% / 2.92% | 1.3% / 1.1% |

### 4B. `TINS` Non-Tandem Insertions (`>= 3 bp`) vs. Shifted Real-Genome Window Null

| Group / Mask | N obs | Unif `>=1.5` obs / null | Dinuc `>=1.5` obs / null | Dinuc `>=2.0` obs / null | Snap-back `>=1.5` obs / null |
|---|---:|---:|---:|---:|---:|
| `ALL__strict_m50_nonrmsk` | 1,197 | 41.69% / 3.92% | **35.0%** / 1.79% | **27.32%** / 0.51% | 11.86% / 1.11% |
| `ALL__nuisance_or_rmsk` | 2,203 | 42.49% / 3.4% | **36.59%** / 1.68% | **28.51%** / 0.82% | 13.12% / 0.64% |
| `NHEJ_blocked__strict_m50_nonrmsk` | 260 | 42.31% / 2.33% | **35.38%** / 1.17% | **29.23%** / 0.0% | 11.54% / 0.39% |
| `WT__strict_m50_nonrmsk` | 722 | 45.57% / 3.98% | **38.09%** / 1.99% | **29.36%** / 0.57% | 13.57% / 1.42% |
| `POLQ_blocked__strict_m50_nonrmsk` | 156 | 25.64% / 5.81% | **20.51%** / 1.94% | **15.38%** / 1.29% | 7.69% / 0.65% |
