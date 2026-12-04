# Gate 1 Mechanistic Ground-Truth Report — Wilson et al. 2024 `svCapture` (`DEV` Only)

- **Split:** `DEV_ONLY` (`91` samples, `21,167` split-read-exact `hg38` junctions; skipped `23,493` other-split and `10,117` imprecise `N_SPLITS == 0` calls)
- **Verdict & Component Framing (B6/B7/W9/W10/W18):** **Sample-level ranking passed (in-sample on `DEV`); absolute collapse toward zero failed.** In `POLQ_KO` cells, `pi_bio[TMEJ]` retains a `~0.66` floor (vs `≈ 0.05–0.09` real-genome chance null depending on regime in `results/mixture_chance_null_dev.json`: `0.078–0.086` strict, `0.047–0.060` nuisance), proving this component measures **alt-EJ / MH-mediated (TMEJ-compatible)** joining rather than a pure Polθ fraction; only Polθ-specific **`TINS`** collapses to `0.000`. All per-sample intervals are approximate plug-in Beta intervals conditional on fixed emissions and soft counts (`alpha=0.5` enters both M-step and `pi_bio`).

## 1. Per-Sample 5-Component EM Deconvolution Across Causal Perturbations (`HCT116 + low_APH`)

| Perturbation Arm | N | Med Jxns | `pi_bio[alt-EJ/TMEJ]` (IQR) | `pi_bio[cNHEJ]` | `pi_bio[SSA]` | `pi_bio[MMBIR-like]` | `pi_5[Artifact]` | Baseline `MH>=2` | Polθ `TINS>=1.5` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `LIG4_KO` | 4 | 212 | **0.820** [0.774–0.856] | 0.092 | 0.063 | 0.038 | 0.005 | 0.521 | 0.084 |
| `NHEJi_NU7441` | 2 | 780 | **0.887** [0.872–0.902] | 0.085 | 0.009 | 0.018 | 0.001 | 0.501 | 0.083 |
| `WT` | 23 | 311 | **0.842** [0.808–0.876] | 0.077 | 0.033 | 0.032 | 0.003 | 0.535 | 0.068 |
| `POLQi_NVB` | 2 | 211 | **0.743** [0.711–0.774] | 0.082 | 0.143 | 0.033 | 0.003 | 0.598 | 0.039 |
| `POLQi_ART558` | 4 | 312 | **0.624** [0.581–0.677] | 0.144 | 0.020 | 0.182 | 0.002 | 0.446 | 0.060 |
| `POLQ_KO` | 4 | 139 | **0.658** [0.635–0.675] | 0.233 | 0.110 | 0.011 | 0.005 | 0.595 | 0.000 |
| `DUAL_TMEJ_NHEJ` | 10 | 76 | **0.640** [0.629–0.762] | 0.170 | 0.152 | 0.020 | 0.007 | 0.655 | 0.000 |

## 2. Sample-Level `POLQ`-Active vs. `POLQ`-Blocked AUROC (`DEV`, `LOW_APH`, In-Sample on `DEV`)

- **All cell lines (`N = 36` active vs `14` blocked):** `juncmech pi_bio[alt-EJ/TMEJ]` = **0.9325** | Exact-MH-only = `0.5665` (`Δ=0.3661`, 95% CI `[0.1289, 0.6042]`) | `INS>=3` frac = `0.7252` (`Δ=0.2073`, CI `[0.0298, 0.4187]`) | `TINS>=1.5` frac = `0.8472` (`Δ=0.0853`, CI `[-0.003, 0.1964]`) | 2-feat (`MH+TINS`) LOPO logistic = `0.8591` (`Δ=0.0734`, CI `[-0.0278, 0.1825]`) | 3-mer div = `0.5982`
- **Batch & Clone Robustness (B7):** Within-project LOPO macro AUROC = **`0.8519`** (across `9` projects with both active & blocked); Clone-deduplicated (`N = 8` active vs `7` blocked unique clones): **`0.9643`** (`TINS`: `0.8929`, `MH>=2`: `0.4821`).
- **`HCT116` only (`N = 29` vs `10`):** `juncmech pi_bio[alt-EJ/TMEJ]` = **0.9207** (`p = 4.656e-05`) | Exact-MH-only = `0.4879` | `INS>=3` frac = `0.6724` | 3-mer div = `0.519`

## 3. Per-Junction Causal AUROC Benchmarks & Ablations (Weak Per-Junction Separation; Clean `M50==1.0`, non-LC)

| Contrast / Subset | N pos / neg | `juncmech` Full | No Interr-MH | No TINS | Baseline Exact MH | Baseline 3-mer Div |
|---|---:|---:|---:|---:|---:|---:|
| `HCT116_APH__LIG4_KO_vs_POLQ_KO` / `all_clean` | 1,242 / 460 | **0.5959** | 0.5969 | 0.5097 | 0.3947 | 0.4843 |
| `HCT116_APH__LIG4_KO_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 610 / 184 | **0.658** | 0.6684 | 0.4722 | 0.3183 | 0.4885 |
| `HCT116_APH__LIG4_KO_vs_POLQ_KO` / `insertions_ge3_nontandem` | 264 / 6 | **0.6237** | 0.6237 | 0.3384 | N/A (const 0) | 0.3232 |
| `HCT116_APH__LIG4_KO_vs_ART558` / `all_clean` | 1,242 / 1,147 | **0.6061** | 0.6102 | 0.5696 | 0.5413 | 0.5002 |
| `HCT116_APH__LIG4_KO_vs_ART558` / `exact_mh_blind_m_le_1` | 610 / 679 | **0.6038** | 0.6045 | 0.5209 | 0.4919 | 0.4942 |
| `HCT116_APH__LIG4_KO_vs_ART558` / `insertions_ge3_nontandem` | 264 / 286 | **0.6875** | 0.6875 | 0.5246 | N/A (const 0) | 0.512 |
| `HCT116_APH__NU7441_vs_POLQ_KO` / `all_clean` | 1,345 / 460 | **0.6016** | 0.5998 | 0.523 | 0.3879 | 0.4932 |
| `HCT116_APH__NU7441_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 673 / 184 | **0.6569** | 0.6689 | 0.493 | 0.3311 | 0.49 |
| `HCT116_APH__NU7441_vs_POLQ_KO` / `insertions_ge3_nontandem` | 270 / 6 | **0.6093** | 0.6093 | 0.3302 | N/A (const 0) | 0.3009 |
| `HCT116_APH__WT_vs_POLQ_KO` / `all_clean` | 7,818 / 460 | **0.5866** | 0.5856 | 0.5153 | 0.4054 | 0.4908 |
| `HCT116_APH__WT_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 3,707 / 184 | **0.6385** | 0.6473 | 0.4786 | 0.3308 | 0.4994 |
| `HCT116_APH__WT_vs_POLQ_KO` / `insertions_ge3_nontandem` | 1,519 / 6 | **0.5894** | 0.5894 | 0.3304 | N/A (const 0) | 0.3168 |
| `HCT116_APH__WT_vs_ART558` / `all_clean` | 7,818 / 1,147 | **0.5976** | 0.5998 | 0.5751 | 0.5525 | 0.5068 |
| `HCT116_APH__WT_vs_ART558` / `exact_mh_blind_m_le_1` | 3,707 / 679 | **0.5861** | 0.5854 | 0.5264 | 0.5044 | 0.5048 |
| `HCT116_APH__WT_vs_ART558` / `insertions_ge3_nontandem` | 1,519 / 286 | **0.6547** | 0.6547 | 0.515 | N/A (const 0) | 0.5103 |
| `HF1_APH__WT_vs_POLQ_KO` / `all_clean` | 506 / 612 | **0.5285** | 0.5364 | 0.4894 | 0.4392 | 0.4791 |
| `HF1_APH__WT_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 267 / 285 | **0.5811** | 0.5912 | 0.5036 | 0.3951 | 0.4887 |
| `HF1_APH__WT_vs_POLQ_KO` / `insertions_ge3_nontandem` | 57 / 6 | **0.8421** | 0.8421 | 0.5439 | N/A (const 0) | 0.6871 |

## 4. Real-Genome CFS Decoy Null Calibration & Oracle-Fail Proof (Excl. `chr18–20`)

### 4A. Exact, 1-bp-Interrupted MH & `interrupted_llr_gain_dinuc >= 1.4` Hurdle on 4,000 CFS Decoy Pairs (Nominal `3.16%` / `1.00%`)

| Regime | Mean `p_match` | Exact Unif/Dinuc `>=1.5` | Interr Unif/Dinuc `>=1.5` | Interr Unif/Dinuc `>=2.0` | Hurdle `llr_gain>=1.4` |
|---|---:|---:|---:|---:|---:|
| `strict_m50_nonrmsk` | 0.2689 | 2.25% / 2.02% | 3.3% / 2.65% | 1.07% / 0.88% | 2.55% |
| `unmasked_all_cfs` | 0.2644 | 2.25% / 2.1% | 2.95% / 2.5% | 1.12% / 1.05% | 2.38% |
| `nuisance_lowmap_or_lc` | 0.2595 | 2.1% / 2.02% | 3.33% / 2.92% | 1.3% / 1.1% | 2.75% |

### 4B. `TINS` Non-Tandem Insertions (`>= 3 bp`) vs. Shifted Real-Genome Window Null (with Wilson 95% CIs)

| Group / Mask | N obs / null | Unif `>=1.5` obs / null | Dinuc `>=1.5` obs (95% CI) / null (95% CI) | Dinuc `>=2.0` obs / null (Ratio) | Snap-back `>=1.5` obs / null |
|---|---:|---:|---:|---:|---:|
| `ALL__strict_m50_nonrmsk` | 1,197 / 1,174 | 41.69% / 3.92% | **35.0%** [32.35, 37.75] / 1.79% [1.17, 2.72] | **27.32%** / 0.51% (53.45x) | 11.86% / 1.11% |
| `ALL__nuisance_or_rmsk` | 2,203 / 2,203 | 42.49% / 3.4% | **36.59%** [34.6, 38.62] / 1.68% [1.22, 2.31] | **28.51%** / 0.82% (34.89x) | 13.12% / 0.64% |
| `NHEJ_blocked__strict_m50_nonrmsk` | 260 / 257 | 42.31% / 2.33% | **35.38%** [29.82, 41.37] / 1.17% [0.4, 3.38] | **29.23%** / 0.0% (inf) | 11.54% / 0.39% |
| `WT__strict_m50_nonrmsk` | 722 / 704 | 45.57% / 3.98% | **38.09%** [34.62, 41.68] / 1.99% [1.19, 3.31] | **29.36%** / 0.57% (51.68x) | 13.57% / 1.42% |
| `POLQ_blocked__strict_m50_nonrmsk` | 156 / 155 | 25.64% / 5.81% | **20.51%** [14.92, 27.52] / 1.94% [0.66, 5.54] | **15.38%** / 1.29% (11.92x) | 7.69% / 0.65% |
