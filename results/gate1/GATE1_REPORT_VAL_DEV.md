# Gate 1 Mechanistic Ground-Truth Report — Wilson et al. 2024 `svCapture` (`VAL_DEV` Only)

- **Split:** `VAL_DEV_ONLY` (`32` samples, `8,748` split-read-exact `hg38` junctions; skipped `42,267` other-split and `3,762` imprecise `N_SPLITS == 0` calls)
- **Verdict & Component Framing (B6/B7/W9/W10/W18):** **Sample-level ranking passed (in-sample on `DEV`); absolute collapse toward zero failed.** In `POLQ_KO` cells, `pi_bio[TMEJ]` retains a `~0.66` floor (vs `≈ 0.05–0.09` real-genome chance null depending on regime in `results/mixture_chance_null_dev.json`: `0.078–0.086` strict, `0.047–0.060` nuisance), proving this component measures **alt-EJ / MH-mediated (TMEJ-compatible)** joining rather than a pure Polθ fraction; only Polθ-specific **`TINS`** collapses to `0.000`. All per-sample intervals are approximate plug-in Beta intervals conditional on fixed emissions and soft counts (`alpha=0.5` enters both M-step and `pi_bio`).

## 1. Per-Sample 5-Component EM Deconvolution Across Causal Perturbations (`HCT116 + low_APH`)

| Perturbation Arm | N | Med Jxns | `pi_bio[alt-EJ/TMEJ]` (IQR) | `pi_bio[cNHEJ]` | `pi_bio[SSA]` | `pi_bio[MMBIR-like]` | `pi_5[Artifact]` | Baseline `MH>=2` | Polθ `TINS>=1.5` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `LIG4_KO` | 1 | 828 | **0.954** [0.954–0.954] | 0.040 | 0.002 | 0.004 | 0.001 | 0.544 | 0.098 |
| `NHEJi_NU7441` | 1 | 584 | **0.856** [0.856–0.856] | 0.099 | 0.012 | 0.033 | 0.001 | 0.511 | 0.072 |
| `WT` | 6 | 429 | **0.864** [0.842–0.871] | 0.098 | 0.027 | 0.026 | 0.002 | 0.556 | 0.059 |
| `POLQi_NVB` | 1 | 64 | **0.771** [0.771–0.771] | 0.160 | 0.044 | 0.025 | 0.008 | 0.528 | 0.075 |
| `POLQi_ART558` | 2 | 481 | **0.620** [0.552–0.688] | 0.104 | 0.043 | 0.233 | 0.002 | 0.426 | 0.052 |
| `POLQ_KO` | 2 | 295 | **0.656** [0.645–0.668] | 0.286 | 0.047 | 0.011 | 0.005 | 0.560 | 0.010 |
| `DUAL_TMEJ_NHEJ` | 4 | 206 | **0.618** [0.598–0.646] | 0.149 | 0.068 | 0.123 | 0.005 | 0.478 | 0.021 |

## 2. Sample-Level `POLQ`-Active vs. `POLQ`-Blocked AUROC (`VAL_DEV`, `LOW_APH`, In-Sample on `DEV`)

- **All cell lines (`N = 10` active vs `7` blocked):** `juncmech pi_bio[alt-EJ/TMEJ]` = **0.9429** | Exact-MH-only = `0.5857` (`Δ=0.3571`, 95% CI `[0.0286, 0.6857]`) | `INS>=3` frac = `0.6857` (`Δ=0.2571`, CI `[-0.0857, 0.6146]`) | `TINS>=1.5` frac = `0.8` (`Δ=0.1429`, CI `[-0.0714, 0.4286]`) | 2-feat (`MH+TINS`) LOPO logistic = `0.7571` (`Δ=0.1857`, CI `[-0.0571, 0.4857]`) | 3-mer div = `0.5571`
- **Batch & Clone Robustness (B7):** Within-project LOPO macro AUROC = **`1.0`** (across `3` projects with both active & blocked); Clone-deduplicated (`N = 5` active vs `5` blocked unique clones): **`1.0`** (`TINS`: `0.76`, `MH>=2`: `0.6`).
- **`HCT116` only (`N = 8` vs `5`):** `juncmech pi_bio[alt-EJ/TMEJ]` = **0.925** (`p = 0.005439`) | Exact-MH-only = `0.6` | `INS>=3` frac = `0.6` | 3-mer div = `0.55`

## 3. Per-Junction Causal AUROC Benchmarks & Ablations (Weak Per-Junction Separation; Clean `M50==1.0`, non-LC)

| Contrast / Subset | N pos / neg | `juncmech` Full | No Interr-MH | No TINS | Baseline Exact MH | Baseline 3-mer Div |
|---|---:|---:|---:|---:|---:|---:|
| `HCT116_APH__LIG4_KO_vs_POLQ_KO` / `all_clean` | 702 / 494 | **0.6093** | 0.6083 | 0.5242 | 0.4668 | 0.5025 |
| `HCT116_APH__LIG4_KO_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 320 / 224 | **0.6741** | 0.6768 | 0.4876 | 0.3594 | 0.5101 |
| `HCT116_APH__LIG4_KO_vs_POLQ_KO` / `insertions_ge3_nontandem` | 136 / 9 | **0.6348** | 0.6348 | 0.4861 | N/A (const 0) | 0.4575 |
| `HCT116_APH__LIG4_KO_vs_ART558` / `all_clean` | 702 / 810 | **0.6505** | 0.6516 | 0.6194 | 0.5755 | 0.4949 |
| `HCT116_APH__LIG4_KO_vs_ART558` / `exact_mh_blind_m_le_1` | 320 / 498 | **0.6164** | 0.6144 | 0.5444 | 0.5272 | 0.5204 |
| `HCT116_APH__LIG4_KO_vs_ART558` / `insertions_ge3_nontandem` | 136 / 246 | **0.7158** | 0.7158 | 0.5329 | N/A (const 0) | 0.5186 |
| `HCT116_APH__NU7441_vs_POLQ_KO` / `all_clean` | 503 / 494 | **0.56** | 0.5599 | 0.4959 | 0.4591 | 0.49 |
| `HCT116_APH__NU7441_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 246 / 224 | **0.6233** | 0.6286 | 0.4867 | 0.3529 | 0.4869 |
| `HCT116_APH__NU7441_vs_POLQ_KO` / `insertions_ge3_nontandem` | 92 / 9 | **0.5604** | 0.5604 | 0.4861 | N/A (const 0) | 0.4801 |
| `HCT116_APH__WT_vs_POLQ_KO` / `all_clean` | 2,106 / 494 | **0.5525** | 0.5522 | 0.4941 | 0.4743 | 0.5063 |
| `HCT116_APH__WT_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 968 / 224 | **0.6122** | 0.6144 | 0.4793 | 0.3432 | 0.5007 |
| `HCT116_APH__WT_vs_POLQ_KO` / `insertions_ge3_nontandem` | 373 / 9 | **0.5615** | 0.5615 | 0.5356 | N/A (const 0) | 0.4751 |
| `HCT116_APH__WT_vs_ART558` / `all_clean` | 2,106 / 810 | **0.596** | 0.5983 | 0.5885 | 0.5784 | 0.4996 |
| `HCT116_APH__WT_vs_ART558` / `exact_mh_blind_m_le_1` | 968 / 498 | **0.5529** | 0.5507 | 0.5256 | 0.511 | 0.5098 |
| `HCT116_APH__WT_vs_ART558` / `insertions_ge3_nontandem` | 373 / 246 | **0.656** | 0.656 | 0.5594 | N/A (const 0) | 0.5357 |
| `HF1_APH__WT_vs_POLQ_KO` / `all_clean` | 405 / 411 | **0.5415** | 0.5387 | 0.4978 | 0.4799 | 0.5004 |
| `HF1_APH__WT_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 199 / 195 | **0.5716** | 0.5741 | 0.479 | 0.3814 | 0.5217 |
| `HF1_APH__WT_vs_POLQ_KO` / `insertions_ge3_nontandem` | 61 / 4 | **0.5902** | 0.5902 | 0.1311 | N/A (const 0) | 0.6434 |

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
| `ALL__strict_m50_nonrmsk` | 489 / 483 | 36.2% / 3.31% | **29.04%** [25.19, 33.21] / 1.04% [0.44, 2.4] | **22.09%** / 0.41% (53.34x) | 7.77% / 0.62% |
| `ALL__nuisance_or_rmsk` | 950 / 950 | 36.63% / 2.74% | **29.47%** [26.66, 32.45] / 1.79% [1.12, 2.85] | **23.26%** / 0.32% (73.67x) | 8.74% / 1.16% |
| `NHEJ_blocked__strict_m50_nonrmsk` | 110 / 109 | 42.73% / 2.75% | **40.0%** [31.33, 49.34] / 0.92% [0.16, 5.01] | **31.82%** / 0.92% (34.68x) | 13.64% / 0.92% |
| `WT__strict_m50_nonrmsk` | 196 / 194 | 42.35% / 4.64% | **34.69%** [28.38, 41.59] / 1.55% [0.53, 4.45] | **26.02%** / 0.52% (50.48x) | 10.2% / 1.03% |
| `POLQ_blocked__strict_m50_nonrmsk` | 114 / 112 | 23.68% / 3.57% | **11.4%** [6.79, 18.54] / 0.89% [0.16, 4.88] | **7.89%** / 0.0% (inf) | 1.75% / 0.0% |
