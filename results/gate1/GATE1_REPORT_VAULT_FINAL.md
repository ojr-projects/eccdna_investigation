# Gate 1 Mechanistic Ground-Truth Report — Wilson et al. 2024 `svCapture` (`VAULT_FINAL` Only)

- **Split:** `VAULT_FINAL_ONLY` (`30` samples, `7,556` split-read-exact `hg38` junctions; skipped `43,794` other-split and `3,427` imprecise `N_SPLITS == 0` calls)
- **Verdict & Component Framing (B6/B7/W9/W10/W18):** **Sample-level ranking passed (in-sample on `DEV`); absolute collapse toward zero failed.** In `POLQ_KO` cells, `pi_bio[TMEJ]` retains a `~0.66` floor (vs `≈ 0.05–0.09` real-genome chance null depending on regime in `results/mixture_chance_null_dev.json`: `0.078–0.086` strict, `0.047–0.060` nuisance), proving this component measures **alt-EJ / MH-mediated (TMEJ-compatible)** joining rather than a pure Polθ fraction; only Polθ-specific **`TINS`** collapses to `0.000`. All per-sample intervals are approximate plug-in Beta intervals conditional on fixed emissions and soft counts (`alpha=0.5` enters both M-step and `pi_bio`).

## 1. Per-Sample 5-Component EM Deconvolution Across Causal Perturbations (`HCT116 + low_APH`)

| Perturbation Arm | N | Med Jxns | `pi_bio[alt-EJ/TMEJ]` (IQR) | `pi_bio[cNHEJ]` | `pi_bio[SSA]` | `pi_bio[MMBIR-like]` | `pi_5[Artifact]` | Baseline `MH>=2` | Polθ `TINS>=1.5` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `LIG4_KO` | 1 | 197 | **0.925** [0.925–0.925] | 0.031 | 0.035 | 0.009 | 0.004 | 0.541 | 0.106 |
| `NHEJi_NU7441` | 1 | 928 | **0.908** [0.908–0.908] | 0.063 | 0.010 | 0.019 | 0.001 | 0.537 | 0.088 |
| `WT` | 11 | 216 | **0.819** [0.765–0.846] | 0.068 | 0.070 | 0.024 | 0.003 | 0.564 | 0.068 |
| `POLQi_ART558` | 2 | 114 | **0.687** [0.663–0.711] | 0.088 | 0.131 | 0.094 | 0.008 | 0.635 | 0.055 |
| `POLQ_KO` | 2 | 414 | **0.656** [0.653–0.659] | 0.275 | 0.061 | 0.009 | 0.003 | 0.554 | 0.002 |
| `DUAL_TMEJ_NHEJ` | 4 | 86 | **0.531** [0.495–0.588] | 0.132 | 0.178 | 0.158 | 0.006 | 0.570 | 0.018 |

## 2. Sample-Level `POLQ`-Active vs. `POLQ`-Blocked AUROC (`VAULT_FINAL`, `LOW_APH`, In-Sample on `DEV`)

- **All cell lines (`N = 15` active vs `4` blocked):** `juncmech pi_bio[alt-EJ/TMEJ]` = **0.9167** | Exact-MH-only = `0.4667` (`Δ=0.45`, 95% CI `[0.05, 0.8333]`) | `INS>=3` frac = `0.75` (`Δ=0.1667`, CI `[-0.135, 0.6333]`) | `TINS>=1.5` frac = `0.85` (`Δ=0.0667`, CI `[-0.1333, 0.3]`) | 2-feat (`MH+TINS`) LOPO logistic = `0.5167` (`Δ=0.4`, CI `[-0.0333, 0.85]`) | 3-mer div = `0.5583`
- **Batch & Clone Robustness (B7):** Within-project LOPO macro AUROC = **`1.0`** (across `4` projects with both active & blocked); Clone-deduplicated (`N = 5` active vs `3` blocked unique clones): **`None`** (`TINS`: `None`, `MH>=2`: `None`).
- **`HCT116` only (`N = 13` vs `4`):** `juncmech pi_bio[alt-EJ/TMEJ]` = **0.9038** (`p = 0.007563`) | Exact-MH-only = `0.4808` | `INS>=3` frac = `0.75` | 3-mer div = `0.5865`

## 3. Per-Junction Causal AUROC Benchmarks & Ablations (Weak Per-Junction Separation; Clean `M50==1.0`, non-LC)

| Contrast / Subset | N pos / neg | `juncmech` Full | No Interr-MH | No TINS | Baseline Exact MH | Baseline 3-mer Div |
|---|---:|---:|---:|---:|---:|---:|
| `HCT116_APH__LIG4_KO_vs_POLQ_KO` / `all_clean` | 170 / 716 | **0.6373** | 0.6351 | 0.5248 | 0.4671 | 0.5111 |
| `HCT116_APH__LIG4_KO_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 78 / 332 | **0.7219** | 0.7255 | 0.4724 | 0.3164 | 0.5031 |
| `HCT116_APH__LIG4_KO_vs_POLQ_KO` / `insertions_ge3_nontandem` | 41 / 12 | **0.75** | 0.75 | 0.3913 | N/A (const 0) | 0.4411 |
| `HCT116_APH__LIG4_KO_vs_ART558` / `all_clean` | 170 / 190 | **0.6136** | 0.61 | 0.5772 | 0.4486 | 0.5153 |
| `HCT116_APH__LIG4_KO_vs_ART558` / `exact_mh_blind_m_le_1` | 78 / 81 | **0.6576** | 0.6453 | 0.6178 | 0.5152 | 0.5158 |
| `HCT116_APH__LIG4_KO_vs_ART558` / `insertions_ge3_nontandem` | 41 / 41 | **0.6681** | 0.6681 | 0.5625 | N/A (const 0) | 0.4607 |
| `HCT116_APH__NU7441_vs_POLQ_KO` / `all_clean` | 791 / 716 | **0.5887** | 0.5911 | 0.5045 | 0.469 | 0.4987 |
| `HCT116_APH__NU7441_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 366 / 332 | **0.649** | 0.6549 | 0.4629 | 0.3501 | 0.5045 |
| `HCT116_APH__NU7441_vs_POLQ_KO` / `insertions_ge3_nontandem` | 172 / 12 | **0.6405** | 0.6405 | 0.3513 | N/A (const 0) | 0.4106 |
| `HCT116_APH__WT_vs_POLQ_KO` / `all_clean` | 2,915 / 716 | **0.5533** | 0.5568 | 0.4866 | 0.4894 | 0.5018 |
| `HCT116_APH__WT_vs_POLQ_KO` / `exact_mh_blind_m_le_1` | 1,338 / 332 | **0.6384** | 0.6431 | 0.4882 | 0.3587 | 0.5034 |
| `HCT116_APH__WT_vs_POLQ_KO` / `insertions_ge3_nontandem` | 562 / 12 | **0.6272** | 0.6272 | 0.3826 | N/A (const 0) | 0.4305 |
| `HCT116_APH__WT_vs_ART558` / `all_clean` | 2,915 / 190 | **0.5376** | 0.539 | 0.5422 | 0.4725 | 0.5061 |
| `HCT116_APH__WT_vs_ART558` / `exact_mh_blind_m_le_1` | 1,338 / 81 | **0.5752** | 0.568 | 0.6187 | 0.5575 | 0.517 |
| `HCT116_APH__WT_vs_ART558` / `insertions_ge3_nontandem` | 562 / 41 | **0.5763** | 0.5763 | 0.567 | N/A (const 0) | 0.4641 |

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
| `ALL__strict_m50_nonrmsk` | 437 / 423 | 41.88% / 3.55% | **32.49%** [28.27, 37.02] / 1.65% [0.8, 3.38] | **25.63%** / 0.71% (36.14x) | 9.61% / 0.24% |
| `ALL__nuisance_or_rmsk` | 846 / 846 | 43.14% / 4.14% | **36.05%** [32.89, 39.34] / 1.65% [0.99, 2.76] | **26.71%** / 0.71% (37.67x) | 13.36% / 0.71% |
| `NHEJ_blocked__strict_m50_nonrmsk` | 68 / 66 | 61.76% / 3.03% | **45.59%** [34.3, 57.34] / 1.52% [0.27, 8.1] | **30.88%** / 1.52% (20.38x) | 16.18% / 0.0% |
| `WT__strict_m50_nonrmsk` | 264 / 254 | 40.91% / 3.54% | **33.71%** [28.28, 39.61] / 1.97% [0.84, 4.52] | **28.03%** / 0.79% (35.6x) | 9.85% / 0.39% |
| `POLQ_blocked__strict_m50_nonrmsk` | 31 / 30 | 32.26% / 6.67% | **29.03%** [16.1, 46.59] / 3.33% [0.59, 16.67] | **25.81%** / 0.0% (inf) | 3.23% / 0.0% |
