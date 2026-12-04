# Gate 2B Report — Amplicon SVs in `ecDNA`-Classified Amplicons vs. `BFB` / `Complex` / `Linear` / `FAN` (`HMF AmpliconRepository`, `VAL_DEV` Only)

- **Split:** `VAL_DEV_ONLY` (`1624` amplicons across `439` `VAL_DEV` patients [`353` with exact junctions], `6,999` assembly-exact `hg19` junctions; skipped `6250` other-split files and `5,262` imprecise calls)
- **Scope & Component Notes (B5/B6/W11/W18/W19):** Junctions are all exact SVs within each amplicon class (not specifically circularisation junctions). `pi_bio[alt-EJ/TMEJ]` reflects MH-mediated/alt-EJ (TMEJ-compatible) joining (anchored to `POLQ_KO` floor `~0.66` vs `≈ 0.05–0.09` chance null depending on regime), while Polθ-specific evidence is reported separately via `TINS>=1.5` and `Snapback`. `MMBIR-like` denotes long non-locally-templated insertions. Pooled CIs are **patient-clustered bootstrap 95% CIs (`B = 1,000`)**; primary contrasts use **fixed-uniform-prior (1/5) junction-weighted posterior means (no per-patient Dirichlet shrinkage)** (`B = 2,000` patient-cluster bootstrap) alongside patient-weighted MWU sensitivity, `n`-matched bands, and paired Wilcoxon tests. Pooled `ecDNA vs BFB` `alt-EJ/TMEJ` is compositional (driven by `63%` foldbacks in `BFB`) and non-mechanistic; topology-controlled `MMBIR-like` contrasts carry the mechanistic claim.

## 1. Pooled 5-Component Repair-Pathway Spectrum by Amplicon Class (Patient-Clustered Bootstrap 95% CIs)

| Amplicon Class | N jxns (N pts) | `cNHEJ` | `alt-EJ/TMEJ` (Pt Boot 95% CI) | `SSA` | `MMBIR-like` | `Art` | Blunt `m=0` | `MH 2-5` | `INS>=3` | Polθ `TINS>=1.5` | `Snapback` | `3mer` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ecDNA` | 692 (122) | **0.233** | **0.632** [0.608–0.660] | 0.068 | 0.067 | 0.002 | 16.1% | 44.1% | 14.1% | 3.64% | 1.59% | 0.6301 |
| `BFB` | 594 (118) | **0.130** | **0.768** [0.746–0.792] | 0.075 | 0.027 | 0.001 | 11.0% | 54.2% | 11.5% | 2.53% | 1.12% | 0.6286 |
| `Complex-non-cyclic` | 726 (123) | **0.248** | **0.530** [0.503–0.559] | 0.117 | 0.105 | 0.021 | 17.3% | 43.0% | 12.4% | 2.57% | 1.40% | 0.6272 |
| `Linear` | 375 (149) | **0.152** | **0.633** [0.601–0.668] | 0.174 | 0.042 | 0.014 | 14.4% | 52.9% | 8.6% | 3.21% | 1.07% | 0.621 |
| `FAN` | 2,753 (54) | **0.387** | **0.535** [0.519–0.550] | 0.029 | 0.049 | 0.006 | 22.4% | 38.7% | 9.2% | 2.00% | 1.28% | 0.632 |

## 2. Fixed-Uniform-Prior Patient-Clustered Contrasts (Exploratory; BH Over 16 Class × Pathway Contrasts + `n`-Matched Sensitivity + Paired Check)

| Contrast | N disj pts (`paired>=5`) | `alt-EJ/TMEJ` diff (Pt Boot `q` / `n[11-25] p`) | `cNHEJ` diff (Pt Boot `q`) | `MMBIR-like` diff (Pt Boot `q` / `n[11-25] p`) | `SSA` diff (Pt Boot `q` / `n[11-25] p`) |
|---|---|---|---|---|---|
| `ecDNA` vs `BFB` | 86 vs 82 (`10`) | `-0.053` (`q=2.40e-02`; n11-25 `p=2.50e-03`; pair `p=4.32e-01`) | `+0.042` (`q=1.35e-01`; pair `p=8.40e-02`) | `+0.012` (`q=6.07e-01`; n11-25 `p=1.27e-01`; pair `p=6.95e-01`) | `-0.002` (`q=9.18e-01`; n11-25 `p=4.37e-01`; pair `p=5.57e-01`) |
| `ecDNA` vs `Linear` | 74 vs 101 (`5`) | `+0.003` (`q=9.18e-01`) | `+0.070` (`q=3.84e-02`) | `+0.037` (`q=1.23e-01`) | `-0.109` (`q=2.67e-03`) |
| `ecDNA` vs `Complex-non-cyclic` | 86 vs 87 (`8`) | `+0.029` (`q=1.97e-01`; n11-25 `p=1.00e+00`; pair `p=6.41e-01`) | `-0.003` (`q=9.18e-01`; pair `p=8.44e-01`) | `+0.006` (`q=9.18e-01`; n11-25 `p=9.33e-01`; pair `p=9.45e-01`) | `-0.032` (`q=1.97e-01`; n11-25 `p=3.36e-01`; pair `p=3.12e-01`) |
| `ecDNA` vs `FAN` | 108 vs 40 (`7`) | `+0.020` (`q=2.27e-01`; n11-25 `p=7.65e-01`; pair `p=6.88e-01`) | `-0.087` (`q=2.67e-03`; pair `p=1.56e-02`) | `+0.026` (`q=1.68e-01`; n11-25 `p=2.82e-01`; pair `p=7.81e-02`) | `+0.041` (`q=2.67e-03`; n11-25 `p=7.65e-01`; pair `p=1.56e-02`) |

## 3. `ecDNA` Stratified by Biogenesis Context (`ecDNA_context_calls.tsv`, Patient-Clustered 95% CIs)

| `ecDNA` Biogenesis Context | N jxns (N pts) | `cNHEJ` | `alt-EJ/TMEJ` (Pt Boot 95% CI) | `SSA` | `MMBIR-like` | `Art` |
|---|---:|---:|---:|---:|---:|---:|
| `Simple circular simple background` | 210 (62) | 0.237 | **0.572** [0.523–0.628] | 0.078 | 0.113 | 0.004 |
| `Heavily rearranged unichromosomal` | 182 (23) | 0.286 | **0.599** [0.540–0.661] | 0.069 | 0.047 | 0.008 |
| `Mixed_multi_ecDNA` | 98 (12) | 0.169 | **0.600** [0.539–0.669] | 0.083 | 0.148 | 0.005 |
| `Unknown` | 62 (17) | 0.242 | **0.544** [0.494–0.619] | 0.074 | 0.140 | 0.015 |
| `Heavily rearranged multichromosomal` | 54 (6) | 0.401 | **0.499** [0.489–0.545] | 0.065 | 0.035 | 0.026 |
| `Simple circular complex background` | 35 (13) | 0.169 | **0.736** [0.699–0.873] | 0.071 | 0.025 | 0.014 |
| `BFB-like` | 33 (5) | 0.037 | **0.882** [0.848–0.963] | 0.048 | 0.034 | 0.033 |

## 4. `SV`-Type Stratified Controls (Patient-Clustered Bootstrap CIs & Disjoint Patient-Clustered Tests)

| Class × SV Type | N jxns (N pts) | `alt-EJ/TMEJ` (Pt 95% CI) | `cNHEJ` | `SSA` | `MMBIR-like` (Pt 95% CI) |
|---|---:|---:|---:|---:|---:|
| `ecDNA__deletion-like` | 200 (84) | **0.559** [0.507, 0.6114] | 0.168 | 0.228 | **0.045** [0.0277, 0.0625] |
| `ecDNA__duplication-like` | 194 (98) | **0.619** [0.5794, 0.6641] | 0.278 | 0.012 | **0.091** [0.0646, 0.1159] |
| `ecDNA__foldback` | 111 (58) | **0.819** [0.7891, 0.8666] | 0.099 | 0.015 | **0.068** [0.0434, 0.0885] |
| `ecDNA__inversion` | 148 (54) | **0.570** [0.5216, 0.6236] | 0.354 | 0.011 | **0.066** [0.0424, 0.085] |
| `BFB__deletion-like` | 130 (69) | **0.525** [0.4663, 0.5933] | 0.148 | 0.262 | **0.065** [0.0406, 0.0866] |
| `BFB__foldback` | 371 (110) | **0.874** [0.8592, 0.8941] | 0.076 | 0.023 | **0.027** [0.0204, 0.0317] |
| `BFB__inversion` | 59 (35) | **0.655** [0.5859, 0.7549] | 0.293 | 0.026 | **0.025** [0.0102, 0.0346] |
| `Complex-non-cyclic__deletion-like` | 274 (93) | **0.511** [0.4691, 0.5567] | 0.198 | 0.220 | **0.072** [0.0543, 0.0887] |
| `Complex-non-cyclic__duplication-like` | 119 (60) | **0.485** [0.4451, 0.5398] | 0.353 | 0.060 | **0.102** [0.068, 0.1348] |
| `Complex-non-cyclic__foldback` | 67 (46) | **0.759** [0.7079, 0.8335] | 0.087 | 0.056 | **0.099** [0.0637, 0.1313] |
| `Complex-non-cyclic__inversion` | 147 (64) | **0.534** [0.4927, 0.58] | 0.368 | 0.016 | **0.082** [0.0555, 0.1086] |
| `Complex-non-cyclic__interchromosomal` | 119 (49) | **0.401** [0.3333, 0.469] | 0.246 | 0.109 | **0.243** [0.1904, 0.2973] |
| `Linear__deletion-like` | 177 (90) | **0.514** [0.4688, 0.5675] | 0.130 | 0.321 | **0.035** [0.0209, 0.0464] |
| `Linear__duplication-like` | 101 (59) | **0.750** [0.7029, 0.8158] | 0.148 | 0.057 | **0.045** [0.0267, 0.0596] |
| `Linear__foldback` | 44 (38) | **0.706** [0.6555, 0.7919] | 0.102 | 0.015 | **0.177** [0.1153, 0.2385] |

**Patient-clustered `ecDNA` vs `BFB` within identical SV topologies (zero-shrinkage `MMBIR-like` & `alt-EJ/TMEJ`):**
- `deletion-like` (`68` vs `53` disj pts): `MMBIR-like` diff = `-0.013` (95% CI `[-0.0711, 0.0481]`, `p = 6.71e-01`); `alt-EJ/TMEJ` diff = `+0.016` (95% CI `[-0.0628, 0.0899]`, `p = 6.93e-01`)
- `duplication-like` (`96` vs `15` disj pts): `MMBIR-like` diff = `+0.075` (95% CI `[0.0231, 0.1362]`, `p = 5.00e-03`); `alt-EJ/TMEJ` diff = `+0.041` (95% CI `[-0.0611, 0.1583]`, `p = 4.61e-01`)
- `foldback` (`34` vs `86` disj pts): `MMBIR-like` diff = `+0.064` (95% CI `[0.0037, 0.13]`, `p = 3.40e-02`); `alt-EJ/TMEJ` diff = `-0.022` (95% CI `[-0.0889, 0.0372]`, `p = 4.66e-01`)
- `inversion` (`49` vs `30` disj pts): `MMBIR-like` diff = `+0.034` (95% CI `[-0.0192, 0.0857]`, `p = 2.29e-01`); `alt-EJ/TMEJ` diff = `-0.052` (95% CI `[-0.1218, 0.0218]`, `p = 1.67e-01`)

## 5. `TINS` Real-Genome Shifted-Window Null Calibration & Oracle-Fail Check (Non-Tandem `INS >= 3 bp`, Wilson 95% CIs)

| Group / Mask | N obs / null | Unif `>=1.5` obs / null | Dinuc `>=1.5` obs (95% CI) / null (95% CI) | Dinuc `>=2.0` obs / null (Ratio) | Snap-back `>=1.5` obs / null |
|---|---:|---:|---:|---:|---:|
| `ALL__strict_m50_nonrmsk` | 168 / 159 | 25.6% / 4.4% | **18.45%** [13.32, 25.0] / 1.26% [0.35, 4.47] | **16.07%** / 1.26% (12.78x) | 8.93% / 0.63% |
| `ALL__nuisance_or_rmsk` | 620 / 615 | 29.68% / 4.55% | **23.23%** [20.07, 26.71] / 3.58% [2.37, 5.36] | **20.32%** / 2.28% (8.93x) | 11.61% / 1.3% |
| `ecDNA__strict_m50_nonrmsk` | 21 / 20 | 14.29% / 10.0% | **14.29%** [4.98, 34.64] / 0.0% [0.0, 16.11] | **4.76%** / 0.0% (inf) | 4.76% / 0.0% |
| `BFB__strict_m50_nonrmsk` | 16 / 14 | 37.5% / 0.0% | **12.5%** [3.5, 36.02] / 0.0% [0.0, 21.53] | **12.5%** / 0.0% (inf) | 6.25% / 0.0% |
| `Complex-non-cyclic__strict_m50_nonrmsk` | 18 / 18 | 16.67% / 5.56% | **5.56%** [0.99, 25.76] / 5.56% [0.99, 25.76] | **0.0%** / 5.56% (0.0x) | 0.0% / 5.56% |
| `Linear__strict_m50_nonrmsk` | 6 / 5 | 16.67% / 20.0% | **16.67%** [3.01, 56.35] / 0.0% [0.0, 43.45] | **16.67%** / 0.0% (inf) | 0.0% / 0.0% |
| `FAN__strict_m50_nonrmsk` | 64 / 63 | 25.0% / 3.17% | **18.75%** [11.06, 29.97] / 0.0% [0.0, 5.75] | **18.75%** / 0.0% (inf) | 12.5% / 0.0% |
