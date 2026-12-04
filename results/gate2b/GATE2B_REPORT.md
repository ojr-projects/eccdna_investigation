# Gate 2B Report — Amplicon SVs in `ecDNA`-Classified Amplicons vs. `BFB` / `Complex` / `Linear` / `FAN` (`HMF AmpliconRepository`, `DEV` Only)

- **Split:** `DEV_ONLY` (`4663` amplicons across `1,314` `DEV` patients [`1,051` with exact junctions], `23,329` assembly-exact `hg19` junctions; skipped `3211` other-split files and `15,250` imprecise calls)
- **Scope & Component Notes (B5/B6/W11/W18/W19):** Junctions are all exact SVs within each amplicon class (not specifically circularisation junctions). `pi_bio[alt-EJ/TMEJ]` reflects MH-mediated/alt-EJ (TMEJ-compatible) joining (anchored to `POLQ_KO` floor `~0.66` vs `≈ 0.05–0.09` chance null depending on regime), while Polθ-specific evidence is reported separately via `TINS>=1.5` and `Snapback`. `MMBIR-like` denotes long non-locally-templated insertions. Pooled CIs are **patient-clustered bootstrap 95% CIs (`B = 1,000`)**; primary contrasts use **fixed-uniform-prior (1/5) junction-weighted posterior means (no per-patient Dirichlet shrinkage)** (`B = 2,000` patient-cluster bootstrap) alongside patient-weighted MWU sensitivity, `n`-matched bands, and paired Wilcoxon tests. Pooled `ecDNA vs BFB` `alt-EJ/TMEJ` is compositional (driven by `63%` foldbacks in `BFB`) and non-mechanistic; topology-controlled `MMBIR-like` contrasts carry the mechanistic claim.

## 1. Pooled 5-Component Repair-Pathway Spectrum by Amplicon Class (Patient-Clustered Bootstrap 95% CIs)

| Amplicon Class | N jxns (N pts) | `cNHEJ` | `alt-EJ/TMEJ` (Pt Boot 95% CI) | `SSA` | `MMBIR-like` | `Art` | Blunt `m=0` | `MH 2-5` | `INS>=3` | Polθ `TINS>=1.5` | `Snapback` | `3mer` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ecDNA` | 2,094 (362) | **0.241** | **0.551** [0.537–0.565] | 0.051 | 0.156 | 0.003 | 16.0% | 39.3% | 19.4% | 4.54% | 2.80% | 0.6267 |
| `BFB` | 1,906 (360) | **0.109** | **0.803** [0.791–0.817] | 0.068 | 0.021 | 0.005 | 9.7% | 54.6% | 13.1% | 4.08% | 2.17% | 0.6305 |
| `Complex-non-cyclic` | 1,987 (391) | **0.253** | **0.542** [0.526–0.557] | 0.097 | 0.108 | 0.018 | 15.7% | 39.2% | 13.7% | 2.58% | 1.29% | 0.6292 |
| `Linear` | 861 (386) | **0.166** | **0.632** [0.607–0.658] | 0.159 | 0.043 | 0.010 | 13.4% | 44.2% | 11.8% | 2.80% | 1.08% | 0.6296 |
| `FAN` | 11,230 (191) | **0.378** | **0.520** [0.513–0.527] | 0.031 | 0.072 | 0.007 | 21.3% | 37.2% | 11.6% | 2.99% | 1.65% | 0.6297 |

## 2. Fixed-Uniform-Prior Patient-Clustered Contrasts (Exploratory; BH Over 16 Class × Pathway Contrasts + `n`-Matched Sensitivity + Paired Check)

| Contrast | N disj pts (`paired>=5`) | `alt-EJ/TMEJ` diff (Pt Boot `q` / `n[11-25] p`) | `cNHEJ` diff (Pt Boot `q`) | `MMBIR-like` diff (Pt Boot `q` / `n[11-25] p`) | `SSA` diff (Pt Boot `q` / `n[11-25] p`) |
|---|---|---|---|---|---|
| `ecDNA` vs `BFB` | 260 vs 258 (`17`) | `-0.057` (`q=8.88e-04`; n11-25 `p=9.04e-06`; pair `p=2.90e-04`) | `+0.048` (`q=8.88e-04`; pair `p=2.32e-02`) | `+0.036` (`q=3.20e-03`; n11-25 `p=1.27e-03`; pair `p=1.20e-01`) | `-0.026` (`q=1.31e-02`; n11-25 `p=1.82e-01`; pair `p=1.79e-01`) |
| `ecDNA` vs `Linear` | 234 vs 258 (`7`) | `+0.020` (`q=2.63e-01`; pair `p=9.38e-01`) | `+0.016` (`q=3.71e-01`; pair `p=4.69e-01`) | `+0.067` (`q=8.88e-04`; pair `p=9.38e-02`) | `-0.103` (`q=8.88e-04`; pair `p=1.56e-02`) |
| `ecDNA` vs `Complex-non-cyclic` | 243 vs 272 (`29`) | `+0.029` (`q=1.60e-02`; n11-25 `p=6.53e-01`; pair `p=5.50e-01`) | `-0.033` (`q=2.09e-02`; pair `p=3.93e-01`) | `+0.044` (`q=8.88e-04`; n11-25 `p=8.50e-02`; pair `p=8.15e-01`) | `-0.040` (`q=8.88e-04`; n11-25 `p=2.94e-02`; pair `p=4.91e-02`) |
| `ecDNA` vs `FAN` | 327 vs 156 (`14`) | `+0.005` (`q=4.62e-01`; n11-25 `p=9.31e-01`; pair `p=2.96e-01`) | `-0.085` (`q=8.88e-04`; pair `p=7.15e-01`) | `+0.051` (`q=8.88e-04`; n11-25 `p=6.47e-02`; pair `p=4.19e-02`) | `+0.029` (`q=8.88e-04`; n11-25 `p=9.50e-01`; pair `p=5.02e-01`) |

## 3. `ecDNA` Stratified by Biogenesis Context (`ecDNA_context_calls.tsv`, Patient-Clustered 95% CIs)

| `ecDNA` Biogenesis Context | N jxns (N pts) | `cNHEJ` | `alt-EJ/TMEJ` (Pt Boot 95% CI) | `SSA` | `MMBIR-like` | `Art` |
|---|---:|---:|---:|---:|---:|---:|
| `Heavily rearranged unichromosomal` | 647 (73) | 0.234 | **0.496** [0.469–0.524] | 0.033 | 0.236 | 0.001 |
| `Simple circular simple background` | 513 (169) | 0.225 | **0.618** [0.592–0.647] | 0.070 | 0.087 | 0.011 |
| `Heavily rearranged multichromosomal` | 303 (23) | 0.288 | **0.468** [0.435–0.505] | 0.043 | 0.201 | 0.002 |
| `Mixed_multi_ecDNA` | 217 (26) | 0.218 | **0.607** [0.578–0.650] | 0.067 | 0.108 | 0.009 |
| `Simple circular complex background` | 213 (59) | 0.289 | **0.533** [0.489–0.579] | 0.086 | 0.091 | 0.003 |
| `Unknown` | 115 (38) | 0.274 | **0.623** [0.569–0.684] | 0.039 | 0.063 | 0.014 |
| `BFB-like` | 52 (7) | 0.124 | **0.670** [0.621–0.773] | 0.060 | 0.146 | 0.011 |
| `Two-foldback` | 34 (14) | 0.108 | **0.656** [0.622–0.786] | 0.028 | 0.208 | 0.057 |

## 4. `SV`-Type Stratified Controls (Patient-Clustered Bootstrap CIs & Disjoint Patient-Clustered Tests)

| Class × SV Type | N jxns (N pts) | `alt-EJ/TMEJ` (Pt 95% CI) | `cNHEJ` | `SSA` | `MMBIR-like` (Pt 95% CI) |
|---|---:|---:|---:|---:|---:|
| `ecDNA__deletion-like` | 542 (231) | **0.443** [0.4119, 0.4723] | 0.246 | 0.157 | **0.154** [0.1341, 0.1761] |
| `ecDNA__duplication-like` | 557 (280) | **0.550** [0.5244, 0.5796] | 0.274 | 0.015 | **0.161** [0.1408, 0.1796] |
| `ecDNA__foldback` | 308 (154) | **0.812** [0.7894, 0.8402] | 0.078 | 0.037 | **0.072** [0.0568, 0.0842] |
| `ecDNA__inversion` | 524 (193) | **0.505** [0.4767, 0.5321] | 0.286 | 0.011 | **0.198** [0.1711, 0.2239] |
| `ecDNA__interchromosomal` | 163 (52) | **0.547** [0.5033, 0.5946] | 0.289 | 0.003 | **0.162** [0.1223, 0.2039] |
| `BFB__deletion-like` | 396 (207) | **0.520** [0.4795, 0.5651] | 0.197 | 0.275 | **0.009** [0.0053, 0.01] |
| `BFB__duplication-like` | 99 (83) | **0.726** [0.6758, 0.7924] | 0.157 | 0.058 | **0.058** [0.0342, 0.08] |
| `BFB__foldback` | 1,200 (340) | **0.916** [0.9083, 0.9248] | 0.045 | 0.016 | **0.023** [0.0201, 0.0259] |
| `BFB__inversion` | 171 (109) | **0.591** [0.5448, 0.6433] | 0.338 | 0.009 | **0.061** [0.0407, 0.0795] |
| `BFB__interchromosomal` | 40 (21) | **0.575** [0.5112, 0.6617] | 0.290 | 0.012 | **0.123** [0.0743, 0.1724] |
| `Complex-non-cyclic__deletion-like` | 699 (293) | **0.493** [0.4656, 0.5209] | 0.233 | 0.213 | **0.061** [0.0518, 0.0712] |
| `Complex-non-cyclic__duplication-like` | 284 (174) | **0.562** [0.5271, 0.6017] | 0.310 | 0.015 | **0.114** [0.0914, 0.1332] |
| `Complex-non-cyclic__foldback` | 267 (169) | **0.694** [0.6573, 0.7346] | 0.075 | 0.063 | **0.168** [0.141, 0.1942] |
| `Complex-non-cyclic__inversion` | 444 (204) | **0.502** [0.4742, 0.5316] | 0.410 | 0.006 | **0.082** [0.0668, 0.0985] |
| `Complex-non-cyclic__interchromosomal` | 293 (147) | **0.491** [0.453, 0.5297] | 0.217 | 0.085 | **0.206** [0.1731, 0.2397] |
| `Linear__deletion-like` | 406 (260) | **0.504** [0.473, 0.5407] | 0.143 | 0.289 | **0.065** [0.0522, 0.0775] |
| `Linear__duplication-like` | 206 (120) | **0.777** [0.7424, 0.8197] | 0.137 | 0.065 | **0.021** [0.0121, 0.0275] |
| `Linear__foldback` | 142 (111) | **0.799** [0.7666, 0.8441] | 0.115 | 0.029 | **0.057** [0.0394, 0.0731] |
| `Linear__inversion` | 76 (61) | **0.516** [0.4447, 0.6011] | 0.460 | 0.007 | **0.016** [0.0079, 0.0129] |

**Patient-clustered `ecDNA` vs `BFB` within identical SV topologies (zero-shrinkage `MMBIR-like` & `alt-EJ/TMEJ`):**
- `deletion-like` (`187` vs `163` disj pts): `MMBIR-like` diff = `+0.096` (95% CI `[0.0603, 0.1293]`, `p = 5.00e-04`); `alt-EJ/TMEJ` diff = `+0.014` (95% CI `[-0.0325, 0.0569]`, `p = 5.81e-01`)
- `duplication-like` (`266` vs `69` disj pts): `MMBIR-like` diff = `+0.052` (95% CI `[0.0019, 0.0971]`, `p = 4.50e-02`); `alt-EJ/TMEJ` diff = `-0.043` (95% CI `[-0.1062, 0.025]`, `p = 2.06e-01`)
- `foldback` (`94` vs `280` disj pts): `MMBIR-like` diff = `-0.005` (95% CI `[-0.0374, 0.0258]`, `p = 7.65e-01`); `alt-EJ/TMEJ` diff = `-0.020` (95% CI `[-0.0608, 0.0195]`, `p = 3.29e-01`)
- `inversion` (`173` vs `89` disj pts): `MMBIR-like` diff = `+0.071` (95% CI `[0.0207, 0.1154]`, `p = 3.00e-03`); `alt-EJ/TMEJ` diff = `-0.003` (95% CI `[-0.0565, 0.0502]`, `p = 9.02e-01`)

## 5. `TINS` Real-Genome Shifted-Window Null Calibration & Oracle-Fail Check (Non-Tandem `INS >= 3 bp`, Wilson 95% CIs)

| Group / Mask | N obs / null | Unif `>=1.5` obs / null | Dinuc `>=1.5` obs (95% CI) / null (95% CI) | Dinuc `>=2.0` obs / null (Ratio) | Snap-back `>=1.5` obs / null |
|---|---:|---:|---:|---:|---:|
| `ALL__strict_m50_nonrmsk` | 692 / 657 | 28.03% / 3.04% | **21.1%** [18.22, 24.29] / 1.37% [0.72, 2.58] | **17.92%** / 0.3% (58.86x) | 12.28% / 0.46% |
| `ALL__nuisance_or_rmsk` | 2,390 / 2,367 | 28.66% / 5.53% | **24.18%** [22.51, 25.94] / 4.06% [3.33, 4.93] | **19.08%** / 2.62% (7.28x) | 12.22% / 1.86% |
| `ecDNA__strict_m50_nonrmsk` | 92 / 90 | 34.78% / 3.33% | **23.91%** [16.36, 33.56] / 1.11% [0.2, 6.03] | **23.91%** / 0.0% (inf) | 14.13% / 0.0% |
| `BFB__strict_m50_nonrmsk` | 58 / 57 | 56.9% / 1.75% | **36.21%** [25.05, 49.07] / 0.0% [0.0, 6.31] | **27.59%** / 0.0% (inf) | 20.69% / 0.0% |
| `Complex-non-cyclic__strict_m50_nonrmsk` | 60 / 57 | 25.0% / 1.75% | **15.0%** [8.1, 26.11] / 1.75% [0.31, 9.29] | **13.33%** / 1.75% (7.6x) | 10.0% / 0.0% |
| `Linear__strict_m50_nonrmsk` | 15 / 14 | 20.0% / 7.14% | **13.33%** [3.74, 37.88] / 0.0% [0.0, 21.53] | **13.33%** / 0.0% (inf) | 0.0% / 0.0% |
| `FAN__strict_m50_nonrmsk` | 292 / 278 | 22.26% / 2.88% | **18.15%** [14.15, 22.98] / 1.44% [0.56, 3.64] | **14.38%** / 0.36% (39.99x) | 10.62% / 0.72% |
