# Gate 2B Report — Cancer `ecDNA` Closure vs. `BFB` / `Complex` / `Linear` Deconvolution (`HMF AmpliconRepository`, `DEV` Only)

- **Split:** `DEV_ONLY` (`4663` amplicons across `1,314` DEV patients [`1,051` with exact junctions], `23,329` assembly-exact `hg19` junctions; skipped `3211` non-DEV files and `15,250` imprecise calls)

## 1. Pooled 5-Component Repair-Pathway Spectrum by Amplicon Class (`HMF DEV`)

| Amplicon Class | N jxns (N samp) | `pi_bio[cNHEJ]` | `pi_bio[TMEJ]` (95% CI) | `pi_bio[SSA]` | `pi_bio[MMBIR]` | `pi_5[Art]` | Blunt `m=0` | `MH 2-5` | `INS>=3` | `TINS>=1.5` | `Snapback` | `3mer div` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ecDNA` | 2,094 (362) | **0.241** | **0.551** [0.530–0.572] | 0.051 | 0.156 | 0.003 | 16.0% | 39.3% | 19.4% | 4.54% | 2.80% | 0.6267 |
| `BFB` | 1,906 (360) | **0.109** | **0.803** [0.785–0.821] | 0.068 | 0.021 | 0.005 | 9.7% | 54.6% | 13.1% | 4.08% | 2.17% | 0.6305 |
| `Complex-non-cyclic` | 1,987 (391) | **0.253** | **0.542** [0.520–0.564] | 0.097 | 0.108 | 0.018 | 15.7% | 39.2% | 13.7% | 2.58% | 1.29% | 0.6292 |
| `Linear` | 861 (386) | **0.166** | **0.632** [0.600–0.664] | 0.159 | 0.043 | 0.010 | 13.4% | 44.2% | 11.8% | 2.80% | 1.08% | 0.6296 |
| `FAN` | 11,230 (191) | **0.378** | **0.520** [0.510–0.529] | 0.031 | 0.072 | 0.007 | 21.3% | 37.2% | 11.6% | 2.99% | 1.65% | 0.6297 |

## 2. Patient-Level Within-Cohort Contrasts (Strictly Disjoint Independent Patients + Paired Within-Patient Check, `>= 5` Exact Junctions)

| Contrast | N disjoint (`paired`) | `pi_bio[TMEJ]` (`ecDNA` vs other, `p`) | `pi_bio[cNHEJ]` (`ecDNA` vs other, `p`) | `pi_bio[MMBIR]` (`ecDNA` vs other, `p`) | `pi_bio[SSA]` (`ecDNA` vs other, `p`) |
|---|---|---|---|---|---|
| `ecDNA` vs `BFB` | 135 vs 134 (`17`) | 0.442 vs 0.550 (`p=1.37e-06; pair p=2.90e-04`) | 0.241 vs 0.184 (`p=1.71e-04; pair p=2.32e-02`) | 0.141 vs 0.110 (`p=3.95e-04; pair p=1.20e-01`) | 0.066 vs 0.076 (`p=1.43e-03; pair p=1.79e-01`) |
| `ecDNA` vs `Linear` | 145 vs 25 (`7`) | 0.442 vs 0.387 (`p=1.56e-01; pair p=9.38e-01`) | 0.250 vs 0.230 (`p=7.80e-01; pair p=4.69e-01`) | 0.144 vs 0.111 (`p=1.44e-01; pair p=9.38e-02`) | 0.066 vs 0.174 (`p=1.21e-05; pair p=1.56e-02`) |
| `ecDNA` vs `Complex-non-cyclic` | 123 vs 133 (`29`) | 0.448 vs 0.434 (`p=3.59e-01; pair p=5.50e-01`) | 0.241 vs 0.264 (`p=1.44e-01; pair p=3.93e-01`) | 0.150 vs 0.115 (`p=1.25e-02; pair p=8.15e-01`) | 0.065 vs 0.076 (`p=1.44e-03; pair p=4.91e-02`) |
| `ecDNA` vs `FAN` | 138 vs 172 (`14`) | 0.442 vs 0.487 (`p=2.45e-02; pair p=2.96e-01`) | 0.246 vs 0.374 (`p=3.26e-09; pair p=7.15e-01`) | 0.142 vs 0.061 (`p=9.76e-15; pair p=4.19e-02`) | 0.072 vs 0.039 (`p=4.28e-12; pair p=5.02e-01`) |

## 3. `ecDNA` Stratified by Biogenesis Context (`ecDNA_context_calls.tsv`, `DEV`)

| `ecDNA` Biogenesis Context | N jxns | `pi_bio[cNHEJ]` | `pi_bio[TMEJ]` (95% CI) | `pi_bio[SSA]` | `pi_bio[MMBIR]` | `pi_5[Art]` |
|---|---:|---:|---:|---:|---:|---:|
| `Heavily rearranged unichromosomal` | 647 | 0.234 | **0.496** [0.458–0.534] | 0.033 | 0.236 | 0.001 |
| `Simple circular simple background` | 513 | 0.225 | **0.618** [0.576–0.660] | 0.070 | 0.087 | 0.011 |
| `Heavily rearranged multichromosomal` | 303 | 0.288 | **0.468** [0.412–0.524] | 0.043 | 0.201 | 0.002 |
| `Mixed_multi_ecDNA` | 217 | 0.218 | **0.607** [0.542–0.671] | 0.067 | 0.108 | 0.009 |
| `Simple circular complex background` | 213 | 0.289 | **0.533** [0.467–0.600] | 0.086 | 0.091 | 0.003 |
| `Unknown` | 115 | 0.274 | **0.623** [0.533–0.709] | 0.039 | 0.063 | 0.014 |
| `BFB-like` | 52 | 0.124 | **0.670** [0.540–0.788] | 0.060 | 0.146 | 0.011 |
| `Two-foldback` | 34 | 0.108 | **0.656** [0.492–0.803] | 0.028 | 0.208 | 0.057 |

## 4. `SV`-Type Stratified Controls (Same Structural Topology Across Amplicon Classes, `DEV`)

| Class × SV Type | N jxns | `pi_bio[TMEJ]` | `pi_bio[cNHEJ]` | `pi_bio[SSA]` | `pi_bio[MMBIR]` |
|---|---:|---:|---:|---:|---:|
| `ecDNA__deletion-like` | 542 | **0.443** | 0.246 | 0.157 | 0.154 |
| `ecDNA__duplication-like` | 557 | **0.550** | 0.274 | 0.015 | 0.161 |
| `ecDNA__foldback` | 308 | **0.812** | 0.078 | 0.037 | 0.072 |
| `ecDNA__inversion` | 524 | **0.505** | 0.286 | 0.011 | 0.198 |
| `ecDNA__interchromosomal` | 163 | **0.547** | 0.289 | 0.003 | 0.162 |
| `BFB__deletion-like` | 396 | **0.520** | 0.197 | 0.275 | 0.009 |
| `BFB__duplication-like` | 99 | **0.726** | 0.157 | 0.058 | 0.058 |
| `BFB__foldback` | 1,200 | **0.916** | 0.045 | 0.016 | 0.023 |
| `BFB__inversion` | 171 | **0.591** | 0.338 | 0.009 | 0.061 |
| `BFB__interchromosomal` | 40 | **0.575** | 0.290 | 0.012 | 0.123 |
| `Complex-non-cyclic__deletion-like` | 699 | **0.493** | 0.233 | 0.213 | 0.061 |
| `Complex-non-cyclic__duplication-like` | 284 | **0.562** | 0.310 | 0.015 | 0.114 |
| `Complex-non-cyclic__foldback` | 267 | **0.694** | 0.075 | 0.063 | 0.168 |
| `Complex-non-cyclic__inversion` | 444 | **0.502** | 0.410 | 0.006 | 0.082 |
| `Complex-non-cyclic__interchromosomal` | 293 | **0.491** | 0.217 | 0.085 | 0.206 |
| `Linear__deletion-like` | 406 | **0.504** | 0.143 | 0.289 | 0.065 |
| `Linear__duplication-like` | 206 | **0.777** | 0.137 | 0.065 | 0.021 |
| `Linear__foldback` | 142 | **0.799** | 0.115 | 0.029 | 0.057 |
| `Linear__inversion` | 76 | **0.516** | 0.460 | 0.007 | 0.016 |

## 5. `TINS` Real-Genome Shifted-Window Null Calibration & Oracle-Fail Check (`HMF DEV` Non-Tandem `INS >= 3 bp`)

| Group / Mask | N obs | Unif `>=1.5` obs / null | Dinuc `>=1.5` obs / null | Dinuc `>=2.0` obs / null | Snap-back `>=1.5` obs / null |
|---|---:|---:|---:|---:|---:|
| `ALL__strict_m50_nonrmsk` | 692 | 28.03% / 3.04% | **21.1%** / 1.37% | **17.92%** / 0.3% | 12.28% / 0.46% |
| `ALL__nuisance_or_rmsk` | 2,390 | 28.66% / 5.53% | **24.18%** / 4.06% | **19.08%** / 2.62% | 12.22% / 1.86% |
| `ecDNA__strict_m50_nonrmsk` | 92 | 34.78% / 3.33% | **23.91%** / 1.11% | **23.91%** / 0.0% | 14.13% / 0.0% |
| `BFB__strict_m50_nonrmsk` | 58 | 56.9% / 1.75% | **36.21%** / 0.0% | **27.59%** / 0.0% | 20.69% / 0.0% |
| `Complex-non-cyclic__strict_m50_nonrmsk` | 60 | 25.0% / 1.75% | **15.0%** / 1.75% | **13.33%** / 1.75% | 10.0% / 0.0% |
| `Linear__strict_m50_nonrmsk` | 15 | 20.0% / 7.14% | **13.33%** / 0.0% | **13.33%** / 0.0% | 0.0% / 0.0% |
| `FAN__strict_m50_nonrmsk` | 292 | 22.26% / 2.88% | **18.15%** / 1.44% | **14.38%** / 0.36% | 10.62% / 0.72% |
