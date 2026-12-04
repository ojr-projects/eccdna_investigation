# Option B (Exp 1) — Direct Intra-Amplicon Distant-Template MMBIR (`HMF DEV` Only)

- **Tested:** `1,096` non-tandem, non-local (`tins_local < 1.5`) insertions `>= 12 bp` across `416` `DEV` patients (`total_bp_own == total_bp_decoy` exact equal-length non-overlapping shifted decoys).
- **OWN vs DECOY Searchable-Space Parity (junction-weighted across `530` amplicons):** non-N `99.65%` vs `99.99%` | GC `42.10%` vs `41.48%` | `M50==1.0` `84.99%` vs `86.22%` | **Strict `M50==1.0 & non-RM` `47.48%` vs `47.77%` (ratio `0.9938x`)**
- **Overall Pre-Registered Verdict (`Holm m = 2`):** `PASS`
  - **`OB-P1` (All `dist > 100 bp`, strict `M50==1.0` non-RepeatMasker hit `S_dinuc >= 2.0`):** Own **`9.4%`** (`103`) vs Decoy **`1.73%`** (`19`), ratio **`5.42x`**, `Δ = +7.66%` (Pt Boot 95% CI `[5.61, 9.9]%`, **`Holm p = 0.0009995`**; patient-weighted paired Wilcoxon `p = 3.7091e-10`) -> `PASS`
  - **`OB-P2` (Long-range `dist > 10 kb` or inter-chromosomal on same amplicon vs decoy):** Own **`6.84%`** (`75`) vs Decoy **`1.73%`** (`19`), ratio **`3.95x`**, `Δ = +5.11%` (Pt Boot 95% CI `[3.34, 7.11]%`, **`Holm p = 0.0009995`**; patient-weighted paired Wilcoxon `p = 8.5005e-06`) -> `PASS`
- **Distance bins (`OB-P1` strict hits):** `{'gt_100kb_same_chrom': 47, '1kb_to_10kb': 5, 'inter_chrom_on_amplicon': 16, '10kb_to_100kb': 12, '101bp_to_1kb': 23}` | **Strands:** `{'direct': 52, 'inverted': 51}`

| Group | N | Unmasked `>=2.0` Own / Decoy (Oracle-Fail) | Strict-Hit `>=2.0` Own (95% CI) / Decoy (95% CI) | Strict Ratio |
|---|---:|---:|---:|---:|
| `ALL__any` | 1,096 | 31.02% / 17.79% | **9.4%** [7.81, 11.27] / 1.73% [1.11, 2.69] | **5.42x** |
| `ALL__strict_brk` | 257 | 34.24% / 20.23% | **12.84%** [9.29, 17.48] / 3.11% [1.59, 6.02] | **4.12x** |
| `ALL__nuisance_brk` | 839 | 30.04% / 17.04% | **8.34%** [6.66, 10.41] / 1.31% [0.73, 2.33] | **6.36x** |
| `ecDNA__any` | 156 | 33.97% / 15.38% | **12.82%** [8.45, 18.97] / 3.85% [1.77, 8.14] | **3.33x** |
| `BFB__any` | 46 | 47.83% / 23.91% | **21.74%** [12.26, 35.57] / 0.0% [0.0, 7.71] | **inf** |
| `Complex-non-cyclic__any` | 108 | 34.26% / 12.96% | **12.04%** [7.17, 19.51] / 2.78% [0.95, 7.85] | **4.33x** |
| `Linear__any` | 26 | 23.08% / 11.54% | **7.69%** [2.14, 24.14] / 0.0% [0.0, 12.87] | **inf** |
| `FAN__any` | 466 | 28.33% / 20.39% | **7.51%** [5.45, 10.27] / 1.72% [0.87, 3.35] | **4.38x** |
