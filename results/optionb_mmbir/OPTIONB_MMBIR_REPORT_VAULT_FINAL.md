# Option B (Exp 1) — Direct Intra-Amplicon Distant-Template MMBIR (`HMF VAULT_FINAL` Only)

- **Tested:** `310` non-tandem, non-local (`tins_local < 1.5`) insertions `>= 12 bp` across `149` `VAULT_FINAL` patients (`total_bp_own == total_bp_decoy` exact equal-length non-overlapping shifted decoys).
- **OWN vs DECOY Searchable-Space Parity (junction-weighted across `194` amplicons):** non-N `99.30%` vs `99.99%` | GC `42.50%` vs `41.26%` | `M50==1.0` `82.79%` vs `84.41%` | **Strict `M50==1.0 & non-RM` `46.96%` vs `46.77%` (ratio `1.004x`)**
- **Overall Pre-Registered Verdict (`Holm m = 2`):** `PASS`
  - **`OB-P1` (All `dist > 100 bp`, strict `M50==1.0` non-RepeatMasker hit `S_dinuc >= 2.0`):** Own **`6.45%`** (`20`) vs Decoy **`1.29%`** (`4`), ratio **`5.0x`**, `Δ = +5.16%` (Pt Boot 95% CI `[2.69, 7.79]%`, **`Holm p = 0.0009995`**; patient-weighted paired Wilcoxon `p = 0.00038402`) -> `PASS`
  - **`OB-P2` (Long-range `dist > 10 kb` or inter-chromosomal on same amplicon vs decoy):** Own **`4.52%`** (`14`) vs Decoy **`1.29%`** (`4`), ratio **`3.5x`**, `Δ = +3.23%` (Pt Boot 95% CI `[0.98, 5.54]%`, **`Holm p = 0.0024988`**; patient-weighted paired Wilcoxon `p = 0.0068794`) -> `PASS`
- **Distance bins (`OB-P1` strict hits):** `{'101bp_to_1kb': 4, 'inter_chrom_on_amplicon': 2, '1kb_to_10kb': 2, '10kb_to_100kb': 4, 'gt_100kb_same_chrom': 8}` | **Strands:** `{'direct': 12, 'inverted': 8}`

| Group | N | Unmasked `>=2.0` Own / Decoy (Oracle-Fail) | Strict-Hit `>=2.0` Own (95% CI) / Decoy (95% CI) | Strict Ratio |
|---|---:|---:|---:|---:|
| `ALL__any` | 310 | 26.77% / 16.45% | **6.45%** [4.21, 9.75] / 1.29% [0.5, 3.27] | **5.0x** |
| `ALL__strict_brk` | 64 | 34.38% / 18.75% | **15.62%** [8.71, 26.43] / 3.12% [0.86, 10.7] | **5.0x** |
| `ALL__nuisance_brk` | 246 | 24.8% / 15.85% | **4.07%** [2.22, 7.32] / 0.81% [0.22, 2.92] | **5.0x** |
| `ecDNA__any` | 47 | 31.91% / 19.15% | **10.64%** [4.63, 22.59] / 4.26% [1.17, 14.25] | **2.5x** |
| `BFB__any` | 24 | 50.0% / 25.0% | **12.5%** [4.34, 31.0] / 0.0% [0.0, 13.8] | **inf** |
| `Complex-non-cyclic__any` | 43 | 27.91% / 20.93% | **2.33%** [0.41, 12.06] / 0.0% [0.0, 8.2] | **inf** |
| `Linear__any` | 18 | 22.22% / 11.11% | **0.0%** [0.0, 17.59] / 0.0% [0.0, 17.59] | **inf** |
| `FAN__any` | 112 | 16.96% / 11.61% | **4.46%** [1.92, 10.03] / 0.0% [0.0, 3.32] | **inf** |
