# Option B (Experiment 1) — Direct Intra-Amplicon Distant-Template MMBIR Discovery (`HMF DEV` Only)

- **Tested junctions:** `1,096` non-tandem, non-local (`tins_local < 1.5`) insertions `>= 12 bp` across `HMF DEV` (`HMF VAULT_FINAL` strictly sealed).
- **Verified strict-template (`M50==1.0` & non-RepeatMasker) distant hits (`S_dinuc >= 2.0`, `dist > 100 bp`):** `103` | Distance bins: `{'gt_100kb_same_chrom': 47, '1kb_to_10kb': 5, 'inter_chrom_on_amplicon': 16, '10kb_to_100kb': 12, '101bp_to_1kb': 23}` | Strands: `{'direct': 52, 'inverted': 51}`

| Group | N | Own `>=1.5` / Decoy `>=1.5` (Ratio) | Own `>=2.0` / Decoy `>=2.0` (Ratio) | Strict-Hit `>=2.0` Own / Decoy (Ratio) |
|---|---:|---:|---:|---:|
| `ALL__any` | 1,096 | 35.22% / 21.17% (1.66x) | **31.02%** / 18.07% (1.72x) | **9.4%** / 1.92% (4.9x) |
| `ALL__strict_brk` | 257 | 41.25% / 24.9% (1.66x) | **34.24%** / 21.4% (1.6x) | **12.84%** / 3.11% (4.12x) |
| `ALL__nuisance_brk` | 839 | 33.37% / 20.02% (1.67x) | **30.04%** / 17.04% (1.76x) | **8.34%** / 1.55% (5.38x) |
| `ecDNA__any` | 156 | 35.9% / 19.23% (1.87x) | **33.97%** / 15.38% (2.21x) | **12.82%** / 3.85% (3.33x) |
| `BFB__any` | 46 | 50.0% / 26.09% (1.92x) | **47.83%** / 26.09% (1.83x) | **21.74%** / 2.17% (10.0x) |
| `Complex-non-cyclic__any` | 108 | 38.89% / 12.96% (3.0x) | **34.26%** / 12.04% (2.85x) | **12.04%** / 1.85% (6.5x) |
| `Linear__any` | 26 | 26.92% / 15.38% (1.75x) | **23.08%** / 15.38% (1.5x) | **7.69%** / 3.85% (2.0x) |
| `FAN__any` | 466 | 33.05% / 24.68% (1.34x) | **28.33%** / 21.03% (1.35x) | **7.51%** / 1.93% (3.89x) |
