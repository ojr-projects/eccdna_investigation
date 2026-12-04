# Pre-Registered Endpoint Evaluation — `DEV` Split

- **Overall Verdict:** `PASS (ALL 3 FAMILIES)`

## 1. Family 1 — Gate 1 (svCapture Within-Batch Technical Replication) — `PASS`
- Multiplicity: Holm-Bonferroni across m = 2 (FWER alpha = 0.05)
- `G1-P1`: `AUROC = 0.9325` vs `exact-MH 0.5665` (`Δ = 0.3661`, 95% CI `[0.1289, 0.6042]`, `Holm p = 0.0009995`) -> `PASS`
- `G1-P2`: `TINS` med active `0.0695` vs blocked `0.0153`, `POLQ_KO` med `0.0`, `Holm p = 0.00015948` -> `PASS`

## 2. Family 2 — Gate 2A (PCAWG Short-Read MAF Non-Inferiority to ID6 & Superiority vs Exact-MH) — `PASS`
- Multiplicity: Holm-Bonferroni across m = 2 (FWER alpha = 0.05)
- `G2A-P1`: `tmej_activity` (`0.9922`) vs `id6_count` (`0.9917`), `Δ = 0.0005`, 95% CI `[-0.0017, 0.0024]`, NI margin `-0.01`, `Holm p = 0.0009995` -> `PASS`
- `G2A-P2`: `pi_bio_TMEJ` (`0.9906`) vs `exact_mh2_frac_all` (`0.9264`), `Δ = 0.0642`, 95% CI `[0.041, 0.0906]`, `Holm p = 0.0009995` -> `PASS`
- *Secondary unpenalized LRTs (Steer 16):* over `log1p(n_jxn_all)`: `chi2=45.587, p=1.46e-11`; over `log1p(n_jxn)+log1p(id6)`: `chi2=5.812, p=0.01592`; over `histology + log1p(id6)`: `chi2=1.342, p=0.2467`.

## 3. Family 3 — Gate 2B (HMF AmpliconRepository Topology-Controlled MMBIR-like Contrasts) — `PASS`
- Multiplicity: BH-FDR across ONLY the m = 3 pre-registered Family 3 primaries (q < 0.05)
- `G2B-P1` (`ecDNA_vs_BFB__deletion-like::MMBIR_like`, `187` vs `163` disj pts): junction-weighted diff = `+0.0957` (95% CI `[0.0603, 0.1293]`, `BH q = 0.0014994`); patient-weighted diff = `+0.0857` (`MWU p = 2.31e-04`) -> `PASS (concordant junction- & patient-weighted)`
- `G2B-P2` (`ecDNA_vs_BFB__inversion::MMBIR_like`, `173` vs `89` disj pts): junction-weighted diff = `+0.0711` (95% CI `[0.0207, 0.1154]`, `BH q = 0.003`); patient-weighted diff = `+0.0375` (`MWU p = 1.57e-02`) -> `PASS (concordant junction- & patient-weighted)`
- `G2B-P3` (`ecDNA_vs_Linear__deletion-like::MMBIR_like`, `177` vs `206` disj pts): junction-weighted diff = `+0.0607` (95% CI `[0.0253, 0.0951]`, `BH q = 0.0015`); patient-weighted diff = `+0.0358` (`MWU p = 2.38e-02`) -> `PASS (concordant junction- & patient-weighted)`
