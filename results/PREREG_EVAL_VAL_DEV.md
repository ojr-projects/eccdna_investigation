# Pre-Registered Endpoint Evaluation — `VAL_DEV` Split

- **Overall Verdict:** `PARTIAL / FAIL`

## 1. Family 1 — Gate 1 (svCapture Within-Batch Technical Replication) — `PASS`
- Multiplicity: Holm-Bonferroni across m = 2 (FWER alpha = 0.05)
- `G1-P1`: `AUROC = 0.9429` vs `exact-MH 0.5857` (`Δ = 0.3571`, 95% CI `[0.0286, 0.6857]`, `Holm p = 0.03998`) -> `PASS`
- `G1-P2`: `TINS` med active `0.0595` vs blocked `0.0192`, `POLQ_KO` med `0.0`, `Holm p = 0.03998` -> `PASS`

## 2. Family 2 — Gate 2A (PCAWG Short-Read MAF Non-Inferiority to ID6 & Superiority vs Exact-MH) — `PASS`
- Multiplicity: Holm-Bonferroni across m = 2 (FWER alpha = 0.05)
- `G2A-P1`: `tmej_activity` (`0.9847`) vs `id6_count` (`0.9842`), `Δ = 0.0005`, 95% CI `[-0.0059, 0.0069]`, NI margin `-0.01`, `Holm p = 0.0014993` -> `PASS`
- `G2A-P2`: `pi_bio_TMEJ` (`0.979`) vs `exact_mh2_frac_all` (`0.8918`), `Δ = 0.0873`, 95% CI `[0.05, 0.1304]`, `Holm p = 0.0009995` -> `PASS`
- *Secondary unpenalized LRTs (Steer 16):* over `log1p(n_jxn_all)`: `chi2=16.853, p=4.038e-05`; over `log1p(n_jxn)+log1p(id6)`: `chi2=0.49, p=0.4839`; over `histology + log1p(id6)`: `chi2=1.048, p=0.306`.

## 3. Family 3 — Gate 2B (HMF AmpliconRepository Topology-Controlled MMBIR-like Contrasts) — `FAIL`
- Multiplicity: BH-FDR across ONLY the m = 3 pre-registered Family 3 primaries (q < 0.05)
- `G2B-P1` (`ecDNA_vs_BFB__deletion-like::MMBIR_like`, `68` vs `53` disj pts): junction-weighted diff = `-0.0126` (95% CI `[-0.0711, 0.0481]`, `BH q = 1.0`); patient-weighted diff = `+0.0083` (`MWU p = 6.68e-01`) -> `FAIL`
- `G2B-P2` (`ecDNA_vs_BFB__inversion::MMBIR_like`, `49` vs `30` disj pts): junction-weighted diff = `+0.0335` (95% CI `[-0.0192, 0.0857]`, `BH q = 0.3435`); patient-weighted diff = `+0.0092` (`MWU p = 8.52e-01`) -> `FAIL`
- `G2B-P3` (`ecDNA_vs_Linear__deletion-like::MMBIR_like`, `65` vs `71` disj pts): junction-weighted diff = `+0.0428` (95% CI `[-0.006, 0.0944]`, `BH q = 0.225`); patient-weighted diff = `+0.0585` (`MWU p = 1.06e-02`) -> `FAIL`
