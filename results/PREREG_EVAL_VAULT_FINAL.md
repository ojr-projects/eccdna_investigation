# Pre-Registered Endpoint Evaluation — `VAULT_FINAL` Split (Families `1,2`)

- **Overall Verdict:** `PASS (ALL EVALUATED FAMILIES)`

## 1. Family 1 — Gate 1 (svCapture Within-Batch Technical Replication) — `PASS`
- Multiplicity: Holm-Bonferroni across m = 2 (FWER alpha = 0.05)
- Realised counts: `15` active vs `4` blocked
- `G1-P1`: `AUROC = 0.9167` vs `exact-MH 0.4667` (`Δ = 0.45`, 95% CI `[0.05, 0.8333]`, `Holm p = 0.027986`) -> `PASS`
- `G1-P2`: `TINS` med active `0.0682` vs blocked `0.0198`, `POLQ_KO` med `0.0016`, `Holm p = 0.027986` -> `PASS`

## 2. Family 2 — Gate 2A (PCAWG Short-Read MAF Non-Inferiority to ID6 & Superiority vs Exact-MH) — `PASS`
- Multiplicity: Holm-Bonferroni across m = 2 (FWER alpha = 0.05)
- `G2A-P1`: `tmej_activity` (`0.9843`) vs `id6_count` (`0.9825`), `Δ = 0.0018`, 95% CI `[-0.0036, 0.0073]`, NI margin `-0.01`, `Holm p = 0.0009995` -> `PASS`
- `G2A-P2`: `pi_bio_TMEJ` (`0.9741`) vs `exact_mh2_frac_all` (`0.9085`), `Δ = 0.0656`, 95% CI `[0.0279, 0.1101]`, `Holm p = 0.0009995` -> `PASS`
- *Secondary unpenalized LRTs & `id6_frac` NI:* over `log1p(n_jxn_all)`: `chi2=4.271, p=0.03877`; over `log1p(n_jxn)+log1p(id6)`: `chi2=0.015, p=0.9014`; over `histology + log1p(id6)`: `chi2=0.504, p=0.4777`; `pi_bio_TMEJ` NI vs `id6_frac` (`-0.01`): `Δ=-0.0044, p=0.12144`.
