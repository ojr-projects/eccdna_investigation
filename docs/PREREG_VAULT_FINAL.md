# Pre-Registered `VAULT_FINAL` Confirmatory Analysis Plan (`docs/PREREG_VAULT_FINAL.md`)

> **Governance (`AUDIT 2` Steers `23–26`):** Strictly scoped to **Families 1 & 2** (which passed `VAL_DEV` in `AUDIT 2`). **Family 3 (`Gate 2B`, HMF `AmpliconRepository`) is retired** and **`HMF VAULT_FINAL` (`439` patients) remains physically sealed** via per-cohort sealing in `src/juncmech/splits.py` (`SEALED_COHORT_SPLITS = {("hmf_amplicon", "VAULT_FINAL")}`) per O.J.R.'s director decision (Option 1). Zero exploratory `VAL_DEV` findings are promoted into `VAULT_FINAL` primaries (`Steer 25`).

---

## 1. Exact Frozen `VAULT_FINAL` Commands (Gate 2B Excluded)
Core model (`src/juncmech/{mixture,gapped_mh,tins}.py`) remains byte-identical to `86f215c`; `scripts/gate1_polq_benchmark.py` and `scripts/gate2a_pcawg_deconvolution.py` remain byte-identical to `ce2cb2d`.
1. `python scripts/gate1_polq_benchmark.py --split VAULT_FINAL` (`30` held-out `svCapture` samples; `splits/gate1_sample_splits.tsv`)
2. `python scripts/gate2a_pcawg_deconvolution.py --split VAULT_FINAL` (`516` held-out PCAWG donors; `splits/pcawg_donor_splits.tsv`)
3. `python scripts/evaluate_prereg_val_dev.py --split VAULT_FINAL --families 1,2`

---

## 2. Pre-Registered Primary Endpoints, Power & Claim Discipline

### Family 1 — Gate 1 (`svCapture`, `VAULT_FINAL` = **Within-Batch Technical Replication**)
- **Metadata & Power (`Steers 23 & 26`):** `VAULT_FINAL` contains `30` samples across `17` projects, **`17 / 17` overlapping with `DEV`** (explicitly within-batch technical replication, not batch/cell-line generalization). In `LOW_APH` prior to the frozen `n_junctions >= 20` filter, `VAULT_FINAL` contains `15` `POLQ`-active (`13 WT, 1 LIG4_KO, 1 NHEJi_NU7441`) and **`4` `POLQ`-blocked (`2 POLQ_KO, 2 POLQi_ART558, 0 NVB`)** samples (compare `VAL_DEV` realised `10` vs `7`, `Holm p = 0.040`). Because `n_blocked <= 4`, expected power is modest (binormal MWU vs `0.50` requires `AUROC ≈ 0.87` at `α=0.05` / `≈ 0.91` at `α=0.025` for 80% power; paired superiority power not analytically derived).
- **Primary Endpoints (`m = 2`, exact Holm-Bonferroni at FWER `α = 0.05`, `B = 2,000, seed = 42`):**
  1. **`G1-P1`:** Paired stratified bootstrap superiority `AUROC(pi_bio_TMEJ) - AUROC(baseline_exact_mh2_frac) > 0` (`Holm p < 0.05`) PLUS point `AUROC(pi_bio_TMEJ) >= 0.80`.
  2. **`G1-P2`:** One-sided MWU (`tins_ge15_frac`, `POLQ`-active > `POLQ`-blocked, `Holm p < 0.05`) PLUS `POLQ_KO` median `tins_ge15_frac <= 0.01`.
- **Licensed Claim if Passed:** Within-batch technical confirmation that `pi_bio_TMEJ` ranks `POLQ`-active above `POLQ`-blocked `svCapture` samples better than exact-MH and that `TINS` collapses in `POLQ_KO` (absolute `pi_bio_TMEJ` collapse toward zero remains failed).

### Family 2 — Gate 2A (`PCAWG` ICGC `VAULT_FINAL`, `516` Donors)
- **Expected Power:** With `~10–12` `BRCA_biallelic` vs `~340` no-TableS3-HRR-driver donors expected (matching `VAL_DEV`'s `12` vs `338`), expected power is `> 99%` for `G2A-P1` (`NI margin -0.01`) and `~99%` for `G2A-P2` (`vs exact-MH`).
- **Primary Endpoints (`m = 2`, exact Holm-Bonferroni at FWER `α = 0.05`, `B = 2,000, seed = 42`):**
  1. **`G2A-P1`:** Non-inferiority of `tmej_activity_score` vs `id6_count` at margin `-0.01` (`Holm p < 0.05`).
  2. **`G2A-P2`:** Superiority of `pi_bio_TMEJ` vs 1-line `baseline_del_mh2_frac_zero` (`Holm p < 0.05`, explicitly vs exact-MH only).
- **Licensed Claim if Passed:** Junction-based TMEJ activity matches `ID6` count (non-inferior within `0.01` AUROC) and beats 1-line exact-MH fraction; no claim of mechanistic superiority over `ID6` is licensed.

### Overall `AUDIT 3` Decision Rule
- **Overall PASS:** Both Family 1 and Family 2 pass their family-level Holm rules (`m = 2` each).
- **Non-Pass Interpretation:** Any non-passing family is mechanically labelled `CONTRADICTED` if primary `delta <= 0` (or `G2A-P1 <= -0.01` / 95% CI excludes `DEV` effect), else `NOT REPLICATED (INCONCLUSIVE)`.
