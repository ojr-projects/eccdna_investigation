# Confirmatory Results Handoff — Option B (`Family 4`) Single-Shot `HMF VAULT_FINAL` (`PASS`)

- **Date:** 2026-12-04
- **Unseal Commit:** `809e3d4` (`v0.6.0-unseal`, automatically cleared under `AUDIT 4` Steers `32–34` in [`docs/audit/AUDIT_LOG.md`](AUDIT_LOG.md))
- **Pre-Registration:** [`docs/PREREG_OPTIONB_HMF_VAULT_FINAL.md`](../PREREG_OPTIONB_HMF_VAULT_FINAL.md)
- **Frozen Script (Zero Code Changes Since `edc1faf`):** [`scripts/optionb_amplicon_mmbir_dev.py`](../../scripts/optionb_amplicon_mmbir_dev.py)
- **Unedited `VAULT_FINAL` Artifacts:**
  - `results/optionb_mmbir/OPTIONB_MMBIR_REPORT_VAULT_FINAL.md`
  - `results/optionb_mmbir/optionb_mmbir_summary_vault_final.json`
  - `results/optionb_mmbir/optionb_amplicon_mmbir_vault_final.tsv`

---

## 1. Execution & Reproducibility Verification (`AUDIT 4` Steer 34)

- **Steer 34(i)-(ii):** Unseal commit `809e3d4` touched only `src/juncmech/splits.py` (removing `("hmf_amplicon", "VAULT_FINAL")`), `tests/test_core_invariants.py`, `docs/PREREG_OPTIONB_HMF_VAULT_FINAL.md`, `LAB_NOTEBOOK.md`, and `AUDIT_STATE.md`. Zero edits to `scripts/optionb_amplicon_mmbir_dev.py`, `splits/*`, or any other `src/juncmech/*` file. All `23/23` unit tests pass.
- **Steer 34(iii):** Re-running `--split DEV` at `809e3d4` produced a **0-byte diff** (`DEV_BYTE_IDENTICAL_OK`) against committed `results/optionb_mmbir/*_dev*`.
- **Steer 34(iv):** `python -u scripts/optionb_amplicon_mmbir_dev.py --split VAULT_FINAL` was executed **exactly once** on the `439` virgin `HMF VAULT_FINAL` patients, and all three output files are committed unedited.

---

## 2. Primary Confirmatory Results (`DEV` → `HMF VAULT_FINAL` Trajectory)

- **Realized `HMF VAULT_FINAL` Sample:** `439` total patients → `149` patients with eligible non-tandem, non-local (`tins_local < 1.5`) insertions `>= 12 bp` (`310` tested junctions across `194` unique amplicons; `427` raw insertions `>= 12 bp` across `246` amplicons before local-TINS/tandem filtering).
- **Overall Pre-Registered Family 4 Verdict (`Holm m = 2`, `FWER α = 0.05`):** **`PASS`** (both `OB-P1` and `OB-P2` passed).
- **Manual §5.4 Non-Pass Label:** `N/A` (neither primary endpoint failed).

| Endpoint | Split | `N` Jxn / Pts | Own Strict (`>= 2.0`) | Decoy Strict (`>= 2.0`) | Ratio | `Δ` (Pt Boot 95% CI) | `Holm p` (`m = 2`) | Pt-Weighted `Δ` / Wilcoxon `p` | Concordant? | Verdict |
|---|---|---:|---:|---:|---:|---:|---:|---:|---|---|
| **`OB-P1`** (Non-local `> 100 bp`) | `DEV` | `1,096 / 416` | `9.40%` (`103`) | `1.73%` (`19`) | `5.42×` | `+7.66%` `[5.61, 9.90]%` | `≤ 0.001` | `+7.71%` / `3.71e-10` | `True` | `PASS` |
| **`OB-P1`** (Non-local `> 100 bp`) | **`VAULT_FINAL`** | **`310 / 149`** | **`6.45%` (`20`)** | **`1.29%` (`4`)** | **`5.00×`** | **`+5.16%` `[2.69, 7.79]%`** | **`≤ 0.001`** | **`+6.70%` / `3.84e-04`** | **`True`** | **`PASS`** |
| **`OB-P2`** (`> 10 kb` or inter-chr) | `DEV` | `1,096 / 416` | `6.84%` (`75`) | `1.73%` (`19`) | `3.95×` | `+5.11%` `[3.34, 7.11]%` | `≤ 0.001` | `+4.31%` / `8.50e-06` | `True` | `PASS` |
| **`OB-P2`** (`> 10 kb` or inter-chr) | **`VAULT_FINAL`** | **`310 / 149`** | **`4.52%` (`14`)** | **`1.29%` (`4`)** | **`3.50×`** | **`+3.23%` `[0.98, 5.54]%`** | **`0.0025`** | **`+3.91%` / `0.00688`** | **`True`** | **`PASS`** |

*(Bootstrap p-values at the `B = 2,000` floor are reported as bounds `≤ 0.001` after Holm adjustment per Steer 28; `OB-P2` on `VAULT_FINAL` is exact `p = 0.0024988`.)*

---

## 3. Mandatory Steer 34 Diagnostics (`HMF VAULT_FINAL`)

1. **OWN vs. DECOY Searchable-Space Parity:**
   - **Junction-weighted (`194` amplicons, `1,095,801,608 bp` own == decoy):** non-N `99.30%` vs `99.99%` | GC `42.50%` vs `41.26%` | `M50==1.0` `82.79%` vs `84.41%` | **Strict `M50==1.0 & non-RM` `46.96%` vs `46.77%` (ratio `1.004×`)**.
   - **Unique amplicons (`627,473,597 bp` own == decoy):** Strict `M50==1.0 & non-RM` `46.83%` vs `46.34%` (ratio **`1.0106×`**).
   - Both parity ratios are well below the pre-registered `1.15×` adjustment threshold (no parity adjustment triggered).
2. **Oracle-Fail Check (Unmasked vs. Strict `>= 2.0`):**
   - Unmasked (`M50` & RepeatMasker ignored): Own **`26.77%`** vs Decoy **`16.45%`**.
   - Strict (`M50==1.0 & non-RM`): Own **`6.45%`** vs Decoy **`1.29%`**.
   - Omitting mappability/repeat masking inflates the decoy false-positive rate **`12.8×`** (`1.29% → 16.45%`).
3. **Wilcoxon Discordance Flags:**
   - `OB-P1`: `patient_weighted_concordant = True` (`mean_diff = +6.70%`, `Wilcoxon p = 3.84e-04`) — **no discordance**.
   - `OB-P2`: `patient_weighted_concordant = True` (`mean_diff = +3.91%`, `Wilcoxon p = 0.00688`) — **no discordance**.
4. **Distance Bins (`20` `OB-P1` strict hits on `VAULT_FINAL`):**
   - `101 bp–1 kb`: `4`
   - `1 kb–10 kb`: `2`
   - `10 kb–100 kb`: `4`
   - `> 100 kb` (same chrom): `8`
   - `inter-chromosomal` (co-amplified segment on same amplicon): `2`
   - *(Descriptive strand counts: `12` direct / `8` inverted; descriptive breakend split: `ALL__strict_brk` `15.62%` vs `3.12%` [`5.0×`], `ALL__nuisance_brk` `4.07%` vs `0.81%` [`5.0×`].)*

---

## 4. Licensed Claim Boundary & Remaining Governance Notes (Steer 32 & Steer 31)

- **Licensed Claim (Verbatim per Steer 32):**
  > *"Non-tandem, non-local (> 100 bp; and > 10 kb or inter-chromosomal) insertions ≥ 12 bp at HMF focal-amplicon junctions match unique (`Umap k50 == 1`), non-repeat sequence elsewhere on the same amplicon more often than equal-length shifted-genome decoys on the same chromosomes."*
- **Explicitly NOT Licensed:**
  - **(a)** Attribution to `MMBIR`/`FoSTeS` over `NHEJ`/`alt-EJ` fragment capture, `Polθ` trans-templating, or unresolved short templated-insertion segments;
  - **(b)** Own-amplicon specificity vs. other amplified DNA (decoy is not copy-number-matched);
  - **(c)** Calling `OB-P1` hits "distant" (`4/20` on `VAULT_FINAL` and `23/103` on `DEV` lie in `101 bp–1 kb`; use "non-local");
  - **(d)** Interpreting strand counts (`12` direct / `8` inverted) as mechanistic evidence;
  - **(e)** Amplicon-class-specific (`ecDNA`/`BFB`/`FAN`) claims (descriptive only).
- **Vault & DAR Notice (Steer 31 & Steer 34):** With `HMF VAULT_FINAL` now executed, **no sealed HMF holdout remains**. `Steer 31` (`[BLOCKING — PRE-DAR]`) remains open: any future Hartwig DAR ingestion must still commit an ID crosswalk to prevent `DEV`/`VAULT_FINAL` patient leakage, and any future DAR-based confirmatory claim will require a new, independent holdout cohort.
