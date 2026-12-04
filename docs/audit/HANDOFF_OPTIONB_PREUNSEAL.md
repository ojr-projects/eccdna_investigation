# Audit Handoff — Option B (`Family 4`) Pre-Unseal Review (`v0.6.0` Frozen on `HMF DEV`; `HMF VAULT_FINAL` Sealed)

- **Date:** 2026-12-04
- **Candidate:** `v0.6.0` (built on `AUDIT 3`-cleared `v0.5.4` at `17265f5`; core `v0.5.4` files `src/juncmech/{mixture,gapped_mh,tins}.py` **untouched and byte-identical to `86f215c`**)
- **Vault Seal Status:** **`("hmf_amplicon", "VAULT_FINAL")` (`439` patients) remains physically sealed** in `src/juncmech/splits.py` (`SEALED_COHORT_SPLITS`). Calling `--split VAULT_FINAL` raises a hard `PermissionError` before any file/directory I/O.
- **Pre-Registration Document:** [`docs/PREREG_OPTIONB_HMF_VAULT_FINAL.md`](../PREREG_OPTIONB_HMF_VAULT_FINAL.md)

---

## 1. Changed vs. Untouched Files (Since `v0.5.4` / `17265f5`)

- **New / Updated for Option B (`Family 4`):**
  - `scripts/optionb_amplicon_mmbir_dev.py` — Hardened single-shot confirmatory script (`--split DEV|VAL_DEV|VAULT_FINAL`, exact 1-to-1 equal-length mutually non-overlapping shifted decoys, `N`-run parity rejection, `own_vs_decoy_parity` diagnostics, patient-clustered paired bootstrap `B = 2,000, seed = 42`, unweighted patient-level paired Wilcoxon sensitivity, exact Holm-Bonferroni across `m = 2`).
  - `docs/PREREG_OPTIONB_HMF_VAULT_FINAL.md` — Locked pre-registration for `HMF VAULT_FINAL` (`439` patients), expected power, discordance & parity rules, and non-pass interpretation rule.
  - `tests/test_core_invariants.py` — Added `test_optionb_mmbir_primitives` (**23/23 passing**).
  - `results/optionb_mmbir/{OPTIONB_MMBIR_REPORT_DEV.md,optionb_mmbir_summary_dev.json,optionb_amplicon_mmbir_dev.tsv}` — Programmatically generated `HMF DEV` results.
  - `src/juncmech/tins_1mm.py`, `scripts/optionb_1mm_tins_dev.py`, `results/optionb_1mm_tins/*` — `DEV`-only Exp 2 (1-mm local `TINS`, confirmed diminishing returns, NOT promoted to confirmatory).
  - `LAB_NOTEBOOK.md` (Entries `009–010`), `AUDIT_STATE.md`.
- **Untouched Core Files:** `src/juncmech/{mixture,gapped_mh,tins,coords,tracks,stats,splits}.py` (all byte-identical to `v0.5.4`).

---

## 2. Fresh Internal Code & Data Integrity Review Fixes (`d803d4da-6f27-4b0c-a65c-7c8cfdc955a6`)

1. **Trial-count consistency (`L > 120`):** Fixed `n_q = max(1, min(L - best_len, min(L, 120) - 12) + 1)` so `S_dinuc` trials match `QUERY_CAP_BP = 120` exactly.
2. **Mutual decoy non-overlap:** Added `used_decoy_ivs` per chromosome so decoy segments cannot overlap each other or `own` intervals.
3. **Strict `N`-run rejection:** Tightened decoy `N` cap to `min(0.20, own_n/seg_len + 0.05)` with expanded `DECOY_SHIFTS` (`±5..40 Mb`).
4. **Searchable-space parity diagnostics:** Added two-pointer `_strict_bp_in_interval` logging `nonN_frac`, `gc_frac`, `m50_frac`, `strict_m50_non_rmsk_frac`, and `strict_bp_ratio_own_over_decoy`.
5. **Guard & edge-case hygiene:** Moved `load_hmf_amplicon_split_guard` ahead of `OUT_DIR.mkdir`, added empty-input guard and `n_own_hits > 0` check, and re-ran `--split DEV` after all fixes.

---

## 3. Frozen `HMF DEV` Claims-to-Artifact Ledger (`results/optionb_mmbir/optionb_mmbir_summary_dev.json`)

| Check / Endpoint | Metric (`HMF DEV`, `N = 1,096` junctions, `416` patients) | Status |
|---|---|---|
| **Searchable-Space Parity** (`530` amplicons, jxn-weighted) | non-N `99.65%` vs `99.99%`; GC `42.10%` vs `41.48%`; Strict `M50==1.0 & non-RM` **`47.48%` vs `47.77%` (`0.9938×`)** | Conservative (favors decoy) |
| **Oracle-Fail Proof** (unmasked vs strict decoy) | Unmasked decoy **`17.79%`** vs Strict decoy **`1.73%`** (**`10.3×` inflation**) | Proven |
| **`OB-P1`** (All `dist > 100 bp` strict `S_dinuc >= 2.0`) | Own **`9.40%`** (`103`) vs Decoy **`1.73%`** (`19`), ratio **`5.42×`**, `Δ = +7.66%` (`[5.61, 9.90]%`), **`Holm p = 0.0010`**, Wilcoxon `p = 3.71e-10` | `PASS` (`> 98%` VF power) |
| **`OB-P2`** (Long-range `dist > 10 kb` or inter-chrom) | Own **`6.84%`** (`75`) vs Decoy **`1.73%`** (`19`), ratio **`3.95×`**, `Δ = +5.11%` (`[3.34, 7.11]%`), **`Holm p = 0.0010`**, Wilcoxon `p = 8.50e-06` | `PASS` (`~87–91%` VF power) |

---

## 4. Copy-Paste Prompt for Claude Fable (`AUDIT 4 — Option B Pre-Unseal`)

```text
Please perform a focused read-only pre-unseal audit of Option B (Family 4: Direct Intra-Amplicon Distant-Template MMBIR) at commit v0.6.0 before we unseal our last virgin vault HMF VAULT_FINAL (439 patients).
Read docs/audit/HANDOFF_OPTIONB_PREUNSEAL.md, docs/PREREG_OPTIONB_HMF_VAULT_FINAL.md, scripts/optionb_amplicon_mmbir_dev.py, and results/optionb_mmbir/optionb_mmbir_summary_dev.json.
Verify: (1) HMF VAULT_FINAL remains physically sealed in src/juncmech/splits.py and v0.5.4 core files are untouched; (2) decoy construction, distance exclusion, S_dinuc trial math, and OWN-vs-DECOY searchable-space parity (0.9938x) have no hidden leak or confounder; and (3) OB-P1/OB-P2 endpoints, Holm-Bonferroni m=2, patient-weighted Wilcoxon discordance rule, and projected VAULT_FINAL power are sound.
Tag any issues [BLOCKING] or [WORDING] in docs/audit/AUDIT_LOG.md and state whether we are cleared to unseal HMF VAULT_FINAL for single-shot execution of `python -u scripts/optionb_amplicon_mmbir_dev.py --split VAULT_FINAL`.
```
