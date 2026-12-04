# Pre-Registration — Option B (Family 4): Direct Intra-Amplicon Distant-Template MMBIR on `HMF VAULT_FINAL`

- **Status:** `FROZEN PRE-UNSEAL` (`HMF VAULT_FINAL` physically sealed in `src/juncmech/splits.py`)
- **Date:** 2026-12-04
- **Candidate Version:** `v0.6.0` (built on top of `AUDIT 3`-cleared `v0.5.4` at `17265f5`; core `v0.5.4` model files `src/juncmech/{mixture,gapped_mh,tins}.py` untouched and byte-identical to `86f215c`)
- **Frozen Confirmatory Script:** [`scripts/optionb_amplicon_mmbir_dev.py`](../scripts/optionb_amplicon_mmbir_dev.py)

---

## 1. Vault Independence & Single-Shot Governance

- **Target Vault:** **`HMF AmpliconRepository` `VAULT_FINAL`** (`439` patients; zero patient overlap with `HMF DEV` [`1,316` patients] or `HMF VAL_DEV` [`439` patients]).
- **Seal Provenance:** When Family 3 (`ecDNA` vs `BFB` `MMBIR-like`) failed on `VAL_DEV` during `v0.5.2`, Family 3 was retired and `("hmf_amplicon", "VAULT_FINAL")` was kept **physically sealed** in [`src/juncmech/splits.py`](../src/juncmech/splits.py) (`SEALED_COHORT_SPLITS`). It has never been opened, parsed, or inspected by any script.
- **Why `HMF VAULT_FINAL` directly (skipping `HMF VAL_DEV`):** `HMF VAL_DEV` was already unsealed during `v0.5.2`. Executing this pre-registered test directly on the virgin `HMF VAULT_FINAL` vault provides a strict single-shot out-of-sample confirmation with zero prior data peeking.
- **Unseal Rule:** `("hmf_amplicon", "VAULT_FINAL")` may ONLY be removed from `SEALED_COHORT_SPLITS` after this pre-registration is committed and cleared for unseal by external audit / O.J.R. Once executed, the result is final — no post-hoc threshold, decoy, or filter tuning is permitted.

---

## 2. Exact Frozen Command & Deterministic Outputs

After unsealing `("hmf_amplicon", "VAULT_FINAL")`, execute **once** with zero code modifications to `scripts/optionb_amplicon_mmbir_dev.py`:

```bash
/home/oliver/micromamba/envs/chimera/bin/python -u scripts/optionb_amplicon_mmbir_dev.py --split VAULT_FINAL
```

Deterministic outputs:
- `results/optionb_mmbir/OPTIONB_MMBIR_REPORT_VAULT_FINAL.md`
- `results/optionb_mmbir/optionb_mmbir_summary_vault_final.json`
- `results/optionb_mmbir/optionb_amplicon_mmbir_vault_final.tsv`

---

## 3. Exact Frozen Cohort, Feature, & Decoy Specification

1. **First-line guard:** `load_hmf_amplicon_split_guard((split_name,))` executes before any file/directory side effect, and `guard.allow_sample(sn)` is the first statement in every tar-member loop.
2. **Eligible insertions:** All focal-amplicon junctions in `data/amplicon/hmf_graphs_only.tar.gz` (`*_SV_summary.tsv`) for `VAULT_FINAL` samples with exact inserted sequence `len(ins_seq) >= 12 bp` (`A/C/G/T` only), oriented into canonical junction strand via `amplicon_ins_to_canonical`.
3. **Local-TINS & tandem-duplication exclusion:** Exclude any junction where `scan_breakend_tins(brk, window=100)` reports `is_tandem_dup == True` OR `neg_log10_p_tins_dinuc >= 1.5`.
4. **Own amplicon search space:** Merged genomic intervals from the junction's own `*_graph.txt` (standard chroms `chr1–22, chrX, chrY`), capped at `MAX_AMP_BP = 5,000,000 bp`.
5. **Paired real-genome decoy search space (1-to-1 equal-length, mutually non-overlapping):**
   - For each own interval `(chrom, s, e)`, search shifted candidate windows on the same chromosome (`±5, ±10, ±15, ±20, ±30, ±40 Mb`, fallback `±1 Mb` grid) that:
     - have exact identical length `e - s`,
     - do NOT overlap any `own` interval on that chromosome,
     - do NOT overlap any previously selected `decoy` interval (`used_decoy_ivs`) on that chromosome,
     - pass `N`-run parity (`dec_n <= int(min(0.20, (own_n / seg_len) + 0.05) * seg_len)`).
   - Assert `total_bp_own == total_bp_decoy` for every tested amplicon.
6. **Distant-template match & scoring (`search_distant_template`):**
   - Seed length `MIN_SEED_K = 12` (stride `3` up to `QUERY_CAP_BP = 120`, both `direct` and `inverted` strands), extended greedily to maximal exact match length `best_len`.
   - **Local exclusion:** Any match within `<= 100 bp` of `cut1` or `cut2` on the same chromosome is rejected (`mdist > 100`). Inter-chromosomal matches receive `min_dist = -1`.
   - **Dinucleotide-calibrated Poisson score (`S_dinuc`):**
     $$n_{\text{trials}} = 2 \cdot \text{total\_bp} \cdot \max\bigl(1,\; \min(L - \text{best\_len},\; \min(L, 120) - 12) + 1\bigr)$$
     $$S_{\text{dinuc}} = -\log_{10}\!\bigl(1 - \exp(-n_{\text{trials}} \cdot p_{\text{dinuc}}(\text{best\_sub}))\bigr)$$
     where $p_{\text{dinuc}}$ is estimated from the local breakend flanking sequence (`retained_L + deleted_L + deleted_R + retained_R`).
   - **Strict hit definition:** `best_len >= 12`, `S_dinuc >= 2.0`, AND hit locus `[g_start, g_end)` is strictly contained inside `Umap hg19 k50 == 1.0` (`m50_idx.contains_interval`) AND does not overlap RepeatMasker (`not rmsk_all.overlaps_interval`).

---

## 4. Pre-Registered Primary Endpoints (`Family 4`, `m = 2`, Holm-Bonferroni `FWER α = 0.05`)

| ID | Endpoint Definition | Null Hypothesis ($H_0$) | Primary Test | Pass Criteria |
|---|---|---|---|---|
| **`OB-P1`** | Strict distant intra-amplicon template rate (`dist > 100 bp`, `M50==1.0 & non-RM`, `S_dinuc >= 2.0`) on Own vs Paired Decoy | $\text{rate}_{\text{own}} - \text{rate}_{\text{decoy}} \le 0$ | One-sided patient-clustered paired bootstrap (`B = 2,000`, `seed = 42`, `+1/(B+1)` floor), Holm-adjusted across `m = 2` | `Holm p < 0.05`, `n_own_hits > 0`, AND `ratio >= 2.0` (or `rate_decoy == 0` with `Holm p < 0.05` & `n_own_hits > 0`) |
| **`OB-P2`** | Strict **long-range** intra-amplicon template rate (`dist > 10 kb` or inter-chromosomal on same amplicon) on Own vs full Paired Decoy | $\text{rate}_{\text{own,long}} - \text{rate}_{\text{decoy}} \le 0$ | Same one-sided patient-clustered paired bootstrap (`B = 2,000`, `seed = 42`), Holm-adjusted across `m = 2` | `Holm p < 0.05`, `n_own_hits > 0`, AND `ratio >= 2.0` (or `rate_decoy == 0` with `Holm p < 0.05` & `n_own_hits > 0`) |

- **Overall Family 4 Confirmatory Verdict:** **`PASS`** if and only if **both `OB-P1` and `OB-P2` pass**.

---

## 5. Mandatory Sensitivity, Parity, Oracle-Fail, & Non-Pass Rules

1. **Unweighted patient-level paired Wilcoxon sensitivity (mandatory discordance rule):**
   - For each primary endpoint, compute per-patient paired rate difference $\bar{y}_{\text{own},i} - \bar{y}_{\text{decoy},i}$ and run one-sided paired Wilcoxon (`alternative="greater"`).
   - If an endpoint passes the junction-weighted patient-clustered bootstrap (`Holm p < 0.05`) but has `patient_weighted_wilcoxon_p >= 0.05`, it MUST be flagged as **discordant (heavy-patient driven)** and may not be reported as an unqualified pan-patient effect.
2. **OWN vs DECOY searchable-space parity check:**
   - Log junction-weighted and unique-amplicon `nonN_frac`, `gc_frac`, `m50_frac`, `strict_m50_non_rmsk_frac`, and `strict_bp_ratio_own_over_decoy`.
   - If `strict_bp_ratio_own_over_decoy > 1.15` on `VAULT_FINAL`, enrichment ratios must be explicitly flagged and parity-adjusted (`ratio / strict_bp_ratio_own_over_decoy`).
3. **Built-in Oracle-Fail check:**
   - Report unmasked (`M50` & RepeatMasker ignored) `>= 2.0` Own vs Decoy rates alongside strict rates to verify repeat/mappability inflation is controlled.
4. **Non-Pass Interpretation Rule (Pre-Committed):**
   - **`contradicted`:** `diff_pct <= 0` OR upper 95% bootstrap CI `< 2.0%` (or `ratio <= 1.0`).
   - **`not replicated (inconclusive)`:** `diff_pct > 0` and `ratio > 1.0`, but fails `Holm p < 0.05` or `ratio >= 2.0` while the 95% CI spans a meaningful positive effect (`hi >= 2.0%`).

---

## 6. Frozen `HMF DEV` Benchmarks & Expected `HMF VAULT_FINAL` Power

Observed on frozen **`HMF DEV`** (`1,316` total patients; `416` with eligible non-local insertions `>= 12 bp`; `1,096` tested junctions; `results/optionb_mmbir/optionb_mmbir_summary_dev.json`):
- **Searchable-space parity (junction-weighted, `530` amplicons):** non-N `99.65%` vs `99.99%` | GC `42.10%` vs `41.48%` | `M50==1.0` `84.99%` vs `86.22%` | Strict `M50==1.0 & non-RM` **`47.48%` vs `47.77%` (ratio `0.9938×` — conservative against Own)**.
- **Oracle-fail:** Unmasked decoy `17.79%` → Strict decoy `1.73%` (**`10.3×` inflation** if repeat/mappability filters are omitted).
- **`OB-P1` (`DEV`):** Own **`9.40%`** (`103`) vs Decoy **`1.73%`** (`19`), ratio **`5.42×`**, `Δ = +7.66%` (`95% CI [5.61, 9.90]%`, `SE ≈ 1.09%`, `Holm p = 0.0010`, Wilcoxon `p = 3.71e-10`).
- **`OB-P2` (`DEV`):** Own **`6.84%`** (`75`) vs Decoy **`1.73%`** (`19`), ratio **`3.95×`**, `Δ = +5.11%` (`95% CI [3.34, 7.11]%`, `SE ≈ 0.96%`, `Holm p = 0.0010`, Wilcoxon `p = 8.50e-06`).

**Projected `HMF VAULT_FINAL` Power (`439` patients = `1/3` of `DEV`, `SE` scales by $\sqrt{3} \approx 1.732\times$):**
- Expected eligible sample: `~139` patients, `~365` non-local insertions `>= 12 bp`.
- **`OB-P1`:** Projected `SE ≈ 1.90%`, expected $z \approx 4.04$ → **`> 98%` power** at Holm $\alpha/2 = 0.025$ ($z_{\text{crit}} = 1.96$).
- **`OB-P2`:** Projected `SE ≈ 1.67%`, expected $z \approx 3.07$ → **`~87%` power** at Holm $\alpha/2 = 0.025$ (`~91%` at $\alpha = 0.05$ step-down once `OB-P1` rejects).

---

## 7. Exploratory Secondary Readouts (Descriptive Only — No Confirmatory Claims)

Reported descriptively in `OPTIONB_MMBIR_REPORT_VAULT_FINAL.md` without multiplicity-adjusted confirmatory claims:
- Amplicon-class stratification (`ecDNA`, `BFB`, `Complex-non-cyclic`, `Linear`, `FAN`),
- Breakend mappability stratification (`ALL__strict_brk` vs `ALL__nuisance_brk`),
- Distance distribution (`101bp–1kb`, `1kb–10kb`, `10kb–100kb`, `>100kb`, `inter-chromosomal`),
- Template strand symmetry (`direct` vs `inverted`).
