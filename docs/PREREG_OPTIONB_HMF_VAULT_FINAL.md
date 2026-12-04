# Pre-Registration — Option B (Family 4): Non-Local Intra-Amplicon Templated Insertions on `HMF VAULT_FINAL`

- **Status:** `CLEARED FOR SINGLE-SHOT UNSEAL` (`AUDIT 4` conditional clearance at `edc1faf`; Steers `32–34` satisfied)
- **Date:** 2026-12-04
- **Candidate Version:** `v0.6.0` (built on top of `AUDIT 3`-cleared `v0.5.4` at `17265f5`; core `v0.5.4` model files `src/juncmech/{mixture,gapped_mh,tins}.py` untouched and byte-identical to `86f215c`)
- **Frozen Confirmatory Script:** [`scripts/optionb_amplicon_mmbir_dev.py`](../scripts/optionb_amplicon_mmbir_dev.py) (zero code edits after `edc1faf`)

---

## 1. Vault Independence & Single-Shot Governance

- **Target Vault:** **`HMF AmpliconRepository` `VAULT_FINAL`** (`439` patients; zero patient overlap with `HMF DEV` [`1,314` patients per `splits/hmf_amplicon_splits.tsv`] or `HMF VAL_DEV` [`439` patients]).
- **Seal Provenance:** When Family 3 (`ecDNA` vs `BFB` `MMBIR-like`) failed on `VAL_DEV` during `v0.5.2`, Family 3 was retired and `("hmf_amplicon", "VAULT_FINAL")` was kept **physically sealed** in [`src/juncmech/splits.py`](../src/juncmech/splits.py) (`SEALED_COHORT_SPLITS`). It has never been opened, parsed, or inspected by any script prior to this unseal.
- **Why `HMF VAULT_FINAL` directly (skipping `HMF VAL_DEV`):** `HMF VAL_DEV` was opened during `v0.5.2` for Family 3 (`ecDNA` vs `BFB`) but was never analysed for Option B. Skipping `HMF VAL_DEV` and proceeding straight from frozen `DEV` to `HMF VAULT_FINAL` is a **director's choice**, not a methodological necessity (note: the external auditor offered a non-binding recommendation to run `HMF VAL_DEV` first as an intermediate replication before spending the last virgin HMF holdout; O.J.R. elected to proceed directly to `HMF VAULT_FINAL`).
- **Unseal Rule (Steer 34):** Once `("hmf_amplicon", "VAULT_FINAL")` is removed from `SEALED_COHORT_SPLITS`, `DEV` is re-run to verify byte-identical reproduction of `results/optionb_mmbir/*_dev*`, and `VAULT_FINAL` is executed **exactly once** with zero code changes; its three output files are committed unedited. No post-hoc threshold, decoy, or filter tuning is permitted. Note: once this run executes, no sealed HMF holdout remains (Steer 31's crosswalk remains mandatory before any future Hartwig DAR ingestion).

---

## 2. Exact Frozen Command & Deterministic Outputs

Execute **once** with zero code modifications to `scripts/optionb_amplicon_mmbir_dev.py`:

```bash
/home/oliver/micromamba/envs/chimera/bin/python -u scripts/optionb_amplicon_mmbir_dev.py --split VAULT_FINAL
```

Deterministic outputs (committed unedited):
- `results/optionb_mmbir/OPTIONB_MMBIR_REPORT_VAULT_FINAL.md`
- `results/optionb_mmbir/optionb_mmbir_summary_vault_final.json`
- `results/optionb_mmbir/optionb_amplicon_mmbir_vault_final.tsv`

---

## 3. Exact Frozen Cohort, Feature, & Decoy Specification (Matched Verbatim to Code)

1. **First-line guard:** `load_hmf_amplicon_split_guard((split_name,))` executes before `OUT_DIR.mkdir(...)` and before any file/directory side effect; `guard.allow_sample(sn)` is the first content-bearing statement in every tar-member loop.
2. **Eligible insertions:** All focal-amplicon junctions in `data/amplicon/hmf_graphs_only.tar.gz` (`*_SV_summary.tsv`) for `VAULT_FINAL` samples with exact inserted sequence `len(ins_seq) >= 12 bp` (`A/C/G/T` only), oriented into canonical junction strand via `amplicon_ins_to_canonical`.
3. **Local-TINS & tandem-duplication exclusion:** Exclude any junction where `scan_breakend_tins(brk, window=100)` reports `is_tandem_dup == True` OR `neg_log10_p_tins_dinuc >= 1.5`.
4. **Own amplicon search space & `MAX_AMP_BP` truncation:** Merged genomic intervals from the junction's own `*_graph.txt` (standard chroms `chr1–22, chrX, chrY`), accumulated in **lexicographic chromosome order (`sorted(amp_ivs.keys())`)** and truncated at `MAX_AMP_BP = 5,000,000 bp`. *(Disclosure: on `DEV`, `56.6%` of tested junctions are searched at the `5 Mb` cap, and breakend chromosomes later in lexicographic order can be truncated out; this truncation is symmetric between own and decoy spaces.)*
5. **Paired real-genome decoy search space (1-to-1 equal-length, mutually non-overlapping):**
   - For each own interval `(chrom, s, e)`, search shifted candidate windows on the same chromosome using `DECOY_SHIFTS = (±5, ±10, ±15, ±20, ±30, ±40 Mb)` (no fallback grid exists; any own segment without a valid decoy among `DECOY_SHIFTS` is dropped from **both** own and decoy spaces) that:
     - sit at least `10 kb` from chromosome ends (`10_000 <= ds` and `de <= clen - 10_000`),
     - have exact identical length `e - s`,
     - do NOT overlap any `own` interval on that chromosome,
     - do NOT overlap any previously selected `decoy` interval (`used_decoy_ivs`) on that chromosome,
     - pass `N`-run parity (`dec_n <= int(min(0.20, (own_n / seg_len) + 0.05) * seg_len)`).
   - Assert `total_bp_own == total_bp_decoy` for every tested amplicon.
6. **Non-local template match & scoring (`search_distant_template`):**
   - Seed length `MIN_SEED_K = 12` (stride `3` up to `QUERY_CAP_BP = 120`, both `direct` and `inverted` strands), extended greedily to maximal exact match length `best_len`.
   - **Local exclusion:** Any match within `<= 100 bp` of `cut1` or `cut2` on the same chromosome is rejected (`mdist > 100`). Inter-chromosomal matches receive `min_dist = -1`. *(Decoy search passes sentinel cuts `-999999` with no ±100 bp exclusion, which is conservative in favor of the decoy.)*
   - **Dinucleotide-calibrated Poisson score (`S_dinuc`):**
     $$n_{\text{trials}} = 2 \cdot \text{total\_bp} \cdot \max\bigl(1,\; \min(L - \text{best\_len},\; \min(L, 120) - 12) + 1\bigr)$$
     $$S_{\text{dinuc}} = -\log_{10}\!\bigl(1 - \exp(-n_{\text{trials}} \cdot p_{\text{dinuc}}(\text{best\_sub}))\bigr)$$
     where $p_{\text{dinuc}}$ is estimated from **`bg_sample`: the first `25 kb` of each of the first two own segments in chromosome-sorted order (`own_seqs[:2]`)**, shared identically between own and decoy searches for that amplicon.
   - **Strict hit definition:** `best_len >= 12`, `S_dinuc >= 2.0`, AND hit locus `[g_start, g_end)` is strictly contained inside `Umap hg19 k50 == 1.0` (`m50_idx.contains_interval`) AND does not overlap RepeatMasker (`not rmsk_all.overlaps_interval`).

---

## 4. Pre-Registered Primary Endpoints (`Family 4`, `m = 2`, Holm-Bonferroni `FWER α = 0.05`)

*(Frozen script key names `OB-P1_all_distant_gt100bp` and `OB-P2_longrange_gt10kb_or_interchrom` are preserved unchanged in code/JSON; prose uses the licensed wording "non-local (> 100 bp)" for `OB-P1`.)*

| ID | Endpoint Definition | Null Hypothesis ($H_0$) | Primary Test | Pass Criteria |
|---|---|---|---|---|
| **`OB-P1`** | Strict **non-local** intra-amplicon template rate (`dist > 100 bp`, `M50==1.0 & non-RM`, `S_dinuc >= 2.0`) on Own vs Paired Decoy | $\text{rate}_{\text{own}} - \text{rate}_{\text{decoy}} \le 0$ | One-sided patient-clustered paired bootstrap (`B = 2,000`, `seed = 42`, `+1/(B+1)` floor), Holm-adjusted across `m = 2` | `Holm p < 0.05`, `n_own_hits > 0`, AND `ratio >= 2.0` (using `ratio = round(rate_own / rate_dec, 2)`, or `rate_decoy == 0` with `Holm p < 0.05` & `n_own_hits > 0`) |
| **`OB-P2`** | Strict **long-range** intra-amplicon template rate (`dist > 10 kb` or inter-chromosomal on same amplicon) on Own vs full Paired Decoy | $\text{rate}_{\text{own,long}} - \text{rate}_{\text{decoy}} \le 0$ | Same one-sided patient-clustered paired bootstrap (`B = 2,000`, `seed = 42`), Holm-adjusted across `m = 2` | `Holm p < 0.05`, `n_own_hits > 0`, AND `ratio >= 2.0` (using `ratio = round(rate_own / rate_dec, 2)`, or `rate_decoy == 0` with `Holm p < 0.05` & `n_own_hits > 0`) |

- **Overall Family 4 Confirmatory Verdict:** **`PASS`** if and only if **both `OB-P1` and `OB-P2` pass**.

---

## 5. Mandatory Sensitivity, Parity, Oracle-Fail, & Non-Pass Rules

1. **Unweighted patient-level paired Wilcoxon sensitivity (mandatory discordance rule):**
   - For each primary endpoint, compute per-patient paired rate difference $\bar{y}_{\text{own},i} - \bar{y}_{\text{decoy},i}$ and run one-sided paired Wilcoxon (`alternative="greater"`, zero differences dropped by SciPy default).
   - If an endpoint passes the junction-weighted patient-clustered bootstrap (`Holm p < 0.05`) but has `patient_weighted_wilcoxon_p >= 0.05`, it MUST be flagged as **discordant (heavy-patient driven)** and may not be reported as an unqualified pan-patient effect.
2. **OWN vs DECOY searchable-space parity check:**
   - Log junction-weighted and unique-amplicon `nonN_frac`, `gc_frac`, `m50_frac`, `strict_m50_non_rmsk_frac`, and `strict_bp_ratio_own_over_decoy`.
   - If `strict_bp_ratio_own_over_decoy > 1.15` on `VAULT_FINAL`, enrichment ratios must be explicitly flagged and parity-adjusted (`ratio / strict_bp_ratio_own_over_decoy`).
3. **Built-in Oracle-Fail check:**
   - Report unmasked (`M50` & RepeatMasker ignored) `>= 2.0` Own vs Decoy rates alongside strict rates to verify repeat/mappability inflation is controlled.
4. **Non-Pass Interpretation Rule (Pre-Committed, Applied By Hand):**
   - *(Note: these categorical non-pass labels are not computed by `optionb_amplicon_mmbir_dev.py`; if either primary fails, they are applied manually in the results handoff exactly as written below.)*
   - **`contradicted`:** `diff_pct <= 0` OR upper 95% bootstrap CI `< 2.0%` (or `ratio <= 1.0`).
   - **`not replicated (inconclusive)`:** `diff_pct > 0` and `ratio > 1.0`, but fails `Holm p < 0.05` or `ratio >= 2.0` while the 95% CI spans a meaningful positive effect (`hi >= 2.0%`).

---

## 6. Licensed Claim if PASS / Explicit Boundaries (Steer 32)

- **Licensed claim if Family 4 (`OB-P1` & `OB-P2`) PASSES:**
  > *"Non-tandem, non-local (> 100 bp; and > 10 kb or inter-chromosomal) insertions ≥ 12 bp at HMF focal-amplicon junctions match unique (`Umap k50 == 1`), non-repeat sequence elsewhere on the same amplicon more often than equal-length shifted-genome decoys on the same chromosomes."*
- **Explicitly NOT licensed (even if Family 4 PASSES):**
  - **(a) Mechanistic attribution to `MMBIR`/`FoSTeS`:** This sequence-matching enrichment does not establish `MMBIR`/`FoSTeS` as the repair mechanism. Unruled-out alternatives include `NHEJ`/`alt-EJ` capture of short co-amplified DNA fragments, `Polθ` templating in trans, and unresolved short templated-insertion segments.
  - **(b) Own-amplicon specificity vs. other amplified DNA:** The shifted-genome decoy is not copy-number-matched, so the test does not distinguish own-amplicon templating from preferential capture of high-copy amplified DNA generally.
  - **(c) Calling `OB-P1` hits "distant":** Because the own space includes the `101 bp–1 kb` neighbourhood of both breakends (which accounts for `23 / 103` `OB-P1` hits on `DEV`), `OB-P1` must be described as **"non-local (> 100 bp)"**, reserving "long-range" for `OB-P2` (`> 10 kb` or inter-chromosomal).
  - **(d) Interpreting ~50/50 strand balance as a "hallmark of template switching":** Random sequence matches are also ~50/50 direct/inverted, and decoy strand counts are not tested.
  - **(e) Any amplicon-class-specific (`ecDNA` vs `BFB` vs `Complex-non-cyclic` vs `FAN`) claim:** §7 stratifications are strictly descriptive.

---

## 7. Frozen `HMF DEV` Benchmarks & Expected `HMF VAULT_FINAL` Power

Observed on frozen **`HMF DEV`** (`1,314` total patients per `splits/hmf_amplicon_splits.tsv`; `416` with eligible non-local insertions `>= 12 bp`; `1,096` tested junctions; `results/optionb_mmbir/optionb_mmbir_summary_dev.json`):
- **Searchable-space parity (junction-weighted, `530` amplicons):** non-N `99.65%` vs `99.99%` | GC `42.10%` vs `41.48%` | `M50==1.0` `84.99%` vs `86.22%` | Strict `M50==1.0 & non-RM` **`47.48%` vs `47.77%` (ratio `0.9938×` — conservative against Own)**.
- **Oracle-fail:** Unmasked decoy `17.79%` → Strict decoy `1.73%` (**`10.3×` inflation** if repeat/mappability filters are omitted).
- **`OB-P1` (`DEV`):** Own **`9.40%`** (`103`) vs Decoy **`1.73%`** (`19`), ratio **`5.42×`**, `Δ = +7.66%` (`95% CI [5.61, 9.90]%`, `SE ≈ 1.09%`, `Holm p = 0.0010`, Wilcoxon `p = 3.71e-10`).
- **`OB-P2` (`DEV`):** Own **`6.84%`** (`75`) vs Decoy **`1.73%`** (`19`), ratio **`3.95×`**, `Δ = +5.11%` (`95% CI [3.34, 7.11]%`, `SE ≈ 0.96%`, `Holm p = 0.0010`, Wilcoxon `p = 8.50e-06`).

**Projected `HMF VAULT_FINAL` Power (`439` patients ≈ `1/3` of `DEV`):**
- Expected eligible sample: `~139` patients, `~365` non-local insertions `>= 12 bp`.
- **Analytic projection (`SE × √3`):** `OB-P1` `SE ≈ 1.89%`, $z \approx 4.05$ (`> 98%` power at $\alpha/2 = 0.025$); `OB-P2` `SE ≈ 1.66%`, $z \approx 3.07$ (`~87%` power at $\alpha/2 = 0.025$).
- **Resampling simulation (`AUDIT 4`, `1,000` `VAULT_FINAL`-sized cohorts, full Holm + `ratio >= 2.0` conjunct):**
  - At observed `DEV` effect: `OB-P1` **`99.4%`**, `OB-P2` **`94.8%`**, Family `PASS` **`94.8%`**.
  - **Winner's-curse sensitivity (25% shrinkage of own-hit rate):** `OB-P1` **`92.9%`**, `OB-P2` **`77.4%`**, Family `PASS` **`77.4%`**.

---

## 8. Exploratory Secondary Readouts (Descriptive Only — No Confirmatory Claims)

Reported descriptively in `OPTIONB_MMBIR_REPORT_VAULT_FINAL.md` without multiplicity-adjusted confirmatory claims:
- Amplicon-class stratification (`ecDNA`, `BFB`, `Complex-non-cyclic`, `Linear`, `FAN`),
- Breakend mappability stratification (`ALL__strict_brk` vs `ALL__nuisance_brk`),
- Distance distribution (`101bp–1kb`, `1kb–10kb`, `10kb–100kb`, `>100kb`, `inter-chromosomal`),
- Template strand counts (`direct` vs `inverted`).
