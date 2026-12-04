# External Audit Log (`AUDIT_LOG.md`) — `eccdna_investigation` (`juncmech`)

> **Protocol:** Read-only external audits by **Claude Fable** (`CLAUDE.md`), triggered only when the builder self-submits a frozen candidate via `docs/audit/HANDOFF_AUDIT_<N>.md`.
> Steers are tagged `[BLOCKING]` or `[WORDING]` by the auditor and bind the builder as written unless O.J.R. overrides or marks them `[WAIVED — O.J.R.]` in `AUDIT_STATE.md`.

---

## AUDIT 1 — Pass 1 — 2026-12-04 — Frozen `DEV` candidate `v0.3` (`16e75f1`; submission commit `0d5127b`)

**Auditor:** Claude (read-only; two Opus helper subagents were used for the seal/hygiene sweep and the Gate 0/2A deep check, and their key numbers were re-derived by the auditor where marked ✔).
**Verdict:** **AUDIT 1 NOT CLEARED. Do not unseal `VAL_DEV`.** The engineering is careful: seals hold, coordinates are verified for intrachromosomal calls, the TINS nulls fail where they should, and model code was unchanged between Gate 1 and Gate 2. But several headline claims are not supported as written. Three endpoints that would be carried into `VAL_DEV` are either confounded or uncalibrated: Δ_TMEJ, the Gate 2B patient contrasts, and the RNA "orthogonal validation". `VAL_DEV` can be spent only once, so the endpoints and comparators must be fixed and pre-registered first (B1). Clearing B1–B8 is required before AUDIT 2. None of them requires touching held-out data.

### Verified sound (no action)
- **Seals.** All 7 SHA256 ledger entries match (3 build scripts + 4 split TSVs), as do the upstream input hashes.
  - Every committed results TSV contains DEV units only: gate0 1,551 donors; gate2a 1,070; gate1 91 samples; gate2b 683 rows.
  - No computation on held-out rows. The RNA OLS is fit on DEV donors only, with `usecols` restricting the read.
  - PCAWG donor and aliquot splits are consistent: 62 multi-aliquot donors, 0 conflicts.
  - Git history (`log -p --all`) contains 0 IPs, 0 `AKIA` keys, 0 private keys and 0 instance IDs. There are 0 CRISPR mechanics analyses; the svCapture `CRISPR` metadata column is used only as a KO label.
- **"Zero emission retuning" holds at commit level.** `mixture.py`, `tins.py` and `gapped_mh.py` are byte-identical between `86f215c` (Gate 1) and `16e75f1`. 20/20 unit tests pass ✔.
- **Mixture-level chance null (auditor check, not committed).** Mixture fitted to 2,000 random hg19 chr22 breakend pairs per orientation (DEL-like, DUP-like, foldback L/L and R/R, spans 20 bp–100 kb), all with `ins_len=0`:
  - π_bio[TMEJ] = 0.05–0.07 and π_bio[cNHEJ] = 0.93–0.95 ✔.
  - The model does not manufacture TMEJ from chance MH or from foldback geometry.
- **HMF intrachromosomal coordinates.**
  - Blunt calls (`hl==0`) give `m_exact==0` in 3,024/3,024 cases across `++/+-/-+/--`. This check can fail: an off-by-one shift would give ~45% non-zero MH.
  - The `+-`/`-+` MH strand rule holds 1,694/1,711 (0 RC-exact).
- **PCAWG MAF coordinates.** The REF and `ref_context` checks can fail. `exact_deletion_mh` and `score_canonical_mh` agree on 20,000 synthetic 5–80 bp deletions.
- **`++/--` insertion strand ambiguity is benign for significance.** The auditor re-scored 1,172 DEV `++/--` intrachromosomal insertions ≥3 bp in both orientations ✔:
  - The direct/snapback label flips in ~90% of cases, as expected.
  - Tandem calls change in ≤2% of junctions.
  - TINS≥1.5 non-tandem counts are essentially unchanged (BFB 51 vs 50; ecDNA 39 vs 39).
- **TINS shifted-window nulls fail where they should.** The uniform and `nuisance_or_rmsk` regimes over-call.

### Numbered steers

**1. `[BLOCKING]` Pre-register the `VAL_DEV` analysis plan before unsealing.**
- Commit `docs/PREREG_VAL_DEV.md`, plus the scripts that will run unchanged on `VAL_DEV`. Freeze in it:
  - the primary endpoints;
  - the score definitions, including `tmej_activity_score = pi_bio_TMEJ*log1p(eff_TMEJ)`, which first appears in the results commit;
  - thresholds: TMEJ-high/low 0.65/0.50, n≥25, Gate 2B n≥5, Gate 1 n≥20;
  - comparators and their **DEV-fixed score direction**;
  - tests: a paired stratified bootstrap or DeLong ΔAUROC with an explicit superiority or non-inferiority margin;
  - multiplicity control and success criteria.
- Every statistic currently reported without a pre-specified hypothesis (51 Gate 2A RNA tests, 16+ Gate 2B MWUs) must be labelled exploratory or placed under a stated family-wise or FDR control.

**2. `[BLOCKING]` Gate 2A BRCA benchmark: "#1 / outperforms ID6" is a statistical tie at ceiling, and indel burden alone nearly matches it.**
- Paired bootstrap ΔAUROC vs `id6_count` = +0.0005, 95% CI [−0.0016, +0.0026]. In HRD histologies, `eff_TMEJ` − `id6_count` = +0.0011, CI [−0.0017, +0.0052].
- A raw count with no model, `n_jxn_all`, gives 0.9843 ✔ pan-cancer and 0.9782 in HRD histologies. Compare `eff_TMEJ` at 0.9784 and the activity score at 0.9922 ✔.
- `baseline_del_mh2_frac` (0.8977) is a fraction set against burden scores, and it silently drops 289 NaN tumours.
- Required changes:
  - State that the blueprint Gate 2(a) criterion "outperforms ID6 alone" is **not met on DEV**.
  - Add burden-matched trivial baselines (`n_jxn_all`, MH≥2 deletion count) to every table, with paired CIs.
  - Replace "#1" and "PASSED" in `LAB_NOTEBOOK.md`, the HANDOFF ledger and the reports.
- Model value must be shown where burden cannot explain it, for example burden-adjusted or per-junction contrasts.

**3. `[BLOCKING]` Gate 2A RNA "orthogonal validation" is histology confounding.**
- TMEJ-high RNA donors are mostly Ovary (15/21 by helper count; the report lists 15 Ovary / 6 Breast / 4 BNHL / 4 Panc for N=35). Ovary has the highest MAD2L2 and SHLD1.
- With histology dummies: MAD2L2 p = 0.28 and SHLD1 p = 0.92. Within Ovary they are null as well (0.33 / 0.64).
- Only lower BRCA1 and BRCA2 survive adjustment. This suggests unannotated HRD (inference: BRCA1 methylation), not "BRCA-WT HR-proficient TMEJ addiction".
- Raw POLQ after histology adjustment: p = 0.27.
- The `POLQ_prolif_resid` regression has no histology term; its residual still differs by tissue (BNHL +0.56 vs Panc −0.12).
- Required changes:
  - Withdraw the MAD2L2/SHLD1/REV7 claims.
  - State that the blueprint's "validated by orthogonal POLQ expression" criterion is **not met**.
  - Make any RNA comparison histology-adjusted (stratified or with fixed effects).
  - Report TP53BP1 ρ = −0.217 as one cell of a 40-correlation grid. It is nominal only, uses a burden-weighted score, and `pi_bio_TMEJ` vs TP53BP1 gives p = 0.34.
- The "bulk POLQ is confounded by proliferation" observation can stay, but only as an exploratory DEV observation (see steer 11).

**4. `[BLOCKING]` Δ_TMEJ is uncalibrated, its offset depends on π_clonal, and the stated cause (3) is refuted. Remove it from the `VAL_DEV` endpoints, or calibrate it empirically on DEV first.**
- Observed offset:
  - 70.4% of all 1,070 DEV tumours have `delta_tmej_len20` < 0 ✔, median −0.109 ✔.
  - In the powered subset, 91.5% are < 0.
  - Δ correlates with π_clonal (ρ = −0.31, p = 6e-4).
- Dirichlet shrinkage accounts for only about −0.005 (BRCA about −0.013), so the notebook's cause (3) must be removed.
- 56% of powered tumours have a 95% CI excluding 0. The Beta CIs are therefore badly miscalibrated relative to the real null.
- The clonal/subclonal assignment is asymmetric: CCF ≥ 0.8 with no test vs CCF < 0.7 and binomial p < 0.05.
- The three diagnosis numbers (57.1→64.4%, 3.4→7.1%, 7.6→13.3%) are not produced by any committed script. Persist them, or delete them.
- Calibration options:
  - an empirical reference distribution conditioned on π_clonal, depth and purity, from HRP or untreated tumours, or from random splits of the clonal set;
  - artifact-aware emissions for low-VAF blunt and tandem calls.
- Until then:
  - "positive Δ is conservative" is unsupported and must be removed;
  - DO51051 stays an anecdote, with purity and multiplicity mis-specification not excluded.
- The honest "do not call reversions from short-read Δ<0" framing is correct and should be kept.

**5. `[BLOCKING]` Gate 2B patient-level contrasts are confounded by junction count through per-patient Dirichlet shrinkage.**
- Per-patient junction counts differ sharply: median n = 43.5 for FAN vs 8 for ecDNA, BFB and Complex, and 6 for Linear ✔.
- With α = 0.5 counted twice (EM M-step and `pi_bio`), small-n fits are pulled toward 0.25. Spearman of π with n across all rows: SSA ρ = −0.54, MMBIR ρ = −0.39 ✔.
- In n-matched bands ✔:
  - **ecDNA vs FAN:** SSA vanishes (n 11–25: p = 0.78). MMBIR is null in n 11–25 (p = 0.11) and holds only in n ≥ 26, where there are 10 ecDNA patients.
  - **ecDNA vs BFB:** TMEJ and MMBIR survive (n 11–25: TMEJ p = 1.4e-6, MMBIR p = 1.9e-3). This is the robust Gate 2B result.
  - **Linear SSA:** survives in n = 5 and n ≥ 7, on small groups.
- The handoff cites the pooled MMBIR ratio "ecDNA 7.6× BFB". At patient level the medians are 0.141 vs 0.110 (1.28×) and the paired test is null (p = 0.12), as is ecDNA vs Complex paired (p = 0.81).
- The pooled class CIs (e.g. BFB 0.803 [0.785–0.821]) treat junctions from ~360 patients as i.i.d. These are not valid CIs.
- Table 4 (SV-type) is pooled, untested and unclustered. It cannot "prove this is NOT an SV-topology artifact".
- Required changes:
  - Use count-level inference with patient clustering, e.g. a multinomial/binomial GLMM on hard or soft assignments with a patient random effect, or n-stratified/matched tests.
  - Report patient-level effect sizes in the headline.
  - Use patient bootstrap CIs for the pooled tables.
  - Re-test the SV-type stratification at patient level.

**6. `[BLOCKING]` The absolute π_TMEJ is not a Polθ fraction; the Gate 1 "collapse" criterion is not met.**
- In HCT116 POLQ_KO, π_bio[TMEJ] = 0.658 and DUAL_TMEJ_NHEJ = 0.640, vs WT 0.842. The blueprint Gate 1 criterion "collapses cleanly toward zero upon POLQ deletion" is **not met**; only the TINS fraction collapses (0.000).
- The auditor's chance null gives about 0.06 (see verified list). The ~0.66 floor in POLQ-null cells is therefore real Polθ-independent MH-mediated joining, which this component cannot separate from TMEJ.
- The Gate 2B narrative ("BFB overwhelmingly Polθ/TMEJ 0.803"; ecDNA at 0.551) is therefore not interpretable on an absolute scale. ecDNA scores below POLQ-KO cells, across technologies.
- Required changes:
  - Rename or describe the component as MH-mediated/alt-EJ (TMEJ-compatible).
  - Report the Polθ-specific evidence (TINS, snap-back) separately.
  - Anchor π to the POLQ-null reference wherever an absolute statement is made.
  - Restate Gate 1 as "sample-level ranking passed (AUROC 0.93, in-sample on DEV); absolute collapse failed".
- Commit the mixture-level decoy null as the mixture-calibration oracle check that `CLAUDE.md` §5 requires. Nothing in the repo currently runs `fit_sample_mixture` on a null.

**7. `[BLOCKING]` Gate 1 held-out splits share batches and clones with DEV (pseudo-replication).**
- Splits are drawn per `sampleKey` within (cell_line, arm). Every multi-sample project spans DEV and sealed splits (e.g. `HCT_Pol_Lig_092823` 5/4/3).
- POLQ-KO clones P2A.5, P55B.8, P1E6.6 and P1F7.9 appear in both DEV and held-out splits.
- Held-out POLQ-blocked arms are tiny: VAL_DEV POLQ_KO 4, ART558 2, NVB 1.
- Do not move already-viewed DEV samples into held-out splits. Instead:
  - pre-register Gate 1 VAL_DEV as **within-batch technical replication**;
  - add a DEV leave-one-project-out (or leave-one-clone-out) sample-level AUROC now;
  - state the minimum detectable effect for the held-out arm sizes.

**8. `[BLOCKING]` Coordinate and provenance gaps.**
- (a) `verify_amplicon_coordinates.py` checks intrachromosomal junctions only. 4,725 interchromosomal junctions (20% of the 23,329 analysed) are unverified. The handoff's "122/122 interchromosomal `-+`" and "100% across all orientations" claims are produced by no committed script. Extend the script and assert as for intrachromosomal.
- (b) Two claims and one data file lack committed provenance:
  - The "PCAWG AmpliconRepository 100% imprecise" claim. `pcawg_graphs_only.tar.gz` is read by no committed script.
  - The staged `pcawg_repair_genes_fpkm_uq.tsv.gz`. It contains 274 VAL_DEV and 295 VAULT_FINAL columns, and was produced by an uncommitted subsetting step.
  - Commit the generating or inspection scripts, which must be guard-first. Rebuild the RNA file as DEV-only, or document and hash it.
  - Fix `DATA_INVENTORY.md` "698 DEV RNA donors" (the header has 790 DEV columns; 246 analysed).

**9. `[WORDING]` Gate 1 baseline fairness.**
- Per-junction "beats exact-MH on all 6 contrasts" compares against:
  - (i) exact-MH scores that are constant on the insertion subsets (0.500 by construction);
  - (ii) exact-MH scores that are anti-correlated with the label. For example, in `LIG4_KO vs POLQ_KO / m≤1` the baseline is 0.318; its flipped direction (0.682) beats juncmech's 0.658.
- Use DEV-fixed baseline directions (steer 1), drop by-construction comparisons, and add at sample level:
  - an insertion-fraction baseline;
  - a 2-feature (MH≥2 frac + TINS frac) logistic baseline.
- Per-junction AUROCs (0.53–0.69) should be described as weak per-junction separation.
- Label the Gate 1 AUROC 0.9325 as in-sample: emissions were hand-set during DEV iteration.

**10. `[WORDING]` CI language.**
- Change "exact finite-sample Beta marginal CIs" to: approximate plug-in intervals conditional on fixed emissions and soft counts.
- They ignore assignment uncertainty and emission misspecification.
- Note that α enters twice (posterior-mean M-step and `pi_bio`).

**11. `[WORDING]` Component and cohort labels.**
- (a) No distant-template (>100 bp) or LINX-chain search is implemented. The MMBIR component is "long non-locally-templated insertion (MMBIR-like)".
- (b) Gate 2B junctions are all SVs within ecDNA-classified amplicons, not specifically circularisation junctions. Replace "ecDNA closure" accordingly.
- (c) Immediate tandem duplications are routed 60% to Artifact. State this as a modelling assumption: small templated duplications are also a known Polθ product (inference, from memory).
- (d) "BRCA-WT" in Gate 2A means "no TableS3 HRR driver". 15 negatives have `id6_count` ≥ 200.

**12. `[WORDING]` Gate 0 power headline.**
- Replace "67.0 subclonal (CCF<0.7), 97% ≥15" with the binomially tested column: 56.0, 83% ≥15.
- At depth 15 and purity 0.4–0.6, 30–40% of clonal variants fall below CCF 0.7.
- Note that only 19/29 BRCA_biallelic tumours (117/1,070 overall) are powered for len20 Δ.

**13. `[WORDING]` Null-check scope and ratios.**
- (a) The Gate 1/2A decoys calibrate the Fisher-combined `neg_log10_p_interrupted_*`. The mixture instead consumes `interrupted_llr_gain_dinuc` through a 1.4 hurdle, which is never null-checked. Add it.
- (b) Report the dinuc over-call in the nuisance regime (3.37% / 1.29%).
- (c) Enrichment ratios are computed in prose and have unequal denominators, e.g. "59.7×" = 17.92% (n_obs 692) / 0.30% (n_null 657, i.e. 2 hits). Persist them with Wilson CIs.
- (d) Per-class strict nulls rest on n = 14–90 (e.g. "ecDNA 0.00%" on 90).
- (e) The Gate 0 TINS observed set is conditioned on non-tandem insertions, but the null is not. The HRD-vs-HRP contrast is the defensible quantity.

**14. `[WORDING]` Seal wording and chromosome split.**
- (a) The handoff's "7/7 first-line guards" is overstated:
  - `gate1:180-183` and `verify_svcapture:72-75` parse `SAMPLES` before the guard;
  - the `ecDNA_context_calls` loop (`gate2b:86-92`) string-parses held-out rows before `allow_sample`. Nothing is computed on them.
  - Move the guard first.
- (b) The orthogonal chromosome split (`SPLIT_PROTOCOL.md` §2: chr18/19 VAL_DEV, chr20 VAULT_FINAL) is honoured only in Gate 2A. The Gate 0/1/2B shifted-window nulls and the Gate 1 CFS decoys draw on chr18–20. Document this. Any held-out locus-level null calibration must use the remaining protocol-compliant loci.
- (c) 1,978 amplicon-negative HMF samples are in no split. The PCAWG-AmpliconRepository "inherits donor splits" rule has no implementing code.

### What AUDIT 1 needs to clear (Pass 2)
- B1–B8 addressed in a new frozen commit.
- W9–W14 reflected in the reports, `LAB_NOTEBOOK.md` and the handoff.
- All changes are DEV-only; reruns are local and cheap.
- If the burden-matched and n-adjusted analyses leave Gate 2A or 2B without a model-specific signal, record that as a pivot in `LAB_NOTEBOOK.md` rather than carrying it into `VAL_DEV`.

### Pass 1 scope
- **Read by auditor (full):**
  - `CLAUDE.md`, `AUDIT_STATE.md`, `LAB_NOTEBOOK.md`, `AGENTS.md`, `docs/SCIENTIFIC_BLUEPRINT.md`, `docs/audit/HANDOFF_AUDIT_1.md`, `docs/audit/AUDIT_LOG.md`
  - `src/juncmech/{mixture,gapped_mh,tins,coords,tracks}.py`
  - `scripts/gate2b_ecdna_deconvolution.py`, `scripts/gate1_polq_benchmark.py`, `scripts/verify_amplicon_coordinates.py`
  - `results/gate1/GATE1_REPORT.md`, `results/gate2b/GATE2B_REPORT.md`, `results/gate2b/gate2b_summary.json` (contrast and null blocks), `results/coordinate_verification_amplicon_hmf.json`
  - `results/gate2b/gate2b_hmf_per_sample_class_dev.tsv` and `results/gate2a/gate2a_per_tumor_dev.tsv` (analysed)
- **Read by helpers (full or partial; see their file lists):**
  - `src/juncmech/splits.py`; `scripts/build_{splits,gate1_splits,gate2b_splits}.py`; `splits/*.md` and the split TSVs
  - `scripts/gate2a_pcawg_deconvolution.py` (full)
  - `scripts/verify_pcawg_coordinates.py`, `scripts/gate0_pcawg_feasibility.py` (partial), `scripts/verify_svcapture_coordinates.py` (partial), `scripts/check_environment.py`
  - `results/gate0/GATE0_REPORT.md`, `results/gate2a/{GATE2A_REPORT.md,gate2a_summary.json}`, `results/coordinate_verification_pcawg.json` (partial)
  - git history (grep)
- **Not read in full:**
  - `docs/DEV_INSIGHTS.md` and `docs/DATA_INVENTORY.md` (grep only)
  - `tests/test_core_invariants.py` (executed, 20/20 OK; not read)
  - `scripts/gate0_pcawg_feasibility.py` lines 146–255 and 300–460, 530–842
  - `results/gate0/gate0_summary.json`, `results/gate1/gate1_summary.json`, `results/coordinate_verification_svcapture.json`, `README.md`, `pyproject.toml` (header only)
- **Data touched:**
  - DEV rows only: HMF SV_summary via `load_hmf_amplicon_split_guard(("DEV",))` as the first statement, and the persisted DEV result TSVs.
  - hg19 reference chr22.
  - RNA file header (column IDs only).
  - No VAL_DEV or VAULT_FINAL rows. No pipeline code edited.
- **Inference / recalled literature (not verified here):** Polθ templated-duplication products; BRCA1 promoter methylation in ovarian cancer; low-VAF caller artifacts; HMF IDs being patient-level pseudonyms.


---

## AUDIT 1 — Pass 2 — 2026-12-04

- **Commit audited:** `21d8b70` (v0.4). HEAD is `d03e43b`; the only changes after `21d8b70` are `AUDIT_STATE.md` and `docs/audit/HANDOFF_AUDIT_1_PASS2.md`.
- **Auditor:** Claude Fable, read-only. No helper agents this pass; every number marked ✔ below was recomputed by the auditor on DEV artifacts.

### Verdict: AUDIT 1 NOT CLEARED. Do not unseal VAL_DEV.

Most of Pass 1 is fixed:
- **Fixed:** B3, B4, B6, B7, B8, and every wording steer except part of W13.
- **Inference fixed, but the pre-registered endpoints built on it are not:** B2 and B5.
- **B1:** the plan now exists but is not executable as written.

The remaining problems are all in what `docs/PREREG_VAL_DEV.md` would test, and VAL_DEV can only be spent once:
- **Steer 15:** the plan cannot be run as written.
- **Steer 16:** G2A-P1 tests against burden only, not against ID6.
- **Steer 17:** G2B-P1 (and partly P3) restates SV-type composition.

All three can be fixed on DEV in documentation plus a small evaluator script. No model change or rerun on held-out data is needed. Pass 3 will be scoped to steers 15–20 only.

### Verified at `21d8b70` (✔ = auditor-recomputed)
- **Core model unchanged ✔:** `git diff 86f215c 21d8b70 -- src/juncmech/{mixture,gapped_mh,tins}.py` is 0 lines. The only `src/` or `splits/` change since `16e75f1` is the new `src/juncmech/stats.py`.
- **Tests ✔:** 21/21 unit tests pass and the tree is clean.
- **Seals ✔:**
  - All 4 split TSV SHA256s match their ledgers.
  - None of the 4,317 VAL_DEV or VAULT_FINAL sample, donor, aliquot or specimen IDs appears anywhere under `results/`. Token matches outside ID columns are only arm, project and class labels, which are shared by design (see B7).
  - Guards come first in `gate1`, `gate2b` and the verifiers. The Gate 1 loop drops multi-sample rows only to build the guard key, which is harmless.
  - In `gate2a`, RNA `usecols` is built from the guard's donors, so it follows whichever split is run.
  - The diff since `16e75f1` contains no IPs, AWS keys or host names. "CRISPR" appears only as the svCapture KO-label metadata column.
- **B8a ✔:** `verify_amplicon_coordinates.py` now covers all 4,725 interchromosomal junctions (23,329 in total).
  - Blunt calls score `m_exact == 0` in 3,024/3,024 intra and 855/855 inter junctions (100% in all 8 strata). This check can genuinely fail: an off-by-one cut gives `m = 0` only about 56% of the time.
  - Insertion length equals |hl| in 4,465/4,465.
  - `+-`/`-+` strand is canonical in 1,324/1,339 intra `+-`, 370/372 intra `-+`, 111/112 inter `+-` and 113/114 inter `-+`, with 0 reverse-complement errors.
  - `++`/`--` sit near 50/50, consistent with the documented 1-bit ambiguity.
  - Inter `-+` MH ≥ hl after the shift is 676/746 = 90.6%, which only just clears the 0.90 assertion. It is worth watching, but there is no evidence of a bug.
- **B8b ✔:**
  - `pcawg_amplicon_provenance_dev.json`: 19,817/19,817 DEV rows are imprecise.
  - `verify_rna_provenance.py` keeps only the header and the feature column, plus a SHA256. Python still reads the bytes of each line; that is acceptable and noted.
  - 790 DEV columns and 698 donors.
- **B6 ✔ (substance):**
  - `mixture_chance_null.py` uses only `chr21`/`chr22` (`chr18`–`chr20` excluded), a fixed seed and no sample data.
  - The component is renamed alt-EJ / MH-mediated (TMEJ-compatible), and the Gate 1 collapse is stated as failed. Correct.
  - The chance-null value is misreported; see steer 18.
- **B3 ✔:** the MAD2L2/SHLD1/REV7 claims are withdrawn. Histology-adjusted OLS with BH across 9 biomarkers is in the report, and the orthogonal POLQ criterion is stated as not met.
- **B4 ✔:** Δ_TMEJ is out of the primary endpoints. The shrinkage cause and "positive Δ conservative" are removed, and the bias warning is kept.
- **B7 ✔:**
  - Gate 1 VAL_DEV is pre-registered as within-batch technical replication.
  - LOPO macro AUROC (0.8519) and clone-deduplicated AUROC (0.9643) are reported. Not recomputed by the auditor.
- **B2 ✔ (report honesty):** "outperforms ID6" is stated as NOT MET, with paired CIs and burden-matched baselines. Its pre-registered endpoint is a different matter; see steer 16.
- **B5 ✔ (inference machinery):**
  - `patient_clustered_pathway_contrast` resamples patients and uses fixed uniform-prior responsibilities, so there is no per-patient Dirichlet shrinkage.
  - n-matched bands and paired Wilcoxon tests are reported, and pooled CIs are patient-clustered.
  - The n-shrinkage confound from Pass 1 is gone.
- **W9–W14 ✔:** reflected in the reports, the notebook and the pre-registration. Gate 0 now shows 56.0 (83% ≥ 15), and the `chr18`–`chr20` scope is documented in PREREG §3. The exception is the chance-null figure (steer 18).

### Pass 2 Steers

**15. [BLOCKING] The pre-registration cannot be run as written (residual of B1).**

The frozen scripts do not compute what `docs/PREREG_VAL_DEV.md` specifies, and VAL_DEV must not be analysed by hand after unsealing.
- **(a) Family 3 multiplicity:**
  - The pre-registration says BH across m = 4 (P1–P4).
  - `gate2b_ecdna_deconvolution.py:384-445` instead applies BH across all 16 class × pathway contrasts, including the exploratory FAN and Complex ones.
  - G2B-P4 (`svtype_patient_clustered_tests`) is not in any BH set.
- **(b) Family 2 "Holm across m = 3" is not what is executed:**
  - P1 uses p < 0.0167, i.e. Bonferroni.
  - P2 and P3 use unadjusted 95% CIs, which is one-sided α = 0.025 each.
  - The family-wise error is therefore not controlled at 0.05 as claimed.
  - Either specify Holm on bootstrap p-values (or (1 − α/3) CIs), or declare an explicit fixed-sequence gatekeeping order.
  - Do the same explicitly for Family 1.
- **(c) G1-P2 is not computed by any frozen script.**
  - It specifies a one-sided MWU on `tins_ge15_frac` across all LOW_APH cell lines, plus the POLQ_KO median ≤ 0.01.
  - `gate1_polq_benchmark.py:635` runs an MWU only on `pi_bio_TMEJ`, and only in HCT116.
- **(d) No decision rule:**
  - The plan does not say what counts as success for each family or for AUDIT 2 overall (all primaries? per family?).
  - It does not say what is reported when the junction-weighted and patient-weighted lenses disagree (see steer 19).
- **Fix:**
  - Commit `scripts/evaluate_prereg_val_dev.py`. It should read only the summary/TSV outputs of a named split and emit pass/fail per endpoint using the exact multiplicity rule.
  - Run it on the DEV outputs now and commit the DEV result.
  - Amend the pre-registration with the decision rules.
  - Model code stays frozen.

**16. [BLOCKING] G2A-P1 tests against burden only, not the ID6 baseline; the "genuine burden-independent value" claim overstates what DEV shows (residual of B2).**

Auditor recomputation on `results/gate2a/gate2a_per_tumor_dev.tsv` (DEV): 29 BRCA-biallelic vs 1,031 tumours without an HRR driver, unpenalised logistic LRT for `pi_bio_TMEJ`.

| Base model | β (`pi_bio_TMEJ`) | χ² | p |
|---|---:|---:|---:|
| `log1p(n_jxn_all)` (replicates the builder) | +11.25 | 45.6 | 1.5e-11 |
| + `log1p(id6_count)` | +7.89 | 5.81 | 0.016 |
| + `id6_frac` | +7.07 | 3.93 | 0.047 |
| Histology fixed effects (6 histologies with ≥ 1 case, n = 373), burden only | +8.71 | 9.95 | 1.6e-3 |
| Histology fixed effects + `log1p(id6_count)` | +6.34 | 1.86 | 0.17 |

What this shows:
- `pi_bio_TMEJ` alone (AUROC 0.9906) is level with `id6_frac` (0.991).
- G2A-P2 picks the weakest proportion baseline as its comparator: `exact_mh2_frac_all`, AUROC 0.926.
- As pre-registered, P1 and P2 can both pass on VAL_DEV without showing any value beyond ID6, which is the blueprint's named baseline. That is the vs-background rescue the charter warns about.
- The builder's LRT also uses an L2-penalised sklearn fit (`C=10`) on unstandardised covariates. The conclusion is unchanged, but an LRT should use unpenalised fits.

**Fix:**
- Re-specify G2A-P1 as the LRT over `log1p(n_jxn_all) + log1p(id6_count)` (unpenalised), stratified by histology among histologies with ≥ 1 case, or as a conditional logistic model.
- Add `id6_frac` as the G2A-P2 comparator (non-inferiority or superiority, stated in advance), or relabel P2 as "vs exact-MH only".
- Keep the burden-only LRT as secondary.
- In the report and notebook, state that value beyond ID6 is not established on DEV.
- If the honest DEV answer is "no value beyond ID6 within histology", record it as a pivot rather than carrying it into VAL_DEV as a model claim.

**17. [BLOCKING] G2B-P1 (ecDNA vs BFB, alt-EJ/TMEJ) restates SV-type composition; G2B-P3 is partly compositional.**

From `gate2b_summary.json` → `svtype_patient_clustered_tests`, ecDNA − BFB `altEJ_TMEJ` within each SV type (DEV):

| SV type | Difference | p | MWU p (patient-weighted) |
|---|---:|---:|---:|
| Deletion-like | +0.014 | 0.58 | 0.89 |
| Duplication-like | −0.043 | 0.21 | |
| Foldback | −0.020 | 0.33 | |
| Inversion | −0.003 | 0.90 | |

All four are null, and they don't agree in direction.
- The pooled −0.057 comes from BFB junctions being 63% foldback (1,200/1,906) against 15% for ecDNA (308/2,094).
- AmpliconArchitect calls BFB from foldback architecture, so this endpoint is close to definitional (inference from tool design).
- G2B-P3 (SSA, ecDNA vs Linear): Linear junctions are 47% deletion-like against 26% for ecDNA, and SSA is concentrated in deletion-like junctions.
  - Rough direct standardisation from the pooled EM table roughly halves the pooled gap. This is auditor inference from §4 of the report, using EM π rather than the q-rate.
  - Linear SSA is still higher within the deletion-like and duplication-like types.

The MMBIR-like contrasts are the ones that hold up when SV type is controlled, and they should carry the mechanistic claim:
- P4 deletion-like: +0.096, p = 5e-4, patient-weighted MWU p = 2.3e-4.
- Inversion: +0.071, p = 0.003.
- Duplication-like: +0.052, p = 0.045.

**Fix:**
- Re-specify G2B-P1 and P3 as SV-type-standardised, patient-clustered contrasts: stratify by `sv_type`, weight by ecDNA type composition, and bootstrap over patients. Alternatively, demote P1 to a descriptive or compositional endpoint explicitly labelled non-mechanistic.
- Replace "robust surviving signal" in the report, notebook and handoff to match.

**18. [WORDING] The mixture chance null is misreported.**
- `results/mixture_chance_null_dev.json` gives π_TMEJ of 0.078–0.086 and π_cNHEJ of 0.91–0.92 in the strict regime, and 0.047–0.060 in the nuisance regime.
- The notebook, Gate 1 and Gate 2B reports, handoff and pre-registration say "0.05–0.06" or "~0.06" and "cNHEJ 0.94".
- Report it as "≈ 0.05–0.09 depending on regime". The conclusion against the 0.658 POLQ_KO floor is unchanged.

**19. [WORDING] Name the Gate 2B estimand and drop "robust" for G2B-P2.**
- `cluster_rate` is a junction-weighted mean of fixed uniform-prior (1/5) posterior responsibilities.
  - It is not π_bio, and it is not prior-free; "zero-shrinkage" should read "fixed uniform prior, no per-patient shrinkage".
  - Within strata it can disagree in sign with the EM π_bio tables. Deletion-like TMEJ: EM pooled BFB 0.520 > ecDNA 0.443, while the q-rate difference is +0.014.
- G2B-P2 (ecDNA vs BFB, MMBIR-like, +0.036) holds only under junction weighting. Weighted per patient, the means are 0.232 vs 0.231 (MWU p = 0.37), the medians 0.202 vs 0.208, and the paired Wilcoxon p = 0.12.
- Name the estimand in the pre-registration and reports. Pre-specify the patient-weighted lens as a mandatory sensitivity analysis, with a reporting rule for when it disagrees (see 15d).

**20. [WORDING] Margin and power statements in the pre-registration.**
- **G2A-P3 margin:**
  - The 0.02 margin at a 0.99 ceiling allows a drop to about 0.97.
  - That is wider than the whole gap between ID6 and raw `n_jxn_all` (0.0074).
  - Justify it or tighten it (for example to 0.01).
- **Gate 1 MDE:**
  - The quoted MDE (~0.83) is for an MWU against 0.5. The auditor's binormal simulation at 18 vs 7 gives ≈ 0.80 at 80% power (one-sided α = 0.05) and ≈ 0.84 at α = 0.025.
  - G1-P1's actual criterion is paired superiority over `baseline_exact_mh2_frac` plus a point AUROC ≥ 0.80, and its power is not stated.
  - Say so.

### What AUDIT 1 needs to clear (Pass 3, scoped to steers 15–20)
- An amended `docs/PREREG_VAL_DEV.md` and a committed, DEV-tested `scripts/evaluate_prereg_val_dev.py` (steer 15).
- Re-specified G2A-P1 and P2 (steer 16) and G2B-P1 and P3 (steer 17), with their DEV values reported.
- Wording fixes for 18–20.
- Core model files byte-identical; VAL_DEV and VAULT_FINAL untouched.
- If 16 or 17 leave Gate 2A or 2B without a model-specific signal on DEV, record the pivot in `LAB_NOTEBOOK.md`. Narrowing the primaries to the surviving controlled contrasts (for example G2B-P4) is acceptable.

### Pass 2 scope
- **Read by auditor (full):**
  - `CLAUDE.md`, `AUDIT_STATE.md`, `docs/PREREG_VAL_DEV.md`, `docs/audit/HANDOFF_AUDIT_1_PASS2.md`
  - `LAB_NOTEBOOK.md` (Entry 004 only)
  - `src/juncmech/stats.py`, `src/juncmech/coords.py`, `scripts/verify_amplicon_coordinates.py`
  - `results/gate1/GATE1_REPORT.md`, `results/gate2a/GATE2A_REPORT.md`
  - `results/coordinate_verification_amplicon_hmf.json`, `results/mixture_chance_null_dev.json`, `results/pcawg_amplicon_provenance_dev.json`, `results/pcawg_rna_provenance.json`
- **Read by auditor (partial):**
  - `scripts/gate2b_ecdna_deconvolution.py`: lines 30–190 and 290–550, plus grep.
  - `scripts/gate2a_pcawg_deconvolution.py`: lines 555–634, plus grep for guard, usecols and LRT.
  - `scripts/gate1_polq_benchmark.py`: lines 192–206, plus grep for endpoints and outputs.
  - `scripts/verify_rna_provenance.py`: lines 25–66.
  - `scripts/mixture_chance_null.py`: grep for chromosomes, seed and split.
  - `src/juncmech/mixture.py`: `score_junction_posteriors_fixed_prior` only; the module is unchanged since `86f215c`.
  - `results/gate2b/GATE2B_REPORT.md`: §1–4.
  - `results/gate2b/gate2b_summary.json`: patient-clustered and SV-type blocks.
  - `results/gate0/GATE0_REPORT.md`: grep.
  - `splits/*.md`: ledger rows.
  - Split TSVs: ID columns only, for the leak scan.
  - `git diff 16e75f1..HEAD`: stat, plus a secrets grep.
- **Analysed (DEV only):** `results/gate2a/gate2a_per_tumor_dev.tsv` (steer 16 LRTs).
- **Not read:**
  - `tests/test_core_invariants.py` (executed, 21/21 OK).
  - `scripts/verify_pcawg_amplicon_imprecise.py` beyond its guard line.
  - The `scripts/verify_svcapture_coordinates.py` diff.
  - Gate 1 LOPO and clone-dedup code, and `results/gate1/{gate1_summary.json,gate1_per_sample_dev.tsv}`. B7's numbers were accepted as reported, not recomputed.
  - `results/gate2a/gate2a_summary.json`, and the RNA OLS and Δ_TMEJ code in `gate2a`. B3 and B4 were checked against the report only.
  - `results/gate2b/gate2b_hmf_per_sample_class_dev.tsv`.
  - The `docs/DATA_INVENTORY.md` diff.
  - Earlier `LAB_NOTEBOOK.md` entries.
  - `AGENTS.md`, `docs/SCIENTIFIC_BLUEPRINT.md`, `docs/DEV_INSIGHTS.md` (not re-read; covered in Pass 1).
- **Data touched:**
  - DEV result files and JSON summaries.
  - Split ledgers and ID columns, for hashing and the leak scan.
  - No VAL_DEV or VAULT_FINAL rows. No pipeline code edited. No reruns of pipeline scripts.
- **Inference (not verified here):**
  - That AmpliconArchitect's BFB call is driven by foldback architecture (from tool design, recalled).
  - The direct-standardisation estimate for SSA in steer 17 (from pooled EM tables, not the q-rate).
  - The binormal assumption in the MDE simulation.


---

## AUDIT 1 — Pass 3 — 2026-12-04 (scoped to Pass 2 steers 15–20)

- **Commit audited:** `5736167` (v0.5). HEAD is `6cd333e`; the only changes after `5736167` are `AUDIT_STATE.md` and `docs/audit/HANDOFF_AUDIT_1_PASS3.md`.
- **Auditor:** Claude Fable, read-only, no helper agents. Every ✔ was recomputed by the auditor on DEV artifacts.

### Verdict: AUDIT 1 NOT CLEARED at `5736167`. It clears automatically once steers 21 and 22 land, with no further full pass.

- Steers 15–20 are substantively resolved (✔ below).
- Two text-only defects remain. They must be fixed before unsealing, because VAL_DEV is one-shot and the scripts are frozen at unseal:
  - **Steer 21:** the pre-registration calls a failing family "falsified", but Family 3 is underpowered.
  - **Steer 22:** the frozen `gate2a` script hard-codes a significance claim.
- **AUDIT 1 is CLEARED at the first commit whose diff against `5736167` meets all of these conditions:**
  - It touches only `docs/PREREG_VAL_DEV.md`, report-text strings in `scripts/gate2a_pcawg_deconvolution.py` and `scripts/gate2b_ecdna_deconvolution.py`, the regenerated DEV report `.md` files, `LAB_NOTEBOOK.md`, `AUDIT_STATE.md` and handoff files.
  - It makes no change to analysis logic, `scripts/evaluate_prereg_val_dev.py`, `src/` or `splits/`.
  - `results/prereg_eval_dev.json` is byte-identical.
- O.J.R. or the auditor can verify that commit from its `git diff --stat` and the diff itself. The builder may then unseal VAL_DEV and run the 4 frozen commands.

### Verified at `5736167`
- **Core model unchanged ✔:** `git diff 86f215c 5736167 -- src/juncmech/{mixture,gapped_mh,tins}.py` is 0 lines.
- **Tests and seals ✔:** 21/21 tests pass and the tree is clean. All 4 split TSV SHA256s still match the ledger. The v0.5 diff adds no data reads; the new evaluator reads only `results/` outputs for the named split.
- **Steer 15 ✔ (`scripts/evaluate_prereg_val_dev.py`):**
  - `holm_adjust` is a correct step-down with a monotonicity carry ✔. A synthetic check of [0.01, 0.04, 0.03] gives [0.03, 0.06, 0.06].
  - Family 3 applies BH to exactly the m = 3 primaries.
  - The one-sided bootstrap p uses the finite-sample (1 + #{Δ* ≤ margin})/(B + 1) form.
  - In Family 3, the two-sided cluster p is used for the directional test, and a wrong sign is set to p = 1. That is conservative.
  - G1-P2 is a one-sided MWU on `tins_ge15_frac` across all LOW_APH lines plus the POLQ_KO median check. On DEV that is 36 active vs 14 blocked.
  - The family and overall decision rules and the discordance labels match the pre-registration.
  - Input paths match what the frozen scripts write for VAL_DEV: `gate1_per_sample_val_dev.tsv`, `gate2a_per_tumor_val_dev.tsv` and `gate2b_summary_val_dev.json`.
  - Re-running all three family evaluators in memory reproduces `results/prereg_eval_dev.json` exactly ✔.
- **Steer 16 ✔:**
  - The Gate 2A pivot is recorded in the pre-registration, Entry 005 and the evaluator.
  - The evaluator's unpenalised LRTs reproduce the Pass 2 values ✔: burden only χ² = 45.587 (p = 1.46e-11); burden + ID6 χ² = 5.812 (p = 0.0159). Its histology + ID6 model gives p = 0.2467. That is consistent with the auditor's p = 0.17, which had a burden term added; both are null.
  - Family 2 is now non-inferiority to `id6_count` at margin 0.01, plus superiority over exact-MH only. Both are honestly labelled.
  - The residual report claim is covered by steer 22.
- **Steer 17 ✔:**
  - The pooled TMEJ contrast is demoted as compositional in the pre-registration and the Gate 2B scope note.
  - Family 3 consists of three SV-type-controlled MMBIR-like contrasts, all concordant on DEV. Selecting them on DEV is legitimate before unsealing.
- **Steers 18–20 ✔:**
  - The chance-null value is corrected everywhere live (no stale "~0.06" or "0.05–0.06" in the pre-registration, reports, state file or handoff).
  - The estimand is named, and the patient-weighted sensitivity is mandatory.
  - The margin is 0.01, and the MDE statement is corrected. Entry 004 is left as a historical record, which is fine.

### Pass 3 Steers

**21. [BLOCKING] Family 3 is underpowered on VAL_DEV, yet the decision rule logs a failing family as "falsified".**

Auditor estimate: take the DEV standard errors from the 95% CIs and scale them by √(1,314 / 439 HMF patients) ≈ 1.73.

| Endpoint | Expected VAL_DEV z |
|---|---:|
| G2B-P1 | ≈ 3.1 |
| G2B-P2 | ≈ 1.7 |
| G2B-P3 | ≈ 2.0 |

Simulating the Family 3 rule (P1 at q < 0.05 and ≥ 2/3 primaries passing) with independent normal estimates:
- P(PASS) ≈ 0.54 if the DEV effects are exactly true.
- P(PASS) ≈ 0.24 if the true effects are 75% of DEV, which is plausible given the effects were selected on DEV.

That is inference with approximations, but the order of magnitude is clear. A FAIL is therefore weak evidence of absence, and "falsified" would misstate it.

**Fix (pre-registration text only):**
- Add a pre-registered expected-power line per family, at least for Family 3. Family 2 is optional, with about one-third of the DEV positives expected.
- Replace "falsified" with a pre-registered rule. A family that fails is reported as "not replicated (inconclusive at expected power X)" unless its point estimate is ≤ 0, or its 95% CI excludes the DEV effect. Only then is it "contradicted".
- Optionally restructure Family 3 so that G2B-P1 (expected power ≈ 0.84) is the sole gate, with P2 and P3 as secondary.
- The builder chooses. The choice must be committed before unsealing.

**22. [BLOCKING] The frozen `gate2a` script hard-codes a significance claim and a penalised LRT into its report.**
- `scripts/gate2a_pcawg_deconvolution.py:791` always prints "Burden-adjusted `pi_bio_TMEJ` adds significant independent information above `log1p(n_jxn_all)`", whatever p the VAL_DEV run produces.
- That p comes from the L2-penalised fit at lines 602–603.
- `results/gate2a/GATE2A_REPORT.md:5` still carries the sentence. It was not edited in v0.5, even though steer 16 asked for the report wording to change.

**Fix:**
- Make the sentence conditional on the computed p, or delete it.
- Point readers to the evaluator's unpenalised LRTs, including "value beyond ID6 within histology not established on DEV".
- Regenerate only the DEV report text.
- Optionally, in the same commit: retitle `GATE2B_REPORT.md` §2 from "Zero-Shrinkage Contrasts" to "fixed-uniform-prior … (exploratory; BH over 16 class × pathway contrasts)" in `scripts/gate2b_ecdna_deconvolution.py`'s report strings, so the pooled 16-test q-values are not mistaken for Family 3 primaries.

### Pass 3 scope
- **Read by auditor (full):**
  - `docs/audit/HANDOFF_AUDIT_1_PASS3.md`, `docs/PREREG_VAL_DEV.md`, `scripts/evaluate_prereg_val_dev.py`, `results/PREREG_EVAL_DEV.md`
  - `git diff 21d8b70 5736167` for `LAB_NOTEBOOK.md` (Entry 005, lines truncated at about 600 characters, so the tails were read separately), `scripts/gate1_polq_benchmark.py`, `scripts/gate2b_ecdna_deconvolution.py`, `results/gate1/GATE1_REPORT.md` and `results/gate2b/GATE2B_REPORT.md`
- **Read by auditor (partial):**
  - `AUDIT_STATE.md` (header and steer rows 15–20).
  - `results/prereg_eval_dev.json` (compared programmatically, not read line by line).
  - Grep only: `scripts/gate2a_pcawg_deconvolution.py` (lines 602–603 and 791), `results/gate2a/GATE2A_REPORT.md` (line 5), `results/gate2b/GATE2B_REPORT.md` (lines 4, 16, 62).
  - The split TSVs: split-column counts only.
- **Not read:**
  - `CLAUDE.md` (in context from the charter).
  - The `docs/audit/AUDIT_LOG.md` additions in the v0.5 diff (which are my own Pass 2 entry) and `docs/audit/HANDOFF_AUDIT_1_PASS2.md` (read in Pass 2).
  - Everything outside steers 15–20: core modules (only diffed), `tests/` (executed, 21/21), and every other script and result.
- **Data touched:**
  - DEV result files only. The evaluator was imported and run in memory, so nothing was written to the repo.
  - No VAL_DEV or VAULT_FINAL rows. No pipeline code edited.
- **Inference:** the steer 21 power figures rest on a normal approximation, SEs scaled by patient-count ratio, independence between endpoints (P1 and P3 share ecDNA deletion-like patients, so in reality they are positively correlated), and a 75% winner's-curse scenario.


---

## AUDIT 2 — VAL_DEV Replication Verification — 2026-12-04

- **Commits audited:**
  - `ce2cb2d` (v0.5.1): the AUDIT 1 automatic-clearance commit.
  - `fc6ccfc` (v0.5.2): the VAL_DEV run and AUDIT 2 handoff.
- **Auditor:** Claude Fable, read-only, no helper agents. Every ✔ was recomputed by the auditor.

### Verdict
**The VAL_DEV replication is VERIFIED VALID, and the reported outcome is correct:**
- Family 1 PASS.
- Family 2 PASS.
- Family 3 FAIL:
  - G2B-P1 is contradicted.
  - G2B-P2 and P3 are not replicated (inconclusive at the low pre-registered power).

**Proceeding to VAULT_FINAL (AUDIT 3) on Families 1 and 2 is CLEARED in principle, but VAULT_FINAL must not be unsealed until steers 23–25 land.** Run as-is, the frozen tooling would force spending, or crash on, the HMF VAULT_FINAL cohort for the retired Family 3, and it would unseal every cohort at once. The conditions for automatic clearance of that preparation commit are given under "AUDIT 3 pre-unseal clearance" below.

### (1) `ce2cb2d` met every AUDIT 1 Pass 3 automatic-clearance condition ✔
- **Files changed:**
  - `docs/PREREG_VAL_DEV.md`
  - Report-text strings only in `scripts/gate2a_pcawg_deconvolution.py` (line 791) and `scripts/gate2b_ecdna_deconvolution.py` (§2 heading)
  - Regenerated `GATE2A_REPORT.md` and `GATE2B_REPORT.md` (one line each)
  - `AUDIT_STATE.md`, `docs/audit/HANDOFF_AUDIT_1_PASS3.md`
  - `docs/audit/AUDIT_LOG.md`. This file is not on the whitelist, but its diff is 0 removed lines, and the added text is byte-identical to the auditor's own Pass 3 entry. It is accepted.
- **Unchanged:** no change to analysis logic, the evaluator, `src/` or `splits/`, and `results/prereg_eval_dev.json` is byte-identical.
- **Steer 21:** per-family expected power plus a "not replicated (inconclusive) vs contradicted" interpretation rule, committed before unsealing.
- **Steer 22:** the hard-coded significance sentence is removed.

### (2) Nothing but the seal changed between `ce2cb2d` and the VAL_DEV run ✔
- Over `ce2cb2d..fc6ccfc`:
  - The diff of `scripts/` and `src/juncmech/{mixture,gapped_mh,tins,stats,coords,tracks}.py` is 0 lines.
  - The core model has a 0-line diff since `86f215c`.
  - The only code change is in `src/juncmech/splits.py`: `SEALED_SPLITS = frozenset({"VAULT_FINAL"})`.
  - Tests were updated to assert that VAL_DEV loads, that VAL_DEV is disjoint from DEV (91/32 Gate 1 samples; 439 HMF patients), and that VAULT_FINAL still raises `PermissionError`.
  - No DEV result file changed.
- **Timing:** `ce2cb2d` was committed at 14:31:22 UTC, and the VAL_DEV outputs are timestamped 14:33–14:37. That is consistent with a single run on the cleared code.
  - Inference: the auditor cannot prove that the working tree at run time equalled `ce2cb2d` plus the seal edit. The committed scripts are identical, and re-evaluation reproduces the outputs.

### (3) VAULT_FINAL stayed sealed ✔
- All 4 split SHA256s match the ledger.
- None of the 2,178 VAULT_FINAL sample, donor, aliquot, specimen or patient IDs appears anywhere under `results/`.
- The guard still raises on VAULT_FINAL for all three cohorts (in the tests).

### Re-verification of the pre-registered evaluation ✔
- **Reproduction:** importing `scripts/evaluate_prereg_val_dev.py` and running all three family evaluators in memory on the persisted VAL_DEV outputs reproduces every family block of `results/prereg_eval_val_dev.json`. Nothing was written to disk.
- **Family 1 (10 active vs 7 blocked; HCT116 13, HF1 4):**
  - Recomputed from `gate1_per_sample_val_dev.tsv`: AUROC `pi_bio_TMEJ` 0.9429 vs exact-MH 0.5857, and `tins_ge15_frac` one-sided MWU p = 0.0225.
  - POLQ_KO `tins_ge15_frac` = [0, 0.0192, 0, 0], median 0.
  - G1-P1 raw one-sided bootstrap p = 0.020; G1-P2 MWU p = 0.0225. Holm gives 0.040 for both, so both pass.
  - Note: all 11 VAL_DEV projects also occur in DEV. This is within-batch technical replication only, as pre-registered.
- **Family 2 (12 BRCA-biallelic vs 338):**
  - Recomputed AUROCs: activity 0.9847, `id6_count` 0.9842, `pi_bio_TMEJ` 0.979, exact-MH fraction 0.8918.
  - G2A-P1 (non-inferiority, margin −0.01) p = 0.0015; G2A-P2 Holm p = 0.0010. Both pass.
  - Secondary diagnostics confirm the DEV pivot on VAL_DEV:
    - LRT over burden + ID6: p = 0.48.
    - LRT over histology + ID6: p = 0.31.
    - `pi_bio_TMEJ` non-inferiority to `id6_frac` fails: p = 0.137, Δ = −0.0035.
- **Family 3:**

  | Endpoint | Estimate | 95% CI | BH q | Patient-weighted | Pre-registered label |
  |---|---:|---|---:|---|---|
  | G2B-P1 | −0.0126 | [−0.071, 0.048] | 1.0 | +0.008, p = 0.67 | Contradicted: estimate ≤ 0, and the CI excludes DEV's +0.0957 ✔ |
  | G2B-P2 | +0.0335 | [−0.019, 0.086] | 0.34 | | Inconclusive: the CI contains DEV's +0.0711 ✔ |
  | G2B-P3 | +0.0428 | [−0.006, 0.094] | 0.23 | Concordant, p = 0.011 | Inconclusive: the CI contains DEV's +0.0607 ✔ |

  - The Family 3 rule fails because G2B-P1 fails. The "contradicted" and "inconclusive" labels are applied by hand from the pre-registered mechanical rule; the evaluator emits only FAIL. The auditor confirms each label.
- **Overall:** PARTIAL PASS. Per the decision rule, Families 1 and 2 advance and Family 3 is retired ✔.

### What the passing families support (claim discipline for AUDIT 3)
- **Family 1:**
  - Within-batch technical replication that `pi_bio_TMEJ` ranks POLQ-active above POLQ-blocked svCapture samples better than exact-MH.
  - TINS collapses in POLQ-blocked samples.
  - This is not batch or cell-line generalisation, and the absolute collapse of `pi_bio_TMEJ` toward zero still fails.
- **Family 2:**
  - Junction-based TMEJ activity matches the ID6 count (non-inferior within 0.01 AUROC) and beats the one-line exact-MH fraction.
  - On both DEV and VAL_DEV it adds no demonstrated information beyond ID6.
  - No claim of mechanistic superiority over ID6 is licensed.

### AUDIT 2 Steers

**23. [BLOCKING — before VAULT_FINAL unseal] Scope the evaluator and the plan to Families 1 and 2.**
- `scripts/evaluate_prereg_val_dev.py --split VAULT_FINAL` unconditionally calls `evaluate_family3_gate2b`, which reads `gate2b_summary_vault_final.json`.
- Running AUDIT 3 as frozen would therefore either crash or require running `gate2b` on HMF VAULT_FINAL for a retired family, spending that cohort's only clean held-out test.
- `overall_pass` would also still require Family 3.
- **Fix:**
  - Commit `docs/PREREG_VAULT_FINAL.md`. Freeze Families 1 and 2 with identical endpoints, thresholds, directions, B, seeds and Holm m = 2 per family.
  - State the overall rule (F1 and F2), the claim language above, and the expected VAULT_FINAL arm counts and power. Gate 1 VAULT_FINAL has 30 samples; state its projects' overlap with DEV.
  - Add a `--families 1,2` option (or equivalent) to the evaluator, and have it emit the contradicted/inconclusive label mechanically.
  - List the exact commands. Gate 2B must not be among them.

**24. [BLOCKING — before VAULT_FINAL unseal] Keep HMF VAULT_FINAL sealed by making the seal per cohort.**
- `SEALED_SPLITS` is global, so removing `VAULT_FINAL` from it unseals PCAWG, Gate 1 and HMF together.
- HMF VAULT_FINAL (439 patients) is now the only clean held-out set for any future Gate 2B hypothesis:
  - HMF VAL_DEV is spent.
  - It has also been looked at through the exploratory VAL_DEV tables, so a hypothesis inspired by it cannot be tested there.
- **Fix:**
  - Make sealing per cohort, for example `SEALED = {("hmf_amplicon", "VAULT_FINAL")}`, and keep HMF VAULT_FINAL sealed during AUDIT 3.
  - Add tests asserting that HMF VAULT_FINAL still raises `PermissionError` while PCAWG and Gate 1 VAULT_FINAL load.
  - If O.J.R. instead wants to keep the option of new PCAWG or Gate 1 hypotheses, the same reasoning applies: running AUDIT 3 spends those cohorts' final held-out sets.
  - That is a director decision. Record it in `AUDIT_STATE.md` before unsealing.

**25. [BLOCKING — before VAULT_FINAL unseal] Don't promote exploratory VAL_DEV findings into VAULT_FINAL primaries.**
- The handoff says several exploratory VAL_DEV results "held cleanly": `Linear` SSA, FAN cNHEJ, BFB-foldback alt-EJ, and TINS calibration.
- They were seen on VAL_DEV, so they are not replications. Pooled ecDNA-vs-Linear SSA was flagged as partly compositional in Pass 2.
- **Fix:** if any is to be tested on VAULT_FINAL, pre-register it in `docs/PREREG_VAULT_FINAL.md` as a single-stage confirmatory test, explicitly labelled "selected after VAL_DEV". Otherwise report it as exploratory only.
- None may be added after VAULT_FINAL is unsealed.

**26. [WORDING] Correct the VAL_DEV report and the plan.**
- The plan assumed about 18 POLQ-active Gate 1 samples. VAL_DEV had 10 (10 vs 7) after the frozen inclusion filters.
  - Record the realised counts in `LAB_NOTEBOOK.md` and the AUDIT 3 plan.
  - The Family 1 pass sits at Holm p = 0.040 on 17 within-batch samples. Report it as such, not as a strong replication.
- `LAB_NOTEBOOK.md` Entry 006 is incomplete on two points; append a correction (Entry 007):
  - It says Gate 1 used "32 held-out samples"; 17 entered the evaluation.
  - Its Family 2 summary omits two VAL_DEV secondary diagnostics: the LRT over burden + ID6 (p = 0.48), and the failed `pi_bio_TMEJ` non-inferiority to `id6_frac` (p = 0.137).
- The handoff's "why Family 3 failed" explanation is post hoc and exploratory, from the heavily-rearranged ecDNA MMBIR-like collapse (0.035–0.047 vs 0.20–0.24). It must not be used to re-specify or rescue Family 3 on VAULT_FINAL.

### AUDIT 3 pre-unseal clearance (automatic, no further full pass)
AUDIT 3 may unseal VAULT_FINAL, for the cohorts O.J.R. records under steer 24, at the first commit after `fc6ccfc` whose diff meets all of these conditions:
- **(a) Scope of changes:** it touches only:
  - `docs/PREREG_VAULT_FINAL.md` (new)
  - the family-selection, label and output-naming logic in `scripts/evaluate_prereg_val_dev.py` (or a thin wrapper)
  - the seal granularity in `src/juncmech/splits.py`, plus tests
  - `LAB_NOTEBOOK.md`, `AUDIT_STATE.md` and handoff files.
- **(b) Unchanged:** no change to `scripts/gate*.py`, the core and statistics modules (`mixture`, `gapped_mh`, `tins`, `stats`, `coords`, `tracks`), or the split TSVs.
- **(c) Reproduction:** re-running the evaluator for Families 1 and 2 on `dev` and `val_dev` reproduces the existing family blocks byte-identically.
- **(d) Tests:** all tests pass, including the per-cohort seal assertions.

**Recommendation on the user's question:** proceed to AUDIT 3 on Families 1 and 2 once 23–26 land; there is no scientific need to delay it. Develop any new Gate 2B (ecDNA) hypothesis on DEV only, with HMF VAULT_FINAL kept sealed as its single clean test. The auditor's view: VAL_DEV HMF is no longer clean for that purpose.

### AUDIT 2 scope
- **Read by auditor (full):** `docs/audit/HANDOFF_AUDIT_2.md`, `LAB_NOTEBOOK.md` Entry 006, and the `AUDIT_STATE.md` status block (lines 8–16).
- **Read by auditor (diffs, full):**
  - `git diff 5736167 ce2cb2d` for `scripts/`, `docs/PREREG_VAL_DEV.md`, `results/`, and `docs/audit/AUDIT_LOG.md` (compared programmatically to the Pass 3 entry).
  - `git diff ce2cb2d HEAD` for `src/` and `tests/`.
- **Analysed programmatically (VAL_DEV outputs, read-only):** `results/prereg_eval_val_dev.json` (all blocks), `results/gate1/gate1_per_sample_val_dev.tsv`, `results/gate2a/gate2a_per_tumor_val_dev.tsv`, `results/gate2b/gate2b_summary_val_dev.json` (through the evaluator), and `results/gate1/gate1_per_sample_dev.tsv` (project overlap).
- **Split files:** ID columns for the VAULT_FINAL leak scan, and SHA256s.
- **Not read:**
  - `CLAUDE.md` (charter already in context).
  - `docs/PREREG_VAL_DEV.md` in full this pass (only its `ce2cb2d` diff; the rest was read in Pass 3).
  - `results/PREREG_EVAL_VAL_DEV.md` (the JSON it is rendered from was verified instead).
  - `results/gate{1,2a,2b}/GATE*_REPORT_VAL_DEV.md`, `results/gate1/gate1_summary_val_dev.json`, `results/gate2a/gate2a_summary_val_dev.json` beyond the evaluator's use, and `results/gate2b/gate2b_hmf_per_sample_class_val_dev.tsv`.
  - All exploratory VAL_DEV tables cited in handoff §2. Those claims are unverified and treated as exploratory.
- **Data touched:**
  - DEV and VAL_DEV result files only.
  - No VAULT_FINAL rows, and no raw cohort data (no tarball, MAF or RDS was opened).
  - No pipeline code edited. Nothing written to the repo except this log entry.
- **Inference:**
  - Run-time working-tree equivalence, from timestamps and reproduction.
  - That HMF VAL_DEV is contaminated for new hypotheses, since it was exposed through exploratory tables.


---

## AUDIT 3 — VAULT_FINAL Confirmation + Sense & Equation Audit — 2026-12-04

- **Commits audited:**
  - `a8b351c` (v0.5.3): pre-unseal preparation.
  - `c966359` (v0.5.4): the single-shot VAULT_FINAL run and AUDIT 3 handoff.
- **Auditor:** Claude Fable, read-only, no helper agents. Every ✔ was recomputed by the auditor.

### Verdict: AUDIT 3 CLEARS v0.5.4 for release, preprint and Hartwig DAR, strictly within the licensed claim boundaries below. HMF VAULT_FINAL (439 patients) is preserved for Option B.
- The confirmatory chain DEV → VAL_DEV → VAULT_FINAL is intact for Families 1 and 2.
- No final steer requires a rerun or a code change.
- Steers 27–30 are binding on the wording of release-facing text: the README or model card, preprint, release notes and DAR text.
- Steer 31 is binding before any Hartwig DAR data are ingested.
- The tagged v0.5.4 code should stay byte-frozen. Correct its overclaiming docstrings in an errata or model card, or in a later comment-only commit whose diff contains no code tokens.

### (1) `a8b351c` met every AUDIT 2 automatic pre-unseal condition ✔
- **(a) Scope ✔:** it touched only:
  - `docs/PREREG_VAULT_FINAL.md` (new);
  - `scripts/evaluate_prereg_val_dev.py`, in `main()` only: the `--families` option, the interpretation labels and output text. `evaluate_family{1,2,3}_*` are unchanged;
  - `src/juncmech/splits.py`: `SEALED_COHORT_SPLITS = {("hmf_amplicon", "VAULT_FINAL")}` and `_check_cohort_seal`, applied in all three guard loaders;
  - `tests/test_core_invariants.py`;
  - `LAB_NOTEBOOK.md` and `AUDIT_STATE.md`;
  - `docs/audit/AUDIT_LOG.md`. Its diff is 0 removed lines, and the added text is byte-identical to the auditor's AUDIT 2 entry, including the auditor's own scope fix.
- **(b) Unchanged ✔:** the diff of `scripts/gate*.py` and `src/juncmech/{stats,coords,tracks}.py` since `fc6ccfc` is 0 lines. The core `mixture`, `gapped_mh` and `tins` modules have a 0-line diff since `86f215c`. The split TSV SHA256s match the ledger.
- **(c) Reproduction ✔:** running `evaluate_family1_gate1` and `evaluate_family2_gate2a` in memory reproduces the committed Family 1 and 2 blocks byte-identically on `dev`, `val_dev` and `vault_final`.
- **(d) Tests ✔:** the suite passes. The HMF VAULT_FINAL `PermissionError` assertion (`tests/test_core_invariants.py:478-479`) is intact.
- **Director decision:** O.J.R.'s Option 1 is recorded in `LAB_NOTEBOOK.md` Entry 007 and `AUDIT_STATE.md`.

### (2) No code changed between `a8b351c` and the VAULT_FINAL run ✔
- **No code diff:** `git diff a8b351c c966359 -- src scripts tests splits` is 0 lines. The core model is byte-identical to `86f215c`.
- **Timing:** `a8b351c` was committed at 15:35:08 UTC. The VAULT_FINAL outputs are timestamped 15:36:01 (gate1), 15:38:22–48 (gate2a) and 15:38:59 (evaluator), in the pre-registered order. No Gate 2B VAULT_FINAL output exists.
- **Inference:** run-time working-tree equivalence is inferred from timestamps and exact reproduction, as in AUDIT 2.

### (3) HMF VAULT_FINAL stayed sealed ✔
- None of the 439 HMF VAULT_FINAL `sample_name` IDs appears in any file under `results/`.
- There are no `results/gate2b/*vault_final*` files.
- The guard raises for `("hmf_amplicon", "VAULT_FINAL")`.
- PCAWG VAULT_FINAL donors are disjoint from the DEV and VAL_DEV donors in the Gate 2A outputs (0 overlap with each).

### Re-verification of the VAULT_FINAL evaluation ✔
- **Family 1** (19 evaluated: 15 active vs 4 blocked, of which 2 are POLQ_KO and 2 ART558; HCT116 17, HF1 1, GM12878 1; all 12 projects also in DEV):
  - Recomputed from `gate1_per_sample_vault_final.tsv`: AUROC `pi_bio_TMEJ` 0.9167 vs exact-MH 0.4667.
  - `tins_ge15_frac` one-sided MWU p = 0.0183.
  - POLQ_KO `tins_ge15_frac` = {0.0032, 0}, median 0.0016.
  - G1-P1 raw p = 0.0140 and G1-P2 p = 0.0183. Holm gives 0.028 for both. **PASS** ✔
- **Family 2** (8 BRCA-biallelic vs 343; histologies: Breast 4, Liver, Ovary, Prostate, Panc-Endocrine 1 each):
  - Recomputed AUROCs: activity 0.9843, `id6_count` 0.9825, `pi_bio_TMEJ` 0.9741, exact-MH fraction 0.9085, `n_jxn_all` 0.9789.
  - G2A-P1 non-inferiority p = 0.0005 and G2A-P2 p = 0.0005, each Holm-adjusted to 0.0010. **PASS** ✔
  - The boundary diagnostics reproduce:
    - over burden: p = 0.039;
    - over burden + ID6: p = 0.90;
    - over histology + ID6: p = 0.48;
    - `pi_bio_TMEJ` vs `id6_frac`: non-inferiority not met (p = 0.12).
- **Overall:** PASS for all evaluated families, consistent across all three splits.

| Endpoint | DEV | VAL_DEV | VAULT_FINAL |
|---|---|---|---|
| G1-P1 AUROC (`pi_bio_TMEJ` vs exact-MH) | 0.9325 vs 0.5665 | 0.9429 vs 0.5857 | 0.9167 vs 0.4667 |
| G2A-P2 Δ (vs exact-MH fraction) | +0.064 | +0.087 | +0.066 |
| G2A-P1 Δ (vs `id6_count`) | +0.0005 | +0.0005 | +0.0018 |

### Sense & Equation audit (`src/juncmech/{mixture,gapped_mh,tins,stats}.py`, frozen since `86f215c`/`5736167`)
**Sound, and supports the licensed claims:**
- Every emission factor is a normalised PMF or Bernoulli. The hurdle-exponential is normalised for s ≥ 1.4. The clipping at s_int ≤ 6 and s_tins ≤ 10 leaves negligible tail mass.
- `fit_sample_mixture` is a deterministic, monotone-converging fixed-point iteration, so its output is a valid ranking score.
- The exact-MH tail P(P + Q ≥ m) = (1 + m(1 − p))pᵐ (sum of two iid geometrics) is correct. So is the two-arm extension maximum, 1 − (1 − p)².
- The TINS Poisson hit approximation counts positions × strands × flank splits. Real-genome shifted-window nulls show it is conservative in the strict regime (about 1.3–1.8% at a nominal 3.16%). It over-calls in nuisance regimes (up to 3.58% on VAL_DEV).
- `stats.py`:
  - the paired stratified bootstrap, Holm, BH and the patient-cluster bootstrap are correct;
  - the one-sided bootstrap p has the valid +1/(B + 1) floor.
- The licensed claims are rank and contrast claims, so they don't depend on the absolute calibration of π.

**Claim-relevant defects (documentation, not maths; see steer 27):**
- **E1:** `mixture.py:5` labels component 1 "TMEJ — Pol-theta". The licensed meaning is **alt-EJ / MH-mediated (TMEJ-compatible)**. POLQ-blocked samples still score 0.64–0.73 on VAULT_FINAL.
- **E2:** `mixture.py:10-11` says the emissions are "calibrated against locus-specific dinucleotide nulls". The emission tables are hand-set; only the MH and TINS surprise features are empirically calibrated.
- **E3:** the `fit_sample_mixture` docstring says "MAP" weights and "exact finite-sample 95% credible intervals".
  - The M-step is a posterior-mean update, (n_k + α)/(n + Kα), and α is applied again in `pi_bio`.
  - The fixed point is neither MAP nor a posterior.
  - The intervals are plug-in Beta intervals on soft counts, conditional on fixed emissions, and treat junctions as conditionally independent (naive-Bayes factors), which makes them overconfident.
  - Likewise, the `compute_delta_tmej` docstring says "exact Beta-difference CI"; Δ_TMEJ is uncalibrated (B4).
- **E4:** a `gapped_mh.py` comment calls `neg_log10_p_interrupted = max(exact, Fisher χ²₄)` "strictly super-uniform under the null".
  - Taking the larger surprise of two statistics is the smaller p-value, which is anti-conservative.
  - Fisher's method also assumes independent components.
  - It is calibrated only empirically, on decoys (strict 2.75% vs 3.16% nominal; nuisance 3.37%).
  - The mixture uses `interrupted_llr_gain_dinuc`, not this combined score, so no licensed claim depends on it. It must not be described as a calibrated p-value.

### Licensed claim boundaries (all that v0.5.4 may claim)
- **Family 1:** within-batch technical confirmation, across three splits, that `pi_bio_TMEJ` ranks POLQ-active above POLQ-blocked svCapture samples better than the exact-MH fraction, and that local TINS collapses with POLQ loss.
  - Not batch, clone or cell-line generalisation: all VAL_DEV and VAULT_FINAL projects occur in DEV.
  - Absolute collapse of `pi_bio_TMEJ` toward zero failed.
  - VAULT_FINAL had only 4 blocked samples, 2 of them POLQ_KO.
- **Family 2:** on short-read PCAWG MAFs, the junction-based TMEJ activity score (`pi_bio_TMEJ × log1p(eff_TMEJ)`) is non-inferior to the ID6 count (margin 0.01 AUROC) for BRCA-biallelic status. The proportion `pi_bio_TMEJ` beats the one-line exact-MH fraction.
  - No value beyond ID6 was shown, on any split (burden + ID6 LRT: p = 0.016 / 0.48 / 0.90).
  - `pi_bio_TMEJ` is not non-inferior to `id6_frac`.
  - The activity score is burden-weighted by construction.
- **Unmet or retired, and must be reported as such:**
  - Blueprint Gate 1 absolute collapse.
  - Gate 2(a) "outperforms ID6".
  - The orthogonal POLQ-mRNA criterion.
  - Short-read Δ_TMEJ (uncalibrated; no reversion calls).
  - Family 3 (G2B-P1 contradicted on VAL_DEV; P2 and P3 inconclusive).
  - Pooled ecDNA-vs-BFB alt-EJ (compositional).
- **Not tested at all:** the long-read eccDNA biogenesis aim in the project title.

### AUDIT 3 Steers (final)

**27. [WORDING — before release] Ship an errata or model card correcting E1–E4.** Do this without editing the tagged v0.5.4 code bytes; a later comment-only commit is acceptable if its diff contains no code tokens. Release text must use "alt-EJ / MH-mediated (TMEJ-compatible)", "plug-in conditional intervals" and "empirically calibrated surprise scores", never "Polθ fraction", "exact credible interval" or "calibrated p-value".

**28. [WORDING — preprint] Report the full three-split trajectory and every negative result.**
- Report every pre-registered endpoint on all three splits, not VAULT_FINAL alone.
- Include all the unmet and retired items above, with equal prominence to the passes, and the realised sample counts (Gate 1: 36/14, 10/7, 15/4; Gate 2A positives: 29/12/8).
- Report bootstrap p-values at the floor as bounds (p ≤ 0.001 after Holm), not exact values.
- Note that the stratified bootstrap with 8 positives (Family 2 on VAULT_FINAL) probably understates uncertainty near the AUROC ceiling (auditor inference).
- Do not pool splits into one headline AUROC.

**29. [WORDING — preprint/DAR] State the claim boundaries verbatim and don't extrapolate.**
- The abstract and DAR must not describe the model as a Polθ activity readout in tumours, a clinical BRCA/HRD classifier superior to ID6, a reversion detector, or evidence for ecDNA MMBIR. Each would exceed what Families 1 and 2 license.
- State the governance honestly: two-speed SANDBOX → confirmatory, three-split pre-registration, external audit, and Family 3 retired.

**30. [WORDING — release] Check data-use terms before any public release of per-sample outputs.**
- `results/` contains per-donor PCAWG rows and per-patient HMF (AmpliconRepository-derived) rows with pseudonymous IDs.
- Confirm the redistribution terms for the PCAWG open tier and the HMF-derived AmpliconRepository data before making the repo or supplementary tables public. Not verified by the auditor; inference.
- If in doubt, release aggregate tables only.

**31. [BLOCKING — before any Hartwig DAR data ingestion] Carry the HMF VAULT_FINAL seal through to DAR data.**
- The per-cohort seal is keyed on cohort `"hmf_amplicon"` and its 439 `sample_name`s.
- Hartwig DAR WGS for the same patients would arrive under a new cohort key, and possibly with different pseudonym IDs, bypassing the seal.
- Before ingestion:
  - commit an ID crosswalk (DAR ID ↔ AmpliconRepository `sample_name`, or patient-level ID);
  - extend `SEALED_COHORT_SPLITS` so that any DAR-derived cohort inherits VAULT_FINAL membership for those 439 patients;
  - add a test asserting a `PermissionError` on them;
  - freeze any Option B hypothesis on DEV-only data first.
- Otherwise the only clean held-out test for Option B is lost silently.

### AUDIT 3 scope
- **Read by auditor (full):**
  - `docs/audit/HANDOFF_AUDIT_3.md`, `docs/PREREG_VAULT_FINAL.md`, `LAB_NOTEBOOK.md` Entries 007–008
  - `src/juncmech/mixture.py`
  - `git diff fc6ccfc a8b351c -- src/juncmech/splits.py tests/ scripts/evaluate_prereg_val_dev.py`
- **Read by auditor (partial):**
  - `AUDIT_STATE.md` (status block, lines 8–16).
  - `src/juncmech/gapped_mh.py` lines 255–305, plus grep of all equations.
  - `src/juncmech/tins.py` lines 215–240 and 360–400, plus grep of all equations.
  - `src/juncmech/stats.py`: not re-read; read in full in Pass 2 and unchanged since `21d8b70`.
- **Analysed programmatically:**
  - `results/prereg_eval_{dev,val_dev,vault_final}.json`
  - `results/gate1/gate1_per_sample_{vault_final,dev}.tsv`
  - `results/gate2a/gate2a_per_tumor_{dev,val_dev,vault_final}.tsv`
  - `docs/audit/AUDIT_LOG.md` commit diff
  - `splits/hmf_amplicon_splits.tsv` (VAULT_FINAL IDs only) and split SHA256s
  - A recursive text scan of `results/`
- **Not read:**
  - `CLAUDE.md` (charter already in context).
  - `results/PREREG_EVAL_VAULT_FINAL.md` (its source JSON was verified instead).
  - `results/gate1/{GATE1_REPORT_VAULT_FINAL.md,gate1_summary_vault_final.json}` and `results/gate2a/{GATE2A_REPORT_VAULT_FINAL.md,gate2a_summary_vault_final.json}`.
  - The rest of `gapped_mh.py` (arm extraction and bulge scan) and of `tins.py` (the exact scan and substring search). Their behaviour was validated empirically in Passes 1–2 through the coordinate checks and nulls.
  - `coords.py` and `tracks.py` (read in Pass 1, unchanged).
  - `README.md`, `docs/SCIENTIFIC_BLUEPRINT.md` and `AGENTS.md` (not re-read).
- **Data touched:**
  - Result files only.
  - No HMF VAULT_FINAL rows, and no raw cohort data.
  - No pipeline code edited. Nothing written to the repo except this log entry.
  - A tracked-file secrets grep found only false positives (decimal numbers in data columns).
- **Inference:**
  - Run-time working-tree equivalence.
  - Bootstrap undercoverage at 8 positives.
  - Data-use terms (steer 30).
  - DAR pseudonym mapping (steer 31).

---

## AUDIT 4 — Option B (Family 4) Pre-Unseal Review — 2026-12-04 — `edc1faf` (`v0.6.0`)

**Verdict: CONDITIONALLY CLEARED to unseal HMF VAULT_FINAL.**
- I found no leak or confounder that invalidates the pre-registered test.
- The endpoints, Holm m = 2, the bootstrap and the power claims are sound.
- Before the unseal commit, a text-only fix is required: Steer 32 [BLOCKING] adds the missing licensed-claim boundary to the prereg. Steers 33–34 [WORDING] must land in the same commit.
- Once that commit meets the conditions in Steer 34, clearance is automatic, with no further audit pass. The single-shot command stays `python -u scripts/optionb_amplicon_mmbir_dev.py --split VAULT_FINAL`, with zero code changes.

### (1) Seal and core integrity — VERIFIED
- **Seal still in place.** `src/juncmech/splits.py` still has `SEALED_COHORT_SPLITS = {("hmf_amplicon", "VAULT_FINAL")}`. `load_hmf_amplicon_split_guard` raises `PermissionError` in `_check_cohort_seal` before the manifest or tar is read. In the script, the guard runs before `OUT_DIR.mkdir`, and `guard.allow_sample(sn)` is the first content-bearing statement in both tar-member loops. Only the `isfile`/name-suffix checks precede it, and those parse no content.
- **Code unchanged.** `git diff c966359 edc1faf -- src/` adds only the new `src/juncmech/tins_1mm.py`. The confirmatory script does not import it. `mixture.py`, `gapped_mh.py` and `tins.py` have 0 diff vs `86f215c`. `stats.py`, `coords.py`, `tracks.py` and `splits.py` have 0 diff vs `c966359` (v0.5.4). `scripts/gate*.py` and `scripts/evaluate_prereg_val_dev.py` have 0 diff vs `a8b351c`.
- **Tests.** `tests/` gains only `test_tins_1mm_rescue_and_tandem_guard` and `test_optionb_mmbir_primitives`. The HMF VAULT_FINAL `PermissionError` test is intact, and `python -m unittest tests.test_core_invariants` runs 23 tests, OK.
- **No VAULT_FINAL IDs in results.** None of the 439 HMF VAULT_FINAL `sample_name`s from the manifest appears in any text file under `results/` (recursive whole-word scan). No Option B `val_dev` or `vault_final` outputs exist.
- **DEV reproducibility.** The frozen script was re-run on `--split DEV` at `edc1faf`, with `OUT_DIR` redirected to the auditor scratch directory (2 min 45 s). All three outputs, `optionb_amplicon_mmbir_dev.tsv`, `optionb_mmbir_summary_dev.json` and `OPTIONB_MMBIR_REPORT_DEV.md`, are byte-identical (`cmp`) to the committed files. The DEV results are therefore regenerated by committed code.

### (2) Decoy, distance exclusion, `S_dinuc` and parity — no hidden leak found
- **Decoy construction is sound.**
  - Each kept own segment gets exactly one same-chromosome decoy of equal length.
  - The decoy overlaps no own interval and no earlier decoy on that chromosome (half-open overlap test, unit-tested). It sits at least 10 kb from the chromosome ends and passes the N-run cap.
  - Own segments without a valid decoy are dropped from both spaces, and `assert total_bp_own == total_bp_decoy` holds per amplicon.
  - The decoy search passes `cut = -999999`, so the decoy has no ±100 bp exclusion. That is conservative: the decoy gets slightly more searchable space.
- **Distance exclusion is correct.**
  - `mdist` is the minimum endpoint distance to `cut1`/`cut2` on the matching chromosome, set to 0 when the hit spans a cut.
  - Hits on neither breakend chromosome get `min_dist = -1` (inter-chromosomal).
  - The longest non-local match is retained, because a rejected local match does not update `best_len`.
- **`S_dinuc` trial maths is correct.**
  - For L ≤ 120 (`q_cap = L`), `n_q = L − best_len + 1`, the number of query start positions for a substring of length `best_len`; the factor 2 counts the two strands.
  - For L > 120, `n_q` is capped at `120 − 12 + 1` seeds, consistent with `QUERY_CAP_BP`.
  - The Poisson form `−log10(1 − e^{−λ})` uses `expm1` correctly.
  - The score is an approximate per-junction null (overlapping seeds and a plug-in Markov-1 background). Its absolute calibration does not matter for the primary contrast: own and decoy share the same `total_bp`, the same formula and the same background model, so the test is a paired same-threshold comparison.
  - The oracle-fail check works: the unmasked decoy rate is 17.79% against 1.73% strict.
- **Searchable-space parity is good.**
  - Strict `M50 == 1.0` and non-RM bp ratio, own/decoy: 0.9938 junction-weighted and 1.0127 per unique amplicon. Both are far from the 1.15 flag.
  - GC is 42.10% vs 41.48%, and non-N is 99.65% vs 99.99%.
  - `_strict_bp_in_interval`'s two-pointer subtraction is valid because `load_rmsk_indices` merges RepeatMasker intervals (`tracks._merge_intervals`), so overlapping repeat records cannot double-count.
- **One structural asymmetry (wording only, Steer 32).** The own space always contains each breakend's 101 bp–1 kb neighbourhood; the decoy never does.
  - On DEV, 23 of the 103 OB-P1 hits fall in that window (2.1% of junctions). Under a random-match null that roughly 3.6 kb of a ~3.8 Mb own space would give about 0.1% (inference, back-of-envelope).
  - So these are real near-breakend templates, beyond the 100 bp local-TINS window or at imprecise breakpoints, and part of OB-P1's excess is near-local rather than "distant".
  - OB-P2 (> 10 kb or inter-chromosomal) is immune, and the family PASS requires OB-P2, so the confirmatory verdict is unaffected. OB-P1 must be described as "non-local (> 100 bp)".
- **Copy-number / abundance alternative — not a leak (inference).** Neither the decoy nor the test controls for copy number. However:
  - A process that samples templates genome-wide in proportion to DNA abundance would place only about 1% of templated insertions in a ~4 Mb own amplicon, assuming copy number ~20 vs ploidy ~2 (inference).
  - That cannot produce the observed +7.7 pp excess.
  - So the excess reflects own-amplicon preference. But it does not identify the mechanism (Steer 32).
- **Duplicates.** No row shares sample/SV type/insertion length/own-hit signature across amplicons, so there is no evidence of junctions double-counted via overlapping amplicons. Inference is patient-clustered regardless.

### (3) Endpoints, multiplicity, discordance rule and power — SOUND
- **Endpoints and multiplicity.**
  - OB-P1 and OB-P2 are well defined.
  - OB-P2 compares own long-range hits against the full decoy rate, which is conservative.
  - `holm_adjust` is exact (unit-tested), and Holm is valid under the positive dependence between OB-P1 and OB-P2.
  - The pass logic matches prereg §4, including the `rate_decoy == 0` branch.
- **Bootstrap.** The patient-clustered paired bootstrap resamples patients with their junctions. Its one-sided p-value convention is `(1 + #{Δ* ≤ 0})/(B + 1)`, the same convention already accepted for Families 1 and 2. The Holm floor is 0.0010.
- **Wilcoxon discordance rule.** The rule (patient-level unweighted Wilcoxon, `alternative = "greater"`, zero differences dropped by SciPy's default) flags and does not gate. That matches prereg §5.1. The `patient_weighted_concordant` field adds `mean_diff > 0`, which is harmless.
- **Power.**
  - The prereg's analytic numbers check out: SE 1.09% × √3 = 1.89%, z = 4.05, giving 98%; and SE 0.96% × √3 = 1.66%, z = 3.07, giving 87%.
  - My resampling simulation drew 1,000 VAULT_FINAL-sized cohorts: Binomial(439, 416/1314) eligible patients, each resampled from the DEV patients with their junctions, with B = 1,000 inner bootstraps. It applies the full pass rule (Holm plus the ratio ≥ 2.0 conjunct):

    | Scenario | OB-P1 power | OB-P2 power | Family PASS |
    |---|---|---|---|
    | DEV effect as observed | 0.994 | 0.948 | 0.948 |
    | Own hits thinned 25% (winner's-curse sensitivity) | 0.929 | 0.774 | 0.774 |

  - The ratio ≥ 2 conjunct alone passes in 96% and 84% of draws respectively.
  - The power claim is sound, and if anything conservative at the DEV effect. It should disclose the shrinkage sensitivity (Steer 33h).

### Steers

32. **[BLOCKING — pre-unseal, text-only]** Add a "Licensed claim if PASS / interpretation if non-pass" section to `docs/PREREG_OPTIONB_HMF_VAULT_FINAL.md` before unsealing. The licensed claim boundary must be committed before the vault opens, as it was for Families 1–3.
    - **Licensed if PASS:** "Non-tandem, non-local (> 100 bp; and > 10 kb or inter-chromosomal) insertions ≥ 12 bp at HMF focal-amplicon junctions match unique (`Umap k50 == 1`), non-repeat sequence elsewhere on the same amplicon more often than equal-length shifted-genome decoys on the same chromosomes."
    - **Not licensed (state explicitly):**
      - (a) MMBIR/FoSTeS as the mechanism. Alternatives include NHEJ/alt-EJ capture of short amplicon fragments, Polθ templating in trans, and unresolved short templated-insertion segments.
      - (b) Own-amplicon specificity versus other amplified DNA, since the decoy is not copy-number-matched.
      - (c) Calling OB-P1 hits "distant". On DEV, 23/103 lie within 101 bp–1 kb of a breakend, so use "non-local".
      - (d) Strand balance as a "hallmark of template switching". Random matches are also about 50/50, and decoy strands are not reported.
      - (e) Any amplicon-class-specific (ecDNA/BFB) claim, since §7 is descriptive.
    - Add an erratum for the "hallmark of fork-stalling template switching (MMBIR/FoSTeS)" sentence in `LAB_NOTEBOOK.md` Entry 009 as a new entry; do not edit Entry 009.
    - Endpoint labels in the frozen code can stay as they are. The prereg and results text must use the licensed wording.

33. **[WORDING — pre-unseal, same commit]** Make the prereg text match the frozen code exactly; the code must not change.
    - (a) §3.6 says `p_dinuc` is estimated from the breakend flanks. The code estimates it from the first 25 kb of the first two own segments in chromosome-sorted order (`bg_sample`), shared by own and decoy.
    - (b) §3.5 lists a "fallback ±1 Mb grid". No fallback exists: own segments without a valid decoy among `DECOY_SHIFTS` are dropped from both spaces.
    - (c) Document that `MAX_AMP_BP` truncation runs in lexicographic chromosome order. 56.6% of DEV junctions are searched at the 5 Mb cap, and the breakend chromosomes can be truncated out. This is symmetric, but must be disclosed.
    - (d) The DEV patient count is 1,314 per `splits/hmf_amplicon_splits.tsv`, not 1,316 (prereg §1 and §6).
    - (e) §5.4 non-pass labels are not computed by the script. State that they are applied by hand exactly as written.
    - (f) The `ratio >= 2.0` gate uses the ratio rounded to 2 decimal places.
    - (g) Rewrite §1's "why skip HMF VAL_DEV". VAL_DEV was opened for Family 3 but never analysed for Option B, so skipping it is a director's choice, not a necessity. *Non-binding auditor recommendation:* run the frozen script on HMF VAL_DEV first as a free intermediate replication, because VAULT_FINAL is the last virgin HMF holdout.
    - (h) §6 power: add the winner's-curse sensitivity, about 77% family power if the own-hit rate shrinks 25% (this audit's simulation).

34. **[WORDING — unseal procedure / automatic clearance conditions]** The unseal commit is cleared automatically, with no further audit pass, if all of the following hold:
    - (i) Its diff is limited to removing `("hmf_amplicon", "VAULT_FINAL")` from `SEALED_COHORT_SPLITS`, the matching edit of the HMF `PermissionError` test, the Steer 32–33 text, `LAB_NOTEBOOK.md` and `AUDIT_STATE.md`.
    - (ii) It makes zero changes to `scripts/optionb_amplicon_mmbir_dev.py`, `src/juncmech/*` (other than that one tuple), and `splits/*`.
    - (iii) The DEV rerun at the unseal commit is byte-identical to the committed `results/optionb_mmbir/*_dev*`.
    - (iv) VAULT_FINAL is run exactly once, and the three outputs are committed unedited.
    - **The results handoff must report:**
      - the parity ratio (and the parity-adjusted ratio if > 1.15);
      - the oracle-fail rates;
      - the Wilcoxon discordance flags;
      - the distance bins;
      - any §5.4 label.
    - **Note:** once this run executes, no sealed HMF holdout remains. Steer 31's crosswalk is still required to prevent DEV/VAULT_FINAL patient leakage in any DAR-derived work. But any future DAR-based confirmatory claim will need a new, independent holdout.

### Scope
- **Read in full:**
  - `docs/audit/HANDOFF_OPTIONB_PREUNSEAL.md`
  - `docs/PREREG_OPTIONB_HMF_VAULT_FINAL.md`
  - `scripts/optionb_amplicon_mmbir_dev.py`
  - `results/optionb_mmbir/optionb_mmbir_summary_dev.json`
  - `LAB_NOTEBOOK.md` Entries 009–010
  - the `tests/test_core_invariants.py` diff (`a8b351c..edc1faf`)
- **Read in part:**
  - `src/juncmech/splits.py` (seal constant, `_check_cohort_seal`, HMF guard)
  - `src/juncmech/tracks.py` (`load_rmsk_indices` and merge)
  - `AUDIT_STATE.md` (status block)
  - `docs/audit/AUDIT_LOG.md` (headers and tail)
- **Analysed programmatically:**
  - `results/optionb_mmbir/optionb_amplicon_mmbir_dev.tsv` (duplicates, cap fraction, power simulation)
  - `splits/hmf_amplicon_splits.tsv` (split counts and VAULT_FINAL IDs, used only as the scan list)
  - `git diff --stat` / `git diff` across `86f215c`, `a8b351c`, `c966359` and `edc1faf`
- **Not read:**
  - `src/juncmech/tins_1mm.py`, `scripts/optionb_1mm_tins_dev.py`, `results/optionb_1mm_tins/*` (DEV-only Exp 2, not confirmatory, not imported by Family 4)
  - `results/optionb_mmbir/OPTIONB_MMBIR_REPORT_DEV.md` (only compared byte-wise)
  - `docs/MODEL_CARD.md`
  - `coords.amplicon_ins_to_canonical` / `amplicon_to_canonical_cuts` and `gapped_mh.extract_breakend_arms` (unchanged and validated in AUDIT 1; insertion orientation does not affect Family 4 because both strands are searched)
  - `README.md`, `AGENTS.md`, `docs/SCIENTIFIC_BLUEPRINT.md`
- **Data touched:**
  - HMF DEV only, via the frozen script with `OUT_DIR` redirected to the auditor's scratch directory.
  - No HMF VAULT_FINAL or VAL_DEV data.
  - No pipeline code edited. Nothing written to the repo except this log entry.
- **Inferences (marked):**
  - the random-match expectation for the 101 bp–1 kb window;
  - the copy-number/abundance back-of-envelope;
  - the alternative mechanisms listed in Steer 32(a);
  - the simulation-based power, which assumes VAULT_FINAL resembles DEV.
