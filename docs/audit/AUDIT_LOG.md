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
