# Confirmatory Audit Handoff — `AUDIT 1` (`DEV` Candidate Freeze `v0.3`)

- **Project:** `eccdna_investigation` (`juncmech`) — Probabilistic Per-Junction DNA Repair-Pathway Deconvolution (`cNHEJ`, `TMEJ/Polθ`, `SSA/NAHR`, `MMBIR`, `Artifact`)
- **Governance Gate:** `AUDIT 1` (Candidate Freeze & `DEV` Verification — required before unsealing `VAL_DEV` or launching any heavy AWS sweep)
- **Frozen Code & Results Commit:** `16e75f1` (`v0.3`; only `AUDIT_STATE.md` and this handoff file were added in the submission commit immediately following `16e75f1`)
- **Vault Seal Status:** **`VAL_DEV` (516 PCAWG + 32 Gate 1 + 439 HMF) and `VAULT_FINAL` (516 PCAWG + 30 Gate 1 + 439 HMF) remain physically sealed and untouched.** Verified 10/10 SHA256 ledger matches (`splits/{SPLIT_PROTOCOL,GATE1_SPLIT_PROTOCOL,GATE2B_SPLIT_PROTOCOL}.md`) and 7/7 first-line `DEV` parser guards. Zero CRISPR real-data analyses; zero AWS secrets/hostnames/IPs in working tree or git history; 20/20 unit tests passing (`tests/test_core_invariants.py`).

---

## 1. File Inventory (`df7efac -> 16e75f1`)
- **Core Package (`src/juncmech/`):** `splits.py` (SHA256-verified first-line guards for PCAWG, Gate 1 `svCapture`, Gate 2B HMF), `coords.py` (exact shift-invariant DEL MH, `flank_kmer_diversity`, `amplicon_to_canonical_cuts`, `amplicon_ins_to_canonical`), `tracks.py` (`IntervalIndex`, `Umap M50==1.0`, nested RepeatMasker family lookup via prefix-max `max_ends`), `gapped_mh.py` (universal 4-orientation canonical breakend + 1-bp-interrupted MH with locus dinucleotide + Fisher $\chi^2_4$ calibration), `tins.py` (exact MAF `TINS` + dual-breakend `scan_breakend_tins` with flanking primer-MH extension, longest substring search, palindrome handling, dinucleotide Poisson null), `mixture.py` (strictly normalized 5-component Dirichlet-EM + exact Beta marginal 95% CIs + `compute_delta_tmej`).
- **Scripts & Tests:** `scripts/build_{splits,gate1_splits,gate2b_splits}.py`, `scripts/verify_{pcawg,svcapture,amplicon}_coordinates.py`, `scripts/gate0_pcawg_feasibility.py`, `scripts/gate1_polq_benchmark.py`, `scripts/gate2a_pcawg_deconvolution.py`, `scripts/gate2b_ecdna_deconvolution.py`, `tests/test_core_invariants.py`.
- **Splits & Generated Artifacts:** `splits/{SPLIT_PROTOCOL,GATE1_SPLIT_PROTOCOL,GATE2B_SPLIT_PROTOCOL}.md`, `splits/{pcawg_donor,pcawg_aliquot,gate1_sample,hmf_amplicon}_splits.tsv`, `results/coordinate_verification_{pcawg,svcapture,amplicon_hmf}.json`, `results/{gate0,gate1,gate2a,gate2b}/*`.
- **Untouched Blueprint / Governance Files:** `AGENTS.md`, `CLAUDE.md`, `docs/SCIENTIFIC_BLUEPRINT.md`, `docs/DEV_INSIGHTS.md`, `docs/audit/AUDIT_LOG.md`, `scripts/check_environment.py`, `pyproject.toml`, `README.md`, `LICENSE`, `.gitignore`. *(Updated logs/ledgers: `LAB_NOTEBOOK.md`, `AUDIT_STATE.md`, `docs/DATA_INVENTORY.md`.)*

---

## 2. Spontaneous Internal Code & Data Integrity Reviews (`SANDBOX` Safety Net)
Four independent clean-context reviews ran during `SANDBOX` (`5c894926`, `ca80d123`, `c53fd784`, `4b91eea4`), catching and fixing **16 real defects** before freeze (all scripts re-run after fixes):
1. **Gate 0 (`5c894926`):** `TableS3` `biallelic != 'no'` encoding; palindromic/`(AT)_n` `TINS` slippage inflation; `exact_deletion_mh` scan-cap shift invariance (`del_len > max_scan`) and `'N' == 'N'`; `IntervalIndex` degenerate/empty bounds; cross-junction 3-mer artifact in `flank_kmer_diversity`; 0-indel MAF donor retention.
2. **Gate 1 (`ca80d123`):** Unnormalized `mixture.py` PMFs & negative Hurdle-Exponential jump at `s_int = 1.4` + final E-step consistency; Fisher $\chi^2_4$ non-monotonicity at `m_exact == 0`; `'N'`-flank extension, Step-2 tandem-substring leak, and palindrome trial count in `tins.py`; nested RepeatMasker shadowing bug (`max_ends` fix in `tracks.py`) and mask-matched shifted `TINS` null.
3. **Gate 2 (`c53fd784`):** **Critical `AmpliconRepository` `homology_sequence` (`ins_seq`) reverse-complement strand convention** on intrachromosomal `+-` (`1,391/1,391`) and interchromosomal `-+` (`122/122`) -> fixed via `amplicon_ins_to_canonical` (verified `0/1,339` RC mismatches, `98.9%` exact ref identity, 15 remaining = 1-bp tumor-contig SNPs or `N`); `"inversion-like"` typo dropping 5,525 inversion junctions; multi-context `ecDNA` row overwrites (`217` junctions -> `"Mixed_multi_ecDNA"`); overlapping patients in Gate 2B MWU -> split into strictly disjoint MWU + paired Wilcoxon; canonical `span = abs(cut2 - cut1)`, PCAWG RNA `usecols` vault hygiene, `max_scan=80` decoy parity, and `SHLD1` table row.
4. **Final Pre-`AUDIT 1` Sweep (`4b91eea4`):** Confirmed 10/10 SHA256 split matches, 7/7 first-line `DEV` guards, 19/19 `py_compile`, 20/20 `unittest`, zero CRISPR real-data/secret/blob leaks, and exact claims-to-artifact reconciliation.

---

## 3. Claims-to-Artifact Ledger (`DEV` Only — Zero Hard-Coded or Unpersisted Results)

| Claim / Gate | Key Persisted Result (vs. Trivial Baselines) | Backing Artifact & Script |
|---|---|---|
| **Coord Verification (3 callers)** | PCAWG MAF `5,000/5,000` DEL/INS/SNP exact; `svCapture` `100.0%` blunt across 7 orientations (`10,117` imprecise `N_SPLITS==0` excluded); HMF `AmpliconRepository` `100.0%` blunt across `++`/`+-`/`-+`/`--`, `3,438/3,438` INS lengths, `0/1,339` RC strand errors on `+-` (`98.9%` exact). | `results/coordinate_verification_{pcawg,svcapture,amplicon_hmf}.json`; `scripts/verify_*_coordinates.py` |
| **Gate 0 Power (`PCAWG DEV`)** | `BRCA_biallelic` (`N=29`): med `175.0` strict `DEL>=5`, **`67.0`** subclonal (`CCF<0.7`, `97% >= 15`), **`56.0`** `p_binom<0.05` (`83% >= 15`); `HRD_any` (`N=72`): `36.0` / `20.5`; `HRP_clean` (`N=867`): `3.0`. Non-tandem `INS>=6` in HRD: `10.6×` pure `TINS` (`25.33%` vs `2.39%` null). | `results/gate0/{GATE0_REPORT.md,gate0_summary.json}`; `scripts/gate0_pcawg_feasibility.py` |
| **Gate 1 Causal Ground Truth (`svCapture DEV`, `91` samples)** | Sample-level `POLQ`-active vs `POLQ`-blocked (`LOW_APH`): **`juncmech pi_bio[TMEJ]` AUROC = `0.9325`** (`N=36` vs `14`) vs Exact-MH-only `0.5665` (`+0.366`), `TINS>=1.5` `0.8472`, `3mer` `0.5982`; `HCT116` only (`29` vs `10`): **`0.9207`** (`p=4.66e-05`) vs `0.4879` (`+0.433`). `HCT116`: `NU7441 0.887`, `WT 0.842`, `LIG4_KO 0.820` -> `NVB 0.743`, `ART558 0.624`, `POLQ_KO 0.658` (`TINS=0.000`). Per-junction `full` beats Exact-MH on all 6 contrasts (`+0.045` to `+0.342`). | `results/gate1/{GATE1_REPORT.md,gate1_summary.json,gate1_per_sample_dev.tsv}`; `scripts/gate1_polq_benchmark.py` |
| **Gate 2A PCAWG Pan-Cancer & RNA (`DEV`, `N=1,070`, `246` RNA)** | Non-circular `BRCA_biallelic` vs ALL non-HRR-driver (`29` vs `1,031`): **`juncmech_tmej_activity_score` = `0.9922`** (#1 vs `ID6_count` `0.9917`, `ID6_frac` `0.9910`, `SBS3` `0.9577`, exact-MH `0.8977`, `3mer` `0.4888`); HRD histologies (`28` vs `326`): **`eff_TMEJ` = `0.9784`** (#1). `BRCA`-WT / TMEJ-high (`N=35`; `13` `SBS3==0`, `4` `ID6==0`): lower `BRCA2` (`p=0.034`), higher `MAD2L2` (`0.768, p=7.49e-05`) & `SHLD1` (`0.726, p=8.45e-04`), negative `TP53BP1` corr (`rho=-0.217, p=0.0032`). | `results/gate2a/{GATE2A_REPORT.md,gate2a_summary.json,gate2a_per_tumor_dev.tsv}`; `scripts/gate2a_pcawg_deconvolution.py` |
| **Gate 2B `HMF AmpliconRepository` (`DEV`, `1,314` pts / `23,329` jxns)** | Zero emission retuning; trivial `3mer` flat `0.627–0.631`. **`BFB` (`1,906`):** `pi_TMEJ = 0.803 [0.785–0.821]` (`BFB__foldback` `0.916`; beats `ecDNA` disjoint `p=1.37e-06` & within-patient paired `N=17, p=2.90e-04`). **`ecDNA` (`2,094`):** highest `INS>=3` (`19.4%`), `TINS>=1.5` (`4.54%`), `pi_MMBIR = 0.156` (`7.6×` `BFB` `0.0205`; disjoint `p=3.95e-04` to `9.76e-15`; paired vs `FAN` `p=4.19e-02`); holds inside `deletion-like` (`0.154`), `duplication-like` (`0.161`), and `inversion` (`0.198`). `Simple circular simple background` (`513`) = `TMEJ 0.618 / MMBIR 0.087` vs `Heavily rearranged` (`950`) = `MMBIR 0.201–0.236`. **`Linear` (`861`):** `SSA = 0.159` (disjoint `p=1.21e-05`, paired `p=1.56e-02`). **`FAN` (`11,230`):** `cNHEJ = 0.378` (disjoint `p=3.26e-09`). | `results/gate2b/{GATE2B_REPORT.md,gate2b_summary.json,gate2b_hmf_per_sample_class_dev.tsv}`; `scripts/gate2b_ecdna_deconvolution.py` |

---

## 4. Real-Genome Null & Oracle-Fail Proofs (`DEV`)
- **Gate 0 (`PCAWG` `hg19`):** `Umap S50` drops only `3.0%` of `DEL>=5`, whereas `Umap M50==1.0` + non-RepeatMasker removes `54.7%` (`70,701 -> 32,023`). Unmasked `nuisance_lowmap_or_lc` `INS>=5` nulls inflate pure `TINS` FP (`8.41% -> 13.94%`) and collapse snap-back enrichment (`2.30× -> 1.05×`).
- **Gate 1 (`svCapture` `hg38`):** 4,000 CFS decoys (nominal `3.16% / 1.00%`): naive uniform fails (`3.30% / 1.07%`), Fisher $\chi^2_4$ + dinuc calibrates (`2.65% / 0.88%`). Shifted `TINS` null (`N=1,197` strict): naive uniform fails (`3.92%`, `5.81%` in `POLQ_blocked`), dinuc stays calibrated (`1.79%`) with **`51.5×`** `WT` enrichment at `>= 2.0` (`29.36%` vs `0.57%`).
- **Gate 2A (`PCAWG` `hg19`):** 4,180 autosomal decoys: strict dinuc = **`2.75% / 0.62%`**, naive uniform fails (`3.90% / 1.20%`), `nuisance` uniform explodes (`4.98% / 2.27%`).
- **Gate 2B (`HMF` `hg19`):** Shifted `TINS` null (`N=692` strict): `ALL` dinuc `>= 2.0` = **`17.92%` vs `0.30%` null (`59.7×`)** (`ecDNA 23.91% vs 0.00%`; `BFB 27.59% vs 0.00%`); `nuisance_or_rmsk` explodes **`8.7×`** (`0.30% -> 2.62%`; uniform `5.53%`).

---

## 5. `LAB_NOTEBOOK.md` Summary & Explicit Honest Caveats (Entries 000–003)
- **Bulk `POLQ` mRNA proliferation confound confirmed (`Gate 2A`):** Raw `POLQ` trends up in `BRCA`-WT / TMEJ-high (`AUROC=0.631, p=0.053`) alongside `prolif_score` (`p=0.048`), while `POLQ_prolif_resid` is null (`p=0.734`) — validating why junction-level Polθ deconvolution is needed over bulk `POLQ` mRNA.
- **Short-read MAF $\Delta_{\text{TMEJ}}$ negative baseline bias (`Gate 2A`):** Untreated primary `BRCA_biallelic` tumors sit at median `-0.1134` raw and **`-0.1409`** (IQR `[-0.2108, -0.1232]`) even inside `DEL 5–20 bp + INS >= 3 bp` (`>= 3 callers`) due to short-read deletion-length reference-mapping bias (`19.0 bp` subclonal vs `11.0 bp` clonal median DEL) and low-VAF effects. Naive `Δ_TMEJ < 0` on short-read MAF VAFs MUST NOT be used to call clinical reversions (requires empirical calibration or longitudinal/assembly-exact `Gate 3` Hartwig biopsies); positive `Δ_TMEJ > 0` is conservative (flagging late-onset `DO51051`: `0.3798 -> 0.7955`, `Δ = +0.4157`).
- **`AmpliconRepository` `++`/`--` 1-bit strand ambiguity (`Gate 2B`):** `AmpliconClassifier` `SV_summary.tsv` omits the 1-bit contig orientation for `++`/`--` junctions (`50/50` forward/rc). MH scoring is unaffected (`hg19.fa.gz` exact) and `TINS` detection stays calibrated/high-recall, but `direct`-vs-`snapback` ratios on `++`/`--` specifically should not be over-interpreted (`+-` and `-+` are 100% strand-exact).
- **Deferred Scope (`docs/DATA_INVENTORY.md`):** PCAWG `AmpliconRepository` has 100% imprecise (`None`) homology calls; long-read `CReSIL` `eccDNA` requires multi-GB raw ONT FASTQ re-calling and is cleanly deferred to post-`AUDIT 1` EC2 Spot scope.

---

## 6. Copy-Paste Prompt for Claude Fable (`AUDIT 1`)

```text
Read CLAUDE.md, AUDIT_STATE.md, LAB_NOTEBOOK.md, and docs/audit/HANDOFF_AUDIT_1.md, then perform a read-only Confirmatory AUDIT 1 of frozen DEV candidate commit 16e75f1 (v0.3) in /home/oliver/code/eccdna_investigation.
Audit core model math (src/juncmech/{gapped_mh,tins,mixture,coords,tracks,splits}.py), coordinate/strand verification scripts, Gate 0/1/2A/2B scripts and outputs, real-genome null/oracle-fail proofs, baseline fairness, and strict VAL_DEV/VAULT_FINAL seal compliance.
Specifically stress-test: (1) mixture emission parameterization and generalizability from Gate 1 svCapture to PCAWG MAF and HMF AmpliconRepository, (2) our honest negative-baseline framing of short-read MAF Delta_TMEJ and bulk POLQ_prolif_resid, and (3) SV-type stratified and disjoint/paired patient contrasts in Gate 2B.
Declare every file read and unread, append numbered steers tagged [BLOCKING] or [WORDING] to docs/audit/AUDIT_LOG.md, and state clearly whether AUDIT 1 clears us to run frozen VAL_DEV replication (AUDIT 2).
Do not edit pipeline code or access VAL_DEV/VAULT_FINAL data.
```
