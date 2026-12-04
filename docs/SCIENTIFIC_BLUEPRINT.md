# Scientific Blueprint — Probabilistic Per-Junction Repair-Pathway Deconvolution (`juncmech`)

> **Scope:** Standalone scientific & mathematical design for `eccdna_investigation`. Deliberately leaves fixed-frame epistasis matrices (`WEFT`) behind in favor of a **per-junction generative/alignment likelihood model** built for variable-offset microhomology, local templated insertions (`TINS`), clonal-vs-subclonal timing, cancer `ecDNA` closure, and long-read `eccDNA` biogenesis.

---

## 1. The Clinical & Biological Problem

### 1.1 POLQ-Inhibitor Patient Selection (The *"Active Right Now"* Problem)
- DNA Polymerase $\theta$ (`POLQ` / Pol$\theta$) drives **Theta-Mediated End Joining (TMEJ)**, a synthetic-lethal salvage pathway in homologous-recombination-deficient (HRD) cancers targeted by clinical POLQ inhibitors (`ART4215`, `ART6043`, `RP-3467`, `GSK4524101`).
- Current clinical selection relies on **a proxy for a proxy**: germline/somatic *BRCA1/2* mutations, coarse genome-wide HRD scores (`HRDetect`, `CHORD`, `ID6`, `SBS3`), or exploratory `POLQ` mRNA/IHC (which correlates imperfectly with functional dependency).
- Three unresolved failure modes:
  1. **Reversion:** A *BRCA*-mutant tumor that relied on Pol$\theta$ for years and recently acquired a *BRCA* reversion still carries all its historical clonal scars in bulk DNA.
  2. **HR-proficient TMEJ addiction:** Some *BRCA*-WT / HR-proficient tumors lean heavily on TMEJ under replication stress, *53BP1*/*REV7*/*SHLD* loss, or `POLQ` upregulation.
  3. **Single-patient signal-to-noise:** A single WGS tumor carries only ~60–150 unique-sequence `DEL >= 12 bp`. Viable `N = 1` patient selection requires **high-specificity per-junction features** (such as locally templated insertions `TINS`, where a 6–20 bp insert matching within `±100 bp` has chance probability `< 10⁻⁴` per individual break), not subtle population-average residuals.

### 1.2 Cancer `ecDNA` Closure & Long-Read `eccDNA` Biogenesis
- Extrachromosomal circular DNA spans two sharply distinct biological regimes:
  1. **Large oncogene `ecDNA`** (100 kb – multi-Mb focal amplicons reconstructed by `AmpliconArchitect` / `AmpliconRepository` across PCAWG, Hartwig, and PedPanCan), which drive rapid tumor evolution and drug resistance.
  2. **Small `eccDNA`** (100 bp – 50 kb), where short-read Circle-seq assays suffer from severe phi29 rolling-circle chimeras, linear carryover, and mappability/repeat biases, whereas **long-read ONT/PacBio callers (`CReSIL` 2.0, `NanoCircle`)** resolve full-pass circular junctions directly.
- Both regimes are governed by the **exact same physical ligation question** as somatic SVs/indels: *Which DNA end-joining pathway (c-NHEJ, Pol$\theta$/TMEJ, SSA/NAHR, or MMBIR) ligated this circle shut — and does inhibiting POLQ block cancer `ecDNA` closure or re-integration?*

---

## 2. Honest Competitive Landscape (2024–2026)

| Tool / Resource | Strength | Structural Gap (`juncmech` White Space) |
|---|---|---|
| **`SIQ` / `SIQPlotteR`** *(van Schendel, Schimmel & Tijsterman)* | Gold-standard base-pair dissection of exact MH, **templated insertions (`TINS`)**, and snap-back priming. | Built for **targeted amplicons** around a single fixed cut site — not genome-wide somatic WGS/SV VCFs with local mappability/repeat nulls and clonal/subclonal VAF structure. |
| **`GRIDSS2` + `PURPLE` + `LINX`** *(Cameron, Priestley, Cuppen — Hartwig)* | Assembly-exact somatic SV caller recovering junction **`INSSEQ`** & **`HOMSEQ`** and chaining complex rearrangements. | Produces the ideal input features, but does not output calibrated **per-junction Pol$\theta$ vs. c-NHEJ vs. SSA posteriors** or a **subclonal-vs-clonal active-TMEJ readout**. |
| **`HRDetect`** *(Nik-Zainal)* & **`CHORD`** *(Nguyen/Cuppen)* | Validated pan-cancer WGS HRD classifiers from coarse summary channels. | Cumulative *historical* HRD proxies; no per-junction `TINS`/interrupted-MH likelihood and no subclonal timing readout for *BRCA* reversions. |
| **`AmpliconArchitect` / `AmpliconRepository`** *(Bafna / Mischel)* | Open-access focal-amplicon graphs (`ecDNA` vs. `BFB` vs. linear) across PCAWG, Hartwig, and PedPanCan. | Macro-scale copy-number topology; does not deconvolve base-pair ligation mechanisms at circularization breakpoints. |
| **`CReSIL` 2.0** & **`CircleBase V2`** *(NAR Jan 2026)* | Long-read circular reconstruction (`CReSIL`) and 7.4M-entry atlas (`CircleBase V2`). | Detection/aggregation with Order-1 HOMER motifs and raw contiguous MH counts; no mappability- and repeat-controlled mechanistic pathway deconvolution. |

---

## 3. Mathematical Formulation (`juncmech` 5-Component Per-Junction Model)

Each assembly-exact junction $J$ is represented in canonical breakend orientation (entering `L` on `strand_l`, exiting `R` on `strand_r`) as:

$$J = \big(L_{[-100..+100]},\ \text{INSSEQ},\ R_{[-100..+100]},\ \text{span},\ \text{sv\_type},\ \text{VAF/CCF},\ \mathbf{c}_{\text{ctx}}\big)$$

where $\mathbf{c}_{\text{ctx}}$ captures local genomic context at *both* anchors: **unique mappability (`umap k50`)**, **RepeatMasker class/subfamily/divergence**, **local 3-mer entropy / simple-repeat fraction**, and **GC content**.

### 3.1 Per-Junction Local Sequence Features (Strictly Conditioned on Local Sequence)
1. **Exact Contiguous Microhomology ($m_{\text{exact}}$):** Shift-invariant exact homology span across all 4 breakend orientations (`++`, `+-`, `-+`, `--`), rejecting ambiguous long homology ($m > 50\text{ bp}$) to the `SSA/NAHR` component.
2. **Interrupted / Mismatched Microhomology ($s_{\text{gapped}}$):** Following Li, Dang, ..., & Wood (*Nat Commun* Jul 2025), compute the best local ungapped/1-bp-bulge alignment between `L` and `R` within `±10 bp` of the outer MH boundary (allowing 1 mismatch inside a `>= 4 bp` match), scored as a **log-likelihood ratio against an exact local-composition / dinucleotide permutation null** at that specific locus (preventing AT-rich or microsatellite flanks from inflating scores).
3. **Local Templated Insertion (`TINS`) Likelihood ($s_{\text{TINS}}$):** For every junction with $|\text{INSSEQ}| \ge 3\text{ bp}$, search both strands of $L_{[-100..+100]}$ and $R_{[-100..+100]}$ for:
   - **Direct local template match** (strand-switching synthesis across the break),
   - **Inverted / snap-back template match** (unimolecular fold-back priming on `L` or `R`), and
   - **Flanking primer microhomology** (`>= 1–2 bp` anchoring the template start/end).
   Score the observed longest/best local template match via an exact **local-sequence empirical null** (matching against shifted local windows of identical k-mer complexity and RepeatMasker class) to emit a calibrated per-junction `TINS` log-Bayes factor $\text{BF}_{\text{TINS}}(J)$.

### 3.2 Five-Component Latent-Pathway Mixture Model
For a tumor (or circle cohort) with junctions $J_1, \dots, J_N$, let $Z_J \in \{1,\dots,5\}$ denote the latent generating mechanism:

1. **`c-NHEJ`:** $m_{\text{exact}} \in \{0, 1\}$, no local `TINS` ($\text{INSSEQ}$ empty or untemplated 1–2 bp N-nucleotide addition), no gapped MH excess.
2. **`TMEJ / Polθ`:** $m_{\text{exact}} \in [2, 8]$ **and/or** significant 1-bp-interrupted MH **and/or** high $\text{BF}_{\text{TINS}}(J)$ (direct or snap-back local template within `±100 bp`), characteristic deletion span enrichment (`5 bp – 10 kb`).
3. **`SSA / NAHR`:** Long exact or near-exact homology ($m \ge 15\text{ bp}$) or homologous RepeatMasker pairs (*Alu–Alu*, *LINE–LINE*) in concordant orientation.
4. **`MMBIR / FoSTeS`:** Complex multi-junction template switches (`> 100 bp` distant templates / `LINX` chains) or tandem-duplication replication-fork stalling scars.
5. **`Artifact / Low-Complexity Nuisance`:** Explicitly absorbs low-mappability anchors (`umap k50 < 1.0`), RepeatMasker simple-repeat / low-complexity overlaps, and RCA/mapping chimeras so technical noise does not inflate biological pathway weights.

Under a hierarchical Dirichlet prior $\boldsymbol{\pi}_t \sim \text{Dirichlet}(\boldsymbol{\alpha})$ per tumor $t$, EM/variational inference yields:
- **Per-junction posteriors** $q_{J,k} = P(Z_J = k \mid J, \hat{\boldsymbol{\pi}}_t)$,
- **Per-tumor pathway activity** $\hat{\pi}_{t,\text{TMEJ}}$ with finite-sample credible intervals (so low-$N$ tumors explicitly carry wide uncertainty rather than false confidence).

### 3.3 Clonal vs. Subclonal Timing Readout ($\Delta_{\text{TMEJ}}$)
Given tumor purity $\rho$ and local copy number $(C_t, C_n)$, convert each junction's `VAF` to Cancer Cell Fraction ($\text{CCF}_J$) (or high-VAF vs. low-VAF quantile within each tumor when purity is unavailable):

$$\Delta_{\text{TMEJ}}(t) = \hat{\pi}_{t,\text{TMEJ}}^{\text{subclonal}} - \hat{\pi}_{t,\text{TMEJ}}^{\text{clonal}}$$

- **High clonal + high subclonal TMEJ:** Sustained, active Pol$\theta$ dependency (prime POLQi candidate).
- **High clonal + collapsed subclonal TMEJ ($\Delta_{\text{TMEJ}} \ll 0$):** Candidate **pathway reversion** (historical HRD scar, Pol$\theta$ no longer driving new breaks).
- **Low clonal + rising subclonal TMEJ ($\Delta_{\text{TMEJ}} \gg 0$):** Newly acquired Pol$\theta$ reliance (including in *BRCA*-WT / HR-proficient tumors).

---

## 4. Non-Negotiable Methodological Safeguards (Lessons Carried Forward)

Six hard operational lessons learned empirically during the `weft-chimera` fast-kill funnel are baked into this design from Day 0:

1. **Mandatory `umap k50 == 1.0` + Repeat-Matched Controls from Day 0:** Never defer mappability filtering; never evaluate junctions solely against random GC-matched genome windows without controlling for RepeatMasker and local k-mer complexity.
2. **Trivial Baselines Benchmarked Side-by-Side:** Every model metric must beat trivial baselines: (a) 1-line exact contiguous MH count (`ID6` fraction), (b) 1-line 3-mer diversity / simple-repeat score, and (c) `SBS3` / `BRCA1/2` status alone.
3. **Programmatic Coordinate Verification:** Commit an explicit coordinate-convention verification script for every caller (`PCAWG MAF`, `PCAWG SV VCF`, `GRIDSS2`, `AmpliconRepository`, `CReSIL`) — never use greedy homology-maximizing coordinate shifts on blunt junctions, and never quote unscripted diagnostics.
4. **No vs-Background Rescue of Null Within-Study Contrasts:** Primary claims must stand on controlled biological contrasts (`POLQ`-KO vs. WT; `BRCA`-deficient vs. `BRCA`-proficient; `BRCA`-reverted vs. non-reverted; `ecDNA` vs. `BFB`/linear amplicons within the same cohort).
5. **Upfront Single-Patient Power / Sample-Size Check (Gate 0):** Measure actual per-patient junction counts (total, `TINS`-eligible `INS`/`delins`, and **subclonal** junctions) *before* fitting models.
6. **Strict Split Hygiene:** Apply split/vault guards as the *very first statement* in every file parser loop, and commit every split-manifest generator script alongside its SHA256 hashes.

---

## 5. Phased Feasibility & Falsification Gates (Open Data First → Hartwig Target)

- **Gate 0 (1-Hour Local Feasibility Check — Open PCAWG + `umap`):**
  - Quantify per-tumor counts of (a) `INS >= 3 bp` & complex `delins`, (b) `TINS` candidates in unique-mappability non-repeat DNA, and (c) **subclonal (`low-VAF`) junctions** in HRD vs. HRP tumors.
  - **Kill/Pivot Trigger:** If individual WGS tumors carry too few subclonal junctions (`median < 15` per HRD tumor even in deep WGS) to bound $\Delta_{\text{TMEJ}}$ with meaningful precision, pivot away from subclonal reversion timing and focus strictly on clonal + `TINS` + `ecDNA` biogenesis.
- **Gate 1 (Mechanistic Ground-Truth Proof — Open `POLQ`-KO vs. WT Isogenic WGS / `svCapture`):**
  - Verify that the `TMEJ/Polθ` posterior cleanly separates true `POLQ`-WT from `POLQ`-KO junctions (`AUROC >= 0.85` on `TINS` + interrupted MH events) and collapses cleanly toward zero upon `POLQ` deletion, outperforming exact-MH-only baselines.
- **Gate 2 (Open Pan-Cancer & `ecDNA` Validation — PCAWG + `AmpliconRepository` + Long-Read `CReSIL`):**
  - (a) On ~2,600 open PCAWG WGS tumors (`DEV` → `VAL` → held-out), test whether `juncmech` outperforms `ID6` alone on *BRCA1/2* deficiency and identifies a reproducible **`BRCA`-WT / TMEJ-high** subgroup validated by orthogonal features (`POLQ` expression / SV class).
  - (b) On open `AmpliconRepository` (`ecDNA` vs. `BFB` vs. linear amplicons) and long-read `CReSIL` tumor circles, test whether cancer `ecDNA` closure junctions show a distinct, reproducible repair-pathway spectrum after mappability and repeat control.
- **Gate 3 (Clinical Translation / Hartwig Collaboration Target):**
  - Freeze the open-data-validated, audited `juncmech` scorer and use the open benchmark + preprint to pursue an institutional collaboration / Data Access Request with **Hartwig Medical Foundation** (`~5,000+` `100×` metastatic `GRIDSS2`/`PURPLE`/`LINX` WGS tumors) specifically to run a single pre-registered clinical test: **does subclonal $\Delta_{\text{TMEJ}}$ separate post-PARPi *BRCA*-reverted metastatic biopsies from persistently HRD tumors?**
