# Visual Communication Brief — `juncmech` (`v0.5.4` + `v0.6.1`)

> **Purpose:** Describes the **scientific meaning, key contrasts, caveats, and exact data files** each main figure should communicate for a methods/discovery paper. Intentionally avoids prescribing specific chart types or visual layouts so the figure designer has full freedom to choose the clearest visual encoding.
> **Strict Rule:** Every number must come verbatim from the cited JSON/TSV files (no pooling across splits; bootstrap floor p-values reported as bounds `p ≤ 0.001`; all licensed claim boundaries in `docs/MODEL_CARD.md` respected).

---

## Figure 1 — Why Naive Junction Scoring Fails & How `juncmech` Separates Real Repair Signal from Repeat/Mappability Noise

**Core Meaning to Convey:**
- Raw junction features (contiguous microhomology, unmasked local or distant sequence matches) are severely confounded on the real human genome by low-mappability regions (`Umap k50 < 1.0`), RepeatMasker elements, and local dinucleotide composition.
- Showing the **oracle-fail contrast** makes the methodological necessity of `juncmech` immediately visceral: when repeat/mappability controls are turned off, real-genome decoys produce massive false-positive rates across both local breakends and intra-amplicon distant templates; turning on `M50 == 1.0 & non-RM` + dinucleotide calibration collapses decoy false positives to nominal rates while preserving true biological signal.
- At the same time, convey the **conceptual architecture** of `juncmech`: a junction enters in canonical orientation → local sequence evidence (exact + interrupted MH, `±100 bp` snap-back/direct `TINS`, repeat/mappability nuisance track) is routed into the 5-component pathway score (`cNHEJ`, `alt-EJ/TMEJ-compatible`, `SSA/NAHR`, `MMBIR-like`, `Artifact/Repeat`), and non-local insertions (`>= 12 bp`, `tins_local < 1.5`) can additionally be queried against the host focal amplicon graph vs. equal-length non-overlapping shifted decoys.

**Key Quantitative Anchors & Data Sources:**
- **Family 4 oracle-fail (`HMF DEV` & `VAULT_FINAL`):**
  - `DEV` (`results/optionb_mmbir/optionb_mmbir_summary_dev.json`): unmasked decoy `17.79%` → strict `M50==1.0 & non-RM` decoy `1.73%` (`10.3×` inflation); own `31.02%` → `9.40%` (`5.42×` strict enrichment).
  - `VAULT_FINAL` (`results/optionb_mmbir/optionb_mmbir_summary_vault_final.json`): unmasked decoy `16.45%` → strict decoy `1.29%` (`12.8×` inflation); own `26.77%` → `6.45%` (`5.00×` strict enrichment).
- **Local real-genome calibration (`DEV`):**
  - Interrupted-MH surprise score (`docs/MODEL_CARD.md` E4): strict real-genome decoy `2.75%` vs `3.16%` nominal; nuisance `3.37%`.
  - Chance-null mixture floor (`results/mixture_chance_null_dev.json`): random genomic pairs score `pi_bio_TMEJ ≈ 0.05–0.09`, establishing that the `~0.64–0.73` floor in `POLQ`-KO cells is biological alt-EJ / MH-mediated joining rather than a model prior artifact.

---

## Figure 2 — Mechanistic Ground Truth (`Family 1`, `svCapture`): What `juncmech` Captures — and What It Does Not — Under `POLQ` Loss

**Core Meaning to Convey:**
- Across **all three independent splits** (`DEV`, `VAL_DEV`, `VAULT_FINAL`, shown side-by-side without pooling), `juncmech` (`pi_bio_TMEJ`) cleanly ranks `POLQ`-active above `POLQ`-blocked (`POLQ_KO` / `ART558`) samples where a 1-line exact-MH baseline collapses to near-chance.
- Equally important is the **honest mechanistic nuance** revealed by pairing the two endpoints:
  1. **Local `TINS` (`G1-P2`) is genuinely Polθ-dependent and collapses near zero** in `POLQ_KO` (`0.0000 / 0.0000 / 0.0016` across splits vs `0.060–0.070` in active samples).
  2. **`pi_bio_TMEJ` (`G1-P1`) ranks active vs blocked accurately (`AUROC 0.93 / 0.94 / 0.92`)**, **yet does NOT collapse to zero in `POLQ_KO`** (retaining a `~0.64–0.73` floor, far above the `0.05–0.09` chance null). That proves `pi_bio_TMEJ` measures broader **alt-EJ / MH-mediated (TMEJ-compatible)** joining, not a pure Polθ readout.
- Include the scope boundary visibly: this is **within-batch technical replication** (`n = 36/14`, `10/7`, `15/4`; `100%` of `VAL_DEV`/`VAULT_FINAL` projects occur in `DEV`).

**Key Quantitative Anchors & Data Sources:**
- `results/prereg_eval_{dev,val_dev,vault_final}.json` (Family 1 `G1-P1` and `G1-P2` AUROCs, `Δ`, 95% CIs, Holm p-values).
- `results/gate1/gate1_per_sample_{dev,val_dev,vault_final}.tsv` (per-sample `pi_bio_TMEJ`, `exact_mh_frac`, `tins_ge15_frac`, and `POLQ` perturbation group: `POLQ_active`, `ART558`, `POLQ_KO`).
- `results/mixture_chance_null_dev.json` (chance-null baseline `0.05–0.09`).

---

## Figure 3 — Pan-Cancer Short-Read Benchmark (`Family 2`, `PCAWG`) & Honest Retirement of `Family 3` (`HMF` `ecDNA` vs `BFB`)

**Core Meaning to Convey:**
- **Part A (`Family 2` — `PCAWG` `BRCA_biallelic` across all 3 splits, unpooled):**
  - Show two distinct, calibrated conclusions simultaneously:
    1. Replacing 1-line exact-MH with `juncmech`'s proportion `pi_bio_TMEJ` (`G2A-P2`) delivers a consistent, replicated **`+0.064` to `+0.087` AUROC gain** across `DEV` (`29` pos), `VAL_DEV` (`12` pos), and `VAULT_FINAL` (`8` pos) (`Holm p ≤ 0.001` on all 3 splits).
    2. The burden-weighted `tmej_activity` score (`G2A-P1`) matches `ID6` count (`AUROC 0.984–0.992`, non-inferior within `0.01` margin across all 3 splits, `Holm p ≤ 0.001`), **but adds no independent predictive signal beyond `ID6` + indel burden** (unpenalized LRT `p = 0.016 / 0.48 / 0.90`; `pi_bio_TMEJ` also fails non-inferiority to `id6_frac` on `VAL_DEV` and `VAULT_FINAL`).
  - Also convey why short-read MAF `Δ_TMEJ` was not promoted: uncalibrated `-0.11` to `-0.14` negative bias (clonal vs subclonal).
- **Part B (`Family 3` — Why Pre-Registered Governance Matters):**
  - Show how the `DEV`-only signal for `ecDNA` `MMBIR-like` enrichment over `BFB` (`G2B-P1`) **failed replication and was contradicted on `VAL_DEV`** (`Δ = -0.0126`, 95% CI `[-0.071, 0.048]`), leading to immediate retirement of Family 3 and preservation of the virgin `HMF VAULT_FINAL` holdout for Family 4.

**Key Quantitative Anchors & Data Sources:**
- `results/prereg_eval_{dev,val_dev,vault_final}.json` (Family 2 `G2A-P1`, `G2A-P2`, LRT p-values, and Family 3 `G2B-P1..P3` on `DEV` and `VAL_DEV`).
- `results/gate2a/gate2a_summary{,_val_dev,_vault_final}.json` and `results/gate2a/gate2a_per_tumor_{dev,val_dev,vault_final}.tsv`.
- `results/gate2b/gate2b_summary{,_val_dev}.json`.

---

## Figure 4 — Single-Shot Discovery Confirmation (`Family 4`, `v0.6.1`): Non-Local & Long-Range Intra-Amplicon Templated Insertions in `HMF` Focal Amplicons

**Core Meaning to Convey:**
- After retiring Family 3's indirect feature-based `MMBIR-like` hypothesis, directly querying non-tandem, non-local (`tins_local < 1.5`) insertions `>= 12 bp` against the host amplicon's own genomic graph vs. strictly equal-length, mutually non-overlapping shifted-genome decoys reveals a **strong, reproducible enrichment** that replicated cleanly on the virgin `439`-patient `HMF VAULT_FINAL` holdout:
  - **`OB-P1` (Non-local `> 100 bp`):** `9.40%` vs `1.73%` (`5.42×`, `Holm p ≤ 0.001`) on `DEV`; **`6.45%` vs `1.29%` (`5.00×`, `Holm p ≤ 0.001`, patient-weighted Wilcoxon `p = 3.84e-04`)** on `VAULT_FINAL`.
  - **`OB-P2` (Long-range `> 10 kb` or inter-chromosomal):** `6.84%` vs `1.73%` (`3.95×`, `Holm p ≤ 0.001`) on `DEV`; **`4.52%` vs `1.29%` (`3.50×`, `Holm p = 0.0025`, patient-weighted Wilcoxon `p = 0.00688`)** on `VAULT_FINAL`.
- **Two critical integrity proofs to show alongside the headline enrichment:**
  1. **Searchable-space parity:** Own and decoy spaces are nearly identical in strict `M50 == 1.0 & non-RM` base fraction (`0.9938×` on `DEV`, `1.004×` on `VAULT_FINAL`) and GC/non-N content, ruling out sequence-composition or mappability bias.
  2. **Distance spectrum:** Most strict hits are genuinely long-range (`> 10 kb`, `> 100 kb`, or **inter-chromosomal** onto a co-amplified segment of the same amplicon: `75/103` on `DEV`, `14/20` on `VAULT_FINAL`), while transparently showing the near-local `101 bp–1 kb` fraction (`23/103` `DEV`, `4/20` `VAULT_FINAL`) that motivates calling `OB-P1` "non-local" rather than "distant".
- **Mandatory claim-boundary discipline (Steer 32):** Frame strictly as **sequence-verified intra-amplicon templated insertion enrichment vs. shifted-genome decoys** — NOT as proof of `MMBIR`/`FoSTeS` over fragment capture or `Polθ` trans-templating, NOT as copy-number-controlled own-amplicon specificity, and keeping amplicon-class breakdowns (`ecDNA`, `BFB`, `Complex-non-cyclic`, `FAN`) explicitly labeled **descriptive/exploratory**.

**Key Quantitative Anchors & Data Sources:**
- `results/optionb_mmbir/optionb_mmbir_summary_{dev,vault_final}.json` (primary endpoints `OB-P1`/`OB-P2`, parity ratios, oracle-fail rates, distance bins, descriptive amplicon-class and strict-vs-nuisance breakend rates).
- `results/optionb_mmbir/optionb_amplicon_mmbir_{dev,vault_final}.tsv` (per-junction distances, `S_dinuc`, match lengths, and strict hit flags).
