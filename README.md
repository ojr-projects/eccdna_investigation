# `eccdna_investigation` (`juncmech`)

**Probabilistic Per-Junction DNA Repair-Pathway Deconvolution for Polθ/TMEJ Activity, Cancer `ecDNA` Closure, and Long-Read `eccDNA` Biogenesis.**

---

## Scientific Premise

Somatic structural-variant breakpoints, complex `delins`, oncogene `ecDNA` circularization junctions, and long-read `eccDNA` circles all share the same physical event: **ligation of two DNA ends** (`L_flank`, optional `INSSEQ`, `R_flank`). Rather than summarizing a tumor with coarse genome-wide HRD proxies (`BRCA1/2` mutation status, `SBS3`, `ID6`) or fixed-frame population matrices, this project models **each individual junction** directly into calibrated posteriors over its underlying physical repair pathway:

$$P(Z_J = k \mid L_{\text{flank}}, \text{INSSEQ}, R_{\text{flank}}, \text{local context}), \quad k \in \{\text{c-NHEJ},\ \text{TMEJ/Pol}\theta,\ \text{SSA/NAHR},\ \text{MMBIR},\ \text{Artifact/Repeat}\}$$

Two primary translational & biological applications unify under this single model:
1. **Direct Polθ/TMEJ Patient-Selection Readout (POLQ Inhibitors):** Combine exact + 1-bp-interrupted microhomology with local `±100 bp` direct and snap-back **templated insertions (`TINS`)**, then stratify per-junction Polθ posteriors by **clonal vs. subclonal timing (VAF/CCF)** to separate *historical* HRD scars from *active right now* Polθ dependency (catching *BRCA* reversions and HR-proficient TMEJ-high tumors).
2. **Cancer `ecDNA` & Long-Read `eccDNA` Biogenesis:** Apply the identical per-junction deconvolution model (with explicit mappability/repeat nuisance modeling) to assembly-exact **oncogene `ecDNA` closure junctions** (`AmpliconRepository`) and **long-read `eccDNA`** (`CReSIL` / ONT / PacBio) to determine which repair pathway physically ligates cancer circles shut.

---

## Documentation & Layout

- [`docs/SCIENTIFIC_BLUEPRINT.md`](docs/SCIENTIFIC_BLUEPRINT.md) — Mathematical formulation, competitive landscape (2024–2026), empirical design constraints, and pre-registered scientific feasibility gates.
- [`docs/DATA_INVENTORY.md`](docs/DATA_INVENTORY.md) — Already-cached shared local references, open-access public datasets to stage, and the Hartwig `GRIDSS2`/`PURPLE` controlled-access target.
- `src/juncmech/` — Core Python package (per-junction local alignment, `TINS` scorer, mappability/repeat context features, and mixture deconvolution).
- `scripts/` — Reproducible data staging, coordinate verification, and experiment drivers (`scripts/check_environment.py` verifies local environment and shared references).
- `splits/`, `results/` — Locked sample/chromosome split manifests and programmatically generated result artifacts (to be populated under project governance).
- `data/` — Gitignored local data staging directory.
