# Confirmatory Audit Handoff — `AUDIT 1` Pass 3 (Scoped to Steers `15–20` Only, `v0.5`)

- **Frozen Commit:** `5736167` (`v0.5`; only `AUDIT_STATE.md` and this handoff file were added immediately after `5736167`)
- **Core Model Immutability Verified:** `git diff 86f215c 5736167 -- src/juncmech/{mixture,gapped_mh,tins}.py` = **0 lines**; `VAL_DEV` & `VAULT_FINAL` strictly sealed and untouched; 21/21 unit tests pass.

---

## 1. Point-by-Point Resolution of Pass 2 Steers (`15–20`)

| Steer | Tag | Exact Resolution at `5736167` | Backing Artifact |
|---:|---|---|---|
| **15** | `[BLOCKING]` | Committed `scripts/evaluate_prereg_val_dev.py` (`--split DEV\|VAL_DEV\|VAULT_FINAL`) reading ONLY persisted summary/TSV outputs, implementing exact Holm-Bonferroni (`m=2` for Family 1 & Family 2), exact BH-FDR (`m=3` for Family 3 primaries ONLY), `G1-P2` all-cell-line `tins_ge15_frac` one-sided MWU + `POLQ_KO` median check, unpenalized MLE logistic LRTs, explicit per-family & overall `AUDIT 2` decision rules, and the patient-weighted discordance reporting rule. Executed on `DEV` (`PASS` across all 3 families). | `scripts/evaluate_prereg_val_dev.py`; `results/prereg_eval_dev.json`; `results/PREREG_EVAL_DEV.md`; `docs/PREREG_VAL_DEV.md` |
| **16** | `[BLOCKING]` | Recorded honest **Gate 2A pivot** in `LAB_NOTEBOOK.md` (Entry 005) & `docs/PREREG_VAL_DEV.md`: on `30×` short-read PCAWG MAFs, value beyond `ID6` within histology is **NOT established on `DEV`** (unpenalized LRT over histology + `log1p(id6_count)`: `chi2 = 1.342, p = 0.2467`). Re-specified Family 2 (`m=2`, Holm) as `G2A-P1` (non-inferiority vs `id6_count` at tightened `0.01` margin, `DEV Holm p = 0.0010`) + `G2A-P2` (superiority vs 1-line exact-MH fraction only, `DEV Holm p = 0.0010`), with unpenalized LRTs & `id6_frac` non-inferiority as secondary diagnostics. | `docs/PREREG_VAL_DEV.md`; `results/PREREG_EVAL_DEV.md`; `LAB_NOTEBOOK.md` |
| **17** | `[BLOCKING]` | Demoted pooled `ecDNA vs BFB` `alt-EJ/TMEJ` (`-0.057`) to a non-mechanistic compositional summary (`63%` foldbacks in `BFB`). Narrowed Family 3 (`m=3`, BH-FDR) to the 3 **SV-type-controlled `MMBIR-like` contrasts** that are 100% concordant in BOTH junction-weighted and patient-weighted lenses on `DEV`: `G2B-P1` (`ecDNA vs BFB deletion-like`: `+0.0957, q = 0.0015`, pt MWU `p = 2.31e-4`), `G2B-P2` (`ecDNA vs BFB inversion`: `+0.0711, q = 0.0030`, pt MWU `p = 1.57e-2`), `G2B-P3` (`ecDNA vs Linear deletion-like`: `+0.0607, q = 0.0015`, pt MWU `p = 2.38e-2`). | `docs/PREREG_VAL_DEV.md`; `results/PREREG_EVAL_DEV.md`; `results/gate2b/GATE2B_REPORT.md` |
| **18** | `[WORDING]` | Corrected mixture chance-null reporting to `≈ 0.05–0.09 depending on regime` (`0.078–0.086` strict / `0.91–0.92` `cNHEJ`; `0.047–0.060` nuisance) across `GATE1_REPORT.md`, `GATE2B_REPORT.md`, `gate1`/`gate2b` scripts, `PREREG_VAL_DEV.md`, and `LAB_NOTEBOOK.md`. | `results/gate{1,2b}/GATE*_REPORT.md`; `docs/PREREG_VAL_DEV.md`; `LAB_NOTEBOOK.md` |
| **19** | `[WORDING]` | Named Gate 2B estimand explicitly (`fixed-uniform-prior (1/5) junction-weighted posterior mean, no per-patient Dirichlet shrinkage`), dropped "robust" for pooled `G2B-P2`, and added mandatory patient-weighted MWU sensitivity + discordance reporting rule. | `docs/PREREG_VAL_DEV.md`; `scripts/evaluate_prereg_val_dev.py`; `results/gate2b/GATE2B_REPORT.md` |
| **20** | `[WORDING]` | Tightened `G2A-P1` non-inferiority margin to `0.01` (`-0.01`) and corrected Gate 1 binormal MWU MDE statement (`≈ 0.80` at `α=0.05`, `≈ 0.84` at `α=0.025`; paired superiority power not analytically derived). | `docs/PREREG_VAL_DEV.md`; `scripts/evaluate_prereg_val_dev.py` |

---

## 2. Copy-Paste Prompt for Claude Fable (`AUDIT 1` Pass 3)

```text
Read CLAUDE.md, AUDIT_STATE.md, docs/PREREG_VAL_DEV.md, LAB_NOTEBOOK.md (Entry 005), and docs/audit/HANDOFF_AUDIT_1_PASS3.md, then perform read-only Confirmatory AUDIT 1 Pass 3 of frozen commit 5736167 (v0.5) in /home/oliver/code/eccdna_investigation, scoped strictly to Pass 2 steers 15-20.
Audit scripts/evaluate_prereg_val_dev.py, results/prereg_eval_dev.json, results/PREREG_EVAL_DEV.md, and docs/PREREG_VAL_DEV.md to verify exact Holm/BH multiplicity, unpenalized LRTs, G1-P2, decision & discordance rules, honest Gate 2A/2B pivots, and wording fixes 18-20.
Confirm core model immutability (0-line diff on mixture/gapped_mh/tins since 86f215c) and continued VAL_DEV/VAULT_FINAL seal compliance.
Declare every file read and unread, append Pass 3 results to docs/audit/AUDIT_LOG.md, and state clearly whether AUDIT 1 now CLEARS us to unseal VAL_DEV and execute the 4 frozen commands in docs/PREREG_VAL_DEV.md (AUDIT 2).
Do not edit pipeline code or access VAL_DEV/VAULT_FINAL data.
```
