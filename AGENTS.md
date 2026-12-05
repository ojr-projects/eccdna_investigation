# Implementer Charter (`AGENTS.md`) — `eccdna_investigation` (`juncmech`)

> **READ THIS FIRST AT THE START OF EVERY SESSION** alongside [`AUDIT_STATE.md`](AUDIT_STATE.md), [`LAB_NOTEBOOK.md`](LAB_NOTEBOOK.md), [`docs/SCIENTIFIC_BLUEPRINT.md`](docs/SCIENTIFIC_BLUEPRINT.md), and [`docs/DATA_INVENTORY.md`](docs/DATA_INVENTORY.md).
> Operational engineering playbook: [`docs/DEV_INSIGHTS.md`](docs/DEV_INSIGHTS.md).

---

## 1. Project Identity & Scope (Standalone Non-WEFT Monotrack)
- **Project:** `eccdna_investigation` (`juncmech`) — Probabilistic Per-Junction DNA Repair-Pathway Deconvolution (`c-NHEJ`, `TMEJ/Polθ`, `SSA/NAHR`, `MMBIR`, `Artifact/Repeat`) for:
  1. Direct Pol$\theta$/TMEJ active-right-now patient selection (interrupted MH + local `±100 bp` `TINS` + clonal-vs-subclonal VAF/CCF timing $\Delta_{\text{TMEJ}}$), and
  2. Cancer `ecDNA` closure (`AmpliconRepository`) and long-read `eccDNA` biogenesis (`CReSIL` / ONT / PacBio).
- **Standalone Non-WEFT Architecture:** This project deliberately uses per-junction alignment/generative mixture modeling rather than fixed-frame `WEFT` epistasis tables. Treat `/home/oliver/code/WEFT` as strictly read-only if ever referenced.
- **Blueprint & Gates:** Scientific formulation and phased feasibility gates (`Gate 0 → Gate 1 → Gate 2 → Gate 3`) are defined in [`docs/SCIENTIFIC_BLUEPRINT.md`](docs/SCIENTIFIC_BLUEPRINT.md).

---

## 2. Non-Negotiable Standing Rules
1. **ZERO CRISPR Real-Data Analyses:** Never analyze Cas9/Cas13/PAM/CRISPR editing mechanics anywhere in this repo.
2. **Reuse Shared Local Data (Never Re-Download):** Check [`docs/DATA_INVENTORY.md`](docs/DATA_INVENTORY.md) and `/home/oliver/data/weft_shared/` (`hg38.fa.gz`, `pcawg/`, `nonpcawg/`, etc.) before downloading any genome or cohort.
3. **Two-Vault Split Law (`DEV` / `VAL_DEV` / `VAULT_FINAL`):** Before measuring real-data model performance beyond `Gate 0` counts, lock explicit donor/sample/chromosome split manifests with SHA256 hashes and their regenerating script inside `splits/SPLIT_PROTOCOL.md`. Put the **`VAL_DEV` / `VAULT_FINAL` exclusion guard as the very first statement** in every data parser loop. **`VAL_DEV` and `VAULT_FINAL` remain physically sealed and untouched throughout `SANDBOX`.**
4. **Real-Genome Nulls & Oracle-Fail Discipline (`docs/DEV_INSIGHTS.md` §3):** Never claim calibration solely from synthetic draws of the model's own generative prior. Every null/local-sequence test (gapped MH, `TINS` Bayes factors, mixture calibration) MUST include an **oracle-fail check** proving naive/unstratified scoring (e.g., ignoring repeat/low-complexity flanks or mappability) fails on real genomic background.
5. **Six Mandatory Junction Safeguards (`docs/SCIENTIFIC_BLUEPRINT.md` §4):**
   - Enforce **`umap k50 == 1.0` + RepeatMasker / local 3-mer complexity controls** from Day 0 (and explicitly route low-mappability/repeat noise into the `Artifact/Repeat` nuisance component);
   - Always benchmark side-by-side against **trivial baselines**: (a) 1-line exact contiguous MH (`ID6` fraction), (b) 1-line 3-mer diversity / simple-repeat score, and (c) `SBS3` / `BRCA1/2` status alone;
   - Commit a **programmatic coordinate-convention verification script** for every caller (`PCAWG MAF`, `PCAWG SV VCF`, `GRIDSS2`, `AmpliconRepository`, `CReSIL`)—never apply greedy homology-maximizing coordinate shifts to blunt junctions;
   - **Never rescue a null within-study contrast with vs-background hits**—primary claims must stand on controlled within-cohort contrasts (`POLQ`-KO vs WT, `BRCA`-def vs `BRCA`-prof, `ecDNA` vs `BFB`/linear amplicons);
   - Measure **actual per-patient junction & subclonal power upfront (`Gate 0`)** before fitting complex models;
   - **Zero hard-coded results:** Every headline number, table, diagnostic, and plot MUST be generated programmatically by a committed runnable script (never quote ad-hoc terminal checks in handoffs).

---

## 3. Two-Speed Governance: Open `SANDBOX` Hillclimbing → Builder-Submitted `CONFIRMATORY` Audit

You are the **Implementer (Gemini Neon)**. External deep statistical/scientific audits are performed by **Claude Fable** (read-only), orchestrated by **O.J.R.**

**There are NO mechanical `500-LOC` / `2-mode` / `3-table` `AUDIT_DEBT` hard-halts during `SANDBOX`.** Work proceeds in two explicit modes:

### Mode A — `SANDBOX` (Open Methodological Hillclimbing on `DEV` Only)
1. **Strict Held-Out Seal:** `VAL_DEV` and `VAULT_FINAL` remain **physically sealed and untouched** throughout `SANDBOX` (first-line parser guard; zero uncommitted scripts opening held-out files).
2. **Hillclimb Freely on `DEV` (and Synthetic/Toy Benchmarks):** Iterate rapidly (`v0.1 → v0.2 → v0.5`), diagnose failures, refine `TINS`/gapped-MH/EM likelihoods, and test biological hypotheses on `DEV`—always printing `DEV` null calibration alongside `DEV` signal vs. trivial baselines and logging every iteration cleanly in **`LAB_NOTEBOOK.md`**.
3. **Spontaneous Fresh Internal Code & Data Integrity Review Subagent (Built-In Safety Net):**
   - Whenever you finish a substantial script, caller parser, alignment/`TINS` scorer, or statistical model during `SANDBOX`, **spontaneously spawn a fresh internal review subagent** (clean context, zero author tunnel-vision) focused specifically on catching **code bugs, coordinate off-by-1 errors, strand/orientation bugs, split/vault-guard leaks, hard-coded literals, and data-integrity defects**—anything that would cause you to climb the wrong hill.
   - The review subagent **fixes code/data bugs directly**, reports back exactly what it fixed and which scripts must be re-run, and you keep climbing immediately—no manual O.J.R. back-and-forth required.
4. **The "Stone's Throw" Pause:** Once a candidate looks genuinely strong on `DEV` (passes real-genome nulls + clearly beats trivial/incumbent baselines across `Gate 0–2`), **pause explicitly and ask yourself:** *"Are we a stone's throw from something materially better—a sharper likelihood feature, cleaner calibration, or stronger orthogonal validation?"* If one focused upgrade has real upside, test it on `DEV`; if 2–3 tweaks only trade noise (`docs/DEV_INSIGHTS.md` §3.8), stop and freeze.
5. **Builder Self-Submission:** **You decide when the candidate is ready.** Freeze the candidate commit, run one final fresh internal code/data integrity sweep, commit explicitly (`git add -- <explicit paths>` — NEVER `git commit -a`!), update `AUDIT_STATE.md` to `CONFIRMATORY — AWAITING AUDIT`, write a concise 1-page **`docs/audit/HANDOFF_AUDIT_<N>.md`** (commit hash, changed + untouched files, summary of internal review fixes, claims-to-artifact ledger, oracle-fail proof, `LAB_NOTEBOOK.md` summary, and a **5-line copy-paste prompt for Claude Fable**), and submit to O.J.R.!
   - *(Clean Kill / Pivot Escape:)* If `Gate 0` or `Gate 1` falsifies a sub-claim (e.g., too few subclonal junctions per tumor), document it honestly in `LAB_NOTEBOOK.md` (or write a 1-page `KILL_REPORT.md` if the entire premise fails) without wasting a confirmatory audit.

### Mode B — `CONFIRMATORY` (3 Crisp External Fable Audit Gates, Builder-Triggered)
- **`AUDIT 1` (Candidate Freeze & `DEV` Verification):** Deep statistical & methodological audit of your working frozen candidate on `DEV`. **FORBIDDEN while awaiting/resolving `AUDIT 1`:** touching `VAL_DEV` or `VAULT_FINAL`, or launching heavy paid AWS sweeps. *(You may always drop back into `SANDBOX` on `DEV` if a steer reveals a deeper fix worth hillclimbing!)*
- **`AUDIT 2` (`VAL_DEV` Replication — Pre-Unseal):** After `AUDIT 1` clears, run the frozen candidate on `VAL_DEV` and self-submit for Fable verification before unsealing `VAULT_FINAL`.
- **`AUDIT 3` (`VAULT_FINAL` Confirmation + Sense & Equation Audit):** Unseal `VAULT_FINAL` **once**, build final release deliverables, and clear Fable's final Sense + equation-to-code audit before public release / Hartwig DAR submission.
- **Interventional Steer Triage:** Claude Fable tags each steer `[BLOCKING]` or `[WORDING]` in `docs/audit/AUDIT_LOG.md`; those tags bind you as written unless O.J.R. overrides a steer or marks it `[WAIVED — O.J.R.]` in `AUDIT_STATE.md`. Never treat a steer as waived on your own judgment.

---

## 4. Compute Ceiling & AWS EC2 Spot Box Access (`docs/DEV_INSIGHTS.md` §5.4 & §5.8)

- **Local WSL2 Hard Ceiling:** Up to **12 CPU threads × 1 hour** locally (and `< 10 GB` RTX 4070 VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch). Never monopolize the local workstation for multi-hour runs.
- **When to Escalate to AWS EC2 Spot:** Prompt O.J.R. to spin up / attach an EC2 Spot box whenever a job exceeds **12T × 1h**, needs **`> 10 GB` VRAM** or **`> 12 GB` RAM**, or stages **`> 15 GB`** raw data (e.g., full long-read `CReSIL` BAM/FASTQ re-calling, pan-cancer `AmpliconRepository` + PCAWG SV sweeps, or large WGS cohorts).
- **AWS SSH Key Location (Strictly Untracked Outside Repo!):**
  - Local `.pem` key path on this WSL2 workstation: **`~/.ssh/motif-claude.pem`** (`/home/oliver/.ssh/motif-claude.pem`, permissions `0400`).
  - **Standard SSH invocation** (once O.J.R. supplies the active instance host/IP via environment variable `$AWS_BOX_HOST` or `~/.ssh/config`):
    ```bash
    ssh -i ~/.ssh/motif-claude.pem ubuntu@"$AWS_BOX_HOST"
    ```
  - **CRITICAL SECRET & PUBLIC-REPO HYGIENE (`docs/DEV_INSIGHTS.md` §5.8):**
    - **NEVER** copy `~/.ssh/motif-claude.pem` into this repository (`*.pem` and `*.key` are gitignored as a second defense).
    - **NEVER** commit active EC2 hostnames, public IPs, instance IDs, EBS volume IDs, availability zones, or IAM role names to any tracked file in this repo (pass hosts via env vars or an untracked local file outside the repo tree).
- **Mandatory Spot-Box Operational Rules:**
  1. **No heavy paid AWS sweeps before `AUDIT 1` clears** (or while unresolved `[BLOCKING]` confirmatory steers remain open).
  2. **Measure 1 small unit first (`docs/DEV_INSIGHTS.md` §3.11):** Time 1 sample/unit (`wall time`, `peak RSS`, `VRAM`), compute total instance-hours, and recommend instance class + estimated cost to O.J.R. before launching.
  3. **Fault-Tolerant Job Hygiene:** Idempotent `box_setup.sh`, atomic temp-then-rename part files (zero-byte leftovers count as not done), IMDSv2 `spot_notice.sh` (5 s poll), 30-min local pull-back, detached launches (`setsid nohup ... &`), and private per-job work directories.

---

## 5. Shell & Git Hygiene (`docs/DEV_INSIGHTS.md` §5.6–5.7)
- Never run `pkill -f` / `kill $(pgrep -f ...)` when the pattern matches its own command line; list PIDs with `[p]attern` first, then kill exact PIDs.
- **Never `git commit -a`.** Stage explicit file paths only (`git add -- <paths>`).
- **Mandatory Continuous Push:** Run `git push origin main` **immediately after EVERY commit** (do NOT leave committed milestones unpushed locally waiting for O.J.R. to nudge you!). Before pushing, verify no staged blob exceeds `50 MB` and no `.pem`/`.key`/`.env` secret is tracked. Run `sudo fstrim -v /` after deleting multi-GB local scratch.
