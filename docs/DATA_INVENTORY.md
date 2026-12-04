# Data Inventory & Staging Plan — `eccdna_investigation`

> **Rule:** Never re-download large reference assets already cached locally in `/home/oliver/data/weft_shared/`. Raw data stays gitignored under `data/` (or in shared read-only caches). For multi-GB public fetches, staging and pre-filtering on an AWS EC2 box before copying compact tables locally is preferred over slow local single-stream downloads (keep all SSH hosts/keys strictly outside this repo).

---

## 1. Already Cached Locally (Read-Only Reuse — Zero Download Needed)

| Asset | Local Path | Size | Notes / Limitations |
|---|---|---:|---|
| Human reference `hg38` | `/home/oliver/data/weft_shared/hg38.fa.gz` | ~900 MB | Primary modern assembly (Hartwig, `CReSIL`, `AmpliconRepository` hg38). |
| Human reference `hg19` | `/home/oliver/data/weft_shared/pcawg/hg19.fa.gz` | 905 MB | Native PCAWG assembly. |
| UCSC RepeatMasker `hg38` | `/home/oliver/data/weft_shared/annotations/hg38_rmsk.txt.gz` | 149 MB | Full class/family/strand/divergence columns. |
| UCSC RepeatMasker `hg19` | `/home/oliver/data/weft_shared/annotations/hg19_rmsk.txt.gz` | 142 MB | Full class/family/strand/divergence columns. |
| PCAWG ICGC Consensus Indels (MAF) | `/home/oliver/data/weft_shared/pcawg/final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz` | 883 MB | Includes `DEL`, `INS` (exact `Tumor_Seq_Allele2`), `i_VAF`, `t_alt_count`, `t_ref_count`, `i_repeat_masker`, `Donor_ID`. *Limitation:* complex `delins` under-represented vs. assembly callers. |
| PCAWG Sample Sheet & SBS Signatures | `/home/oliver/data/weft_shared/pcawg/pcawg_sample_sheet.tsv`, `PCAWG_sigProfiler_SBS_signatures_in_samples.csv` | 2 MB | Sample/donor mapping + SBS signatures (`SBS3`). |
| PCAWG Consensus SV BEDPEs (ICGC & TCGA) | `/home/oliver/data/weft_shared/pcawg/consensus_sv/final_consensus_sv_bedpe_passonly.{icgc,tcga}.public.tgz` | 7.7 MB | *Limitation:* BEDPE format omits `INSSEQ` and VAF; `dRANGER`-merged calls carry `±2–3 bp` blur. Prefer open PCAWG consensus SV **VCFs** (below) where `INSSEQ`/`HOMSEQ` are retained. |

---

## 2. Open-Access Assets to Gather (No Data-Access Wait)

| Priority | Asset | Public Source / Endpoint | Est. Size | Purpose |
|---:|---|---|---:|---|
| **P0 (Day 0)** | **Unique-Mappability Tracks (`umap k50`, `hg19` & `hg38`)** | Hoffman Lab Bismap (`k50.umap.bedgraph.gz` -> exact `M50 == 1.0` merged BED + `k50.umap.bed.gz` `S50`) | **STAGED (`56 MB` in `data/umap/`)** | Mandatory unique-mappability mask (`umap M50 == 1.0`: `2.30 Gb` hg19, `2.43 Gb` hg38) from Day 0. |
| **P0 (Day 0)** | **PCAWG `ID83` Signatures, `BRCA1/2` Driver Calls, Local CNA & Consensus Purity/Ploidy** | Open ICGC ARGO (`s3://icgc25k-open/PCAWG/`) | **STAGED (`6.3 MB` in `data/pcawg_meta/`)** | Converts `i_VAF` + local `total_cn` -> exact `CCF_1` & binomial subclonal calls; provides `ID6`, `TableS3` biallelic `BRCA1/2`/HRR drivers, and `icgc_sample_annotations_summary_table.txt`. |
| **P1 (Gate 1)** | **Isogenic `POLQ`-KO / `ART558` / `NVB` / `LIG4`-KO / `NU7441` / `RAD52`-KO `svCapture` Junction Callsets** | Wilson et al. (*Nat Commun* 2024), Zenodo `10.5281/zenodo.13921265` (`all_data.svCapture.assemble.mdi.package.zip` + `hf1_polq_062222` + Figure 5/6 tables) | **STAGED (`19 MB` in `data/gate1_wilson2024/`)** | Direct mechanistic ground truth: 153 `hg38` samples, 54,777 assembly-exact endogenous replication-stress SV junctions across `POLQ` loss/inhibition, `LIG4`/`NU7441` c-NHEJ loss, and `RAD52` SSA loss. |
| **P1 (Gate 2A)** | **PCAWG Open Consensus SV Calls & Repair-Gene RNA-seq** | Open ICGC ARGO (`icgc25k-open/PCAWG/consensus_sv/` & `transcriptome/gene_expression/tophat_star_fpkm_uq.v2_aliquot_gl.tsv.gz`) | **STAGED (`280 KB` in `data/pcawg_meta/pcawg_repair_genes_fpkm_uq.tsv.gz` + cached `7.7 MB` SV BEDPEs)** | 25 DNA repair + proliferation control genes (`POLQ`, `BRCA1/2`, `TP53BP1`, `MAD2L2`, `SHLD1–3`, `MKI67`, `TOP2A`, `PCNA`, `CDK1`, etc.); header carries `790` `DEV` aliquot columns (`246` ICGC-MAF `DEV` donors analysed; verified & SHA256-hashed by `scripts/verify_rna_provenance.py`, non-`DEV` columns excluded via `usecols`). *(PCAWG SV VCFs are controlled-access.)* |
| **P1 (Gate 2B)** | **Cancer `ecDNA` Breakpoint Graphs (`AmpliconRepository`)** | Open REST API (`https://ampliconrepository.org/api/v1/`, Hartwig `6af0c30870857c346362ae23` + PCAWG `6af26f7f8836c8ce5862aeab` graphs/SV summaries stripped of PNG/PDF plots) | **STAGED (`91 MB` `hmf_graphs_only.tar.gz` + `36 MB` `pcawg_graphs_only.tar.gz` in `data/amplicon/`)** | 2,192 HMF patients (`1,314 DEV` / `439 VAL_DEV` / `439 VAULT_FINAL`; `23,329` assembly-exact `DEV` `hg19` junctions across `ecDNA`, `BFB`, `Complex-non-cyclic`, `Linear`, `FAN`). *(PCAWG `AmpliconRepository` `SV_summary.tsv` has 100% imprecise `None` homology calls.)* |
| **P2 (Post-`AUDIT 1`)** | **Long-Read `eccDNA` (`CReSIL` / ONT / PacBio)** | `visanuwan/cresil` (PRJNA806866 raw ONT FASTQs) | Multi-GB raw ONT reads (**DEFERRED post-`AUDIT 1` EC2 Spot scope**) | Pre-called assembly-exact `hg38` circularization junction tables are not directly packaged; raw ONT `CReSIL` re-calling exceeds local scratch and is deferred until after `AUDIT 1` clears. |

---

## 3. Controlled-Access Clinical Validation Target (Post-Open-Prototype)

- **Hartwig Medical Foundation (`~5,000+` `100×` Metastatic WGS Tumors — `GRIDSS2` + `PURPLE` + `LINX`):**
  - **Why it is the clinical gold standard:** Assembly-exact `INSSEQ` + `HOMSEQ` on every SV and complex indel, `100×` depth + `PURPLE` purity/ploidy/CCF for subclonal timing, and post-PARPi / platinum-resistant metastatic biopsies with documented *BRCA1/2* reversions.
  - **Access Path:** Requires an institutional legal agreement (university, hospital, or incorporated research entity + GDPR/GCP compliance via `dataaccess@hartwigmedicalfoundation.org`). Strategy: validate and publish/preprint the open-data `juncmech` prototype (Gates 0–2) first, then pursue an academic collaboration or institutional Data Access Request specifically for the pre-registered subclonal *BRCA*-reversion test.
