# Non-apoptotic cell death and fibroblasts in cervical cancer

Analysis code for *A Non-Apoptotic Cell Death Signature and Fibroblast Context in Cervical Cancer*.

## Scope and validation

This repository contains 18 study-specific R modules and two Python scripts adapted from the analysis and revision history. It excludes patient-level data, licensed resources, manuscript files and unrelated exploratory analyses (ESTIMATE, chromosome mapping, GraphBAN and molecular dynamics). Use a new working directory for each run. Several modules create, rename or overwrite files and load cached objects. Never run them against the sole copy of a data archive.

The score checks were run against the original exported expression, survival and score tables. The R survival package and the independent Python log-rank calculation agreed. The full workflow from raw data has not been rerun. In particular, the secondary analyses below require further verification.

| Cohort | High risk | Low risk | Deaths (high / low) | Log-rank P |
|---|---:|---:|---:|---:|
| Training | 52 | 118 | 21 / 21 | 0.00068190 |
| Internal test | 48 | 65 | 14 / 12 | 0.01208093 |

The split uses caret with seed 1446. The LASSO model uses ten folds and lambda.min. Only the training set determines the cutoff (surv_cutpoint, minprop 0.3). Scores at or below −7.39560973925627 are low risk. The Python scripts compare the reported coefficients with the R export, recompute scores to check precision and ignore any previously stored group labels. They use the full published cutoff for both cohorts. The one-degree-of-freedom chi-square tail is evaluated with erfc. S2C displays the computed P value. Time-dependent ROC curves use continuous scores.

## Setup

The manuscript reports R 4.3.3. See R_packages.txt for package names used by individual modules. This inventory is not a version lock. Install packages for the modules you intend to run using their upstream repositories. Key versions include caret 6.0-94, glmnet 4.1-8, survival 3.7-0, timeROC 0.4, limma 3.56.2, DESeq2 1.38.0, Seurat 5.1.1, CellChat 1.6.1, monocle 2.28.0, oncoPredict 1.2 and xCell 1.1.0. The virtual knockout script also calls scTenifoldNet.lite::scTenifoldKnk with fast mode. Confirm the exact implementation and version before attempting a full replication. Some modules use multicore processing, internet access and large in-memory matrices.

Use Python 3.12 and an isolated environment. From the repository root run:

```sh
python -m pip install -r requirements.txt
python tests/test_risk.py
Rscript --vanilla tests/check_analysis.R
```

These commands check the classification boundary and R syntax without research data.

## Work directory and external inputs

Create a writable directory outside the repository. In the examples replace WORK with its absolute path. Use a short ASCII path for R on Windows. Supply the following files in the indicated subdirectories. Obtain data directly from the providers under their terms.

| Directory under WORK | Inputs |
|---|---|
| 00_rawdata/TCGA-CESC | TCGA-CESC.survival.tsv.gz and TCGA-CESC.clinical.tsv.gz in the fields used by r.00. For exact reproduction supply CESC.gdc_2025.5.rda containing the GDC STAR count and FPKM SummarizedExperiment named expquery. Without it, r.00 queries the current [GDC](https://portal.gdc.cancer.gov/projects/TCGA-CESC) release. Release changes can alter samples and fitted coefficients. |
| 00_rawdata/Gene | Non-Apoptotic Regulatory Cell Death.xls with one leading row, then Type and ID columns. The published 606-gene set is in Supplementary Table S1. For analysis starting at r.02 supply NARCDs.xlsx with a Gene column. |
| 00_rawdata/GSE9750 and 00_rawdata/GSE56363 | r.00 uses GEOquery for [GSE9750](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE9750) and [GSE56363](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE56363) and their platforms. |
| 05_GeneNetwork | miRDB.xlsx, miRWalk_miRNA_Targets.csv and 01_miRNA_lncRNA_spongeScan.csv from the respective web tools. Network layout is external. |
| 06_GSEAgene and 06_GSEArisk | Place c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt from MSigDB in both directories. |
| 10_drugSensitivity | GDSC2 training matrices and COSMIC tissue annotations in the DataFiles/DataFiles tree referenced in r.10. Use the original oncoPredict training assets. |
| 12_SC/00_rawdata | E-MTAB-12305.zip from [BioStudies](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-12305), with barcodes, features and matrix files for T1–T4 and N1–N3 at archive root. |
| 12_SC/03_annotation | markers.xlsx with a Marker column. Review the manual marker sets and cluster labels before applying them to a new clustering. |

## Execution order

Run each module in its own fresh process, for example:

```sh
Rscript --vanilla run.R WORK r.00_rawdata.r
Rscript --vanilla run.R WORK "r.01_DEGs(radiotherapy).r"
Rscript --vanilla run.R WORK "r.01_DEGs(tumorVScontrol).r"
Rscript --vanilla run.R WORK r.02_venn.r
Rscript --vanilla run.R WORK r.03_ppiEnrich.r
Rscript --vanilla run.R WORK r.04_riskScore1.r
```

| Manuscript output | Modules in R/ |
|---|---|
| Figure 1 | r.00 through r.03, including both r.01 comparisons |
| Figures 2–3, S1, S2D–E | r.04 and r.11_Exp |
| Figure 4 and Tables S2–S6 | r.05_GeneNetwork and both r.06 modules |
| Figure 5 and Table S7 | r.07_xcell, r.08_mutation and r.10_drugSensitivity |
| Figure 6 and Figures S3–S4 | r.12_SC_01_04 |
| Figure 7 | r.12_SC_05_scMetabolism and r.12_SC_06_CellChat |
| Figure 8 and Table S8 | r.12_SC_07_monocle and r.12_SC_08_scTenifoldKnk |

Use the full filename including .r with run.R. Figure assembly and table typography are separate from the analysis. For S2A–C use the Python plots below. The three inputs under WORK/04_riskScore1 are 03.riskScore_Lasso_gene_coef.csv, 03.riskScore_train_data_riskScore.csv and 03.riskScore_test_riskScore.csv. The first contains Gene and Coefficient. The other two have sample IDs in column one, OS, OS.time in days, log2(FPKM+1) expression of the four genes, and riskScore.

```sh
python python/recompute_test_cutoff.py WORK/04_riskScore1 OUTPUT
python python/update_supplementary_s2.py WORK/04_riskScore1 OUTPUT
python tests/test_risk.py WORK/04_riskScore1
Rscript --vanilla tests/check_analysis.R WORK
```

OUTPUT receives risk_summary.json and three PDF/PNG pairs. The R check also tests the row counts of downstream files when present.

## Changes and outstanding checks

- The historical validation script optimized a separate threshold. The revised R and Python code applies the training threshold unchanged. Do not reuse older risk-group labels.
- The older workflow used a combined 283-sample risk table. This revision restricts risk-group GSEA, xCell, somatic mutation and drug analyses to training samples. Single-gene correlations use all eligible tumors and exclude the focal gene. Confirm the intended GSEA cohorts and compare the recalculated enrichments with Tables S2–S6. The archived risk GSEA export differs from S6.
- Filtering the archived xCell scores to training samples yielded four significant cell types. The mutation input matched 49 high-risk and 108 low-risk training samples. The archived adjusted knockout list had 215 entries. These checks use intermediate outputs.
- Filtering the older 283-sample drug prediction matrix to training cases yielded 60 significant drug labels among 173. Table S7 reports 61. Filtering after batch adjustment differs from fitting on training samples alone. Re-run r.10 with the original training inputs and verify drug identifier handling and Table S7 before interpreting this comparison. The historical script pools measurements sharing a label after suffix removal.
- The cell-proportion tests now adjust P values across cell types. The source Seurat call uses min.cells = 3 (at least three cells). Check the corresponding wording in the manuscript. The knockout script uses the original lite namespace, which must be distinguished from the package version cited in the manuscript.
