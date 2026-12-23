# Cervical cancer NARCD reanalysis

This repository contains code only. No individual records, expression matrices, proprietary resources or manuscript files are distributed. The analysis is retrospective. The fixed training threshold was applied in a revision after the original test-specific optimization had been examined.

## Reproduce the revised outputs

Use a separate copy of the prepared study results as WORK, an empty directory OUT, and the original panel directory PANELS (containing Figure 4/Figure 4G.pdf, Figure 5/Figure 5E.pdf and 5F with the same prefix, and Figure 8/Figure 8A.pdf through Figure 8D.pdf). MAIN and SUPP are output directories. Start with copies of the retained PDFs and tables, including S1, S8 and S2D. Replace the uppercase paths below. Run each step from this repository in a fresh process. Use a short ASCII path if a package cannot handle Unicode.

```text
python -m pip install -r requirements.txt
Rscript --vanilla revision.R WORK OUT model
Rscript --vanilla revision.R WORK OUT gsea
Rscript --vanilla revision.R WORK OUT drug
python python/read_annotation.py WORK/12_SC/03_annotation/scRNA_anno.qs OUT/cells.csv
Rscript --vanilla revision.R WORK OUT tissue
Rscript --vanilla revision.R WORK OUT statistics
python python/update_supplementary_s2.py WORK/04_riskScore1 SUPP
python python/build_revision.py WORK OUT PANELS MAIN SUPP
Rscript --vanilla tests/check_analysis.R WORK
python tests/test_risk.py WORK/04_riskScore1
python tests/verify_revision.py WORK PANELS SUPP
```

Only submit PDFs and XLSX files from SUPP. The S2 script also creates local previews and a JSON diagnostic. Keep OUT private. R 4.6.1 and Python 3.12 were used for revision. The model stage requires glmnet 4.1-8 (a different release changed the cross-validation result), survival 3.8-6 and limma 3.68.5. Other stages used DESeq2 1.52.0, fgsea 1.38.0, oncoPredict 1.3.1 and readxl. R_packages.txt covers additional historical dependencies. Keep version-specific libraries separate. Version reports are written by revision.R. The tissue stage reads seven sparse matrices sequentially and needs several GB of RAM.

## Inputs and interpretation

- GEO GSE9750 and GSE56363. Prepared sample groups and expression matrices under 00_rawdata/GSE*/ are used to check nominal limma screening. Table S10 includes the eight selected gene comparisons, candidate Cox results and xCell tests. The response cohort contributed to discovery.
- TCGA-CESC. Keep 00_rawdata/TCGA-CESC expression, counts and MAF, 02_venn/02.venn_interGenes.csv and the 04_riskScore1 training expression, coefficient and risk files. Preserve archived split and row order. The scripts refit glmnet with seed 1446, check the maximally selected training log-rank score, recompute scores and use the fixed threshold in both partitions. The independent AUC check uses marginal inverse censoring weights. The timeROC confidence intervals come from retained panels. No external validation is claimed.
- Figure 4 and S2–S6 use the MSigDB file 06_GSEArisk/c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt, subject to its original terms. Single-gene ranks use 283 tumors excluding the index gene. Risk ranks use 170 training tumors. Unavailable fgsea estimates remain missing. Only selected pathways contribute to plots. The regulatory network is retained.
- Figure 5 uses the training subset of 07_xcell/00.XCELL_score.csv (raw enrichment scores computed across 283 tumors). Mutation panels are retained and tested against the matched MAF using the 15 displayed genes per group. Missing mutation profiles are excluded.
- Figure 5G and S7 use GDSC2 expression, response and cell-line metadata under 10_drugSensitivity/DataFiles/DataFiles as named in revision_drug.r. Only 13 cervical lines matched, below the historical minimum of 20. This exploratory replacement uses oncoPredict preprocessing and an explicit linear kernel ridge model with an intercept, without outcome transformation. The 177 complete IDs remain separate. Leave-one-out error tunes the penalty on a fixed preprocessed design. It is optimistic and gives no independent validation. BH covers all 177 comparisons. The earlier pooled drug labels and 61/173 counts are superseded.
- E-MTAB-12305. Retain 12_SC/00_rawdata/N1 through N3 and T1 through T4 with gzipped features, barcodes and matrix files. The Python reader is specific to the saved annotated QS object and checks the archive layout. Alternatively export the two columns cell and cell_type from the annotated object's metadata using R (cell is the row name). Recovered fibroblast IDs are checked against 12_SC/07_monocle/00_sce_sc_v1.rds. The original 12_SC/04_kc cell screen and 12_SC/06_CellChat group exports support S9. Per-tissue summaries replace pooled significance tests in Figure 6E and S4. S9 records 34 available nominal comparisons. CDO1 has no archived test for neutrophils or B/plasma cells. Cell-level P values cannot support tissue-level inference.

## Scope

R/r.* files document earlier preparation and analyses. Run an individual historical module with Rscript --vanilla run.R WORK MODULE_FILENAME only on a disposable working copy. These scripts can write over inputs, contact databases, or require manual annotation and version-specific resources. The revision stages above take precedence. Historical per-cell plots are not final figures. Legacy GSEA and drug entry points are disabled. The workflow does not reconstruct the original annotated object, database predictions, pseudotime root, CellChat fits, or stochastic virtual knockout from raw reads. The retained Figures 1–3 and 7–8, parts of 4–6, S1, S2D, S3 and tables S1 and S8 are not regenerated by the revision commands. Accessions alone do not supply all prepared inputs or original panels. No patient-level data should be committed.
