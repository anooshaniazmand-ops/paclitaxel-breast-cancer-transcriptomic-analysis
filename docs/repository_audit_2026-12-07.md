# Repository audit and revised workflow status

Repository: anooshaniazmand-ops/paclitaxel-breast-cancer-transcriptomic-analysis  
Branch: revised-analysis-reorganization  
Audit date: 2026-12-07

## Implemented workflow

- scripts/01_prepare_GSE5258_RMA.R: downloads the verified GSM119037/GSM119039 CEL files and reprocesses the selected pair jointly with RMA; output is descriptive only.
- scripts/02_metadata_extraction.R: clean GEO sample-metadata retrieval and sample-selection log; obsolete appended legacy code and undefined objects removed.
- scripts/03_probe_annotation.R: platform annotation retrieval and standardization.
- scripts/04_limma_GSE4298.R: within-study limma model for GSE4298, QC, probe annotation, nominal/FDR summaries, and probe-level result tables.
- scripts/05_sensitivity_analysis_GSE4298.R: threshold sensitivity, gene-set overlap, Jaccard, directional concordance, and sensitivity figure.
- scripts/06_descriptive_GSE116446_GSE5258.R: descriptive-only time-matched and matched-pair fold changes, with MCF7 metadata validation for GSE116446.
- scripts/07_generate_revised_figures.R: two-panel revised Figure 8 and an explicit probe-count audit table.
- .github/workflows/revised-reanalysis.yml: automated ordered execution and artifact upload.

The duplicate scripts/05_sensitivity_analysis.R is deprecated because it expected filenames and columns not produced by script 04. Use scripts/05_sensitivity_analysis_GSE4298.R.

## Methodological corrections

1. No edgeR/TMM, filterByExpr, or voom is applied to microarray fluorescence/log-ratio data.
2. GSE4298 is analyzed independently using GEO-provided processed GenePix log2-ratio values; no second log transformation or cross-study normalization is applied.
3. No pooled four-study inferential model or cross-study batch correction is used.
4. GSE116446 and GSE5258 are descriptive only because each comparison has one sample per condition.
5. GSE131480 is excluded because it is a cold atmospheric plasma study, not a paclitaxel experiment.
6. GSE131479 is audit-only.
7. Probe-level and gene-level counts are distinguished; the revised scripts export the exact tables used to generate figures.
8. The historical 1,962/1,658 count discrepancy is not assigned a speculative explanation. Those outputs are retired and replaced by an auditable probe-level figure.

## QC warning

The GSE4298 pairwise QC reports Pearson correlation approximately 0.041 between GSM98325 and GSM98327 (the two control samples). This is a serious within-group discrepancy. No sample is automatically removed. The GSE4298 differential-expression findings must be interpreted cautiously until this discrepancy has been checked against the source matrix and original sample records.

## Execution-validation status

The ordered workflow is implemented, including the new reproducible GSE5258 CEL-to-RMA step and the required `svglite` dependency for SVG output. The first two GitHub Actions attempts (run numbers 1 and 2, 2026-12-07) reached the GSE4298 limma script but stopped when `ggsave()` attempted to write SVG without `svglite`. The workflow dependency list has now been amended to install `svglite`; a subsequent successful run is still required. After it completes, inspect the regenerated limma tables, sensitivity outputs, descriptive fold-change files, Figure 8, and QC flags before describing the pipeline as execution-validated. The GSE4298 low control correlation (r approximately 0.041) remains a scientific limitation regardless of workflow success.
