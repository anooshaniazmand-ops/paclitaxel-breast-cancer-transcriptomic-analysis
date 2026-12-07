# Repository audit and revised workflow status

Repository: anooshaniazmand-ops/paclitaxel-breast-cancer-transcriptomic-analysis  
Branch: revised-analysis-reorganization  
Audit date: 2026-12-07

## Implemented workflow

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

The analysis scripts and GitHub Actions workflow are implemented. The workflow runs the scripts in sequence and uploads regenerated outputs, figures, QC files, and R session information as an artifact. Execution validation remains pending until the GitHub Actions run completes successfully and the generated numerical outputs and Figure 8 have been inspected. Do not describe the workflow as fully execution-validated before that check.
