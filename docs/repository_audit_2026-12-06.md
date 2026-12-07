# Revised repository audit and implementation status

Branch: revised-analysis-reorganization  
Updated: 2026-12-07

## Implemented workflow files

- scripts/02_metadata_extraction.R: GEO sample metadata and sample selection.
- scripts/03_probe_annotation.R: platform annotation retrieval and standardization.
- scripts/04_limma_GSE4298.R: within-study limma model for GSE4298, QC, probe annotation, nominal/FDR summaries, common-gene intersection, and individual volcano plots.
- scripts/05_sensitivity_analysis.R: threshold sensitivity, gene-set overlap, Jaccard, and directional agreement.
- scripts/06_descriptive_GSE116446_GSE5258.R: descriptive-only time-matched and matched-pair fold changes.
- scripts/07_generate_revised_figures.R: two-panel revised Figure 8 volcano plot.
- docs/revised_analysis_workflow.md: analytical decisions, run order, thresholds, and limitations.

## Corrected methodological decisions

1. No edgeR/TMM, filterByExpr, or voom is applied to microarray fluorescence/log-ratio data.
2. GSE4298 is analyzed independently using limma on GEO-provided processed log2-ratio values; no second log transformation or cross-study normalization is applied.
3. No pooled four-study inferential model or cross-study batch correction is used.
4. GSE116446 and GSE5258 are descriptive only because each comparison has one sample per condition.
5. GSE131480 is excluded because it is a cold atmospheric plasma study, not a paclitaxel experiment.
6. GSE131479 is audit-only.
7. Probe-level and gene-level counts are distinguished; the revised scripts export the exact tables used to generate figures.

## QC warning requiring scientific attention

The committed GSE4298 pairwise QC table reports Pearson correlation approximately 0.041 between GSM98325 and GSM98327 (the two control samples). This is a serious within-group discrepancy. The revised script recomputes this statistic from the retrieved GEO matrix and writes a QC flag. The primary GSE4298 analysis must be interpreted cautiously until this discrepancy has been checked against the source matrix and original sample records. No sample is automatically removed by the script.

## Execution-validation status

The scripts have been added and their inputs/outputs and package requirements documented. A fresh end-to-end execution in an R/Bioconductor environment is still required. The current assistant execution environment does not provide R, so it cannot certify that the scripts have run successfully or that regenerated numerical outputs match currently committed historical result tables. Do not describe the workflow as fully execution-validated until the ordered scripts have been run from a clean checkout and generated QC and result files have been inspected.
