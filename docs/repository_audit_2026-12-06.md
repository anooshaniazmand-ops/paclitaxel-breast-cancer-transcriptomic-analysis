> **Historical snapshot:** This audit records the repository state on 2026-12-06 before implementation of the revised limma and sensitivity-analysis workflow. Its “planned actions” describe the state at that date and are superseded by [the 2026-12-07 audit](repository_audit_2026-12-07.md). For the current workflow and validation status, use the newer audit and README.

# Revised repository audit and implementation status

Branch: revised-analysis-reorganization  
Updated: 2026-12-07

## Implemented workflow files

- scripts/02_metadata_extraction.R: GEO sample metadata, self-contained GEO retrieval/cache, and sample selection; GSE5258 now uses the verified GSM119037/GSM119039 matched pair.
- scripts/03_probe_annotation.R: platform annotation retrieval and standardization.
- scripts/04_limma_GSE4298.R: within-study limma model for GSE4298, QC, probe annotation, nominal/FDR summaries, common-gene intersection, and individual volcano plots.
- scripts/05_sensitivity_analysis.R: threshold sensitivity, gene-set overlap, Jaccard, and directional agreement.
- scripts/06_descriptive_GSE116446_GSE5258.R: descriptive-only time-matched and matched-pair fold changes.
- scripts/07_generate_revised_figures.R: two-panel revised Figure 8 volcano plot.
- docs/revised_analysis_workflow.md: analytical decisions, run order, thresholds, sensitivity analysis, figure provenance, and limitations.

## Corrected methodological decisions

1. No edgeR/TMM, filterByExpr, or voom is applied to microarray fluorescence/log-ratio data.
2. GSE4298 is analyzed independently using limma on GEO-provided processed log2-ratio values; no second log transformation or cross-study normalization is applied.
3. No pooled four-study inferential model or cross-study batch correction is used.
4. GSE116446 and GSE5258 are descriptive only because each comparison has one sample per condition.
5. GSE131480 is excluded because it is a cold atmospheric plasma study, not a paclitaxel experiment.
6. GSE131479 is audit-only.
7. GSE5258's time-matched pair is GSM119037 (DMSO vehicle, 6 h) and GSM119039 (100 nM PTX, 6 h), one sample per condition.
8. Probe-level and gene-level counts are distinguished; the revised scripts export the exact tables used to generate figures.

## QC warning requiring scientific attention

The committed GSE4298 pairwise QC table reports Pearson correlation approximately 0.041 between GSM98325 and GSM98327 (the two control samples). This is a serious within-group discrepancy. The revised script recomputes this statistic from the retrieved GEO matrix and writes a QC flag. The primary GSE4298 analysis must be interpreted cautiously until this discrepancy has been checked against the source matrix and original sample records. No sample is automatically removed by the script.

## Figure status

A two-panel SVG preview is committed at figures/differential_expression/GSE4298_Figure8_volcano_preview.svg. It plots all rows in the currently committed GSE4298 contrast tables: 6,034 probes for 8 h and 6,001 probes for 48 h. It is generated from existing committed outputs and is explicitly provisional until the new limma script and figure script are run from a clean R session. The old 1,658-variable plot should not be retained as the final figure.

## Sensitivity-analysis provenance

The reproducible script 05 recalculates threshold sensitivity from the new GSE4298 limma outputs. A separate CSV preserves the previously calculated original-versus-reanalysis comparison summary. The source original DEG table is not currently committed, so that historical comparison is an archival summary rather than a fully reproducible computation from this branch.

## Execution-validation status

The scripts, workflow documentation, metadata corrections, and figure preview have been committed. A fresh end-to-end execution in an R/Bioconductor environment is still required. The current assistant execution environment does not provide R, so it cannot certify that the scripts have run successfully or that regenerated numerical outputs match currently committed historical result tables. Do not describe the workflow as fully execution-validated until the ordered scripts have been run from a clean checkout and the generated QC and result files have been inspected.
