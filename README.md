# Paclitaxel-related breast cancer transcriptomic analysis

This repository contains a dataset-specific reanalysis of public GEO microarray data related to paclitaxel exposure in MCF7 breast cancer cells. The revised branch preserves the historical main branch and separates inferential analysis from descriptive comparisons.

## Dataset roles

- GSE4298 (GPL1998): primary within-study limma analysis, interpreted cautiously because there are only two samples per group/time condition and the control replicates show poor correlation in existing QC.
- GSE116446 (GPL571): descriptive time-matched dose comparisons only; one sample per dose/time condition.
- GSE5258 (GPL96): descriptive matched-pair comparison only (GSM119037 vehicle control vs GSM119039 100 nM paclitaxel, 6 h; one sample per condition).
- GSE131480: excluded because it is a cold atmospheric plasma study, not a paclitaxel study.
- GSE131479: audit-only; not substituted for GSE116446.

See docs/dataset_selection.md and docs/revised_analysis_workflow.md.

## Run order

Run from the repository root:

    source("scripts/02_metadata_extraction.R")
    source("scripts/03_probe_annotation.R")
    source("scripts/04_limma_GSE4298.R")
    source("scripts/05_sensitivity_analysis.R")
    source("scripts/06_descriptive_GSE116446_GSE5258.R")
    source("scripts/07_generate_revised_figures.R")

Required R/Bioconductor packages are checked at the start of each script. GEO data are retrieved through GEOquery and cached under data/raw/GEO. The GSE5258 RMA expression matrix and platform annotations are committed under data/.

## Statistical approach

The primary DEG selection criterion is nominal P < 0.05 and absolute log2 fold change >= 1. Benjamini-Hochberg adjusted P-values are also calculated and reported separately. No RNA-seq-specific TMM, edgeR filtering, or voom transformation is applied to microarray data.

## Key files

- docs/revised_analysis_workflow.md: methods, execution order, thresholds, and limitations.
- results/differential_expression/sensitivity/legacy_vs_revised_historical_summary.csv: archived summary of the previously recalculated original-versus-sensitivity comparison.
- figures/differential_expression/GSE4298_Figure8_volcano_preview.svg: provisional two-panel volcano figure based on the currently committed contrast tables.

## Reproducibility status

The revised scripts and workflow documentation are present. A clean R/Bioconductor execution is still required before the new outputs can be called execution-validated. See docs/repository_audit_2026-12-06.md for the outstanding QC warning and validation status.
