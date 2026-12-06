# Paclitaxel breast cancer transcriptomic analysis

Reproducible analysis of public GEO expression datasets investigating MCF7 responses to paclitaxel.

## Repository structure

- scripts/: R workflows for metadata extraction, probe annotation, within-study analysis, descriptive comparisons, and cross-dataset overlap.
- data/metadata/: GEO phenotype metadata and sample-selection records.
- data/annotation/: platform-specific probe annotations.
- data/processed/: selected processed expression objects.
- results/: tabular analysis outputs.
- figures/: quality-control and analysis figures.
- docs/: dataset decisions and workflow interpretation.

## Main workflow

Run scripts from the repository root:

1. scripts/02_metadata_extraction.R
2. scripts/03_probe_annotation.R
3. scripts/04_gse4298_limma.R
4. scripts/05_gse116446_descriptive_analysis.R
5. scripts/06_cross_dataset_intersection.R

See docs/stage2_descriptive_and_sensitivity_workflow.md for the analytical scope, limitations, and network input definitions.

## Interpretation notes

GSE4298 is a low-replication within-study limma analysis. GSE116446 supports descriptive dose/time comparisons because the selected design has one sample per dose/time cell. Cross-dataset gene overlap is a consistency check, not a pooled meta-analysis. GSE5258 is retained as descriptive evidence pending verification of its time-matched control. GSE131480 is excluded because it is a cold atmospheric plasma study.

Raw GEO files, CEL files, and temporary outputs are excluded from version control by .gitignore.
