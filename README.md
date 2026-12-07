# Paclitaxel-related breast cancer transcriptomic analysis

Revised, dataset-aware GEO microarray analysis. Inferential and descriptive analyses are separated; incompatible studies and platforms are not pooled.

## Primary inferential analysis
GSE4298 (MCF7, GPL1998): two controls, two PTX 8 h samples, and two PTX 48 h samples. GEO provides processed GenePix log2 ratios, analyzed as supplied using limma without a second normalization step. The two control samples have low Pearson correlation (approximately 0.041); group sizes are n=2. Results require cautious interpretation.

## Descriptive datasets
- GSE116446: MCF7 subset with three time-matched 0 nM controls and six PTX samples (10 or 100 nM at 2, 6, or 24 h); one sample per dose/time. Descriptive fold changes only, no inferential P-values or FDR.
- GSE5258: GSM119037 (6 h DMSO control) and GSM119039 (100 nM PTX, 6 h, DMSO); n=1 per group. Descriptive only.
- GSE131480: cold atmospheric plasma study; excluded from PTX analysis.
- GSE131479: audit-only.

## Execution order
Run from the repository root:
1. source("scripts/02_metadata_extraction.R")
2. source("scripts/03_probe_annotation.R")
3. source("scripts/04_limma_GSE4298.R")
4. source("scripts/05_sensitivity_analysis_GSE4298.R")

## Statistical criteria
Nominal criterion: raw P.Value < 0.05 and |logFC| >= 1. BH-adjusted P-values are retained and a stricter BH FDR < 0.05 plus |logFC| >= 1 criterion is reported separately. Probe-level and unique gene-symbol counts are both reported. For gene-level summaries, after probe-level filtering the probe with the smallest raw P-value is retained per symbol; ties use larger |logFC|.

## Methodological exclusions
No edgeR filterByExpr, TMM normalization, voom, sequential quantile normalization plus TMM, pooled cross-platform differential-expression model, or cross-study batch correction is used.

## Outputs
- results/differential_expression/GSE4298/: limma tables, sample QC, nominal and FDR gene lists, overlap and sensitivity summaries.
- figures/differential_expression/GSE4298_limma_volcano_8h_48h.svg and PNG.
- figures/differential_expression/GSE4298_threshold_sensitivity.svg and PNG.
- docs/dataset_selection.md and docs/revised_analysis_workflow.md.

## Reproducibility
Scripts and documented outputs are committed on revised-analysis-reorganization. Existing result tables were independently checked for probe counts, nominal-P and FDR selections, unique gene-symbol counts, overlap, and directional concordance. Clean-session execution in an R/Bioconductor environment remains necessary before claiming full execution validation. Retain the GEO input snapshots and package versions used for the manuscript revision.

## Final figures

![GSE4298 limma volcano plots](figures/differential_expression/GSE4298_limma_volcano_8h_48h.svg)

![GSE4298 threshold sensitivity](figures/differential_expression/GSE4298_threshold_sensitivity.svg)

Current audit and validation status: docs/repository_audit_2026-12-07.md. The 2026-12-06 audit is retained only as a historical snapshot.
