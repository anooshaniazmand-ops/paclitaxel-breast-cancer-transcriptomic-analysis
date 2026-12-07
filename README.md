# Paclitaxel-related breast cancer transcriptomic analysis

Revised, dataset-aware GEO microarray analysis. Inferential and descriptive analyses are separated; incompatible studies and platforms are not pooled.

## Primary inferential analysis
GSE4298 (MCF7, GPL1998): two controls, two PTX 8 h samples, and two PTX 48 h samples. GEO provides processed GenePix log2 ratios, analyzed as supplied using limma without a second normalization step. The two control samples have low Pearson correlation (approximately 0.041); group sizes are n=2. Results require cautious interpretation.

## Descriptive datasets
- GSE116446: MCF7 subset with three time-matched 0 nM controls and six PTX samples (10 or 100 nM at 2, 6, or 24 h); one sample per dose/time. Descriptive fold changes only, no inferential P-values or FDR. GEO identifies the values as RMA-normalized signal intensities.
- GSE5258: GSM119037 (6 h DMSO control) and GSM119039 (100 nM PTX, 6 h, DMSO); n=1 per group. Descriptive only.
- GSE131480: cold atmospheric plasma study; excluded from PTX analysis.
- GSE131479: audit-only.

## Execution order
Run from the repository root:
1. source("scripts/01_prepare_GSE5258_RMA.R")
2. source("scripts/02_metadata_extraction.R")
3. source("scripts/03_probe_annotation.R")
4. source("scripts/04_limma_GSE4298.R")
5. source("scripts/05_sensitivity_analysis_GSE4298.R")
6. source("scripts/06_descriptive_GSE116446_GSE5258.R")
7. source("scripts/07_generate_revised_figures.R")

## Statistical criteria
Nominal criterion: raw P.Value < 0.05 and |logFC| >= 1. BH-adjusted P-values are retained and a stricter BH FDR < 0.05 plus |logFC| >= 1 criterion is reported separately. Probe-level and unique gene-symbol counts are both reported. For gene-level summaries, after probe-level filtering the probe with the smallest raw P-value is retained per symbol; ties use larger |logFC|.

## Methodological exclusions
No edgeR filterByExpr, TMM normalization, voom, sequential quantile normalization plus TMM, pooled cross-platform differential-expression model, or cross-study batch correction is used.

## Automated reproducibility
The workflow in .github/workflows/revised-reanalysis.yml runs the seven scripts in order on pushes to this branch and can also be started manually. It installs the required CRAN/Bioconductor packages, retrieves the two specified GSE5258 CEL files, reprocesses them jointly with RMA, and uploads metadata, annotations, results, figures, QC files, and R session information as a GitHub Actions artifact. A workflow run is not considered validated unless all analytical steps finish successfully and the generated outputs have been inspected.

## Outputs
- results/differential_expression/GSE4298/: limma tables, sample QC, nominal and FDR gene lists, overlap and sensitivity summaries.
- figures/differential_expression/: revised Figure 8 and threshold-sensitivity figure.
- docs/dataset_selection.md and docs/revised_analysis_workflow.md.

## Important limitations
- GSE4298 has only two samples per group/time condition. The two control samples show a Pearson correlation of approximately 0.041. No sample is automatically removed; this discrepancy must be investigated and disclosed.
- GSE116446 has one sample per dose/time condition; no inferential P-values or FDR estimates are calculated.
- GSE5258 has one matched control/treatment pair; fold changes are descriptive only. RMA is applied jointly to these two selected CEL arrays, so this preprocessing is not a substitute for reprocessing the complete parent study.
- Cross-dataset gene overlap is exploratory and is not a substitute for a formal meta-analysis.
- Historical merged-matrix outputs, including the former 1,962/1,658 gene counts, are not treated as final results.
