# Repository audit and revised workflow status

Repository: anooshaniazmand-ops/paclitaxel-breast-cancer-transcriptomic-analysis  
Branch: revised-analysis-reorganization  
Audit date: 2026-12-07

## Implementation
The branch contains scripts/02_metadata_extraction.R, scripts/03_probe_annotation.R, scripts/04_limma_GSE4298.R, and scripts/05_sensitivity_analysis_GSE4298.R. The revised inferential workflow is restricted to GSE4298; the former pooled four-dataset inferential matrix is not used.

## Methodological corrections
The historical pipeline applied quantile normalization followed by edgeR filterByExpr, TMM, and voom to microarray data. These RNA-seq-specific operations are not used in the revised workflow. GSE4298 GEO values are processed GenePix log2 ratios and are analyzed as supplied. The historical removeBatchEffect call omitted the batch argument and did not implement the stated study-origin correction. The revised analysis does not pool studies or apply cross-study batch correction.

## Dataset roles
GSE4298 is the primary within-study limma analysis (n=2 per group). GSE116446 is descriptive only (one sample per dose/time). GSE5258 is a descriptive matched pair (GSM119037 versus GSM119039, n=1 per group). GSE131480 is excluded as CAP; GSE131479 is audit-only.

## QC limitation
The committed pairwise QC reports Pearson r approximately 0.0406 between the two GSE4298 controls. The revised script warns when control correlation is below 0.5. Small group sizes also limit robustness.

## Gene-count reporting
Historical counts of 1,962 common genes and 1,658 volcano variables are not used. Revised scripts report probes tested, nominal-P probes, FDR probes, and unique annotated gene-symbol counts.

## Validation status
Committed result tables were independently checked for row counts, nominal-P selections, FDR selections, gene-symbol counts, temporal overlap, and direction concordance. The R scripts were authored to regenerate the result tables and figures. A clean-session R/Bioconductor execution was not available during this audit. Implementation is committed, but clean-environment execution validation remains pending. Do not describe the repository as fully execution-validated until that run succeeds.
