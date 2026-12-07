# Revised analysis workflow

Branch: revised-analysis-reorganization

## Dataset roles

| Dataset | Role | Analysis |
|---|---|---|
| GSE4298 / GPL1998 | Primary within-study comparison; exploratory because n=2/group | limma contrasts: PTX 8 h vs control and PTX 48 h vs control |
| GSE116446 / GPL571 | Descriptive/exploratory | Time-matched fold changes only; one sample per dose/time condition |
| GSE5258 / GPL96 | Descriptive matched pair | RMA expression difference for GSM119039 (100 nM PTX, 6 h) vs GSM119037 (DMSO vehicle, 6 h); n=1/group |
| GSE131480 | Excluded | Cold atmospheric plasma, not paclitaxel |
| GSE131479 | Audit only | Historical accession; not used as a substitute for GSE116446 |

## Execution order

Run from the repository root in a fresh R session:

    source("scripts/02_metadata_extraction.R")
    source("scripts/03_probe_annotation.R")
    source("scripts/04_limma_GSE4298.R")
    source("scripts/05_sensitivity_analysis.R")
    source("scripts/06_descriptive_GSE116446_GSE5258.R")
    source("scripts/07_generate_revised_figures.R")

## Normalization and modeling

GSE4298 is a two-colour microarray dataset whose GEO-provided processed values are log2 ratios. The revised script uses those processed values directly in limma. It does not apply RNA-seq procedures (DGEList, filterByExpr, TMM, or voom), does not apply a second log transformation, and does not apply cross-study quantile normalization or batch correction.

The GSE4298 model uses a group-only design and explicit within-study contrasts. No study-origin batch term is fitted because the primary inferential analysis contains one study only. GSE116446 and GSE5258 are not pooled with GSE4298.

## DEG criteria and reporting

The primary user-specified selection rule is nominal P.Value < 0.05 and abs(logFC) >= 1. Benjamini-Hochberg adjusted P-values are calculated and reported for transparency; the number passing FDR < 0.05 plus the fold-change threshold is reported separately. FDR is not silently substituted for the nominal-P selection rule.

Probe-level results are retained. For gene-set intersections only, multiple probes mapping to one gene symbol are represented by the probe with the smallest nominal P-value. This selection rule is implemented explicitly in the scripts.

## Sensitivity analysis

The sensitivity script compares the primary nominal-P/effect-size rule with a more stringent FDR/effect-size rule and an effect-size-only set. It reports gene counts, overlaps, Jaccard indices, and directional agreement between the 8 h and 48 h comparisons.

Historical original-versus-reanalysis workbooks are not a reproducible repository analysis unless the original DEG table and its provenance are committed alongside the script.

## Important limitations

- GSE4298 has only two samples per group/time condition. Existing QC reports Pearson r approximately 0.04 between the two controls. This must be investigated and disclosed; limma does not repair poor replicate concordance.
- GSE116446 has one sample per dose/time condition; no inferential P-values or FDR estimates are calculated.
- GSE5258 has one matched control/treatment pair; fold changes are descriptive only.
- Cross-dataset gene overlap is exploratory and is not a substitute for a formal meta-analysis.
- A clean R/Bioconductor execution is required before generated outputs can be considered execution-validated. The current repository update adds reproducible code and specifications but does not claim that R scripts have been run in the current execution environment.
