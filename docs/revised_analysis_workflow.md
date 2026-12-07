# Revised analysis workflow and statistical decisions

The historical workflow combined studies/platforms and applied RNA-seq-specific normalization to processed microarray values. The revised workflow separates inferential analysis from descriptive comparisons and does not estimate a pooled cross-study treatment effect.

## Dataset roles

| Dataset | Role | Analysis |
|---|---|---|
| GSE4298 / GPL1998 | Primary within-study comparison; exploratory because n=2/group | limma contrasts: PTX 8 h vs control and PTX 48 h vs control |
| GSE116446 / GPL571 | Descriptive/exploratory | Time-matched fold changes only; one sample per dose/time condition; GEO sample records describe the values as RMA-normalized signal intensities |
| GSE5258 / GPL96 | Descriptive matched pair | RMA expression difference for GSM119039 (100 nM PTX, 6 h) vs GSM119037 (DMSO vehicle, 6 h); n=1/group |
| GSE131480 | Excluded | Cold atmospheric plasma, not paclitaxel |
| GSE131479 | Audit only | Historical accession; not used as a substitute for GSE116446 |

## Execution order

Run from the repository root:

    source("scripts/01_prepare_GSE5258_RMA.R")
    source("scripts/02_metadata_extraction.R")
    source("scripts/03_probe_annotation.R")
    source("scripts/04_limma_GSE4298.R")
    source("scripts/05_sensitivity_analysis_GSE4298.R")
    source("scripts/06_descriptive_GSE116446_GSE5258.R")
    source("scripts/07_generate_revised_figures.R")

The same ordered workflow is configured in .github/workflows/revised-reanalysis.yml. Script 01 downloads the two pre-specified raw CEL files (GSM119037 and GSM119039), applies RMA jointly to this pair, and writes the matrix consumed by script 06. Because only one sample per condition is available, this remains a descriptive matched-pair analysis; the two-array RMA preprocessing is not equivalent to processing the full GSE5258 study. The workflow uploads generated outputs and session information as an artifact.

## Normalization and modeling

GSE4298 is a two-channel cDNA microarray study. GEO sample metadata describe the processed VALUE field as GenePix log2 ratios. The revised script uses those processed values directly in limma. It does not apply RNA-seq procedures (DGEList, filterByExpr, TMM, or voom), does not apply a second log transformation, and does not apply cross-study quantile normalization or batch correction.

The GSE4298 model uses a group-only design and explicit within-study contrasts. No study-origin batch term is fitted because the primary inferential analysis contains one study only. GSE116446 and GSE5258 are not pooled with GSE4298.

## DEG criteria and reporting

The primary selection rule is nominal P.Value < 0.05 and abs(logFC) >= 1. Benjamini-Hochberg adjusted P-values are calculated and reported for transparency; the number passing FDR < 0.05 plus the fold-change threshold is reported separately. FDR is not silently substituted for the nominal-P selection rule.

Probe-level results are retained. For gene-level summaries, multiple probes mapping to one gene symbol are represented by the probe with the smallest nominal P-value; ties are resolved by larger absolute logFC.

## Sensitivity analysis

The reproducible GSE4298 sensitivity script compares nominal P < 0.05 and |log2FC| >= 1 against BH FDR < 0.05 and |log2FC| >= 1. It reports probe counts, unique gene-symbol counts, overlap, Jaccard similarity, and directional concordance among shared nominal-threshold genes. This is temporal overlap within GSE4298, not independent replication.

## Figure 8 and gene-count reconciliation

The historical merged analysis reported 1,962 common genes in the text and 1,658 variables in the former volcano plot. The old workflow did not preserve a complete filtering audit that allows the difference of 304 variables to be attributed reliably to one specific operation. Those historical counts are therefore retired rather than retrospectively rationalized.

The revised Figure 8 is generated from the complete probe-level limma result tables. Script 07 writes GSE4298_Figure8_volcano_counts.csv, reporting the exact number of probes plotted, annotated probes, unique annotated gene symbols, and nominal/FDR-selected probes for each contrast. The plotted unit is a probe, not a collapsed gene.

## Important limitations

- GSE4298 has only two samples per group/time condition. The two controls have Pearson r approximately 0.041. This must be investigated and disclosed; limma does not repair poor replicate concordance.
- GSE116446 has one sample per dose/time condition; no inferential P-values or FDR estimates are calculated.
- GSE5258 has one matched control/treatment pair; fold changes are descriptive only.
- Cross-dataset gene overlap is exploratory and is not a substitute for a formal meta-analysis.
- The GitHub Actions workflow must complete successfully and the generated outputs must be inspected before the workflow is described as execution-validated.
