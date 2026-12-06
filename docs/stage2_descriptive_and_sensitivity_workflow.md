# Stage 2: descriptive analysis and cross-dataset consistency

## Scope and dataset roles

This workflow follows the uploaded Final codes(1).DOCX while separating statistical inference from descriptive comparisons.

- **GSE4298:** within-study limma analysis with separate PTX 8 h vs control and PTX 48 h vs control contrasts. There are two samples per group, so power is limited.
- **GSE116446:** descriptive comparisons of MCF7 samples at 10 nM or 100 nM against the time-matched 0 nM sample at 2 h, 6 h, and 24 h. The selected design has one sample per dose/time cell; no inferential P value or FDR can be calculated from this design.
- **GSE5258:** descriptive evidence only pending confirmation of the correct time-matched control. It is not part of the cross-dataset intersection scripts below.
- **GSE131480:** excluded from the paclitaxel analysis because it is a cold atmospheric plasma study.
- **GSE131479:** audit-only accession from the historical script; it is not substituted for GSE116446.

## Execution order

Run from the repository root:

1. scripts/03_probe_annotation.R
2. scripts/04_gse4298_limma.R
3. scripts/05_gse116446_descriptive_analysis.R
4. scripts/06_cross_dataset_intersection.R

### GSE4298

The script retrieves GSE4298 through GEOquery, verifies GPL1998 and the six GSM identifiers, fits a limma model, and exports separate 8 h and 48 h contrasts. Complete probe-level results are retained. A supplementary subset uses adj.P.Val < 0.05 and absolute logFC > 1.

### GSE116446

The script selects the nine pre-specified MCF7 samples, verifies the one-sample-per-dose/time layout, and calculates treated-minus-time-matched-control expression differences. These values are descriptive expression differences, not statistically tested log fold changes. The workflow annotates probes and identifies gene symbols observed across all three time points at each dose and across both doses.

### Cross-dataset intersection

The script intersects the GSE116446 descriptive common-gene set with the annotated GSE4298 8 h and 48 h result tables. It retains GSE4298 logFC, nominal P value, adjusted P value, and direction. It then identifies genes shared by the 8 h and 48 h overlap tables.

The representative-probe rule selects the probe with the largest absolute logFC per gene symbol in GSE4298, matching the uploaded workflow. This is a probe-selection heuristic, not a gene-level statistical model.

## Interpretation limits

- GSE116446 has no biological replication within a dose/time cell. Its expression differences are descriptive; no P values or FDR are produced.
- GSE4298 has two samples per group. limma empirical Bayes moderation does not remove the limitation of small sample size.
- Gene-symbol overlap is not a pooled meta-analysis and does not establish that every shared gene is statistically significant in both datasets.
- The uploaded DOCX documents dose/time comparisons, cross-dataset overlap, and direction checks. It does not specify a conventional leave-one-out, resampling, or alternative-model sensitivity analysis. Unless a separate procedure is added, describe this component as a cross-dataset consistency/robustness check, not a formal sensitivity analysis.

## Network input tables

The cleaned workflow writes these three tables under results/cross_dataset_intersection:

- Final_Shared_Genes_GSE116446_GSE4298_8h.csv
- Final_Shared_Genes_GSE116446_GSE4298_48h.csv
- Common_DEGs_GSE4298_8h_48h.csv

The third file is the normalized filename for the common 8 h/48 h gene table in the uploaded workflow. Review the adjusted P value columns before describing the network input genes as FDR-significant DEGs.
