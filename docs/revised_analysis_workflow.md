# Revised analysis workflow and statistical decisions

The historical workflow combined studies/platforms and applied RNA-seq-specific normalization to processed microarray values. The revised workflow separates inferential analysis from descriptive comparisons and does not estimate a pooled cross-study treatment effect.

GSE4298 is a two-channel cDNA microarray study on GPL1998. GEO describes the processed values as GenePix log2 ratios. These values are used as supplied. No second normalization, normalizeQuantiles, edgeR filterByExpr, TMM, or voom is applied.

The primary limma model includes Control (GSM98325, GSM98327), PTX 8 h (GSM98328, GSM98329), and PTX 48 h (GSM98330, GSM98331). A no-intercept design is fitted using lmFit. Contrasts are PTX_8h - Control and PTX_48h - Control. contrasts.fit and eBayes are applied, and BH-adjusted P-values are retained. Positive logFC indicates higher expression in PTX relative to control.

Pairwise Pearson correlations and shared-probe counts are reported. The two controls have low Pearson correlation (approximately 0.041), which limits confidence in the contrasts, particularly 8 h. Group sizes are n=2. Pre-specified samples are retained; the low correlation is disclosed.

Nominal selection is raw P.Value < 0.05 and |logFC| >= 1. This is unadjusted and reported as nominal. BH-adjusted P < 0.05 and |logFC| >= 1 is reported separately. Probe and unique gene-symbol counts are distinguished. After probe-level filtering, the probe with smallest raw P-value is retained per symbol; ties use larger |logFC|.

The sensitivity script reports nominal and FDR counts, unique symbols, 8 h/48 h overlap, Jaccard similarity, and directional concordance among shared nominal-threshold genes. This is temporal overlap within GSE4298, not independent replication.

GSE116446 has one sample per MCF7 dose/time condition; GSE5258 has one 6 h matched pair. Both are descriptive only and are not pooled with GSE4298 for limma inference.

The former 1,962 common genes and 1,658 volcano variables came from the historical integrated workflow and are not carried forward. Revised tables report probes tested, probes passing each threshold, and unique annotated gene symbols.

Run scripts 02_metadata_extraction.R, 03_probe_annotation.R, 04_limma_GSE4298.R, and 05_sensitivity_analysis_GSE4298.R in order. A clean-session R/Bioconductor run is required before claiming full execution validation.
