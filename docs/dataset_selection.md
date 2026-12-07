# Dataset selection and analytical roles

| Accession | Verified sample/model information | Decision | Role and limitation |
|---|---|---|---|
| GSE4298 | MCF7, GPL1998; GSM98325/98327 controls; GSM98328/98329 PTX 8 h; GSM98330/98331 PTX 48 h | Primary within-study analysis | limma contrasts; n=2 per group. Control-replicate Pearson r approximately 0.041. |
| GSE116446 | MCF7 subset, GPL571: GSM3236352–6354 are 0 nM controls at 24, 2, 6 h; GSM3236355–6357 are 100 nM at 24, 2, 6 h; GSM3236358–6360 are 10 nM at 24, 2, 6 h | Exploratory/descriptive only | One sample per dose/time; time-matched fold changes only; no inferential P-values or FDR. |
| GSE5258 | MCF7, GPL96; GSM119037 is 6 h DMSO control; GSM119039 is 100 nM PTX for 6 h in DMSO | Descriptive matched pair | n=1 per group. |
| GSE131480 | Cold atmospheric plasma study | Exclude | Not a PTX exposure experiment. |
| GSE131479 | Accession present in historical code | Audit-only | Not used in revised PTX breast-cancer analysis. |

GSE4298 GEO values are processed GenePix log2 ratios and are analyzed as supplied using limma. No second quantile normalization, TMM, edgeR filtering, or voom is applied. GSE116446 and GSE5258 are descriptive only and are not pooled with GSE4298 for inferential testing. The low GSE4298 control correlation is a material limitation.
