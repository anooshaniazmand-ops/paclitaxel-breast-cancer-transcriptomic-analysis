# GSE4298 result-count audit (2026-12-07)

Counts were recalculated from the committed limma tables. Probe-level filtering was applied first; unique non-empty gene symbols were counted after selecting the qualifying probe with the smallest raw P-value per symbol (ties: largest absolute logFC).

| Contrast | Probes tested | Nominal P<0.05 and |logFC|>=1 probes | Unique nominal genes | BH FDR<0.05 and |logFC|>=1 probes | Unique FDR genes |
|---|---:|---:|---:|---:|---:|
| PTX 8 h vs control | 6034 | 1042 | 668 | 3 | 3 |
| PTX 48 h vs control | 6001 | 1509 | 949 | 644 | 409 |

At the nominal threshold, 506 unique gene symbols were shared between time points; 162 were unique to 8 h and 443 were unique to 48 h. Jaccard similarity was 0.4554. Among shared genes, 503 had concordant directions and 3 had opposite directions.

These are within-study GSE4298 results, not pooled cross-study estimates. Low control correlation (Pearson r approximately 0.041) and n=2 per group remain important limitations.
