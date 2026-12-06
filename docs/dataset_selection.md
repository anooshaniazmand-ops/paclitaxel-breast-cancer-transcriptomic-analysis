# Dataset selection and metadata

## Purpose

This document records which GEO accessions were present in the historical R script and how they are treated in the revised project.

## Accession-level decisions

| GEO accession | Study/sample context | Project decision | Important limitation |
|---|---|---|---|
| GSE4298 | MCF7 paclitaxel time-course | Include cautiously as the main within-study comparison | Two controls, two PTX 8 h samples, and two PTX 48 h samples. Very low sample size. |
| GSE116446 | MCF7 paclitaxel dose/time experiment | Exploratory/descriptive | Nine MCF7 samples, one per dose/time condition. No biological replication within a condition. |
| GSE5258 | MCF7 samples, including GSM119039 | Descriptive only pending control verification | Historical selection used MCF7, control, medium vehicle samples plus GSM119039. A time-matched control must be confirmed. |
| GSE131480 | Cold atmospheric plasma study | Exclude from PTX treatment analysis | It is not a paclitaxel exposure dataset. |
| GSE131479 | Accession appearing in the historical script | Audit only | The historical script retrieves this accession where GSE116446 was expected. Do not silently substitute it. |

## Sample selection

The script `scripts/02_metadata_extraction.R` exports the full GEO phenotype metadata and a sample-level selection log.

The sample-selection log records:
- GEO accession and platform;
- GSM identifier;
- selected/not-selected status;
- the reason for the decision;
- group, dose, and time labels when they were pre-specified;
- the intended analytical role.

## Important interpretation notes

1. Metadata extraction does not establish that datasets are statistically poolable.
2. GSE4298 has very low replication and should be interpreted cautiously.
3. GSE116446 supports descriptive dose/time comparisons, not conventional replicated differential-expression inference.
4. GSE5258 should not be used for a formal PTX-versus-control test until an appropriate time-matched control is confirmed.
5. GSE131480 is not a PTX treatment dataset.
6. GSE131479 must be verified independently before it is considered for this project.

## Reproducibility

Run the metadata script from the repository root:

```r
source("scripts/02_metadata_extraction.R")
```

The script writes CSV files to `data/metadata/`. GEO records are retrieved using GEOquery at run time. Exact metadata can change if GEO records are updated, so retain the downloaded metadata snapshots used for a reported analysis.
