# Dataset selection and metadata

## Purpose

This document records the GEO accessions and the analytical role assigned to each dataset after checking sample-level metadata, cell line, treatment, dose, time point, platform, and available biological replication.

## Accession-level decisions

| GEO accession | Study/sample context | Project decision | Important limitation |
|---|---|---|---|
| GSE4298 / GPL1998 | MCF7 paclitaxel time course | Main within-study limma comparison, interpreted cautiously | Two controls, two PTX 8 h samples, and two PTX 48 h samples. Control replicate Pearson correlation in the existing QC output is approximately 0.04 and requires investigation. |
| GSE116446 / GPL571 | MCF7 paclitaxel dose/time experiment | Descriptive/exploratory | Nine MCF7 samples, one per dose/time condition. No biological replication within a condition; calculate time-matched fold changes only. |
| GSE5258 / GPL96 | MCF7, 6 h vehicle/PTX matched pair | Descriptive matched-pair comparison | GSM119037 is the 6 h DMSO vehicle control and GSM119039 is 100 nM paclitaxel for 6 h. One sample per condition; no inferential P-values or FDR. |
| GSE131480 | Cold atmospheric plasma study | Exclude from PTX treatment analysis | It is not a paclitaxel exposure dataset. |
| GSE131479 | Accession appearing in the historical script | Audit only | Do not silently substitute it for GSE116446. |

## Verified GSE5258 matched pair

- GSM119037: MCF7, DMSO vehicle control, 6 h, 0.1% DMSO.
- GSM119039: MCF7, paclitaxel 100 nM, 6 h, 0.1% DMSO.

This is a time- and vehicle-matched pair. Because there is one sample in each condition, the comparison is descriptive and cannot support conventional inferential differential-expression testing.

## Sample selection

The script scripts/02_metadata_extraction.R exports the full GEO phenotype metadata and a sample-level selection log. It retrieves GEO Series Matrix records through GEOquery and caches downloaded files under data/raw/GEO/.

The sample-selection log records GEO accession, platform, GSM identifier, selection status, selection reason, group, dose, time, and intended analytical role.

## Interpretation notes

1. Metadata extraction does not establish that datasets are statistically poolable.
2. GSE4298 has very low replication. Its poor control-replicate concordance must be investigated before strong biological claims are made.
3. GSE116446 supports descriptive dose/time comparisons, not replicated inferential testing.
4. GSE5258 supports only a descriptive matched-pair fold-change comparison.
5. GSE131480 is not a PTX treatment dataset.
6. GSE131479 is audit-only.

## Reproducibility

Run the metadata script from the repository root:

    source("scripts/02_metadata_extraction.R")

The script writes CSV files to data/metadata/ and caches GEO files under data/raw/GEO/. GEO records may be updated by NCBI; retain the metadata snapshots used for a reported analysis.
