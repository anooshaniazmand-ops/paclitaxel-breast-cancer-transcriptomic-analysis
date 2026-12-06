# Paclitaxel-related breast cancer transcriptomic analysis

This repository contains R workflows, GEO sample metadata, microarray platform annotations, quality-control outputs, and analysis results for a study of gene-expression responses to paclitaxel.

The repository is being reorganized to make the revised analysis transparent and reproducible. The original `main` branch and its history are being preserved. Reorganization is taking place on the `revised-analysis-reorganization` branch.

## Repository contents

- `data/metadata/`: GEO sample-level metadata, dataset manifests, and sample-selection records.
- `data/annotation/`: standardized probe annotations and annotation quality-control summaries.
- `data/processed/`: processed expression data currently retained in the repository.
- `scripts/`: R scripts for metadata extraction and probe annotation. Additional analysis scripts will be added after their final versions and dependencies have been verified.
- `results/`: current differential-expression and descriptive-analysis outputs.
- `figures/`: quality-control and analysis figures.
- `docs/`: dataset-selection notes and repository audit documentation.

## Dataset selection and analytical roles

Dataset eligibility is determined from GEO sample-level metadata, experimental design, cell-line identity, treatment, dose, time point, and availability of appropriate controls. Accession-level inclusion does not by itself establish that studies can be pooled or that a contrast supports replicated statistical inference.

See [Dataset selection and metadata](docs/dataset_selection.md) and the [initial repository audit](docs/repository_audit_2026-12-06.md). The final revised-analysis workflow and sensitivity-analysis documentation are being added only after the supplied final analysis code and sample manifest have been reconciled.

## Reproducibility

Run scripts from the repository root unless a script explicitly states otherwise. GEO metadata and platform records are retrieved using Bioconductor's GEOquery package. Raw CEL files and compressed GEO Series Matrix files are not committed by default; they must be obtained from GEO as documented by the relevant workflow.

Do not assume that generated outputs can be reproduced from the current repository until the required raw inputs, package versions, and complete execution order are documented. The workflow is undergoing a reproducibility review.

## Software

The current scripts use R and Bioconductor packages including GEOquery and Biobase. The probe-annotation workflow retrieves platform records from GEO. Exact package versions and a complete dependency lockfile will be added after the scripts are finalized and tested.

## Data provenance

Public expression and sample metadata originate from the Gene Expression Omnibus (GEO). GEO accessions and sample identifiers are retained in the metadata files to support traceability. Please consult the dataset-selection documentation before interpreting any result.

## Current development branch

`revised-analysis-reorganization`

The revised branch is under active review. Existing outputs are retained pending provenance checks; no historical results should be interpreted as final revised-analysis results unless explicitly labeled as such.
