# Repository audit

**Repository:** `anooshaniazmand-ops/paclitaxel-breast-cancer-transcriptomic-analysis`  
**Audited branch:** `main`  
**Audit date:** 2026-12-06  
**Purpose:** Record the current repository state before reorganizing the revised analysis.

## 1. Current repository contents

The current repository contains:

- `scripts/02_metadata_extraction.R`
- `scripts/03_probe_annotation.R`
- GEO sample metadata and dataset-selection tables under `data/metadata/`
- Platform annotation tables under `data/annotation/`
- One processed GSE5258 RMA ExpressionSet and expression matrix under `data/processed/`
- Differential-expression outputs for GSE4298 and descriptive outputs for GSE5258
- QC and differential-expression figures
- `docs/dataset_selection.md`
- A minimal `README.md`

The current tree does not yet contain a separately organized, end-to-end revised differential-expression/sensitivity-analysis workflow.

## 2. Confirmed methodological and reproducibility issues

### 2.1 Metadata script mixes separate workflow stages

The current `scripts/02_metadata_extraction.R` begins as a GEO metadata extraction script, but later repeats platform-annotation retrieval and annotation preparation. It also refers to objects such as `expr116446` and `eset4298` that are not created within that script. This makes the script unsuitable as a clean, standalone metadata step.

**Planned action:** keep metadata extraction and probe annotation in separate scripts. Remove duplicated annotation code from the metadata script only after confirming the standalone annotation script reproduces the committed annotation outputs.

### 2.2 GSE5258 control-selection inconsistency

The current metadata script selects MCF7 controls with `vehicle = medium` and adds `GSM119039` as the PTX sample. However, the committed `GSE5258_matched_pair.csv` records `GSM119037` as a 6-hour DMSO vehicle control and `GSM119039` as a 6-hour, 100 nM PTX sample with DMSO vehicle. The current selection rule therefore does not select the control recorded in the matched-pair table.

**Planned action:** retain the explicitly matched pair as a descriptive/exploratory comparison, consistent with the low sample size. Do not present it as replicated inferential differential-expression analysis.

### 2.3 GSE116446 sample mapping

The nine GSM accessions currently mapped in the script (`GSM3236352`–`GSM3236360`) correspond to MCF7 samples in the committed GSE116446 phenotype metadata. The mapping should be retained, while the lack of biological replication within each dose/time condition must remain explicit.

### 2.4 GEO Series Matrix dependency

The metadata script expects a local `data/metadata/GSE116446_series_matrix.txt.gz` file. The `.gitignore` excludes compressed Series Matrix files, and the script currently stops if this local file is absent. A fresh clone therefore cannot run the script without a separate manual download.

**Planned action:** add a documented, reproducible download/cache step or a clear input check with GEO source and retrieval instructions.

### 2.5 Documentation and workflow gaps

- The current README contains only a title and one-sentence description.
- Dataset-selection documentation needs to distinguish primary/reference, sensitivity, descriptive, excluded, and audit-only roles consistently with the final analysis.
- Script names and numbering need to reflect actual dependencies and execution order.
- The sensitivity-analysis code and its exact outputs must be recovered from the final analysis scripts before the revised workflow is described as complete.

## 3. Repository size and data management

The current tree tracks full platform annotation CSV files for GPL571 and GPL96, each approximately 48 MB. These are generated reference tables and should be assessed for whether compact standardized annotation files can replace the full exports. No large files will be deleted until their downstream use and reproducibility requirements have been checked.

Raw CEL files and compressed GEO Series Matrix files are already excluded by the current ignore rules, but the repository documentation should explain how to obtain them.

## 4. Conservative change policy

1. Preserve the existing `main` branch and its commit history.
2. Perform reorganization on `revised-analysis-reorganization`.
3. Preserve legacy outputs until each file has been mapped to a reproducible script or explicitly classified as obsolete.
4. Do not delete or overwrite raw data, annotation, expression matrices, or published-analysis outputs as part of the initial cleanup.
5. Keep the primary/reference analysis, sensitivity analysis, and descriptive analysis clearly separated.
6. Record any excluded dataset and the reason for exclusion.
7. Do not claim that a script is reproducible until it has been checked from a clean R session and a fresh repository checkout.

## 5. Next implementation steps

1. Reconcile the final analysis decisions and exact sensitivity-analysis code with the supplied `Final codes.DOCX`.
2. Refactor metadata extraction into a standalone script.
3. Keep probe annotation in its own standalone script.
4. Correct and document the GSE5258 matched-pair selection.
5. Organize the revised analysis scripts and outputs by analytical role.
6. Rewrite the README and dataset-selection documentation.
7. Review file sizes and ignore rules before considering any removals.
