# 02_metadata_extraction.R
# GEO metadata retrieval and sample-level selection audit.
# Run from the repository root. This script does not normalize or merge expression data.

required <- c("GEOquery", "Biobase", "dplyr", "readr", "stringr", "tibble")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))

suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(dplyr)
  library(readr); library(stringr); library(tibble)
})

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
metadata_dir <- file.path(root, "data", "metadata")
raw_dir <- file.path(root, "data", "raw", "GEO")
dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)

geo_accessions <- c("GSE4298", "GSE5258", "GSE116446", "GSE131480", "GSE131479")

get_geo_esets <- function(accession) {
  message("Retrieving GEO Series Matrix: ", accession)
  z <- GEOquery::getGEO(
    GEO = accession, GSEMatrix = TRUE, getGPL = FALSE, destdir = raw_dir
  )
  if (inherits(z, "ExpressionSet")) {
    out <- list(z)
  } else if (is.list(z) && length(z)) {
    out <- z
  } else {
    stop("Unexpected getGEO() output for ", accession)
  }
  if (is.null(names(out)) || any(names(out) == "")) {
    names(out) <- paste0(accession, "_platform_", seq_along(out))
  }
  out
}

all_esets <- setNames(lapply(geo_accessions, get_geo_esets), geo_accessions)
metadata_list <- list()

for (accession in names(all_esets)) {
  esets <- all_esets[[accession]]
  for (i in seq_along(esets)) {
    eset <- esets[[i]]
    platform <- tryCatch(Biobase::annotation(eset), error = function(e) NA_character_)
    if (length(platform) != 1 || is.na(platform) || !nzchar(platform)) {
      platform <- names(esets)[i]
    }
    pheno <- as.data.frame(Biobase::pData(eset), check.names = FALSE)
    colnames(pheno) <- make.unique(colnames(pheno), sep = "_duplicate_")
    if ("geo_accession" %in% names(pheno)) {
      pheno$geo_accession <- as.character(pheno$geo_accession)
    } else {
      pheno <- tibble::rownames_to_column(pheno, var = "geo_accession")
    }
    pheno$dataset <- accession
    pheno$platform <- platform
    metadata_list[[paste(accession, platform, sep = "_")]] <- pheno

    safe_platform <- gsub("[^A-Za-z0-9_-]", "_", platform)
    readr::write_csv(
      pheno,
      file.path(metadata_dir, paste0(accession, "_", safe_platform, "_phenoData.csv")),
      na = ""
    )
  }
}

geo_sample_metadata <- bind_rows(metadata_list)
write_csv(geo_sample_metadata, file.path(metadata_dir, "GEO_sample_metadata.csv"), na = "")

get_dataset_metadata <- function(accession) {
  geo_sample_metadata %>% filter(dataset == accession)
}

selection_parts <- list()

gse4298_map <- tribble(
  ~geo_accession, ~group, ~treatment, ~time_h, ~dose_nM,
  "GSM98325", "control", "vehicle", NA_real_, NA_real_,
  "GSM98327", "control", "vehicle", NA_real_, NA_real_,
  "GSM98328", "treatment", "PTX", 8, 100,
  "GSM98329", "treatment", "PTX", 8, 100,
  "GSM98330", "treatment", "PTX", 48, 100,
  "GSM98331", "treatment", "PTX", 48, 100
)
gse4298_meta <- get_dataset_metadata("GSE4298")
if (!all(gse4298_map$geo_accession %in% gse4298_meta$geo_accession)) {
  stop("One or more pre-specified GSE4298 GSMs are missing from GEO metadata.")
}
selection_parts[["GSE4298"]] <- gse4298_meta %>%
  left_join(gse4298_map, by = "geo_accession") %>%
  mutate(
    selection_status = if_else(!is.na(group), "selected", "not_selected"),
    selection_reason = if_else(
      !is.na(group),
      "Pre-specified MCF7 control/PTX sample in GSE4298",
      "Not part of the pre-specified six-sample comparison"
    ),
    analysis_role = if_else(
      !is.na(group), "primary_within_study_exploratory_low_n",
      "not_in_selected_analysis"
    )
  )

gse116446_map <- tribble(
  ~geo_accession, ~group, ~treatment, ~dose_nM, ~time_h,
  "GSM3236352", "control", "PTX_0nM", 0, 24,
  "GSM3236353", "control", "PTX_0nM", 0, 2,
  "GSM3236354", "control", "PTX_0nM", 0, 6,
  "GSM3236355", "treatment", "PTX_100nM", 100, 24,
  "GSM3236356", "treatment", "PTX_100nM", 100, 2,
  "GSM3236357", "treatment", "PTX_100nM", 100, 6,
  "GSM3236358", "treatment", "PTX_10nM", 10, 24,
  "GSM3236359", "treatment", "PTX_10nM", 10, 2,
  "GSM3236360", "treatment", "PTX_10nM", 10, 6
)
gse116446_meta <- get_dataset_metadata("GSE116446")
if (!all(gse116446_map$geo_accession %in% gse116446_meta$geo_accession)) {
  stop("One or more pre-specified GSE116446 MCF7 GSMs are missing from GEO metadata.")
}
selection_parts[["GSE116446"]] <- gse116446_meta %>%
  left_join(gse116446_map, by = "geo_accession") %>%
  mutate(
    selection_status = if_else(!is.na(group), "selected", "not_selected"),
    selection_reason = if_else(
      !is.na(group),
      "Pre-identified MCF7 paclitaxel dose/time sample",
      "Not part of the pre-specified MCF7 paclitaxel subset"
    ),
    analysis_role = if_else(
      !is.na(group), "descriptive_exploratory_no_biological_replicates",
      "not_in_selected_analysis"
    )
  )

gse5258_meta <- get_dataset_metadata("GSE5258") %>% filter(platform == "GPL96")
required_fields <- c(
  "cell:ch1", "type:ch1", "name:ch1", "concentration:ch1",
  "vehicle:ch1", "duration:ch1"
)
missing_fields <- setdiff(required_fields, names(gse5258_meta))
if (length(missing_fields)) {
  stop("GSE5258 metadata lacks fields: ", paste(missing_fields, collapse = ", "))
}
pair_ids <- c("GSM119037", "GSM119039")
pair_meta <- gse5258_meta %>% filter(geo_accession %in% pair_ids)
if (!all(pair_ids %in% pair_meta$geo_accession) || nrow(pair_meta) != 2) {
  stop("GSE5258 matched pair GSM119037/GSM119039 is incomplete.")
}
ctrl <- pair_meta %>% filter(geo_accession == "GSM119037")
ptx <- pair_meta %>% filter(geo_accession == "GSM119039")
ctrl_ok <- tolower(trimws(ctrl[["cell:ch1"]])) == "mcf7" &&
  tolower(trimws(ctrl[["type:ch1"]])) == "control" &&
  tolower(trimws(ctrl[["vehicle:ch1"]])) == "dmso" &&
  tolower(trimws(ctrl[["duration:ch1"]])) == "6 h"
ptx_ok <- tolower(trimws(ptx[["cell:ch1"]])) == "mcf7" &&
  tolower(trimws(ptx[["type:ch1"]])) == "treatment" &&
  tolower(trimws(ptx[["name:ch1"]])) == "paclitaxel" &&
  tolower(trimws(ptx[["concentration:ch1"]])) == ".0000001 m" &&
  tolower(trimws(ptx[["vehicle:ch1"]])) == "dmso" &&
  tolower(trimws(ptx[["duration:ch1"]])) == "6 h"
if (!ctrl_ok || !ptx_ok) {
  stop("GSE5258 GSM119037/GSM119039 failed the pre-specified matched-pair metadata check.")
}
selection_parts[["GSE5258"]] <- gse5258_meta %>%
  mutate(
    group = case_when(
      geo_accession == "GSM119037" ~ "control",
      geo_accession == "GSM119039" ~ "treatment",
      TRUE ~ NA_character_
    ),
    treatment = case_when(
      geo_accession == "GSM119037" ~ "DMSO_vehicle",
      geo_accession == "GSM119039" ~ "PTX_100nM",
      TRUE ~ NA_character_
    ),
    time_h = if_else(geo_accession %in% pair_ids, 6, NA_real_),
    dose_nM = case_when(
      geo_accession == "GSM119037" ~ 0,
      geo_accession == "GSM119039" ~ 100,
      TRUE ~ NA_real_
    ),
    selection_status = if_else(geo_accession %in% pair_ids, "selected", "not_selected"),
    selection_reason = case_when(
      geo_accession == "GSM119037" ~ "MCF7 DMSO vehicle control, 6 h",
      geo_accession == "GSM119039" ~ "MCF7 100 nM paclitaxel, 6 h, DMSO vehicle",
      TRUE ~ "Not part of the pre-specified matched pair"
    ),
    analysis_role = if_else(
      geo_accession %in% pair_ids, "descriptive_matched_pair_n1_per_group",
      "not_in_selected_analysis"
    )
  )

for (accession in c("GSE131480", "GSE131479")) {
  selection_parts[[accession]] <- get_dataset_metadata(accession) %>%
    mutate(
      group = NA_character_, treatment = NA_character_,
      time_h = NA_real_, dose_nM = NA_real_,
      selection_status = "not_selected",
      selection_reason = if_else(
        accession == "GSE131480",
        "Excluded: cold atmospheric plasma study, not paclitaxel exposure",
        "Audit only: historical accession, not substituted for GSE116446"
      ),
      analysis_role = if_else(accession == "GSE131480", "excluded_non_PTX", "audit_only")
    )
}

sample_selection_log <- bind_rows(selection_parts)
write_csv(
  sample_selection_log,
  file.path(metadata_dir, "sample_selection_log.csv"),
  na = ""
)

dataset_manifest <- tribble(
  ~accession, ~role, ~decision, ~notes,
  "GSE4298", "MCF7 PTX time-course", "include_cautiously",
  "2 controls, 2 PTX 8 h, 2 PTX 48 h; low n; control replicate correlation requires investigation.",
  "GSE116446", "MCF7 PTX dose/time experiment", "exploratory_only",
  "9 MCF7 samples; one sample per dose/time condition; time-matched fold changes only.",
  "GSE5258", "MCF7 PTX 6 h matched pair", "descriptive_only",
  "GSM119037 DMSO vehicle control vs GSM119039 100 nM PTX, both 6 h; n=1 per condition.",
  "GSE131480", "Cold atmospheric plasma study", "exclude_from_PTX",
  "Not a paclitaxel exposure dataset.",
  "GSE131479", "Accession in historical script", "audit_only",
  "Appears where GSE116446 was expected; not used in analysis."
)
write_csv(dataset_manifest, file.path(metadata_dir, "GEO_dataset_manifest.csv"))
message("GEO metadata extraction and sample-selection audit completed.")
