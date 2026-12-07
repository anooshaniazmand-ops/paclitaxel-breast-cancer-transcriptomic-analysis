# ============================================================
# 02_metadata_extraction.R
# Project: Paclitaxel-related breast cancer transcriptomic analysis
#
# Purpose:
#   1. Retrieve GEO Series Matrix metadata.
#   2. Export sample-level metadata without modifying expression values.
#   3. Create a transparent sample-selection log.
#
# IMPORTANT:
#   - Run this script from the repository root directory.
#   - This script does NOT perform expression normalization,
#     probe annotation, dataset merging, PCA, batch correction,
#     or differential expression analysis.
#   - GSE131479 is retained only as an audit item because it
#     appears in the historical script in place of GSE116446.
#   - GSE131480 is documented but excluded from the PTX analysis
#     because it is a cold atmospheric plasma (CAP) study.
# ============================================================

# --------------------------- 0. Setup ---------------------------

required_packages <- c("GEOquery", "Biobase", "dplyr", "readr", "stringr", "tibble")

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Install the following packages before running this script: ",
    paste(missing_packages, collapse = ", "),
    "\nFor Bioconductor packages, use BiocManager::install()."
  )
}

suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
})




# Run from the repository root (the folder containing README.md).
project_root <- normalizePath(".", winslash = "/", mustWork = TRUE)

metadata_dir <- file.path(project_root, "data", "metadata")
dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------- 1. GEO accessions -----------------------

# GSE131479 is included only to audit the historical script.
# It is NOT silently substituted for GSE116446.
geo_accessions <- c(
  "GSE4298",
  "GSE5258",
  "GSE116446",
  "GSE131480",
  "GSE131479"
)

# ------------------ 2. Retrieve GEO metadata --------------------


# ------------------ 2. Retrieve GEO metadata --------------------

get_geo_esets <- function(accession) {

  if (accession == "GSE116446") {

  # GEOquery downloads/caches the Series Matrix in the project data directory.
  raw_geo_dir <- file.path(project_root, "data", "raw", "GEO")
  dir.create(raw_geo_dir, recursive = TRUE, showWarnings = FALSE)
  message("Retrieving GEO Series Matrix: ", accession)

  geo_object <- GEOquery::getGEO(
    GEO = accession,
    GSEMatrix = TRUE,
    getGPL = FALSE,
    destdir = raw_geo_dir
  )

    message("Reading local GEO Series Matrix: GSE116446")

    geo_object <- GEOquery::getGEO(
      filename = local_file,
      GSEMatrix = TRUE,
      getGPL = FALSE
    )

  } else {

    message("Downloading GEO Series Matrix: ", accession)

    geo_object <- GEOquery::getGEO(
      GEO = accession,
      GSEMatrix = TRUE,
      getGPL = FALSE
    )
  }

  if (inherits(geo_object, "ExpressionSet")) {

    eset_list <- list(geo_object)

  } else if (is.list(geo_object) && length(geo_object) > 0) {

    eset_list <- geo_object

  } else {

    stop("Unexpected getGEO() output for ", accession)
  }

  # Give each ExpressionSet a stable platform label
  if (is.null(names(eset_list)) || any(names(eset_list) == "")) {

    names(eset_list) <- paste0(
      accession,
      "_platform_",
      seq_along(eset_list)
    )
  }

  return(eset_list)
}


all_esets <- setNames(
  lapply(geo_accessions, get_geo_esets),
  geo_accessions
)

# ---------------- 3. Export platform-level metadata ------------

metadata_list <- list()

for (accession in names(all_esets)) {
  eset_list <- all_esets[[accession]]

  for (i in seq_along(eset_list)) {
    eset <- eset_list[[i]]

    platform_from_annotation <- tryCatch(
      Biobase::annotation(eset),
      error = function(e) NA_character_
    )

    platform_label <- if (
      length(platform_from_annotation) == 1 &&
      !is.na(platform_from_annotation) &&
      nzchar(platform_from_annotation)
    ) {
      platform_from_annotation
    } else {
      names(eset_list)[i]
    }

    
    pheno <- as.data.frame(
      Biobase::pData(eset),
      check.names = FALSE
    )
    
    # Resolve duplicated column names before processing
    original_names <- colnames(pheno)
    
    colnames(pheno) <- make.unique(
      original_names,
      sep = "_duplicate_"
    )
    
    # Preserve GEO sample accession
    if ("geo_accession" %in% colnames(pheno)) {
      
      pheno$geo_accession <- as.character(
        pheno$geo_accession
      )
      
    } else {
      
      pheno <- tibble::rownames_to_column(
        pheno,
        var = "geo_accession"
      )
      
    }

    pheno$dataset <- accession
    pheno$platform <- platform_label

    # Keep all GEO phenotype columns. Different studies have
    # different metadata fields, so do not force them into a
    # small, potentially lossy common schema here.
    metadata_list[[paste(accession, platform_label, sep = "_")]] <- pheno

    safe_platform <- gsub("[^A-Za-z0-9_-]", "_", platform_label)
    output_file <- file.path(
      metadata_dir,
      paste0(accession, "_", safe_platform, "_phenoData.csv")
    )

    readr::write_csv(pheno, output_file, na = "")
    message("Saved: ", output_file)
  }
}

geo_sample_metadata <- dplyr::bind_rows(metadata_list)

readr::write_csv(
  geo_sample_metadata,
  file.path(metadata_dir, "GEO_sample_metadata.csv"),
  na = ""
)

# ---------------- 4. Helper functions for sample selection ------

get_dataset_metadata <- function(accession) {
  geo_sample_metadata %>%
    filter(dataset == accession)
}

make_selection_rows <- function(df, selected_ids, reason_selected,
                                reason_not_selected,
                                analysis_role = "not_selected") {
  df %>%
    mutate(
      selection_status = if_else(
        geo_accession %in% selected_ids,
        "selected",
        "not_selected"
      ),
      selection_reason = if_else(
        selection_status == "selected",
        reason_selected,
        reason_not_selected
      ),
      analysis_role = if_else(
        selection_status == "selected",
        analysis_role,
        "not_in_selected_analysis"
      )
    )
}

selection_parts <- list()

# -------------------- 5. GSE4298 sample selection ---------------

# Sample identities are taken from the previously established
# GEO sample mapping. Verify that every GSM is present in metadata.
gse4298_map <- tibble::tribble(
  ~geo_accession, ~group,       ~treatment, ~time_h, ~dose_nM,
  "GSM98325",     "control",    "vehicle",  NA_real_, NA_real_,
  "GSM98327",     "control",    "vehicle",  NA_real_, NA_real_,
  "GSM98328",     "treatment",  "PTX",       8,       100,
  "GSM98329",     "treatment",  "PTX",       8,       100,
  "GSM98330",     "treatment",  "PTX",      48,       100,
  "GSM98331",     "treatment",  "PTX",      48,       100
)

gse4298_meta <- get_dataset_metadata("GSE4298")

selection_parts[["GSE4298"]] <- gse4298_meta %>%
  left_join(gse4298_map, by = "geo_accession") %>%
  mutate(
    selection_status = if_else(!is.na(group), "selected", "not_selected"),
    selection_reason = if_else(
      !is.na(group),
      "Pre-specified MCF7 control/PTX sample from the GSE4298 design",
      "Not part of the pre-specified six-sample MCF7 comparison"
    ),
    analysis_role = if_else(
      !is.na(group),
      "primary_within_study_exploratory_low_n",
      "not_in_selected_analysis"
    )
  )

# -------------------- 6. GSE116446 sample selection -------------

# MCF7 samples previously identified from the GEO sample titles.
# Each dose/time combination has one sample; comparisons are
# descriptive/exploratory and do not have biological replication.
gse116446_map <- tibble::tribble(
  ~geo_accession, ~group,      ~treatment, ~dose_nM, ~time_h,
  "GSM3236352",   "control",   "PTX_0nM",   0,       24,
  "GSM3236353",   "control",   "PTX_0nM",   0,        2,
  "GSM3236354",   "control",   "PTX_0nM",   0,        6,
  "GSM3236355",   "treatment", "PTX_100nM", 100,     24,
  "GSM3236356",   "treatment", "PTX_100nM", 100,      2,
  "GSM3236357",   "treatment", "PTX_100nM", 100,      6,
  "GSM3236358",   "treatment", "PTX_10nM",  10,      24,
  "GSM3236359",   "treatment", "PTX_10nM",  10,       2,
  "GSM3236360",   "treatment", "PTX_10nM",  10,       6
)

gse116446_meta <- get_dataset_metadata("GSE116446")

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
      !is.na(group),
      "descriptive_exploratory_no_biological_replicates",
      "not_in_selected_analysis"
    )
  )

# -------------------- 7. GSE5258 sample selection ---------------

# Matched pair verified from GEO sample metadata:
# GSM119037 = MCF7 DMSO vehicle control, 6 h, 0.1% DMSO.
# GSM119039 = MCF7 paclitaxel 100 nM, 6 h, 0.1% DMSO.
# One sample per condition: descriptive only, no inferential test.
gse5258_meta <- get_dataset_metadata("GSE5258") %>%
  filter(platform == "GPL96")

if (nrow(gse5258_meta) == 0) {
  warning("No GPL96 samples found for GSE5258. Check platform labels.")
} else {
  required_fields <- c("cell:ch1", "type:ch1", "vehicle:ch1", "duration:ch1")
  missing_fields <- setdiff(required_fields, colnames(gse5258_meta))
  if (length(missing_fields) > 0) {
    stop("GSE5258 metadata lacks matched-pair verification fields: ",
         paste(missing_fields, collapse = ", "))
  }

  gse5258_pair <- c("GSM119037", "GSM119039")
  pair_meta <- gse5258_meta %>% filter(geo_accession %in% gse5258_pair)
  if (!all(gse5258_pair %in% pair_meta$geo_accession)) {
    stop("The documented GSE5258 matched pair GSM119037/GSM119039 is incomplete.")
  }

  control_meta <- pair_meta %>% filter(geo_accession == "GSM119037")
  treatment_meta <- pair_meta %>% filter(geo_accession == "GSM119039")
  control_verified <- (
    str_to_lower(str_trim(control_meta[["cell:ch1"]])) == "mcf7" &&
    str_to_lower(str_trim(control_meta[["type:ch1"]])) == "control" &&
    str_to_lower(str_trim(control_meta[["vehicle:ch1"]])) == "dmso" &&
    str_to_lower(str_trim(control_meta[["duration:ch1"]])) == "6 h"
  )
  treatment_verified <- (
    str_to_lower(str_trim(treatment_meta[["cell:ch1"]])) == "mcf7" &&
    str_to_lower(str_trim(treatment_meta[["type:ch1"]])) == "treatment" &&
    str_to_lower(str_trim(treatment_meta[["name:ch1"]])) == "paclitaxel" &&
    str_to_lower(str_trim(treatment_meta[["concentration:ch1"]])) == ".0000001 m" &&
    str_to_lower(str_trim(treatment_meta[["vehicle:ch1"]])) == "dmso" &&
    str_to_lower(str_trim(treatment_meta[["duration:ch1"]])) == "6 h"
  )
  if (!control_verified || !treatment_verified) {
    stop("GSE5258 GSM119037/GSM119039 metadata failed the predefined matched-pair verification.")
  }

  gse5258_selected <- gse5258_pair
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
      time_h = if_else(geo_accession %in% gse5258_pair, 6, NA_real_),
      dose_nM = case_when(
        geo_accession == "GSM119037" ~ 0,
        geo_accession == "GSM119039" ~ 100,
        TRUE ~ NA_real_
      ),
      selection_status = if_else(
        geo_accession %in% gse5258_selected, "selected", "not_selected"
      ),
      selection_reason = case_when(
        geo_accession == "GSM119037" ~
          "Verified MCF7 DMSO vehicle control matched to the 6 h PTX sample",
        geo_accession == "GSM119039" ~
          "Verified MCF7 100 nM paclitaxel sample; 6 h, DMSO vehicle",
        TRUE ~ "Not part of the pre-specified matched 6 h MCF7 comparison"
      ),
      analysis_role = if_else(
        selection_status == "selected",
        "descriptive_matched_pair_n1_per_group",
        "not_in_selected_analysis"
      )
    )
}
# -------------------- 8. GSE131480: document exclusion ---------

gse131480_meta <- get_dataset_metadata("GSE131480")

selection_parts[["GSE131480"]] <- gse131480_meta %>%
  mutate(
    group = NA_character_,
    treatment = NA_character_,
    dose_nM = NA_real_,
    time_h = NA_real_,
    selection_status = "not_selected",
    selection_reason = paste(
      "Excluded from the PTX treatment comparison:",
      "the study concerns cold atmospheric plasma (CAP), not a PTX exposure design."
    ),
    analysis_role = "excluded_from_PTX_analysis"
  )

# -------------------- 9. GSE131479: audit only ------------------

gse131479_meta <- get_dataset_metadata("GSE131479")

selection_parts[["GSE131479"]] <- gse131479_meta %>%
  mutate(
    group = NA_character_,
    treatment = NA_character_,
    dose_nM = NA_real_,
    time_h = NA_real_,
    selection_status = "not_selected",
    selection_reason = paste(
      "Audit-only accession: it appears in the historical script",
      "where GSE116446 was expected. Do not treat it as a PTX dataset",
      "without verifying the study design and sample identities."
    ),
    analysis_role = "audit_only_not_in_primary_analysis"
  )

# -------------------- 10. Combine and validate selection log ----

sample_selection_log <- bind_rows(selection_parts)

# Report missing pre-specified GSMs instead of silently ignoring them.
expected_ids <- c(
  gse4298_map$geo_accession,
  gse116446_map$geo_accession,
  "GSM119037", "GSM119039"
)

observed_ids <- unique(geo_sample_metadata$geo_accession)
missing_expected_ids <- setdiff(expected_ids, observed_ids)

if (length(missing_expected_ids) > 0) {
  warning(
    "Some pre-specified GSMs were not found in the downloaded metadata: ",
    paste(missing_expected_ids, collapse = ", "),
    ". Check GEO platform selection and sample metadata."
  )
}

readr::write_csv(
  sample_selection_log,
  file.path(metadata_dir, "sample_selection_log.csv"),
  na = ""
)

# -------------------- 11. Dataset manifest ---------------------

dataset_manifest <- tibble::tribble(
  ~accession,    ~role,                                      ~decision,                 ~notes,
  "GSE4298",     "MCF7 PTX time-course",                     "include_cautiously",      "2 controls, 2 PTX 8h, 2 PTX 48h; low n per group.",
  "GSE116446",   "MCF7 PTX dose/time experiment",            "exploratory_only",        "9 MCF7 samples; one sample per dose/time condition; no biological replication.",
  "GSE5258",     "MCF7 PTX-related sample plus controls",    "descriptive_only",        "Verified 6 h matched pair: GSM119037 DMSO vehicle control and GSM119039 100 nM PTX; n=1 per condition, descriptive only.",
  "GSE131480",   "Cold atmospheric plasma study",            "exclude_from_PTX",        "Not a paclitaxel exposure dataset.",
  "GSE131479",   "Accession in historical script",           "audit_only",              "Appears where GSE116446 was expected; verify before any analytical use."
)

readr::write_csv(
  dataset_manifest,
  file.path(metadata_dir, "GEO_dataset_manifest.csv"),
  na = ""
)

# -------------------- 12. Final checks -------------------------

message("\nMetadata extraction completed.")
message("Files written to: ", metadata_dir)
message(" - GEO_sample_metadata.csv")
message(" - sample_selection_log.csv")
message(" - GEO_dataset_manifest.csv")
message(" - One *_phenoData.csv file per accession/platform")

# Basic integrity checks
stopifnot(file.exists(file.path(metadata_dir, "GEO_sample_metadata.csv")))
stopifnot(file.exists(file.path(metadata_dir, "sample_selection_log.csv")))
stopifnot(file.exists(file.path(metadata_dir, "GEO_dataset_manifest.csv")))



# Define required GEO platforms
platform_ids <- c("GPL1998", "GPL571", "GPL96")

# Create a list to store platform annotation tables
platform_annotations <- list()

for (platform_id in platform_ids) {
  
  cat("\nRetrieving annotation for:", platform_id, "\n")
  
  # Download platform information
  gpl_object <- GEOquery::getGEO(platform_id)
  
  # Extract annotation table
  gpl_table <- GEOquery::Table(gpl_object)
  
  # Store the table
  platform_annotations[[platform_id]] <- gpl_table
  
  cat("Dimensions:", dim(gpl_table), "\n")
  cat("Columns:\n")
  print(colnames(gpl_table))
  
  cat("\nFirst 3 rows:\n")
  print(head(gpl_table, 3))
}

names(platform_annotations)



# GSE116446: expression probes vs GPL571 annotation IDs

expr_ids_116446 <- rownames(expr116446)

annot_ids_571 <- as.character(
  platform_annotations[["GPL571"]]$ID
)

cat("\nGSE116446 vs GPL571\n")

cat("Number of expression probes:",
    length(expr_ids_116446), "\n")

cat("Number of annotation IDs:",
    length(annot_ids_571), "\n")

cat("Matched probes:",
    sum(expr_ids_116446 %in% annot_ids_571), "\n")

cat("Unmatched expression probes:",
    sum(!expr_ids_116446 %in% annot_ids_571), "\n")

cat("Duplicated annotation IDs:",
    sum(duplicated(annot_ids_571)), "\n")

cat("\nExamples of unmatched probes:\n")

print(
  head(
    setdiff(expr_ids_116446, annot_ids_571),
    20
  )
)


# GSE4298: expression probes vs GPL1998 annotation IDs

expr_ids_4298 <- as.character(
  Biobase::featureNames(eset4298)
)

annot_ids_1998 <- as.character(
  platform_annotations[["GPL1998"]]$ID
)

cat("\nGSE4298 vs GPL1998\n")

cat("Number of expression probes:",
    length(expr_ids_4298), "\n")

cat("Number of annotation IDs:",
    length(annot_ids_1998), "\n")

cat("Matched probes:",
    sum(expr_ids_4298 %in% annot_ids_1998), "\n")

cat("Unmatched expression probes:",
    sum(!expr_ids_4298 %in% annot_ids_1998), "\n")

cat("Duplicated annotation IDs:",
    sum(duplicated(annot_ids_1998)), "\n")

cat("\nExamples of unmatched probes:\n")

print(
  head(
    setdiff(expr_ids_4298, annot_ids_1998),
    20
  )
)



cat("\nFirst 15 expression IDs:\n")
print(head(expr_ids_4298, 15))

cat("\nFirst 15 annotation IDs:\n")
print(head(annot_ids_1998, 15))

cat("\nLast 15 expression IDs:\n")
print(tail(expr_ids_4298, 15))

cat("\nLast 15 annotation IDs:\n")
print(tail(annot_ids_1998, 15))



# Create annotation directory
dir.create(
  "data/annotation",
  recursive = TRUE,
  showWarnings = FALSE
)

# Standardize platform annotation tables
prepare_annotation <- function(
    annotation_table,
    platform_id,
    symbol_column,
    entrez_column = NULL,
    title_column = NULL
) {
  
  annotation_table <- as.data.frame(
    annotation_table,
    stringsAsFactors = FALSE
  )
  
  # Standardized probe ID
  annotation_table$probe_id <- as.character(
    annotation_table$ID
  )
  
  # Standardized gene symbol
  annotation_table$gene_symbol_raw <- as.character(
    annotation_table[[symbol_column]]
  )
  
  # Standardized Entrez ID
  if (!is.null(entrez_column) &&
      entrez_column %in% colnames(annotation_table)) {
    
    annotation_table$entrez_gene_id <- as.character(
      annotation_table[[entrez_column]]
    )
    
  } else {
    
    annotation_table$entrez_gene_id <- NA_character_
  }
  
  # Standardized gene title
  if (!is.null(title_column) &&
      title_column %in% colnames(annotation_table)) {
    
    annotation_table$gene_title <- as.character(
      annotation_table[[title_column]]
    )
    
  } else {
    
    annotation_table$gene_title <- NA_character_
  }
  
  # Add platform information
  annotation_table$platform_id <- platform_id
  
  # Preserve original columns and standardized columns
  annotation_table
}


# GPL1998
annotation_1998 <- prepare_annotation(
  annotation_table = platform_annotations[["GPL1998"]],
  platform_id = "GPL1998",
  symbol_column = "GENE NAME",
  title_column = "DESCRIPTION"
)

# GPL571
annotation_571 <- prepare_annotation(
  annotation_table = platform_annotations[["GPL571"]],
  platform_id = "GPL571",
  symbol_column = "Gene Symbol",
  entrez_column = "ENTREZ_GENE_ID",
  title_column = "Gene Title"
)

# GPL96
annotation_96 <- prepare_annotation(
  annotation_table = platform_annotations[["GPL96"]],
  platform_id = "GPL96",
  symbol_column = "Gene Symbol",
  entrez_column = "ENTREZ_GENE_ID",
  title_column = "Gene Title"
)


cat("\nGPL1998 annotation:\n")
print(dim(annotation_1998))
print(head(
  annotation_1998[
    ,
    c(
      "probe_id",
      "gene_symbol_raw",
      "gene_title",
      "platform_id"
    )
  ],
  10
))

cat("\nGPL571 annotation:\n")
print(dim(annotation_571))
print(head(
  annotation_571[
    ,
    c(
      "probe_id",
      "gene_symbol_raw",
      "entrez_gene_id",
      "gene_title",
      "platform_id"
    )
  ],
  10
))

cat("\nGPL96 annotation:\n")
print(dim(annotation_96))
print(head(
  annotation_96[
    ,
    c(
      "probe_id",
      "gene_symbol_raw",
      "entrez_gene_id",
      "gene_title",
      "platform_id"
    )
  ],
  10
))


# Function for annotation quality assessment
annotation_qc <- function(annotation_table) {
  
  symbols <- trimws(
    as.character(annotation_table$gene_symbol_raw)
  )
  
  missing_symbols <- is.na(symbols) | symbols == ""
  
  multiple_symbols <- !missing_symbols &
    grepl("///", symbols, fixed = TRUE)
  
  data.frame(
    platform = unique(annotation_table$platform_id),
    total_probes = nrow(annotation_table),
    unique_probe_IDs = length(unique(annotation_table$probe_id)),
    missing_gene_symbols = sum(missing_symbols),
    multiple_gene_symbols = sum(multiple_symbols),
    annotated_probes = sum(!missing_symbols),
    stringsAsFactors = FALSE
  )
}

# Combine QC results
annotation_qc_summary <- rbind(
  annotation_qc(annotation_1998),
  annotation_qc(annotation_571),
  annotation_qc(annotation_96)
)

print(annotation_qc_summary)


write.csv(
  annotation_1998,
  "data/annotation/GPL1998_annotation.csv",
  row.names = FALSE,
  na = ""
)

write.csv(
  annotation_571,
  "data/annotation/GPL571_annotation.csv",
  row.names = FALSE,
  na = ""
)

write.csv(
  annotation_96,
  "data/annotation/GPL96_annotation.csv",
  row.names = FALSE,
  na = ""
)

write.csv(
  annotation_qc_summary,
  "data/annotation/annotation_QC_summary.csv",
  row.names = FALSE
)

cat("\nAnnotation files saved successfully.\n")


list.files(
  "data/annotation",
  full.names = TRUE
)

