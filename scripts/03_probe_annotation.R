
############################################################
# Script: 03_probe_annotation.R
# Project: Paclitaxel breast cancer transcriptomic analysis
# Purpose: Retrieve, standardize and QC GEO platform annotations
############################################################

# 1. Project configuration ---------------------------------

project_dir <- getwd()

annotation_dir <- file.path(
  project_dir,
  "data",
  "annotation"
)

dir.create(
  annotation_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# 2. Required package ---------------------------------------

if (!requireNamespace("GEOquery", quietly = TRUE)) {
  stop("Package GEOquery is required.")
}

# 3. Retrieve platform annotations -------------------------

platform_ids <- c(
  "GPL1998",
  "GPL571",
  "GPL96"
)

platform_annotations <- list()

for (platform_id in platform_ids) {
  
  message("Retrieving annotation: ", platform_id)
  
  gpl_object <- GEOquery::getGEO(platform_id)
  
  platform_annotations[[platform_id]] <-
    GEOquery::Table(gpl_object)
}

# 4. Standardize annotation tables -------------------------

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
  
  required_columns <- c("ID", symbol_column)
  
  missing_columns <- setdiff(
    required_columns,
    colnames(annotation_table)
  )
  
  if (length(missing_columns) > 0) {
    stop(
      "Missing columns in ",
      platform_id,
      ": ",
      paste(missing_columns, collapse = ", ")
    )
  }
  
  annotation_table$probe_id <- as.character(
    annotation_table$ID
  )
  
  annotation_table$gene_symbol_raw <- as.character(
    annotation_table[[symbol_column]]
  )
  
  if (!is.null(entrez_column) &&
      entrez_column %in% colnames(annotation_table)) {
    
    annotation_table$entrez_gene_id <- as.character(
      annotation_table[[entrez_column]]
    )
    
  } else {
    
    annotation_table$entrez_gene_id <- NA_character_
  }
  
  if (!is.null(title_column) &&
      title_column %in% colnames(annotation_table)) {
    
    annotation_table$gene_title <- as.character(
      annotation_table[[title_column]]
    )
    
  } else {
    
    annotation_table$gene_title <- NA_character_
  }
  
  annotation_table$platform_id <- platform_id
  
  if (any(is.na(annotation_table$probe_id)) ||
      any(annotation_table$probe_id == "")) {
    stop("Missing probe IDs detected in ", platform_id)
  }
  
  if (anyDuplicated(annotation_table$probe_id) > 0) {
    stop("Duplicated probe IDs detected in ", platform_id)
  }
  
  annotation_table
}

# 5. Generate standardized annotation ----------------------

annotation_1998 <- prepare_annotation(
  platform_annotations[["GPL1998"]],
  "GPL1998",
  symbol_column = "GENE NAME",
  title_column = "DESCRIPTION"
)

annotation_571 <- prepare_annotation(
  platform_annotations[["GPL571"]],
  "GPL571",
  symbol_column = "Gene Symbol",
  entrez_column = "ENTREZ_GENE_ID",
  title_column = "Gene Title"
)

annotation_96 <- prepare_annotation(
  platform_annotations[["GPL96"]],
  "GPL96",
  symbol_column = "Gene Symbol",
  entrez_column = "ENTREZ_GENE_ID",
  title_column = "Gene Title"
)

# 6. Annotation quality control ----------------------------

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
    unique_probe_IDs = length(
      unique(annotation_table$probe_id)
    ),
    missing_gene_symbols = sum(missing_symbols),
    multiple_gene_symbols = sum(multiple_symbols),
    annotated_probes = sum(!missing_symbols),
    stringsAsFactors = FALSE
  )
}

annotation_qc_summary <- do.call(
  rbind,
  list(
    annotation_qc(annotation_1998),
    annotation_qc(annotation_571),
    annotation_qc(annotation_96)
  )
)

print(annotation_qc_summary)

# 7. Save annotation tables -------------------------------

write.csv(
  annotation_1998,
  file.path(annotation_dir, "GPL1998_annotation.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  annotation_571,
  file.path(annotation_dir, "GPL571_annotation.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  annotation_96,
  file.path(annotation_dir, "GPL96_annotation.csv"),
  row.names = FALSE,
  na = ""
)

write.csv(
  annotation_qc_summary,
  file.path(annotation_dir, "annotation_QC_summary.csv"),
  row.names = FALSE
)

# 8. Save retrieval information ---------------------------

retrieval_info <- data.frame(
  platform_id = platform_ids,
  retrieval_date = as.character(Sys.Date()),
  annotation_source = "NCBI GEO platform annotation",
  stringsAsFactors = FALSE
)

write.csv(
  retrieval_info,
  file.path(annotation_dir, "annotation_retrieval_info.csv"),
  row.names = FALSE
)

# 9. Final verification ------------------------------------

message("Annotation workflow completed.")

print(
  list.files(
    annotation_dir,
    full.names = TRUE
  )
)
