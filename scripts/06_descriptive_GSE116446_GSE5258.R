# 06_descriptive_GSE116446_GSE5258.R
# Descriptive comparisons only. No inferential P-values or FDR are generated.
# GSE116446: one sample per dose/time condition.
# GSE5258: one matched 6 h vehicle/PTX pair (n=1 per condition).

required <- c("GEOquery", "Biobase", "dplyr", "readr")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(dplyr); library(readr)
})
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
raw_dir <- file.path(root, "data", "raw", "GEO")
out_dir <- file.path(root, "results", "descriptive")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# GEO identifies GSE116446 VALUE entries as RMA-normalized signal intensities.
# The processed log2 values are used as supplied; no further normalization.
geo <- GEOquery::getGEO(
  "GSE116446", GSEMatrix = TRUE, getGPL = FALSE, destdir = raw_dir
)
if (inherits(geo, "ExpressionSet")) geo <- list(geo)
platforms <- vapply(geo, function(x) Biobase::annotation(x), character(1))
idx <- which(platforms == "GPL571")
if (length(idx) != 1L) stop("Expected one GSE116446 GPL571 ExpressionSet.")
eset <- geo[[idx]]
expr <- Biobase::exprs(eset)
pheno <- Biobase::pData(eset)

sample_map <- data.frame(
  GSM = c(
    "GSM3236352", "GSM3236353", "GSM3236354",
    "GSM3236355", "GSM3236356", "GSM3236357",
    "GSM3236358", "GSM3236359", "GSM3236360"
  ),
  dose_nM = c(0, 0, 0, 100, 100, 100, 10, 10, 10),
  time_h = c(24, 2, 6, 24, 2, 6, 24, 2, 6)
)
if (!all(sample_map$GSM %in% colnames(expr))) stop("Missing selected GSE116446 samples.")
if (!all(sample_map$GSM %in% rownames(pheno))) stop("Selected GSMs missing from GSE116446 metadata.")
selected_pheno <- pheno[sample_map$GSM, , drop = FALSE]
metadata_text <- apply(
  selected_pheno, 1, function(z) paste(as.character(z), collapse = " ")
)
if (!all(grepl("MCF.?7", metadata_text, ignore.case = TRUE))) {
  stop("At least one selected GSE116446 sample is not verified as MCF7.")
}
expr <- expr[, sample_map$GSM, drop = FALSE]
stopifnot(identical(colnames(expr), sample_map$GSM))

fc_list <- list()
for (tm in c(2, 6, 24)) {
  control_id <- sample_map$GSM[sample_map$dose_nM == 0 & sample_map$time_h == tm]
  for (dose in c(10, 100)) {
    treated_id <- sample_map$GSM[sample_map$dose_nM == dose & sample_map$time_h == tm]
    stopifnot(length(control_id) == 1L, length(treated_id) == 1L)
    fc_list[[paste0(dose, "nM_", tm, "h")]] <- data.frame(
      probe_id = rownames(expr),
      control_GSM = control_id,
      treatment_GSM = treated_id,
      dose_nM = dose,
      time_h = tm,
      control_expression = as.numeric(expr[, control_id]),
      treatment_expression = as.numeric(expr[, treated_id]),
      log2FC = as.numeric(expr[, treated_id] - expr[, control_id])
    )
  }
}
gse116446_fc <- bind_rows(fc_list)
ann571_path <- file.path(root, "data", "annotation", "GPL571_annotation.csv")
if (file.exists(ann571_path)) {
  ann571 <- read_csv(ann571_path, show_col_types = FALSE) %>%
    transmute(
      probe_id = as.character(probe_id),
      gene_symbol = as.character(gene_symbol_raw),
      gene_title = as.character(gene_title)
    ) %>%
    distinct(probe_id, .keep_all = TRUE)
  gse116446_fc <- gse116446_fc %>% left_join(ann571, by = "probe_id")
}
write_csv(
  gse116446_fc,
  file.path(out_dir, "GSE116446_MCF7_descriptive_fold_changes.csv")
)

matrix_path <- file.path(root, "data", "processed", "GSE5258_RMA_expression_matrix.csv")
if (!file.exists(matrix_path)) stop("Missing GSE5258 RMA matrix: ", matrix_path)
mat <- read_csv(matrix_path, show_col_types = FALSE)
if (!all(c("GSM119037", "GSM119039") %in% names(mat))) {
  stop("GSE5258 matrix must contain GSM119037 and GSM119039.")
}
probe_col <- names(mat)[1]
gse5258 <- data.frame(
  probe_id = as.character(mat[[probe_col]]),
  control_GSM = "GSM119037",
  treatment_GSM = "GSM119039",
  dose_nM = 100,
  time_h = 6,
  control_expression = mat[["GSM119037"]],
  treatment_expression = mat[["GSM119039"]],
  log2FC = mat[["GSM119039"]] - mat[["GSM119037"]]
)
ann96_path <- file.path(root, "data", "annotation", "GPL96_annotation.csv")
if (file.exists(ann96_path)) {
  ann96 <- read_csv(ann96_path, show_col_types = FALSE) %>%
    transmute(
      probe_id = as.character(probe_id),
      gene_symbol = as.character(gene_symbol_raw),
      gene_title = as.character(gene_title)
    ) %>%
    distinct(probe_id, .keep_all = TRUE)
  gse5258 <- gse5258 %>% left_join(ann96, by = "probe_id")
}
write_csv(
  gse5258,
  file.path(out_dir, "GSE5258_MCF7_matched_pair_descriptive_fold_changes.csv")
)

summary116 <- gse116446_fc %>%
  group_by(dose_nM, time_h) %>%
  summarise(
    dataset = "GSE116446",
    n_samples_per_condition = 1L,
    n_probes = n(),
    median_log2FC = median(log2FC, na.rm = TRUE),
    mean_log2FC = mean(log2FC, na.rm = TRUE),
    .groups = "drop"
  )
summary5258 <- data.frame(
  dataset = "GSE5258", dose_nM = 100, time_h = 6,
  n_samples_per_condition = 1L, n_probes = nrow(gse5258),
  median_log2FC = median(gse5258$log2FC, na.rm = TRUE),
  mean_log2FC = mean(gse5258$log2FC, na.rm = TRUE)
)
write_csv(
  bind_rows(summary116, summary5258),
  file.path(out_dir, "descriptive_dataset_summary.csv")
)
message("Descriptive comparisons completed. No inferential P-values were calculated.")
