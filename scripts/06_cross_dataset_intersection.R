# 06_cross_dataset_intersection.R
# Cross-dataset overlap and direction comparison.
# This is not a pooled meta-analysis. Overlap membership alone does not
# establish FDR significance in both datasets.

pkgs <- c("dplyr", "readr", "tibble")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({ library(dplyr); library(readr); library(tibble) })

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
d4298 <- file.path(root, "results", "differential_expression", "GSE4298")
d116446 <- file.path(root, "results", "descriptive", "GSE116446")
out <- file.path(root, "results", "cross_dataset_intersection")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

files <- c(
  deg8 = file.path(d4298, "GSE4298_PTX_8h_vs_Control_annotated.csv"),
  deg48 = file.path(d4298, "GSE4298_PTX_48h_vs_Control_annotated.csv"),
  common116 = file.path(d116446, "GSE116446_common_genes_both_doses_all_timepoints.csv"),
  directions116 = file.path(d116446, "GSE116446_common_genes_direction_consistency.csv")
)
missing_files <- files[!file.exists(files)]
if (length(missing_files)) stop("Run scripts 04 and 05 first. Missing:\n",
                                paste(missing_files, collapse = "\n"))

deg8 <- read_csv(files[["deg8"]], show_col_types = FALSE)
deg48 <- read_csv(files[["deg48"]], show_col_types = FALSE)
common116 <- read_csv(files[["common116"]], show_col_types = FALSE) |>
  filter(!is.na(GeneSymbol), GeneSymbol != "") |>
  distinct(GeneSymbol)
directions116 <- read_csv(files[["directions116"]], show_col_types = FALSE)

# Select one representative probe per symbol using the largest absolute
# logFC, as in the submitted workflow. This is a probe-selection heuristic.
best_probe <- function(x) {
  required <- c("ProbeID", "GeneSymbol", "logFC", "P.Value", "adj.P.Val")
  if (!all(required %in% names(x))) stop("Missing required GSE4298 columns.")
  x |>
    filter(!is.na(GeneSymbol), GeneSymbol != "", is.finite(logFC)) |>
    group_by(GeneSymbol) |>
    slice_max(order_by = abs(logFC), n = 1, with_ties = FALSE) |>
    ungroup() |>
    mutate(Direction = case_when(logFC > 0 ~ "Up",
                                 logFC < 0 ~ "Down",
                                 TRUE ~ "Unchanged"))
}
best8 <- best_probe(deg8)
best48 <- best_probe(deg48)

join_time <- function(ref, best, suffix) {
  ref |>
    inner_join(select(best, GeneSymbol, ProbeID, logFC, P.Value, adj.P.Val, Direction),
               by = "GeneSymbol") |>
    rename(
      !!paste0("ProbeID_GSE4298_", suffix) := ProbeID,
      !!paste0("logFC_GSE4298_", suffix) := logFC,
      !!paste0("PValue_GSE4298_", suffix) := P.Value,
      !!paste0("AdjPValue_GSE4298_", suffix) := adj.P.Val,
      !!paste0("Direction_GSE4298_", suffix) := Direction
    )
}
full8 <- join_time(common116, best8, "8h") |>
  left_join(directions116, by = "GeneSymbol")
full48 <- join_time(common116, best48, "48h") |>
  left_join(directions116, by = "GeneSymbol")

write_csv(full8, file.path(out, "GSE116446_GSE4298_8h_Full.csv"))
write_csv(full48, file.path(out, "GSE116446_GSE4298_48h_Full.csv"))

final8 <- select(full8, GeneSymbol, ProbeID_GSE4298_8h, logFC_GSE4298_8h,
                 PValue_GSE4298_8h, AdjPValue_GSE4298_8h, Direction_GSE4298_8h)
final48 <- select(full48, GeneSymbol, ProbeID_GSE4298_48h, logFC_GSE4298_48h,
                  PValue_GSE4298_48h, AdjPValue_GSE4298_48h, Direction_GSE4298_48h)
write_csv(final8, file.path(out, "Final_Shared_Genes_GSE116446_GSE4298_8h.csv"))
write_csv(final48, file.path(out, "Final_Shared_Genes_GSE116446_GSE4298_48h.csv"))

common_times <- inner_join(final8, final48, by = "GeneSymbol") |>
  select(
    GeneSymbol,
    logFC_GSE4298_8h, PValue_GSE4298_8h, AdjPValue_GSE4298_8h, Direction_GSE4298_8h,
    logFC_GSE4298_48h, PValue_GSE4298_48h, AdjPValue_GSE4298_48h, Direction_GSE4298_48h
  )
write_csv(common_times, file.path(out, "Common_DEGs_GSE4298_8h_48h.csv"))

direction_counts <- as.data.frame(table(
  Direction_8h = common_times$Direction_GSE4298_8h,
  Direction_48h = common_times$Direction_GSE4298_48h
))
write_csv(direction_counts, file.path(out, "Common_DEGs_direction_comparison_8h_48h.csv"))

write_csv(tibble(
  file = c("Final_Shared_Genes_GSE116446_GSE4298_8h.csv",
           "Final_Shared_Genes_GSE116446_GSE4298_48h.csv",
           "Common_DEGs_GSE4298_8h_48h.csv"),
  n_genes = c(nrow(final8), nrow(final48), nrow(common_times))
), file.path(out, "network_input_manifest.csv"))

message("Cross-dataset intersections completed. Check adjusted P values before claiming FDR significance.")
