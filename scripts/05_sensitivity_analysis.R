# 05_sensitivity_analysis.R
# Threshold sensitivity analysis for GSE4298 limma results.
# Primary criterion: nominal P < 0.05 and abs(log2FC) >= 1.
# FDR results are reported separately, not substituted for nominal P.
# Run after 04_limma_GSE4298.R from repository root.

required <- c("dplyr", "readr")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({ library(dplyr); library(readr) })

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
in_dir <- file.path(root, "results", "differential_expression", "GSE4298")
out_dir <- file.path(root, "results", "differential_expression", "sensitivity")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
paths <- c(
  "8h" = file.path(in_dir, "GSE4298_PTX_8h_vs_Control_limma.csv"),
  "48h" = file.path(in_dir, "GSE4298_PTX_48h_vs_Control_limma.csv")
)
if (!all(file.exists(paths))) stop("Run scripts/04_limma_GSE4298.R first.")

read_gene_level <- function(path) {
  x <- read_csv(path, show_col_types = FALSE)
  needed <- c("gene_symbol", "logFC", "P.Value", "adj.P.Val")
  if (!all(needed %in% names(x))) stop("Missing columns in ", path)
  x %>% filter(!is.na(gene_symbol), gene_symbol != "") %>%
    group_by(gene_symbol) %>%
    arrange(P.Value, desc(abs(logFC)), .by_group = TRUE) %>%
    slice(1) %>% ungroup() %>%
    mutate(nominal = P.Value < 0.05 & abs(logFC) >= 1,
           FDR = adj.P.Val < 0.05 & abs(logFC) >= 1,
           effect_only = abs(logFC) >= 1)
}
x8 <- read_gene_level(paths[["8h"]])
x48 <- read_gene_level(paths[["48h"]])
write_csv(x8, file.path(out_dir, "GSE4298_gene_level_8h_all.csv"))
write_csv(x48, file.path(out_dir, "GSE4298_gene_level_48h_all.csv"))

metrics <- function(x, time) data.frame(
  time = time, tested_unique_genes = nrow(x),
  nominal_P_lt_0.05_abs_logFC_ge_1 = sum(x$nominal, na.rm = TRUE),
  FDR_lt_0.05_abs_logFC_ge_1 = sum(x$FDR, na.rm = TRUE),
  abs_logFC_ge_1_regardless_of_P = sum(x$effect_only, na.rm = TRUE)
)
write_csv(bind_rows(metrics(x8, "8h"), metrics(x48, "48h")),
          file.path(out_dir, "GSE4298_threshold_sensitivity_summary.csv"))

write_csv(filter(x8, nominal), file.path(out_dir, "GSE4298_8h_nominal_DEGs.csv"))
write_csv(filter(x48, nominal), file.path(out_dir, "GSE4298_48h_nominal_DEGs.csv"))
write_csv(filter(x8, FDR), file.path(out_dir, "GSE4298_8h_FDR_DEGs.csv"))
write_csv(filter(x48, FDR), file.path(out_dir, "GSE4298_48h_FDR_DEGs.csv"))

jaccard <- function(a, b) {
  u <- union(a, b)
  if (!length(u)) return(NA_real_)
  length(intersect(a, b)) / length(u)
}
nom8 <- x8$gene_symbol[x8$nominal]
nom48 <- x48$gene_symbol[x48$nominal]
fdr8 <- x8$gene_symbol[x8$FDR]
fdr48 <- x48$gene_symbol[x48$FDR]
set_comparison <- data.frame(
  criterion = c("nominal_P_lt_0.05_and_abs_logFC_ge_1",
                "FDR_lt_0.05_and_abs_logFC_ge_1"),
  genes_8h = c(length(nom8), length(fdr8)),
  genes_48h = c(length(nom48), length(fdr48)),
  shared = c(length(intersect(nom8, nom48)), length(intersect(fdr8, fdr48))),
  jaccard = c(jaccard(nom8, nom48), jaccard(fdr8, fdr48))
)
write_csv(set_comparison, file.path(out_dir, "GSE4298_timepoint_set_overlap_sensitivity.csv"))

shared_nominal <- inner_join(
  x8 %>% filter(nominal) %>% select(gene_symbol, logFC_8h = logFC),
  x48 %>% filter(nominal) %>% select(gene_symbol, logFC_48h = logFC),
  by = "gene_symbol"
) %>% mutate(direction_8h = ifelse(logFC_8h > 0, "Up", "Down"),
             direction_48h = ifelse(logFC_48h > 0, "Up", "Down"),
             same_direction = direction_8h == direction_48h)
write_csv(shared_nominal, file.path(out_dir, "GSE4298_shared_nominal_gene_directions.csv"))
direction_summary <- data.frame(
  shared_nominal_genes = nrow(shared_nominal),
  same_direction = sum(shared_nominal$same_direction),
  opposite_direction = sum(!shared_nominal$same_direction),
  directional_concordance_percent = if (nrow(shared_nominal)) {
    100 * mean(shared_nominal$same_direction)
  } else NA_real_
)
write_csv(direction_summary, file.path(out_dir, "GSE4298_directional_concordance_summary.csv"))
message("Threshold sensitivity analysis completed.")
