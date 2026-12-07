# 07_generate_revised_figures.R
# Generates revised two-panel, probe-level volcano Figure 8.
# Run after scripts/04_limma_GSE4298.R.

required <- c("dplyr", "readr", "ggplot2", "patchwork")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({
  library(dplyr); library(readr); library(ggplot2); library(patchwork)
})
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
in_dir <- file.path(root, "results", "differential_expression", "GSE4298")
out_dir <- file.path(root, "figures", "differential_expression")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Exact filenames written by scripts/04_limma_GSE4298.R.
f8 <- file.path(in_dir, "GSE4298_PTX_8h_vs_Control.csv")
f48 <- file.path(in_dir, "GSE4298_PTX_48h_vs_Control.csv")
if (!file.exists(f8) || !file.exists(f48)) stop("Run script 04 before plotting.")

make_panel <- function(path, label) {
  x <- read_csv(path, show_col_types = FALSE)
  needed <- c("logFC", "P.Value", "adj.P.Val", "gene_name")
  if (!all(needed %in% names(x))) stop("Required plotting columns missing from ", path)
  x <- x %>% mutate(
    negLog10P = -log10(pmax(P.Value, .Machine$double.xmin)),
    class = case_when(
      P.Value < 0.05 & logFC >= 1 ~ "Up",
      P.Value < 0.05 & logFC <= -1 ~ "Down",
      TRUE ~ "Other"
    )
  )
  n_up <- sum(x$class == "Up", na.rm = TRUE)
  n_down <- sum(x$class == "Down", na.rm = TRUE)
  n_annotated <- sum(!is.na(x$gene_name) & trimws(x$gene_name) != "")
  n_unique_symbols <- dplyr::n_distinct(
    x$gene_name[!is.na(x$gene_name) & trimws(x$gene_name) != ""]
  )

  p <- ggplot(x, aes(logFC, negLog10P, color = class)) +
    geom_point(alpha = 0.65, size = 1.0) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4) +
    scale_color_manual(values = c(Up = "#C43C39", Down = "#2878B5", Other = "grey75")) +
    labs(
      title = label,
      subtitle = paste0(
        "Probes tested: ", nrow(x),
        " | annotated probes: ", n_annotated,
        " | unique symbols: ", n_unique_symbols,
        " | nominally selected: ", n_up + n_down,
        " (", n_up, " up; ", n_down, " down)"
      ),
      x = "log2 fold change (PTX minus control)",
      y = expression(-log[10](P)),
      color = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())

  counts <- data.frame(
    comparison = label,
    total_probes_plotted = nrow(x),
    annotated_probes = n_annotated,
    unique_annotated_gene_symbols = n_unique_symbols,
    nominal_up_probes = n_up,
    nominal_down_probes = n_down,
    nominal_total_probes = n_up + n_down,
    FDR_up_probes = sum(x$adj.P.Val < 0.05 & x$logFC >= 1, na.rm = TRUE),
    FDR_down_probes = sum(x$adj.P.Val < 0.05 & x$logFC <= -1, na.rm = TRUE),
    FDR_total_probes = sum(x$adj.P.Val < 0.05 & abs(x$logFC) >= 1, na.rm = TRUE)
  )
  list(plot = p, counts = counts)
}

panel8 <- make_panel(f8, "A. Paclitaxel 8 h vs control")
panel48 <- make_panel(f48, "B. Paclitaxel 48 h vs control")
write_csv(
  bind_rows(panel8$counts, panel48$counts),
  file.path(in_dir, "GSE4298_Figure8_volcano_counts.csv")
)

fig <- (panel8$plot | panel48$plot) +
  plot_annotation(
    title = "GSE4298 differential expression analysis",
    caption = paste(
      "Probe-level limma results from GEO-provided processed log2-ratio values.",
      "Dashed lines indicate |log2FC| = 1 and nominal P = 0.05.",
      "BH-adjusted P-values are reported separately in the result tables."
    )
  ) & theme(plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(
  file.path(out_dir, "Figure_8_revised_GSE4298_volcano.png"),
  fig, width = 12, height = 6.8, dpi = 600
)
ggsave(
  file.path(out_dir, "Figure_8_revised_GSE4298_volcano.pdf"),
  fig, width = 12, height = 6.8
)
message("Revised Figure 8 and its probe-count audit table were saved.")
