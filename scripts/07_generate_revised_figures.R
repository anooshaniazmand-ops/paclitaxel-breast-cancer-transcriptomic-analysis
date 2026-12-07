# 07_generate_revised_figures.R
# Generates a two-panel volcano figure for the two GSE4298 limma contrasts.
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
f8 <- file.path(in_dir, "GSE4298_PTX_8h_vs_Control_limma.csv")
f48 <- file.path(in_dir, "GSE4298_PTX_48h_vs_Control_limma.csv")
if (!file.exists(f8) || !file.exists(f48)) stop("Run script 04 before plotting.")

make_panel <- function(path, label) {
  x <- read_csv(path, show_col_types = FALSE) %>% mutate(
    negLog10P = -log10(pmax(P.Value, .Machine$double.xmin)),
    class = case_when(
      P.Value < 0.05 & logFC >= 1 ~ "Up",
      P.Value < 0.05 & logFC <= -1 ~ "Down",
      TRUE ~ "Other"
    )
  )
  n_up <- sum(x$class == "Up", na.rm = TRUE)
  n_down <- sum(x$class == "Down", na.rm = TRUE)
  ggplot(x, aes(logFC, negLog10P, color = class)) +
    geom_point(alpha = 0.65, size = 1.1) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", linewidth = 0.4) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.4) +
    scale_color_manual(values = c(Up = "#C43C39", Down = "#2878B5", Other = "grey75")) +
    labs(title = label,
         subtitle = paste0("Nominally selected: ", n_up, " up / ", n_down, " down"),
         x = "log2 fold change (PTX minus control)",
         y = expression(-log[10](P)), color = NULL) +
    theme_bw(base_size = 10) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
}
p8 <- make_panel(f8, "A. Paclitaxel 8 h vs control")
p48 <- make_panel(f48, "B. Paclitaxel 48 h vs control")

# Save the exact denominators and point classifications used in Figure 8.
figure_counts <- bind_rows(lapply(
  list("8h" = f8, "48h" = f48),
  function(path) {
    x <- read_csv(path, show_col_types = FALSE)
    data.frame(
      comparison = if (grepl("_8h_", basename(path))) "8h" else "48h",
      total_probes_plotted = nrow(x),
      nominal_up = sum(x$P.Value < 0.05 & x$logFC >= 1, na.rm = TRUE),
      nominal_down = sum(x$P.Value < 0.05 & x$logFC <= -1, na.rm = TRUE),
      nominal_total = sum(x$P.Value < 0.05 & abs(x$logFC) >= 1, na.rm = TRUE),
      FDR_up = sum(x$adj.P.Val < 0.05 & x$logFC >= 1, na.rm = TRUE),
      FDR_down = sum(x$adj.P.Val < 0.05 & x$logFC <= -1, na.rm = TRUE),
      FDR_total = sum(x$adj.P.Val < 0.05 & abs(x$logFC) >= 1, na.rm = TRUE)
    )
  }
))
write_csv(figure_counts, file.path(in_dir, "GSE4298_Figure8_volcano_counts.csv"))

fig <- (p8 | p48) +
  plot_annotation(
    title = "GSE4298 differential expression analysis",
    caption = "GEO-provided processed log2-ratio data analyzed using limma. Dashed lines: |log2FC| = 1 and nominal P = 0.05. FDR is reported in the result tables."
  ) & theme(plot.title = element_text(face = "bold", hjust = 0.5))
ggsave(file.path(out_dir, "Figure_8_revised_GSE4298_volcano.png"),
       fig, width = 12, height = 6.4, dpi = 600)
ggsave(file.path(out_dir, "Figure_8_revised_GSE4298_volcano.pdf"),
       fig, width = 12, height = 6.4)
message("Revised Figure 8 saved.")
