# 05_sensitivity_analysis_GSE4298.R
# Run after 04_limma_GSE4298.R.
# Nominal criterion: raw P.Value < 0.05 AND abs(logFC) >= 1.
# Stricter sensitivity criterion: BH-adjusted P < 0.05 AND abs(logFC) >= 1.
# Filter probes first, then retain the smallest-P probe per gene symbol;
# ties are resolved by larger absolute logFC.

pkgs <- c("dplyr", "readr", "ggplot2")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({library(dplyr); library(readr); library(ggplot2)})
root <- normalizePath(".", winslash = "/", mustWork = TRUE)
out <- file.path(root, "results", "differential_expression", "GSE4298")
fig <- file.path(root, "figures", "differential_expression")
f8 <- file.path(out, "GSE4298_PTX_8h_vs_Control.csv")
f48 <- file.path(out, "GSE4298_PTX_48h_vs_Control.csv")
if (!file.exists(f8) || !file.exists(f48)) stop("Run scripts/04_limma_GSE4298.R first.")
d8 <- read_csv(f8, show_col_types = FALSE); d48 <- read_csv(f48, show_col_types = FALSE)
needed <- c("probe_id", "gene_name", "logFC", "P.Value", "adj.P.Val")
if (!all(needed %in% names(d8)) || !all(needed %in% names(d48))) stop("Missing required columns.")

select_probes <- function(x, kind) {
  if (kind == "nominal") x %>% filter(!is.na(P.Value), P.Value < .05, abs(logFC) >= 1)
  else x %>% filter(!is.na(adj.P.Val), adj.P.Val < .05, abs(logFC) >= 1)
}
collapse_gene <- function(x) {
  x %>% filter(!is.na(gene_name), trimws(gene_name) != "") %>%
    mutate(gene_name = trimws(gene_name)) %>%
    arrange(P.Value, desc(abs(logFC))) %>%
    group_by(gene_name) %>% slice(1) %>% ungroup()
}
n8p <- select_probes(d8, "nominal"); n48p <- select_probes(d48, "nominal")
f8p <- select_probes(d8, "FDR"); f48p <- select_probes(d48, "FDR")
n8 <- collapse_gene(n8p); n48 <- collapse_gene(n48p)
f8 <- collapse_gene(f8p); f48 <- collapse_gene(f48p)

write_csv(n8, file.path(out, "GSE4298_nominal_DEGs_8h_gene_level.csv"))
write_csv(n48, file.path(out, "GSE4298_nominal_DEGs_48h_gene_level.csv"))
write_csv(f8, file.path(out, "GSE4298_FDR_DEGs_8h_gene_level.csv"))
write_csv(f48, file.path(out, "GSE4298_FDR_DEGs_48h_gene_level.csv"))

common <- n8 %>% transmute(gene_name, logFC_8h = logFC, P.Value_8h = P.Value,
  adj.P.Val_8h = adj.P.Val, direction_8h = if_else(logFC > 0, "Up", "Down")) %>%
  inner_join(n48 %>% transmute(gene_name, logFC_48h = logFC, P.Value_48h = P.Value,
    adj.P.Val_48h = adj.P.Val, direction_48h = if_else(logFC > 0, "Up", "Down")),
    by = "gene_name") %>%
  mutate(direction_concordant = direction_8h == direction_48h)
write_csv(common, file.path(out, "GSE4298_common_nominal_DEGs_8h_48h.csv"))

jaccard <- function(a, b) {
  u <- union(a, b)
  if (!length(u)) NA_real_ else length(intersect(a, b)) / length(u)
}
ng8 <- n8$gene_name; ng48 <- n48$gene_name
fg8 <- f8$gene_name; fg48 <- f48$gene_name
summary <- data.frame(
  criterion = c("raw_P_lt_0.05_abs_logFC_ge_1", "BH_FDR_lt_0.05_abs_logFC_ge_1"),
  probes_8h = c(nrow(n8p), nrow(f8p)), unique_genes_8h = c(nrow(n8), nrow(f8)),
  probes_48h = c(nrow(n48p), nrow(f48)), unique_genes_48h = c(nrow(n48), nrow(f48)),
  shared_genes_8h_48h = c(length(intersect(ng8, ng48)), length(intersect(fg8, fg48))),
  jaccard_8h_48h = c(jaccard(ng8, ng48), jaccard(fg8, fg48)),
  same_direction_shared_nominal = c(sum(common$direction_concordant), NA_integer_),
  opposite_direction_shared_nominal = c(sum(!common$direction_concordant), NA_integer_)
)
write_csv(summary, file.path(out, "GSE4298_sensitivity_summary.csv"))

pd <- data.frame(time = rep(c("8 h", "48 h"), each = 2),
  threshold = rep(c("Nominal P < 0.05", "BH FDR < 0.05"), times = 2),
  genes = c(nrow(n8), nrow(f8), nrow(n48), nrow(f48)))
p <- ggplot(pd, aes(threshold, genes, fill = threshold)) +
  geom_col(width = .65, show.legend = FALSE) +
  geom_text(aes(label = genes), vjust = -.35, size = 4) +
  facet_wrap(~time, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = c("Nominal P < 0.05" = "#2878B5", "BH FDR < 0.05" = "#C43C39")) +
  labs(title = "GSE4298 threshold sensitivity",
       subtitle = "Unique annotated gene symbols; both criteria require |logFC| >= 1",
       x = NULL, y = "Unique gene symbols") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = .5),
        plot.subtitle = element_text(hjust = .5), axis.text.x = element_text(angle = 15, hjust = 1),
        strip.text = element_text(face = "bold"), panel.grid.minor = element_blank())
ggsave(file.path(fig, "GSE4298_threshold_sensitivity.svg"), p, width = 10, height = 5.5, device = "svg")
ggsave(file.path(fig, "GSE4298_threshold_sensitivity.png"), p, width = 10, height = 5.5, dpi = 300)
message("GSE4298 sensitivity analysis completed.")
