# 04_limma_GSE4298.R
# Primary within-study limma analysis of GEO-provided processed log2 ratios.
# No edgeR/TMM, filterByExpr, voom, second log transform, cross-study
# quantile normalization, or batch correction is applied.
# Run from repository root: source("scripts/04_limma_GSE4298.R")

required <- c("GEOquery", "Biobase", "limma", "dplyr", "readr", "ggplot2")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))

suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(dplyr); library(readr); library(ggplot2)
})

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
out_dir <- file.path(root, "results", "differential_expression", "GSE4298")
qc_dir <- file.path(root, "results", "quality_control", "GSE4298")
fig_dir <- file.path(root, "figures", "differential_expression", "GSE4298")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

geo <- GEOquery::getGEO("GSE4298", GSEMatrix = TRUE, getGPL = FALSE)
if (inherits(geo, "ExpressionSet")) geo <- list(geo)
if (!is.list(geo) || !length(geo)) stop("GSE4298 did not return an ExpressionSet.")
platforms <- vapply(geo, function(x) Biobase::annotation(x), character(1))
idx <- which(platforms == "GPL1998")
if (length(idx) != 1L) stop("Expected exactly one GSE4298 GPL1998 ExpressionSet.")
eset <- geo[[idx]]
expr <- Biobase::exprs(eset)
storage.mode(expr) <- "double"

sample_ids <- c("GSM98325", "GSM98327", "GSM98328",
                "GSM98329", "GSM98330", "GSM98331")
if (!all(sample_ids %in% colnames(expr))) stop("A required GSE4298 GSM is absent.")
expr <- expr[, sample_ids, drop = FALSE]
if (!nrow(expr) || any(is.infinite(expr), na.rm = TRUE)) stop("Invalid expression matrix.")

# GEO processing annotation identifies these as processed log2-ratio values.
# Preserve their scale; do not log-transform or quantile-normalize again.
sample_info <- data.frame(
  GSM = sample_ids,
  group = c("Control", "Control", "PTX_8h", "PTX_8h", "PTX_48h", "PTX_48h")
)
sample_info$group <- factor(sample_info$group,
                            levels = c("Control", "PTX_8h", "PTX_48h"))
stopifnot(identical(colnames(expr), sample_info$GSM))
write_csv(sample_info, file.path(qc_dir, "GSE4298_sample_manifest_used.csv"))

# QC: recompute within-group correlations. Low correlation is flagged,
# not silently used as a reason to remove a sample.
cor_mat <- cor(expr, use = "pairwise.complete.obs", method = "pearson")
write.csv(cor_mat, file.path(qc_dir, "GSE4298_sample_correlations_recomputed.csv"))
pairs <- list(
  Control = c("GSM98325", "GSM98327"),
  PTX_8h = c("GSM98328", "GSM98329"),
  PTX_48h = c("GSM98330", "GSM98331")
)
pair_qc <- bind_rows(lapply(names(pairs), function(g) {
  ids <- pairs[[g]]
  data.frame(group = g, sample_1 = ids[1], sample_2 = ids[2],
             pearson_r = cor_mat[ids[1], ids[2]])
}))
pair_qc$QC_flag <- ifelse(pair_qc$pearson_r < 0.5,
                          "low_within_group_correlation_review",
                          "no_low_correlation_flag")
write_csv(pair_qc, file.path(qc_dir, "GSE4298_within_group_correlation_QC.csv"))

sample_summary <- data.frame(
  GSM = colnames(expr), group = sample_info$group,
  n_nonmissing = colSums(!is.na(expr)),
  mean_expression = colMeans(expr, na.rm = TRUE),
  median_expression = apply(expr, 2, median, na.rm = TRUE),
  sd_expression = apply(expr, 2, sd, na.rm = TRUE)
)
write_csv(sample_summary, file.path(qc_dir, "GSE4298_sample_expression_summary.csv"))

# GPL1998 annotation.
gpl <- GEOquery::getGEO("GPL1998")
ann0 <- as.data.frame(GEOquery::Table(gpl), stringsAsFactors = FALSE)
if (!all(c("ID", "GENE NAME") %in% colnames(ann0))) {
  stop("GPL1998 annotation lacks ID or GENE NAME.")
}
gene_title <- if ("DESCRIPTION" %in% names(ann0)) {
  as.character(ann0[["DESCRIPTION"]])
} else {
  rep(NA_character_, nrow(ann0))
}
ann <- data.frame(
  probe_id = as.character(ann0[["ID"]]),
  gene_symbol = trimws(as.character(ann0[["GENE NAME"]])),
  gene_description = gene_title,
  stringsAsFactors = FALSE
) %>% distinct(probe_id, .keep_all = TRUE)

# limma: within-study group model and explicit PTX-minus-control contrasts.
design <- model.matrix(~ 0 + group, data = sample_info)
colnames(design) <- levels(sample_info$group)
contrast_matrix <- makeContrasts(
  PTX_8h_vs_Control = PTX_8h - Control,
  PTX_48h_vs_Control = PTX_48h - Control,
  PTX_48h_vs_PTX_8h = PTX_48h - PTX_8h,
  levels = design
)
fit <- lmFit(expr, design)
fit2 <- eBayes(contrasts.fit(fit, contrast_matrix))

extract_result <- function(coef_name) {
  tab <- topTable(fit2, coef = coef_name, number = Inf,
                  adjust.method = "BH", sort.by = "P")
  tab$probe_id <- rownames(tab)
  tab <- tab %>% left_join(ann, by = "probe_id") %>%
    relocate(probe_id, gene_symbol, gene_description)
  tab$nominal_DEG <- !is.na(tab$P.Value) &
    tab$P.Value < 0.05 & abs(tab$logFC) >= 1
  tab$FDR_DEG <- !is.na(tab$adj.P.Val) &
    tab$adj.P.Val < 0.05 & abs(tab$logFC) >= 1
  tab
}
res8 <- extract_result("PTX_8h_vs_Control")
res48 <- extract_result("PTX_48h_vs_Control")
res_time <- extract_result("PTX_48h_vs_PTX_8h")
write_csv(res8, file.path(out_dir, "GSE4298_PTX_8h_vs_Control_limma.csv"))
write_csv(res48, file.path(out_dir, "GSE4298_PTX_48h_vs_Control_limma.csv"))
write_csv(res_time, file.path(out_dir, "GSE4298_PTX_48h_vs_PTX_8h_limma.csv"))

summary_table <- bind_rows(
  data.frame(comparison = "PTX_8h_vs_Control", total_probes = nrow(res8),
             nominal_P_lt_0.05_abs_logFC_ge_1 = sum(res8$nominal_DEG, na.rm = TRUE),
             FDR_lt_0.05_abs_logFC_ge_1 = sum(res8$FDR_DEG, na.rm = TRUE)),
  data.frame(comparison = "PTX_48h_vs_Control", total_probes = nrow(res48),
             nominal_P_lt_0.05_abs_logFC_ge_1 = sum(res48$nominal_DEG, na.rm = TRUE),
             FDR_lt_0.05_abs_logFC_ge_1 = sum(res48$FDR_DEG, na.rm = TRUE)),
  data.frame(comparison = "PTX_48h_vs_PTX_8h", total_probes = nrow(res_time),
             nominal_P_lt_0.05_abs_logFC_ge_1 =
               sum(res_time$P.Value < 0.05 & abs(res_time$logFC) >= 1, na.rm = TRUE),
             FDR_lt_0.05_abs_logFC_ge_1 =
               sum(res_time$adj.P.Val < 0.05 & abs(res_time$logFC) >= 1, na.rm = TRUE))
)
write_csv(summary_table, file.path(out_dir, "GSE4298_limma_DEG_summary.csv"))

# Representative probe per gene is used only for gene-set comparisons.
best_probe <- function(x) {
  x %>% filter(!is.na(gene_symbol), gene_symbol != "") %>%
    group_by(gene_symbol) %>% arrange(P.Value, desc(abs(logFC)), .by_group = TRUE) %>%
    slice(1) %>% ungroup()
}
gene8 <- best_probe(res8)
gene48 <- best_probe(res48)
nom8 <- gene8 %>% filter(nominal_DEG)
nom48 <- gene48 %>% filter(nominal_DEG)
common <- inner_join(
  nom8 %>% select(gene_symbol, probe_id, logFC, P.Value, adj.P.Val),
  nom48 %>% select(gene_symbol, probe_id, logFC, P.Value, adj.P.Val),
  by = "gene_symbol", suffix = c("_8h", "_48h")
) %>%
  rename(GeneSymbol = gene_symbol,
         Probe_8h = probe_id_8h, logFC_8h = logFC_8h,
         PValue_8h = P.Value_8h, FDR_8h = adj.P.Val_8h,
         Probe_48h = probe_id_48h, logFC_48h = logFC_48h,
         PValue_48h = P.Value_48h, FDR_48h = adj.P.Val_48h) %>%
  mutate(Direction_8h = ifelse(logFC_8h > 0, "Up", "Down"),
         Direction_48h = ifelse(logFC_48h > 0, "Up", "Down"),
         Direction_concordant = Direction_8h == Direction_48h)
write_csv(common, file.path(out_dir, "Common_DEGs_GSE4298_8h_48h.csv"))

make_volcano <- function(tab, title, filename) {
  pdat <- tab %>% mutate(
    negLog10P = -log10(pmax(P.Value, .Machine$double.xmin)),
    category = case_when(
      P.Value < 0.05 & logFC >= 1 ~ "Upregulated",
      P.Value < 0.05 & logFC <= -1 ~ "Downregulated",
      TRUE ~ "Not selected"
    )
  )
  p <- ggplot(pdat, aes(logFC, negLog10P, color = category)) +
    geom_point(alpha = 0.65, size = 1.2) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
    scale_color_manual(values = c(Upregulated = "#C43C39",
                                  Downregulated = "#2878B5",
                                  "Not selected" = "grey75")) +
    labs(title = title,
         subtitle = "Probe-level limma results; nominal P < 0.05 and |log2FC| >= 1",
         x = "log2 fold change (PTX minus control)",
         y = expression(-log[10](P)), color = NULL) +
    theme_bw(base_size = 11) +
    theme(legend.position = "bottom", panel.grid.minor = element_blank())
  ggsave(filename, p, width = 7.2, height = 6, dpi = 300)
  p
}
make_volcano(res8, "GSE4298: Paclitaxel 8 h vs control",
             file.path(fig_dir, "GSE4298_volcano_8h.png"))
make_volcano(res48, "GSE4298: Paclitaxel 48 h vs control",
             file.path(fig_dir, "GSE4298_volcano_48h.png"))

limitations <- data.frame(
  item = c("Biological replication", "Control replicate correlation",
           "Statistical interpretation", "Normalization", "Batch correction"),
  finding = c("n=2 per group/time condition",
              paste0("Control Pearson r=", signif(pair_qc$pearson_r[pair_qc$group == "Control"], 3)),
              "Exploratory within-study inference; interpret small-n estimates cautiously",
              "GEO-provided processed log2 ratios; no RNA-seq normalization",
              "No pooled cross-study model or study-origin batch correction")
)
write_csv(limitations, file.path(qc_dir, "GSE4298_analysis_limitations.csv"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("GSE4298 limma workflow completed. Inspect QC flags before interpreting DEGs.")
