# 04_limma_GSE4298.R
# Primary within-study limma analysis for GSE4298 (MCF7, GPL1998).
# GEO provides processed GenePix log2 ratios. Analyze as supplied.
# No second normalization, TMM, edgeR filtering, voom, cross-study pooling,
# or cross-study batch correction.
# Run from repository root: source("scripts/04_limma_GSE4298.R")

pkgs <- c("GEOquery", "Biobase", "limma", "dplyr", "readr", "ggplot2")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install: ", paste(missing, collapse = ", "))
suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(dplyr); library(readr); library(ggplot2)
})

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
out <- file.path(root, "results", "differential_expression", "GSE4298")
fig <- file.path(root, "figures", "differential_expression")
raw <- file.path(root, "data", "raw")
processed <- file.path(root, "data", "processed")
for (x in c(out, fig, raw, processed)) dir.create(x, recursive = TRUE, showWarnings = FALSE)

geo <- getGEO("GSE4298", GSEMatrix = TRUE, getGPL = TRUE, destdir = raw)
esets <- if (inherits(geo, "ExpressionSet")) list(geo) else
  geo[vapply(geo, methods::is, logical(1), "ExpressionSet")]
if (!length(esets)) stop("No ExpressionSet returned.")
platforms <- vapply(esets, function(x) as.character(annotation(x)), character(1))
ii <- which(platforms == "GPL1998")
if (length(ii) != 1) stop("Expected one GPL1998 ExpressionSet; got: ", paste(platforms, collapse = ", "))
eset <- esets[[ii]]
expr <- exprs(eset)
if (ncol(expr) != 6) stop("Expected six samples; found ", ncol(expr))
message("GEO processing: ", paste(unique(pData(eset)$data_processing), collapse = " | "))

sample_info <- data.frame(
  GSM = c("GSM98325", "GSM98327", "GSM98328", "GSM98329", "GSM98330", "GSM98331"),
  group = c("Control", "Control", "PTX_8h", "PTX_8h", "PTX_48h", "PTX_48h")
)
if (!all(sample_info$GSM %in% colnames(expr))) stop("A specified GSM is missing.")
expr <- expr[, sample_info$GSM, drop = FALSE]
stopifnot(identical(colnames(expr), sample_info$GSM))
sample_info$group <- factor(sample_info$group, levels = c("Control", "PTX_8h", "PTX_48h"))
write_csv(sample_info, file.path(out, "GSE4298_sample_info.csv"))
saveRDS(expr, file.path(processed, "GSE4298_expression_matrix.rds"))

cor_mat <- cor(expr, use = "pairwise.complete.obs")
write.csv(cor_mat, file.path(out, "GSE4298_sample_correlations.csv"), row.names = TRUE)
pairs <- combn(colnames(expr), 2, simplify = FALSE)
pair_qc <- bind_rows(lapply(pairs, function(z) {
  x <- expr[, z[1]]; y <- expr[, z[2]]; ok <- complete.cases(x, y)
  data.frame(sample1 = z[1], sample2 = z[2], n_shared_probes = sum(ok),
             pearson_r = if (sum(ok) >= 3) cor(x[ok], y[ok]) else NA_real_)
}))
write_csv(pair_qc, file.path(out, "GSE4298_pairwise_QC_statistics.csv"))
control_r <- cor_mat["GSM98325", "GSM98327"]
if (is.finite(control_r) && control_r < 0.5)
  warning("Low control replicate correlation (r = ", round(control_r, 3), "); interpret cautiously.")

design <- model.matrix(~ 0 + group, data = sample_info)
colnames(design) <- levels(sample_info$group)
fit <- lmFit(expr, design)
cm <- makeContrasts(
  PTX_8h_vs_Control = PTX_8h - Control,
  PTX_48h_vs_Control = PTX_48h - Control,
  levels = design
)
fit2 <- eBayes(contrasts.fit(fit, cm))

fd <- as.data.frame(fData(eset)); fd$probe_id <- rownames(fd)
find_col <- function(x, candidates) {
  exact <- candidates[candidates %in% names(x)]
  if (length(exact)) return(exact[1])
  nm <- toupper(gsub("[^A-Z0-9]", "", names(x)))
  ca <- toupper(gsub("[^A-Z0-9]", "", candidates))
  m <- match(ca, nm); m <- m[!is.na(m)]
  if (!length(m)) return(NA_character_)
  names(x)[m[1]]
}
sym <- find_col(fd, c("GENE NAME", "Gene Symbol", "GeneSymbol", "SYMBOL"))
desc <- find_col(fd, c("DESCRIPTION", "Gene Description", "GENE TITLE"))
if (is.na(sym)) stop("Could not identify GPL1998 gene-symbol column.")
ann <- data.frame(
  probe_id = fd$probe_id,
  gene_name = as.character(fd[[sym]]),
  gene_description = if (!is.na(desc)) as.character(fd[[desc]]) else NA_character_
)

export_one <- function(coef, filename) {
  z <- topTable(fit2, coef = coef, number = Inf, adjust.method = "BH", sort.by = "P")
  z$probe_id <- rownames(z)
  z <- z %>% left_join(ann, by = "probe_id") %>%
    select(probe_id, gene_name, gene_description, logFC, AveExpr, t, P.Value, adj.P.Val, B)
  write_csv(z, file.path(out, filename))
  z
}
d8 <- export_one("PTX_8h_vs_Control", "GSE4298_PTX_8h_vs_Control.csv")
d48 <- export_one("PTX_48h_vs_Control", "GSE4298_PTX_48h_vs_Control.csv")

summarize_one <- function(z, label) {
  nom <- z %>% filter(P.Value < 0.05, abs(logFC) >= 1)
  fdr <- z %>% filter(adj.P.Val < 0.05, abs(logFC) >= 1)
  data.frame(
    comparison = label, total_probes_tested = nrow(z),
    nominal_P_probes = nrow(nom), nominal_P_up = sum(nom$logFC > 0, na.rm = TRUE),
    nominal_P_down = sum(nom$logFC < 0, na.rm = TRUE),
    nominal_P_unique_symbols = n_distinct(nom$gene_name[!is.na(nom$gene_name) & trimws(nom$gene_name) != ""]),
    FDR_probes = nrow(fdr), FDR_up = sum(fdr$logFC > 0, na.rm = TRUE),
    FDR_down = sum(fdr$logFC < 0, na.rm = TRUE),
    FDR_unique_symbols = n_distinct(fdr$gene_name[!is.na(fdr$gene_name) & trimws(fdr$gene_name) != ""])
  )
}
write_csv(bind_rows(summarize_one(d8, "PTX_8h_vs_Control"),
                    summarize_one(d48, "PTX_48h_vs_Control")),
          file.path(out, "GSE4298_DEG_summary.csv"))

pd <- bind_rows(d8 %>% mutate(comparison = "PTX 8 h vs Control"),
                d48 %>% mutate(comparison = "PTX 48 h vs Control")) %>%
  mutate(neglog10P = -log10(pmax(P.Value, .Machine$double.xmin)),
         status = case_when(P.Value < .05 & logFC >= 1 ~ "Upregulated",
                            P.Value < .05 & logFC <= -1 ~ "Downregulated",
                            TRUE ~ "Not selected"))
p <- ggplot(pd, aes(logFC, neglog10P, colour = status)) +
  geom_point(alpha = .65, size = .8) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(.05), linetype = "dashed") +
  facet_wrap(~comparison, nrow = 1) +
  scale_colour_manual(values = c(Upregulated = "#C43C39", Downregulated = "#2878B5", "Not selected" = "grey75")) +
  labs(title = "GSE4298: Paclitaxel-associated expression changes",
       subtitle = "Nominal selection: raw P < 0.05 and |logFC| >= 1; BH-adjusted P-values reported separately",
       x = expression(log[2]~fold~change), y = expression(-log[10]~(raw~P-value)),
       colour = "Probe classification") +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = .5),
        plot.subtitle = element_text(hjust = .5), strip.text = element_text(face = "bold"),
        legend.position = "bottom", panel.grid.minor = element_blank())
ggsave(file.path(fig, "GSE4298_limma_volcano_8h_48h.svg"), p, width = 13, height = 6, device = "svg")
ggsave(file.path(fig, "GSE4298_limma_volcano_8h_48h.png"), p, width = 13, height = 6, dpi = 300)
message("GSE4298 limma workflow completed.")
