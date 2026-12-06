# 04_gse4298_limma.R
# GSE4298 within-study differential expression.
# Two biological samples per group: low-n results require caution.
# GEO Series Matrix expression values are modelled as supplied; no RNA-seq
# normalization (TMM/voom) is applied to this microarray dataset.

pkgs <- c("GEOquery", "Biobase", "limma", "dplyr", "readr", "tibble")
missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install packages: ", paste(missing, collapse = ", "))

suppressPackageStartupMessages({
  library(GEOquery); library(Biobase); library(limma)
  library(dplyr); library(readr); library(tibble)
})

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
raw_dir <- file.path(root, "data", "raw")
out_dir <- file.path(root, "results", "differential_expression", "GSE4298")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

geo <- getGEO("GSE4298", GSEMatrix = TRUE, getGPL = TRUE, destdir = raw_dir)
if (inherits(geo, "ExpressionSet")) {
  eset <- geo
} else if (is.list(geo) && length(geo) && inherits(geo[[1]], "ExpressionSet")) {
  eset <- geo[[1]]
} else stop("Unexpected GSE4298 GEOquery object.")

if (annotation(eset) != "GPL1998") stop("Expected platform GPL1998.")
expr <- exprs(eset)
if (ncol(expr) != 6L) stop("Expected six selected GSE4298 samples.")

sample_info <- tibble::tribble(
  ~GSM,       ~group,    ~time_h, ~dose_nM,
  "GSM98325", "Control", NA_real_, NA_real_,
  "GSM98327", "Control", NA_real_, NA_real_,
  "GSM98328", "PTX_8h",  8, 100,
  "GSM98329", "PTX_8h",  8, 100,
  "GSM98330", "PTX_48h", 48, 100,
  "GSM98331", "PTX_48h", 48, 100
)
if (!setequal(colnames(expr), sample_info$GSM)) {
  stop("Expression columns do not match the pre-specified GSM manifest.")
}
sample_info <- sample_info[match(colnames(expr), sample_info$GSM), ]
stopifnot(identical(sample_info$GSM, colnames(expr)))
sample_info$group <- factor(sample_info$group,
                            levels = c("Control", "PTX_8h", "PTX_48h"))
write_csv(sample_info, file.path(out_dir, "GSE4298_sample_info.csv"))

if (any(!is.finite(expr))) stop("Non-finite expression values detected.")
saveRDS(expr, file.path(root, "data", "processed",
                        "GSE4298_expression_matrix.rds"))

design <- model.matrix(~ 0 + group, data = sample_info)
colnames(design) <- levels(sample_info$group)
contrasts <- makeContrasts(
  PTX_8h_vs_Control = PTX_8h - Control,
  PTX_48h_vs_Control = PTX_48h - Control,
  levels = design
)
fit <- lmFit(expr, design)
fit <- eBayes(contrasts.fit(fit, contrasts))

deg8 <- topTable(fit, coef = "PTX_8h_vs_Control", number = Inf,
                 adjust.method = "BH", sort.by = "P") |>
  as.data.frame() |>
  tibble::rownames_to_column("ProbeID")
deg48 <- topTable(fit, coef = "PTX_48h_vs_Control", number = Inf,
                  adjust.method = "BH", sort.by = "P") |>
  as.data.frame() |>
  tibble::rownames_to_column("ProbeID")

ann <- as.data.frame(fData(eset))
ann$ProbeID <- rownames(ann)
needed <- c("ProbeID", "GENE NAME", "DESCRIPTION")
if (!all(needed %in% names(ann))) {
  stop("GPL1998 annotation is missing required columns.")
}
ann <- ann |>
  transmute(ProbeID = as.character(ProbeID),
            GeneSymbol = as.character(.data[["GENE NAME"]]),
            GeneDescription = as.character(.data[["DESCRIPTION"]])) |>
  distinct(ProbeID, .keep_all = TRUE)

deg8 <- left_join(deg8, ann, by = "ProbeID")
deg48 <- left_join(deg48, ann, by = "ProbeID")
write_csv(deg8, file.path(out_dir, "GSE4298_PTX_8h_vs_Control_annotated.csv"))
write_csv(deg48, file.path(out_dir, "GSE4298_PTX_48h_vs_Control_annotated.csv"))

# Thresholded outputs are supplementary subsets, not the input to the
# cross-dataset overlap unless explicitly selected by the analyst.
sig8 <- filter(deg8, !is.na(adj.P.Val), adj.P.Val < 0.05, abs(logFC) > 1)
sig48 <- filter(deg48, !is.na(adj.P.Val), adj.P.Val < 0.05, abs(logFC) > 1)
write_csv(sig8, file.path(out_dir, "GSE4298_PTX_8h_vs_Control_FDR05_logFC1.csv"))
write_csv(sig48, file.path(out_dir, "GSE4298_PTX_48h_vs_Control_FDR05_logFC1.csv"))
write_csv(tibble(
  comparison = c("PTX_8h_vs_Control", "PTX_48h_vs_Control"),
  n_probes = c(nrow(deg8), nrow(deg48)),
  n_FDR05_absLogFC1 = c(nrow(sig8), nrow(sig48))
), file.path(out_dir, "GSE4298_DEG_summary.csv"))

message("GSE4298 limma analysis completed: ", out_dir)
