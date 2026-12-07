# 01_prepare_GSE5258_RMA.R
# Reprocess the pre-specified MCF7 matched CEL pair from GSE5258.
# This is a descriptive n=1-per-condition comparison, not inferential DE.
# Run from repository root before scripts/02_metadata_extraction.R.

required <- c("GEOquery", "Biobase", "affy", "readr")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))

suppressPackageStartupMessages({
  library(GEOquery)
  library(Biobase)
  library(affy)
  library(readr)
})

root <- normalizePath(".", winslash = "/", mustWork = TRUE)
raw_dir <- file.path(root, "data", "raw", "GSE5258_RMA")
processed_dir <- file.path(root, "data", "processed")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(processed_dir, recursive = TRUE, showWarnings = FALSE)

# GEO sample records identify GSM119037 as the MCF7 DMSO vehicle control
# (6 h) and GSM119039 as MCF7 + 100 nM paclitaxel in DMSO (6 h).
gsm <- c("GSM119037", "GSM119039")
urls <- c(
  GSM119037 = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM119nnn/GSM119037/suppl/GSM119037.CEL.gz",
  GSM119039 = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM119nnn/GSM119039/suppl/GSM119039.CEL.gz"
)

cel_files <- setNames(file.path(raw_dir, paste0(gsm, ".CEL.gz")), gsm)
for (id in gsm) {
  dest <- cel_files[[id]]
  if (!file.exists(dest) || file.info(dest)$size < 1000) {
    message("Downloading raw CEL: ", id)
    status <- utils::download.file(urls[[id]], destfile = dest, mode = "wb", quiet = FALSE)
    if (!identical(status, 0L) || !file.exists(dest) || file.info(dest)$size < 1000) {
      stop("Failed to download a valid CEL file for ", id)
    }
  }
}

# The selected pair is processed together with RMA. Because this is a single
# pair, the resulting fold changes are descriptive only.
ab <- affy::ReadAffy(filenames = unname(cel_files), verbose = TRUE)
if (length(Biobase::sampleNames(ab)) != 2L) stop("Expected exactly two CEL arrays.")
Biobase::sampleNames(ab) <- gsm
eset <- affy::rma(ab)
mat <- Biobase::exprs(eset)
if (!all(gsm %in% colnames(mat))) stop("RMA matrix does not contain both requested GSMs.")
mat <- mat[, gsm, drop = FALSE]

out <- data.frame(probe_id = rownames(mat), mat, check.names = FALSE)
readr::write_csv(
  out,
  file.path(processed_dir, "GSE5258_RMA_expression_matrix.csv"),
  na = ""
)

provenance <- data.frame(
  GSM = gsm,
  role = c("MCF7 DMSO vehicle control, 6 h", "MCF7 100 nM paclitaxel, 6 h, DMSO vehicle"),
  raw_file = basename(unname(cel_files)),
  raw_file_bytes = as.numeric(file.info(unname(cel_files))$size),
  preprocessing = "RMA applied jointly to the two selected CEL arrays",
  analysis_role = "descriptive_only_n1_per_condition",
  stringsAsFactors = FALSE
)
readr::write_csv(
  provenance,
  file.path(processed_dir, "GSE5258_RMA_provenance.csv")
)

saveRDS(eset, file.path(processed_dir, "GSE5258_RMA_expression_set.rds"))
message("GSE5258 RMA preprocessing completed: ", nrow(mat), " probes x ", ncol(mat), " samples.")
