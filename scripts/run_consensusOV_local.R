#!/usr/bin/env Rscript
# ============================================================
# ConsensusOV subtyping for a single bulk dataset
# (Snakemake-friendly, one-dataset-per-run)
#
# Purpose:
#   Run consensusOV subtyping on a single bulk expression matrix
#   provided as a TSV file, producing subtype calls, subtype
#   probabilities (IMR/DIF/PRO/MES), and a classification margin
#   for each sample.
#
#   This script is designed to be:
#     - Stateless and Snakemake-compatible
#     - Free of hardcoded paths or dataset lists
#     - Robust to missing probabilities and ID mapping issues
#
# Inputs (command-line options):
#   --dataset    : dataset name (used for logging only)
#   --in_tsv     : input TSV (rows = genes, cols = samples;
#                  first column must be 'Gene')
#   --out_tsv    : output TSV path
#   --id_type    : gene ID type in input ('SYMBOL' or 'ENTREZID')
#   --log2_if_gt : if max(expr) > threshold, apply log2(x + 1)
#
# Outputs:
#   - TSV with columns:
#       sample, subtype, IMR, DIF, PRO, MES, margin
#
# Notes:
#   - Requires ENTREZ IDs internally (as required by consensusOV)
#   - No low-overlap rescue logic is enabled by default
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
  library(consensusOV)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(data.table)
})

# ------------------------------------------------------------
# Define and parse command-line options
# ------------------------------------------------------------
option_list <- list(
  make_option("--dataset", type="character", default="DATASET",
              help="Dataset name for logging [default %default]"),
  make_option("--in_tsv", type="character",
              help="Input TSV: rows=genes, cols=samples; first col 'Gene'"),
  make_option("--out_tsv", type="character",
              help="Output TSV path"),
  make_option("--id_type", type="character", default="SYMBOL",
              help="Gene ID type in input rownames: SYMBOL or ENTREZID [default %default]"),
  make_option("--log2_if_gt", type="double", default=1000,
              help="If max(expr) > this, apply log2(x+1) [default %default]"),
  make_option("--remove_using_cutoff", action="store_true", default=FALSE,
              help="Enable margin cutoff behavior in consensusOV"),
  make_option("--percentage_dataset_removed", type="double", default=0.75,
              help="If cutoff enabled, fraction to set NA [default %default]")
)

opt <- parse_args(OptionParser(option_list = option_list))
ds <- opt$dataset

# Helper for consistent logging
msg <- function(...) message(sprintf("[%s] %s", ds, sprintf(...)))

# ------------------------------------------------------------
# Validate inputs
# ------------------------------------------------------------
stopifnot(!is.null(opt$in_tsv), !is.null(opt$out_tsv))
if (!file.exists(opt$in_tsv)) stop("Missing file: ", opt$in_tsv)

# ------------------------------------------------------------
# Load expression matrix (Gene + samples)
# ------------------------------------------------------------
msg("Loading: %s", opt$in_tsv)
dt <- fread(opt$in_tsv)

if (!"Gene" %in% names(dt)) {
  names(dt)[1] <- "Gene"
}

genes <- as.character(dt$Gene)
expr <- as.data.frame(dt[, setdiff(names(dt), "Gene"), with = FALSE])
rownames(expr) <- genes

# Ensure numeric matrix
expr_mat <- as.matrix(expr)
storage.mode(expr_mat) <- "double"

# ------------------------------------------------------------
# Conditional log2 transformation (auto-detect linear-scale inputs)
#   If the matrix maximum exceeds `log2_if_gt`, assume the data are
#   not log-transformed and convert to log2(expr + 1) for ConsensusOV.
# ------------------------------------------------------------
mx <- suppressWarnings(max(expr_mat, na.rm = TRUE))
if (is.finite(mx) && mx > opt$log2_if_gt) {
  msg("Applying log2(expr+1): max=%.2f exceeds threshold (log2_if_gt=%.2f).", mx, opt$log2_if_gt)
  expr_mat <- log2(expr_mat + 1)
} else {
  msg("Skipping log2 transform: max=%.2f ≤ threshold (log2_if_gt=%.2f).", mx, opt$log2_if_gt)
}

# Drop rows with non-finite values
keep_finite <- apply(expr_mat, 1, function(x) all(is.finite(x)))
expr_mat <- expr_mat[keep_finite, , drop = FALSE]

samples <- colnames(expr_mat)
msg("Prepared matrix: %d genes x %d samples", nrow(expr_mat), ncol(expr_mat))

# ------------------------------------------------------------
# Map gene identifiers to ENTREZ IDs (required by consensusOV)
# ------------------------------------------------------------
id_type <- toupper(opt$id_type)
entrez_ids <- NULL

if (id_type == "ENTREZID") {
  entrez_ids <- rownames(expr_mat)

} else if (id_type == "SYMBOL") {
  msg("Mapping SYMBOL -> ENTREZID.")
  entrez_ids <- AnnotationDbi::mapIds(
    org.Hs.eg.db,
    keys = rownames(expr_mat),
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
  )
  keep <- !is.na(entrez_ids)
  expr_mat <- expr_mat[keep, , drop = FALSE]
  entrez_ids <- as.character(entrez_ids[keep])

} else {
  stop("Unsupported --id_type: ", opt$id_type, " (use SYMBOL or ENTREZID)")
}

# Handle edge case: no genes after mapping
if (nrow(expr_mat) == 0) {
  msg("0 genes after mapping; writing empty output and exiting.")
  dir.create(dirname(opt$out_tsv), recursive = TRUE, showWarnings = FALSE)
  fwrite(data.frame(), opt$out_tsv, sep = "\t")
  quit(status = 0)
}

# De-duplicate ENTREZ IDs (keep first occurrence)
dup <- duplicated(entrez_ids)
if (any(dup)) {
  expr_mat <- expr_mat[!dup, , drop = FALSE]
  entrez_ids <- entrez_ids[!dup]
  msg("Dropped %d duplicated Entrez IDs (kept first occurrence).", sum(dup))
}

# ------------------------------------------------------------
# Run consensusOV subtyping
# ------------------------------------------------------------
msg("Running get.consensus.subtypes() ...")
sts <- consensusOV::get.consensus.subtypes(
  expression.matrix = expr_mat,
  entrez.ids = entrez_ids,
  remove.using.cutoff = opt$remove_using_cutoff,
  percentage.dataset.removed = opt$percentage_dataset_removed
)

# ------------------------------------------------------------
# Extract subtype calls and probabilities
# ------------------------------------------------------------
subtype_raw <- as.character(sts$consensusOV.subtypes)
subtype_short <- sub("_consensus$", "", subtype_raw)

# Random forest probabilities
probs <- sts$rf.probs
probs <- as.data.frame(probs)

# rf.probs may lack rownames; enforce sample IDs
if (is.null(rownames(probs)) || length(rownames(probs)) == 0) {
  msg("rf.probs had no rownames; assigning sample IDs explicitly.")
  rownames(probs) <- samples
}

# Ensure row order matches samples
if (!all(samples %in% rownames(probs))) {
  msg("WARNING: some samples not found in rf.probs rownames; forcing by position.")
  rownames(probs) <- samples
}
probs <- probs[samples, , drop = FALSE]

# Standardize probability column names
colnames(probs) <- sub("_consensus$", "", colnames(probs))
expected <- c("IMR", "DIF", "PRO", "MES")

missing_cols <- setdiff(expected, colnames(probs))
for (mc in missing_cols) probs[[mc]] <- NA_real_
probs <- probs[, expected, drop = FALSE]

# Classification margin (difference between top two subtype probs)
marg <- tryCatch(
  consensusOV::margin(as.matrix(sts$rf.probs)),
  error = function(e) rep(NA_real_, length(samples))
)
marg <- as.numeric(marg)
if (length(marg) != length(samples)) marg <- rep(NA_real_, length(samples))

# ------------------------------------------------------------
# Assemble output table
# ------------------------------------------------------------
out_df <- data.frame(
  sample = samples,
  subtype = subtype_short,
  IMR = as.numeric(probs$IMR),
  DIF = as.numeric(probs$DIF),
  PRO = as.numeric(probs$PRO),
  MES = as.numeric(probs$MES),
  margin = marg,
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------
# Write output
# ------------------------------------------------------------
dir.create(dirname(opt$out_tsv), recursive = TRUE, showWarnings = FALSE)
fwrite(out_df, opt$out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
msg("Saved -> %s", opt$out_tsv)
