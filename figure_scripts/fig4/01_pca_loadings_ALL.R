#!/usr/bin/env Rscript
# ============================================================
# Fig4 — PCA gene loadings tables (and PCA scores + feature genes)
#   - computes PCA from ALL tumors (expression matrices + merged_ALL.csv)
#   - writes:
#       - pca_feature_genes_common.tsv
#       - pca_scores.tsv
#       - pca_loadings_with_genes.tsv
#       - pca_variance_explained.tsv
#       - pca_loadings_top50pos_top50neg_perPC.tsv
#
# Usage:
#   Rscript 01_pca_loadings_ALL.R <in_dir> <merged_dir> <out_dir> [top_mad_genes] [n_pcs]
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(irlba)
})

args <- commandArgs(trailingOnly = TRUE)

usage_and_quit <- function(exit_code = 1L) {
  cat(
    "\n",
    "Usage:\n",
    "  Rscript 01_pca_loadings_ALL.R <in_dir> <merged_dir> <out_dir> [top_mad_genes] [n_pcs]\n\n",
    "Example:\n",
    "  Rscript 01_pca_loadings_ALL.R data_local/deconvolution_input data_local/merged results/Fig4_PCA_expression 5000 10\n\n",
    sep = ""
  )
  quit(status = exit_code, save = "no")
}

if (length(args) < 3) {
  message("[ERROR] Missing required arguments.")
  usage_and_quit(2L)
}

in_dir <- args[1]
merged_dir <- args[2]
out_dir <- args[3]

top_mad_genes <- ifelse(length(args) >= 4, as.integer(args[4]), 5000)
n_pcs <- ifelse(length(args) >= 5, as.integer(args[5]), 10)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(out_dir)) stop("Could not create output directory: ", out_dir)

message("[INFO] Input dir:     ", in_dir)
message("[INFO] Merged dir:    ", merged_dir)
message("[INFO] Output dir:    ", out_dir)
message("[INFO] top_mad_genes: ", top_mad_genes)
message("[INFO] n_pcs:         ", n_pcs)

# ----------------------------
# Canonicalization helpers
# ----------------------------
canon_dataset <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.", "_", x)
  x <- gsub("_eset$", "", x)
  trimws(x)
}
canon_sample <- function(x) trimws(as.character(x))

strip_dataset_prefix <- function(sample, dataset) {
  sample <- as.character(sample)
  dataset <- as.character(dataset)
  s <- trimws(sample)
  s <- sub(paste0("^", dataset, "[_.]"), "", s)
  ds_us <- canon_dataset(dataset)
  s <- sub(paste0("^", ds_us, "[_.]"), "", s)
  trimws(s)
}

# ----------------------------
# Expression helpers
# ----------------------------
clean_gene_ids <- function(g) {
  g <- gsub("^X", "", g)
  g <- gsub("\\.\\d+$", "", g)
  g
}

should_log1p <- function(mat) {
  vals <- as.numeric(mat[seq_len(min(nrow(mat), 200)),
                        seq_len(min(ncol(mat), 50))])
  vals <- vals[is.finite(vals)]
  if (!length(vals)) return(FALSE)
  frac_int <- mean(abs(vals - round(vals)) < 1e-6)
  q99 <- as.numeric(quantile(vals, 0.99, na.rm = TRUE))
  (frac_int > 0.8 && q99 > 50)
}

zscore_genes <- function(mat) {
  mu <- rowMeans(mat, na.rm = TRUE)
  sdv <- rowSds(mat, na.rm = TRUE)
  sdv[sdv == 0 | !is.finite(sdv)] <- NA
  z <- (mat - mu) / sdv
  z[!is.finite(z)] <- 0
  z
}

top_by_mad <- function(mat, top_n = 5000) {
  if (top_n <= 0) return(rownames(mat))
  mads <- rowMads(mat, na.rm = TRUE)
  o <- order(mads, decreasing = TRUE)
  rownames(mat)[o[seq_len(min(top_n, length(o)))]]
}

read_expr_any <- function(path) {
  bn <- basename(path)
  sep <- "\t"
  if (grepl("\\.csv(\\.(gz|bgz))?$", bn, ignore.case = TRUE)) sep <- ","
  df <- fread(path, sep = sep, header = TRUE)
  rn <- df[[1]]
  mat <- as.matrix(df[, -1, with = FALSE])
  rownames(mat) <- rn
  storage.mode(mat) <- "numeric"
  mat
}

# ----------------------------
# Load merged_ALL.csv
# ----------------------------
merged_all_path <- file.path(merged_dir, "merged_ALL.csv")
if (!file.exists(merged_all_path)) stop("Expected merged_ALL.csv but not found: ", merged_all_path)
merged_all <- fread(merged_all_path)

pick_col <- function(nms, candidates) {
  nms_l <- tolower(nms)
  hit <- match(tolower(candidates), nms_l)
  hit <- hit[!is.na(hit)]
  if (length(hit)) return(hit[1])
  NA_integer_
}

nms <- names(merged_all)
ds_idx <- pick_col(nms, c("dataset", "cohort", "study", "source_id"))
sm_idx <- pick_col(nms, c("sample", "tumor", "tumor_id", "sample_id"))
sg_idx <- pick_col(nms, c("sample_global", "sample_key"))

if (is.na(ds_idx)) stop("merged_ALL.csv: could not find dataset column.")

if (!is.na(sm_idx)) {
  merged_all$dataset_raw <- merged_all[[ds_idx]]
  merged_all$sample_raw  <- merged_all[[sm_idx]]
} else if (!is.na(sg_idx)) {
  merged_all$dataset_raw <- merged_all[[ds_idx]]
  merged_all$sample_raw  <- sub("^.*::", "", as.character(merged_all[[sg_idx]]))
} else {
  stop("merged_ALL.csv: could not find a sample/tumor column.")
}

merged_all$dataset <- canon_dataset(merged_all$dataset_raw)
merged_all$sample  <- canon_sample(merged_all$sample_raw)
merged_all$sample  <- strip_dataset_prefix(merged_all$sample, merged_all$dataset)
merged_all$sample_key <- paste(merged_all$dataset, merged_all$sample, sep = "::")

message("[LOAD] merged_ALL rows: ", nrow(merged_all))

# ----------------------------
# Discover expression datasets
# ----------------------------
is_expr_matrix_file <- function(bn) {
  is_matrix <- grepl("^(bulk_data|expression)_", bn)
  is_meta   <- grepl("^(bulk_meta|expression_meta)_", bn)
  has_ext   <- grepl("\\.(tsv|csv|txt)(\\.(gz|bgz))?$", bn, ignore.case = TRUE)
  is_matrix && !is_meta && has_ext
}

all_files <- list.files(in_dir, full.names = TRUE)
data_files <- all_files[vapply(basename(all_files), is_expr_matrix_file, logical(1))]
if (!length(data_files)) stop("No expression matrix files found in: ", in_dir)

get_dataset_id_raw <- function(path) {
  bn <- basename(path)
  x <- sub("^(bulk_data|expression)_", "", bn)
  x <- sub("\\.(tsv|csv|txt)(\\.(gz|bgz))?$", "", x)
  x
}

datasets_raw <- vapply(data_files, get_dataset_id_raw, character(1))
datasets <- canon_dataset(datasets_raw)

dup <- duplicated(datasets)
if (any(dup)) {
  message("WARNING: Duplicate canonical dataset IDs; keeping first occurrence for: ",
          paste(unique(datasets[dup]), collapse = ", "))
  data_files <- data_files[!dup]
  datasets   <- datasets[!dup]
}
names(data_files) <- datasets

message("[LOAD] Expression matrix files detected:")
message(paste(" -", basename(data_files), collapse = "\n"))

# ----------------------------
# Read expression, MAD filter, z-score within dataset, combine
# ----------------------------
expr_list_raw <- list()

for (ds in sort(datasets)) {
  message("\n[LOAD] ", ds)
  mat <- read_expr_any(data_files[[ds]])

  if (nrow(mat) < ncol(mat)) {
    mat <- t(mat)
    message("  [expr] Transposed to genes x samples")
  }
  message("  [expr] dim genes x samples = ", nrow(mat), " x ", ncol(mat))

  rownames(mat) <- clean_gene_ids(rownames(mat))
  colnames(mat) <- canon_sample(colnames(mat))
  mat[!is.finite(mat)] <- NA

  if (should_log1p(mat)) {
    message("  [norm] Count-like detected; applying log1p.")
    mat <- log1p(mat)
  } else {
    message("  [norm] No transform (continuous/log-scale assumed).")
  }

  mat <- mat[rowMeans(is.na(mat)) < 0.2, , drop = FALSE]
  keep <- top_by_mad(mat, top_n = top_mad_genes)
  mat <- mat[keep, , drop = FALSE]

  expr_list_raw[[ds]] <- mat
}

common_genes <- Reduce(intersect, lapply(expr_list_raw, rownames))
message("\n[INFO] Common genes across datasets (after MAD filter): ", length(common_genes))
if (length(common_genes) < 500) stop("Too few common genes. Increase top_mad_genes or set top_mad_genes=0.")

# ---- NEW: Export the PCA feature gene set ----
feature_out <- file.path(out_dir, "pca_feature_genes_common.tsv")
fwrite(data.table(gene = sort(common_genes)), feature_out, sep = "\t")
message("[SAVE] ", feature_out, " (n=", length(common_genes), ")")

expr_list_z <- list()
for (ds in sort(datasets)) {
  mat <- expr_list_raw[[ds]][common_genes, , drop = FALSE]
  z <- zscore_genes(mat)
  colnames(z) <- paste(ds, colnames(z), sep = "::")
  expr_list_z[[ds]] <- z
}

expr_z <- do.call(cbind, expr_list_z)  # genes x samples
message("[INFO] Combined z-scored matrix dim (genes x samples): ", nrow(expr_z), " x ", ncol(expr_z))

# ----------------------------
# Intersect samples with merged_ALL metadata
# ----------------------------
keep_keys <- intersect(colnames(expr_z), merged_all$sample_key)
message("[INFO] Samples with metadata (intersection): ", length(keep_keys))
if (length(keep_keys) < (n_pcs + 5)) stop("Too few samples after intersecting with merged_ALL metadata.")

expr_z <- expr_z[, keep_keys, drop = FALSE]

# ----------------------------
# PCA
# ----------------------------
X <- t(expr_z)  # samples x genes
if (is.null(colnames(X)) || all(grepl("^[0-9]+$", colnames(X)))) colnames(X) <- rownames(expr_z)

set.seed(1)
pca <- prcomp_irlba(X, n = n_pcs, center = FALSE, scale. = FALSE)
ve <- (pca$sdev^2) / sum(pca$sdev^2)

# ---- NEW: Export PCA scores (PC coords per sample) ----
scores <- as.data.frame(pca$x)
scores$sample_key <- rownames(scores)
# attach minimal identifiers (handy for plotting / debugging)
meta_m <- merged_all[match(scores$sample_key, merged_all$sample_key), .(dataset, sample, sample_key)]
scores <- cbind(scores, as.data.frame(meta_m)[, c("dataset","sample"), drop = FALSE])

scores_out <- file.path(out_dir, "pca_scores.tsv")
fwrite(scores, scores_out, sep = "\t")
message("[SAVE] ", scores_out)

# ----------------------------
# Export PCA scores (needed for 04_pca_plots.R)
# ----------------------------
scores <- as.data.frame(pca$x)

# Ensure we have real sample keys (DATASET::SAMPLE)
# X rows should be samples; rownames(X) should be colnames(expr_z)
if (!is.null(rownames(X)) && length(rownames(X)) == nrow(scores)) {
  scores$sample_key <- rownames(X)
} else {
  # fallback: use colnames(expr_z) (samples) if available
  if (!is.null(colnames(expr_z)) && length(colnames(expr_z)) == nrow(scores)) {
    scores$sample_key <- colnames(expr_z)
  } else {
    stop("Could not assign sample_key to PCA scores: no rownames(X) and no matching colnames(expr_z).")
  }
}

# Optional: also split dataset/sample (convenient for debugging)
tmp <- tstrsplit(scores$sample_key, "::", fixed = TRUE)
scores$dataset <- tmp[[1]]
scores$sample  <- tmp[[2]]

scores_out <- file.path(out_dir, "pca_scores.tsv")
fwrite(as.data.table(scores), scores_out, sep = "\t")
message("[SAVE] ", scores_out)

# ----------------------------
# Loadings
# ----------------------------
loadings <- as.data.frame(pca$rotation)
loadings$gene <- colnames(X)
if (all(grepl("^[0-9]+$", loadings$gene))) stop("Loadings gene names are numeric; colnames(X) are wrong.")
loadings$gene <- as.character(loadings$gene)

# ----------------------------
# Export loadings + variance explained
# ----------------------------
loadings_out <- file.path(out_dir, "pca_loadings_with_genes.tsv")
fwrite(loadings, loadings_out, sep = "\t")
message("[SAVE] ", loadings_out)

ve_out <- file.path(out_dir, "pca_variance_explained.tsv")
fwrite(data.table(PC = paste0("PC", seq_along(ve)), var_explained = ve), ve_out, sep = "\t")
message("[SAVE] ", ve_out)

# ----------------------------
# Export top +/- loadings per PC
# ----------------------------
export_top_loadings_per_pc <- function(load_df, pcs, top_n = 50, out_file) {
  stopifnot("gene" %in% names(load_df))
  out_list <- list()

  for (pc in pcs) {
    if (!(pc %in% names(load_df))) next

    tmp <- data.table(
      pc      = pc,
      gene    = as.character(load_df$gene),
      loading = as.numeric(load_df[[pc]])
    )
    tmp <- tmp[is.finite(loading)]

    pos <- tmp[order(-loading)][1:min(top_n, .N)]
    pos[, direction := "positive"]

    neg <- tmp[order(loading)][1:min(top_n, .N)]
    neg[, direction := "negative"]

    out_list[[pc]] <- rbind(pos, neg, fill = TRUE)
  }

  out_dt <- rbindlist(out_list, fill = TRUE)
  out_dt <- out_dt[order(pc, direction, ifelse(direction == "positive", -loading, loading))]
  fwrite(out_dt, out_file, sep = "\t")
  invisible(out_dt)
}

pc_all <- paste0("PC", seq_len(n_pcs))
top_loadings_out <- file.path(out_dir, "pca_loadings_top50pos_top50neg_perPC.tsv")
export_top_loadings_per_pc(loadings, pcs = pc_all, top_n = 50, out_file = top_loadings_out)
message("[SAVE] ", top_loadings_out)

message("\n✅ Fig4 PCA tables complete. Outputs in: ", out_dir)
