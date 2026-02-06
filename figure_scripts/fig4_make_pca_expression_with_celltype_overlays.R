#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(irlba)
  library(ggplot2)
  library(tidyr)
  library(dplyr)
  library(scales)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)

in_dir <- ifelse(length(args) >= 1, args[1],
  "/local/storage/Stephanie/CU/HGSC_subtype_deconvolution/Fig3_Snakemake_TEST/data_local/deconvolution_input"
)
merged_dir <- ifelse(length(args) >= 2, args[2],
  "/local/storage/Stephanie/CU/HGSC_subtype_deconvolution/Fig3_Snakemake_TEST/data_local/merged"
)
out_dir <- ifelse(length(args) >= 3, args[3],
  "/local/storage/Stephanie/CU/HGSC_subtype_deconvolution/Fig3_Snakemake_TEST/results/Fig4_PCA_expression"
)

top_mad_genes <- ifelse(length(args) >= 4, as.integer(args[4]), 5000)
n_pcs <- ifelse(length(args) >= 5, as.integer(args[5]), 10)

# ---- Ensure output directory exists ----
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(out_dir)) {
  stop("Could not create output directory: ", out_dir,
       "\nCheck permissions and that the parent path exists.")
}

message("Input dir:     ", in_dir)
message("Merged dir:    ", merged_dir)
message("Output dir:    ", out_dir)
message("top_mad_genes: ", top_mad_genes)
message("n_pcs:         ", n_pcs)

# ---- Save helpers: PDF + PNG + TIFF ----

save_plot_3fmt <- function(plot, out_dir, stem,
                           width, height,
                           dpi_png = 400,
                           dpi_tiff = 400,
                           tiff_compression = "lzw") {

  # PDF
  ggsave(
    filename = file.path(out_dir, paste0(stem, ".pdf")),
    plot = plot,
    width = width, height = height,
    useDingbats = FALSE
  )

  # PNG
  ggsave(
    filename = file.path(out_dir, paste0(stem, ".png")),
    plot = plot,
    width = width, height = height,
    dpi = dpi_png
  )

  # TIFF (journals like LZW)
  ggsave(
    filename = file.path(out_dir, paste0(stem, ".tiff")),
    plot = plot,
    width = width, height = height,
    dpi = dpi_tiff,
    compression = tiff_compression
  )
}

# ----------------------------
# Canonicalization helpers
# ----------------------------
canon_dataset <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.", "_", x)     # dots -> underscores
  x <- gsub("_eset$", "", x)   # strip trailing _eset
  x <- trimws(x)
  x
}

canon_sample <- function(x) {
  x <- as.character(x)
  trimws(x)
}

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
  g <- gsub("\\.\\d+$", "", g)   # strip Ensembl version if present
  g
}

should_log1p <- function(mat) {
  vals <- as.numeric(mat[seq_len(min(nrow(mat), 200)),
                        seq_len(min(ncol(mat), 50))])
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0) return(FALSE)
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
# Load merged metadata ONLY from merged_ALL.csv
# ----------------------------
merged_all_path <- file.path(merged_dir, "merged_ALL.csv")
if (!file.exists(merged_all_path)) {
  stop("Expected merged_ALL.csv in merged_dir but did not find it: ", merged_all_path)
}

merged_all <- fread(merged_all_path)
if (ncol(merged_all) < 2) stop("merged_ALL.csv has <2 columns: ", merged_all_path)

pick_col <- function(nms, candidates) {
  nms_l <- tolower(nms)
  cand_l <- tolower(candidates)
  hit <- match(cand_l, nms_l)
  hit <- hit[!is.na(hit)]
  if (length(hit)) return(hit[1])
  NA_integer_
}

nms <- names(merged_all)

ds_idx <- pick_col(nms, c("dataset", "cohort", "study", "source_id"))
sm_idx <- pick_col(nms, c("sample", "tumor", "tumor_id", "sample_id"))
sg_idx <- pick_col(nms, c("sample_global", "sample_key"))

if (is.na(ds_idx)) {
  stop("merged_ALL.csv: could not find dataset column. Columns: ", paste(nms, collapse = ", "))
}

if (!is.na(sm_idx)) {
  merged_all$dataset_raw <- merged_all[[ds_idx]]
  merged_all$sample_raw  <- merged_all[[sm_idx]]
} else if (!is.na(sg_idx)) {
  merged_all$dataset_raw <- merged_all[[ds_idx]]
  merged_all$sample_raw  <- sub("^.*::", "", as.character(merged_all[[sg_idx]]))
} else {
  stop("merged_ALL.csv: could not find a sample/tumor column. Need `sample` or `sample_global`/`sample_key`.\n",
       "Columns: ", paste(nms, collapse = ", "))
}

merged_all$dataset <- canon_dataset(merged_all$dataset_raw)
merged_all$sample  <- canon_sample(merged_all$sample_raw)
merged_all$sample  <- strip_dataset_prefix(merged_all$sample, merged_all$dataset)
merged_all$sample_key <- paste(merged_all$dataset, merged_all$sample, sep = "::")

if (!"subtype" %in% colnames(merged_all)) {
  stop("merged_ALL.csv does not contain a 'subtype' column. Columns: ",
       paste(colnames(merged_all), collapse = ", "))
}

merged_all$subtype_simple <- as.character(merged_all$subtype)
merged_all$subtype_simple[merged_all$subtype_simple %in% c("Immunoreactive")] <- "IMR"
merged_all$subtype_simple[merged_all$subtype_simple %in% c("Differentiated")] <- "DIF"
merged_all$subtype_simple[merged_all$subtype_simple %in% c("Proliferative")]  <- "PRO"
merged_all$subtype_simple[merged_all$subtype_simple %in% c("Mesenchymal")]    <- "MES"
merged_all$subtype_simple <- factor(merged_all$subtype_simple, levels = c("IMR","DIF","PRO","MES"))

message("Loaded merged_ALL rows: ", nrow(merged_all))
message("Merged_ALL datasets (canonical): ", paste(sort(unique(merged_all$dataset)), collapse = ", "))
message("Example merged_ALL sample_keys: ", paste(head(merged_all$sample_key, 5), collapse = ", "))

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
bn_all <- basename(all_files)

data_files <- all_files[vapply(bn_all, is_expr_matrix_file, logical(1))]
if (length(data_files) == 0) {
  stop(
    "No expression matrix files found in: ", in_dir, "\n",
    "Expected bulk_data_<DATASET>.tsv or expression_<DATASET>.tsv"
  )
}

message("Expression matrix files detected:")
message(paste(" -", basename(data_files), collapse = "\n"))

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
  data_files   <- data_files[!dup]
  datasets_raw <- datasets_raw[!dup]
  datasets     <- datasets[!dup]
}
names(data_files) <- datasets

map_dt <- data.table(file = basename(data_files),
                     dataset_raw = datasets_raw,
                     dataset_can = datasets)
message("Detected dataset IDs (raw -> canonical):")
print(map_dt)

# ----------------------------
# Read expression, normalize within cohort, z-score, combine
# ----------------------------
expr_list_raw <- list()

for (ds in sort(datasets)) {
  message("\n--- Loading expression for ", ds, " ---")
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
    message("  [norm] Detected count-like data; applying log1p.")
    mat <- log1p(mat)
  } else {
    message("  [norm] Treating as already on continuous/log scale (no transform).")
  }

  mat <- mat[rowMeans(is.na(mat)) < 0.2, , drop = FALSE]

  keep <- top_by_mad(mat, top_n = top_mad_genes)
  mat <- mat[keep, , drop = FALSE]

  expr_list_raw[[ds]] <- mat
}

common_genes <- Reduce(intersect, lapply(expr_list_raw, rownames))
message("\nCommon genes across datasets (after MAD filter): ", length(common_genes))
if (length(common_genes) < 500) {
  stop("Too few common genes (", length(common_genes),
       "). Increase top_mad_genes or set top_mad_genes=0.")
}

expr_list_z <- list()
for (ds in sort(datasets)) {
  mat <- expr_list_raw[[ds]][common_genes, , drop = FALSE]
  z <- zscore_genes(mat)
  colnames(z) <- paste(ds, colnames(z), sep = "::")
  expr_list_z[[ds]] <- z
}

expr_z <- do.call(cbind, expr_list_z)  # genes x samples
message("Combined z-scored matrix dim (genes x samples): ", nrow(expr_z), " x ", ncol(expr_z))

# ----------------------------
# Intersect samples with merged_ALL metadata
# ----------------------------
keep_keys <- intersect(colnames(expr_z), merged_all$sample_key)
message("Samples with subtype metadata (intersection): ", length(keep_keys))

if (length(keep_keys) < (n_pcs + 5)) {
  stop(
    "Too few samples after intersecting with merged_ALL metadata.\n",
    "Example expr keys: ", paste(head(colnames(expr_z), 5), collapse = ", "), "\n",
    "Example merged keys: ", paste(head(merged_all$sample_key, 5), collapse = ", ")
  )
}

expr_z <- expr_z[, keep_keys, drop = FALSE]
meta_use <- merged_all[match(keep_keys, merged_all$sample_key), ]
stopifnot(all(meta_use$sample_key == keep_keys))

# ----------------------------
# PCA
# ----------------------------
X <- t(expr_z)  # samples x genes
if (is.null(colnames(X)) || all(grepl("^[0-9]+$", colnames(X)))) {
  colnames(X) <- rownames(expr_z)
}
stopifnot(!is.null(colnames(X)))

set.seed(1)
pca <- prcomp_irlba(X, n = n_pcs, center = FALSE, scale. = FALSE)
ve <- (pca$sdev^2) / sum(pca$sdev^2)

scores <- as.data.frame(pca$x)
scores$sample_key <- keep_keys

loadings <- as.data.frame(pca$rotation)
loadings$gene <- colnames(X)

# Attach metadata
meta_keep_cols <- intersect(c("dataset", "sample", "subtype", "subtype_simple"), colnames(meta_use))
meta_keep <- as.data.frame(meta_use)[, meta_keep_cols, drop = FALSE]
meta_keep <- meta_keep[, setdiff(colnames(meta_keep), colnames(scores)), drop = FALSE]
scores <- cbind(scores, meta_keep)

# ----------------------------
# ALSO attach all cell-type proportions for plotting overlays
# ----------------------------
excluded_for_celltypes <- c(
  "dataset", "dataset_raw", "sample", "sample_raw", "sample_global", "sample_key",
  "subtype", "subtype_simple",
  "Immunoreactive", "Differentiated", "Proliferative", "Mesenchymal",
  "IMR", "DIF", "PRO", "MES", "margin",
  "consensusOV", "source"
)
celltype_cols <- setdiff(colnames(meta_use), excluded_for_celltypes)

# keep only numeric-ish columns (proportions)
is_num_col <- function(v) {
  suppressWarnings(all(is.na(as.numeric(v)) == is.na(v)))
}
celltype_cols <- celltype_cols[vapply(meta_use[, ..celltype_cols], is_num_col, logical(1))]

if (length(celltype_cols) == 0) {
  stop("No numeric cell-type proportion columns detected in merged_ALL metadata for overlay.")
}

cell_df <- as.data.frame(meta_use[, ..celltype_cols])
# ensure numeric
for (cc in colnames(cell_df)) cell_df[[cc]] <- suppressWarnings(as.numeric(cell_df[[cc]]))

# bind (avoid duplicates)
cell_df <- cell_df[, setdiff(colnames(cell_df), colnames(scores)), drop = FALSE]
scores <- cbind(scores, cell_df)

# ----------------------------
# Save PCA tables
# ----------------------------
fwrite(scores,   file.path(out_dir, "pca_scores.tsv"),   sep = "\t")
fwrite(loadings, file.path(out_dir, "pca_loadings.tsv"), sep = "\t")
fwrite(data.table(PC = paste0("PC", seq_along(ve)), var_explained = ve),
       file.path(out_dir, "pca_variance_explained.tsv"), sep = "\t")

loadings_out <- file.path(out_dir, "pca_loadings_with_genes.tsv")
loadings$gene <- as.character(loadings$gene)
fwrite(loadings, loadings_out, sep = "\t")
chk <- fread(loadings_out, nrows = 5)
message("WROTE: ", loadings_out)
message("On-disk gene head: ", paste(chk$gene, collapse = ", "))

# ----------------------------
# Plot styling helpers
# ----------------------------
BUMP <- 6

BASE_P0 <- 24 + BUMP   # subtype PCA
BASE_PB <- 24 + BUMP   # arrows PCA
BASE_PA <- 18 + BUMP   # faceted gradient PCA

subtype_colors <- c(
  IMR = "#6A3D9A",
  DIF = "#4D4D4D",
  PRO = "#1F4E79",
  MES = "#8C2D23"
)

theme_scatter_facets <- function(base_size = BASE_PA) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "plain", size = base_size * 0.80),
      panel.border = element_rect(fill = NA, colour = "grey30", linewidth = 0.6),
      axis.line = element_line(linewidth = 0.6, colour = "grey10"),
      axis.ticks = element_line(linewidth = 0.6, colour = "grey10"),
      axis.ticks.length = unit(2.5, "pt"),
      axis.text = element_text(size = base_size * 0.85, colour = "grey10"),
      axis.title = element_text(size = base_size * 0.95, colour = "grey10"),
      legend.position = "none",
      plot.background = element_rect(fill = NA, colour = NA),
      plot.margin = margin(10, 10, 10, 10)
    )
}

# ============================================================
# Supplementary tables: PC-celltype correlations (raw + adjusted)
# Outputs:
#   - Supp_PC_celltype_spearman_raw.tsv / .csv
#   - Supp_PC_celltype_spearman_adj.tsv / .csv
#   - (optional) wide matrices for heatmaps
# ============================================================

# ---- pick covariates for adjustment (cohort/platform) ----
# We always have dataset; platform might exist in merged_ALL.csv under different names.
pick_first_present <- function(df, candidates) {
  cand <- candidates[candidates %in% colnames(df)]
  if (length(cand) == 0) return(NA_character_)
  cand[1]
}

platform_col <- pick_first_present(meta_use, c("platform", "technology", "assay", "data_type", "type"))
cohort_col   <- pick_first_present(meta_use, c("cohort", "study", "dataset"))  # dataset is already canonical

# We'll build a covariate data.frame. dataset is the safe default.
covar_df <- data.frame(dataset = factor(meta_use$dataset))
if (!is.na(platform_col)) covar_df$platform <- factor(meta_use[[platform_col]])
if (!is.na(cohort_col) && cohort_col != "dataset") covar_df$cohort <- factor(meta_use[[cohort_col]])

message("[Supp tables] Adjustment covariates: ",
        paste(colnames(covar_df), collapse = ", "),
        if (!is.na(platform_col)) paste0(" (platform column = ", platform_col, ")") else " (no platform column detected)")

# ---- PCs to test (cap at 10 to match your plan) ----
pcs_to_export <- paste0("PC", seq_len(min(n_pcs, 10)))
pcs_to_export <- pcs_to_export[pcs_to_export %in% colnames(scores)]
if (length(pcs_to_export) == 0) stop("No PC columns found in scores for supplementary export.")

# ---- Cell types to export (the numeric proportion columns you already detected) ----
ct_cols_export <- celltype_cols
ct_cols_export <- ct_cols_export[ct_cols_export %in% colnames(scores)]
if (length(ct_cols_export) == 0) stop("No cell-type columns found in scores for supplementary export.")

# ---- Spearman helper (raw) ----
spearman_stats_vec <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  n  <- sum(ok)
  if (n < 10) return(list(rho = NA_real_, p = NA_real_, n = n))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  list(rho = unname(ct$estimate), p = ct$p.value, n = n)
}

# ---- Residualization helper for adjustment ----
# Residualize a numeric vector on covariates (dataset/platform/etc.)
resid_on_covars <- function(y, covars_df) {
  df <- data.frame(y = y, covars_df)
  ok <- is.finite(df$y)
  # require at least some data
  if (sum(ok) < 10) return(rep(NA_real_, length(y)))
  fit <- stats::lm(y ~ ., data = df[ok, , drop = FALSE])
  r <- rep(NA_real_, length(y))
  r[ok] <- resid(fit)
  r
}

# ---- Build RAW correlation table ----
raw_dt <- rbindlist(lapply(ct_cols_export, function(ct) {
  rbindlist(lapply(pcs_to_export, function(pc) {
    st <- spearman_stats_vec(scores[[pc]], scores[[ct]])
    data.table(
      pc = pc,
      cell_type = ct,
      rho = st$rho,
      p = st$p,
      n = st$n
    )
  }))
}))

# ---- Build ADJUSTED correlation table (residualize PC and proportion on covars) ----
adj_dt <- rbindlist(lapply(ct_cols_export, function(ct) {
  # residualize the cell-type proportion once
  ct_res <- resid_on_covars(scores[[ct]], covar_df)

  rbindlist(lapply(pcs_to_export, function(pc) {
    pc_res <- resid_on_covars(scores[[pc]], covar_df)
    st <- spearman_stats_vec(pc_res, ct_res)
    data.table(
      pc = pc,
      cell_type = ct,
      rho_adj = st$rho,
      p_adj = st$p,
      n = st$n
    )
  }))
}))

# ---- Merge raw + adjusted into one long table (nice for supplement) ----
supp_long <- merge(raw_dt, adj_dt, by = c("pc", "cell_type", "n"), all = TRUE)

# Attach a display label if available; otherwise fall back to the raw column name
if (exists("celltype_labels")) {
  supp_long[, cell_type_label := ifelse(cell_type %in% names(celltype_labels),
                                        unname(celltype_labels[cell_type]),
                                        cell_type)]
} else {
  supp_long[, cell_type_label := cell_type]
}

# Order: PC1..PC10; then by |rho_adj| (or |rho| if no adj)
supp_long[, pc := factor(pc, levels = pcs_to_export)]
supp_long <- supp_long[order(pc, -abs(rho_adj), -abs(rho))]

# ---- Write long-form tables ----
out_raw_tsv <- file.path(out_dir, "Supp_PC_celltype_spearman_raw.tsv")
out_raw_csv <- file.path(out_dir, "Supp_PC_celltype_spearman_raw.csv")
out_adj_tsv <- file.path(out_dir, "Supp_PC_celltype_spearman_adj.tsv")
out_adj_csv <- file.path(out_dir, "Supp_PC_celltype_spearman_adj.csv")
out_all_tsv <- file.path(out_dir, "Supp_PC_celltype_spearman_raw_plus_adj.tsv")
out_all_csv <- file.path(out_dir, "Supp_PC_celltype_spearman_raw_plus_adj.csv")

fwrite(raw_dt,  out_raw_tsv, sep = "\t")
fwrite(raw_dt,  out_raw_csv)
fwrite(adj_dt,  out_adj_tsv, sep = "\t")
fwrite(adj_dt,  out_adj_csv)
fwrite(supp_long, out_all_tsv, sep = "\t")
fwrite(supp_long, out_all_csv)

message("[Supp tables] Wrote:")
message(" - ", out_raw_tsv)
message(" - ", out_adj_tsv)
message(" - ", out_all_tsv)

# ---- Optional: wide matrices (useful for heatmaps) ----
# Raw rho matrix
rho_wide <- dcast(raw_dt, cell_type ~ pc, value.var = "rho")
rhoadj_wide <- dcast(adj_dt, cell_type ~ pc, value.var = "rho_adj")

fwrite(rho_wide,   file.path(out_dir, "Supp_PC_celltype_rho_matrix.tsv"), sep = "\t")
fwrite(rhoadj_wide, file.path(out_dir, "Supp_PC_celltype_rhoAdj_matrix.tsv"), sep = "\t")

# ----------------------------
# Base PCA plot (existing): PC1 vs PC2 colored by subtype
# ----------------------------
plot_df <- scores[!is.na(scores$subtype_simple) & is.finite(scores$PC1) & is.finite(scores$PC2), , drop = FALSE]
if (nrow(plot_df) == 0) stop("No rows left to plot after filtering missing subtype_simple.")
plot_df$subtype_simple <- factor(plot_df$subtype_simple, levels = c("IMR","DIF","PRO","MES"))

# ============================================================
# Supplementary Fig SX: PCA colored by cohort and by platform
#   - platform mapping uses CANONICAL dataset IDs in merged_ALL
# ============================================================

# Microarray cohorts (canonical)
microarray_sets <- c("GSE26712", "GSE32062", "GSE49997", "TCGA_microarray")

# RNA-seq cohorts (canonical)
rnaseq_sets <- c("GSE240929", "SCHILDKRAUT", "TCGA_RNASeqV2")

# Sanity check: show what we have and what will be labeled
message("[Supp Fig SX] Datasets present in plot_df: ",
        paste(sort(unique(plot_df$dataset)), collapse = ", "))

missing_from_map <- setdiff(unique(plot_df$dataset), c(microarray_sets, rnaseq_sets))
if (length(missing_from_map) > 0) {
  message("[Supp Fig SX] WARNING: These datasets are not in platform map and will be labeled Other/Unknown: ",
          paste(missing_from_map, collapse = ", "))
}

plot_df$platform_simple <- ifelse(plot_df$dataset %in% microarray_sets, "Microarray",
                           ifelse(plot_df$dataset %in% rnaseq_sets, "RNA-seq",
                                  "Other/Unknown"))

plot_df$platform_simple <- factor(plot_df$platform_simple,
                                  levels = c("Microarray", "RNA-seq", "Other/Unknown"))

message("[Supp Fig SX] Platform counts:")
print(table(plot_df$platform_simple, useNA = "ifany"))

# ============================================================
# Quantify how strongly subtype aligns with PC structure
# Outputs:
#   - Fig4B_PC_subtype_alignment_metrics.csv
# ============================================================

suppressPackageStartupMessages({
  library(nnet)   # multinom
})

# helper: eta^2 for one-way ANOVA (variance explained by subtype)
eta2_oneway <- function(y, grp) {
  df <- data.frame(y = y, grp = grp)
  df <- df[is.finite(df$y) & !is.na(df$grp), , drop = FALSE]
  if (nrow(df) < 10 || length(unique(df$grp)) < 2) return(NA_real_)
  fit <- stats::aov(y ~ grp, data = df)
  ss <- summary(fit)[[1]][["Sum Sq"]]
  if (length(ss) < 2) return(NA_real_)
  ss_between <- ss[1]
  ss_total <- sum(ss, na.rm = TRUE)
  as.numeric(ss_between / ss_total)
}

# --- (A) How much of each PC is structured by subtype? ---
pcs_to_test <- paste0("PC", seq_len(min(n_pcs, 10)))  # usually enough; adjust if you want
pcs_to_test <- pcs_to_test[pcs_to_test %in% colnames(plot_df)]

eta_dt <- rbindlist(lapply(pcs_to_test, function(pc) {
  data.table(
    metric = "eta2_subtype_explains_PC",
    target = pc,
    value  = eta2_oneway(plot_df[[pc]], plot_df$subtype_simple)
  )
}))

# --- (B) How well do PC1/PC2 predict subtype? (multinomial + CV accuracy) ---
df_mn <- plot_df[, c("subtype_simple","PC1","PC2")]
df_mn <- df_mn[complete.cases(df_mn), , drop = FALSE]

# multinomial logistic regression
fit_full <- nnet::multinom(subtype_simple ~ PC1 + PC2, data = df_mn, trace = FALSE)
fit_null <- nnet::multinom(subtype_simple ~ 1,          data = df_mn, trace = FALSE)

# Likelihood ratio test (full vs null)
ll_full <- as.numeric(stats::logLik(fit_full))
ll_null <- as.numeric(stats::logLik(fit_null))
df_diff <- attr(stats::logLik(fit_full), "df") - attr(stats::logLik(fit_null), "df")
lrt_stat <- 2 * (ll_full - ll_null)
lrt_p <- stats::pchisq(lrt_stat, df = df_diff, lower.tail = FALSE)

# simple k-fold CV accuracy (macro-accuracy)
kfold_accuracy <- function(df, k = 5, seed = 1) {
  set.seed(seed)
  n <- nrow(df)
  folds <- sample(rep(1:k, length.out = n))
  acc <- numeric(k)
  for (i in 1:k) {
    train <- df[folds != i, , drop = FALSE]
    test  <- df[folds == i, , drop = FALSE]
    m <- nnet::multinom(subtype_simple ~ PC1 + PC2, data = train, trace = FALSE)
    pred <- predict(m, newdata = test)
    acc[i] <- mean(pred == test$subtype_simple)
  }
  list(mean = mean(acc), sd = sd(acc), k = k)
}

cv <- kfold_accuracy(df_mn, k = 5, seed = 1)

mn_dt <- data.table(
  metric = c("multinom_PC1_PC2_LRT_stat", "multinom_PC1_PC2_LRT_df", "multinom_PC1_PC2_LRT_p",
             "multinom_PC1_PC2_CV_accuracy_mean", "multinom_PC1_PC2_CV_accuracy_sd",
             "multinom_PC1_PC2_n"),
  target = c("subtype_simple", "subtype_simple", "subtype_simple",
             "subtype_simple", "subtype_simple",
             "subtype_simple"),
  value  = c(lrt_stat, df_diff, lrt_p,
             cv$mean, cv$sd,
             nrow(df_mn))
)

# Combine + save
pc_subtype_metrics <- rbind(eta_dt, mn_dt, fill = TRUE)

metrics_out_csv <- file.path(out_dir, "Fig4B_PC_subtype_alignment_metrics.csv")
fwrite(pc_subtype_metrics, metrics_out_csv)

message("\n[PC~Subtype alignment] wrote: ", metrics_out_csv)
message("[PC~Subtype alignment] key results:")
message("  - eta^2(subtype -> PC1) = ", sprintf("%.3f", pc_subtype_metrics[metric=="eta2_subtype_explains_PC" & target=="PC1"]$value))
message("  - eta^2(subtype -> PC2) = ", sprintf("%.3f", pc_subtype_metrics[metric=="eta2_subtype_explains_PC" & target=="PC2"]$value))
message("  - Multinom (PC1+PC2): CV accuracy = ", sprintf("%.3f", cv$mean), " ± ", sprintf("%.3f", cv$sd),
        " (k=", cv$k, "), LRT p = ", format(signif(lrt_p, 3), scientific = TRUE))

p0 <- ggplot(plot_df, aes(PC1, PC2)) +
  geom_point(aes(color = subtype_simple), alpha = 0.9, size = 2.6) +
  scale_color_manual(values = subtype_colors, drop = FALSE) +
  theme_classic(base_size = BASE_P0) +
  theme(
    panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.8),
    axis.line = element_line(linewidth = 0.6, colour = "grey10"),
    axis.ticks = element_line(linewidth = 0.6, colour = "grey10"),
    axis.text  = element_text(size = 18 + BUMP, colour = "grey10"),
    axis.title = element_text(size = 18 + BUMP, colour = "grey10"),
    legend.position = "right",
    legend.title = element_text(size = 18 + BUMP),
    legend.text  = element_text(size = 18 + BUMP),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  labs(
    x = paste0("PC1 (", round(100 * ve[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve[2], 1), "%)"),
    color = "Subtype"
  )

save_plot_3fmt(
  plot = p0,
  out_dir = out_dir,
  stem = "Fig4B_PCA_PC1_PC2_subtype",
  width = 7.5, height = 6.5,
  dpi_png = 400, dpi_tiff = 400
)

# ============================================================
# PCA colored by cell-type proportion (ALL cell types)
#   - One facet per cell type
# ============================================================
make_long_for_celltypes <- function(df, cell_cols) {
  keep <- df[, c("PC1","PC2","sample_key","dataset","subtype_simple", cell_cols), drop = FALSE]
  keep_long <- suppressWarnings(
    pivot_longer(
      as_tibble(keep),
      cols = all_of(cell_cols),
      names_to = "cell_type",
      values_to = "proportion"
    )
  )
  keep_long <- keep_long %>%
    filter(is.finite(PC1), is.finite(PC2), is.finite(proportion))
  keep_long
}

celltype_labels <- c(
  "T cell"            = "T cell",
  "B cell"            = "B cell",
  "monocyte"          = "Monocyte",
  "dendritic cell"    = "Dendritic cell",
  "mast cell"         = "Mast cell",
  "plasma cell"       = "Plasma cell",
  "endothelial cell"  = "Endothelial cell",
  "fibroblast"        = "Fibroblast",
  "malignant"         = "Malignant cell"
)

long_ct <- make_long_for_celltypes(plot_df, celltype_cols)

# cap to [0,1] if proportions, but don’t force if you have some slight >1 due to scaling
long_ct$proportion <- pmax(long_ct$proportion, 0)
long_ct$proportion <- pmin(long_ct$proportion, 1)

# facet ordering - set manually
celltype_order <- names(celltype_labels)

long_ct$cell_type <- factor(
  long_ct$cell_type,
  levels = celltype_order,
  labels = celltype_labels[celltype_order]
)


pA <- ggplot(long_ct, aes(PC1, PC2, color = proportion)) +
  geom_point(alpha = 0.85, size = 1.6) +
  facet_wrap(~ cell_type, ncol = 3) +
  scale_color_gradientn(
    colours = c("#F7FBFF", "#6BAED6", "#08306B"),
    limits = c(0, 1),
    oob = squish
  ) +
  theme_scatter_facets(base_size = BASE_PA) +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 11 + BUMP),
    legend.text  = element_text(size = 10 + BUMP),
    strip.text   = element_text(size = 11 + BUMP),
    panel.spacing.x = unit(0.8, "lines")
  ) +
  labs(
    x = paste0("PC1 (", round(100 * ve[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve[2], 1), "%)"),
    color = "Proportion"
  )

save_plot_3fmt(
  plot = pA,
  out_dir = out_dir,
  stem = "Fig4B_PCA_PC1_PC2_byCellTypeProportion_facet",
  width = 12.5, height = 12.0,
  dpi_png = 350, dpi_tiff = 350
)

# ============================================================
# PCA arrows for selected cell types (fibroblast/monocyte/malignant)
#   - arrows point to (rho(PC1,prop), rho(PC2,prop))
#   - NO on-plot text
#   - legend contains: label + rho(PC1), p(PC1), rho(PC2), p(PC2)
# ============================================================

# Helper: find best-matching column name by keywords (case-insensitive)
find_ct_col <- function(cols, keyword) {
  cols_l <- tolower(cols)
  key_l  <- tolower(keyword)
  hit <- which(grepl(key_l, cols_l))
  if (length(hit) == 0) return(NA_character_)
  cols[hit[1]]
}

fib_col <- find_ct_col(celltype_cols, "fibro")
mon_col <- find_ct_col(celltype_cols, "mono")
mal_col <- find_ct_col(celltype_cols, "malig")

sel_cols <- c(fibroblast = fib_col, monocyte = mon_col, malignant = mal_col)
if (any(is.na(sel_cols))) {
  stop("Could not find required columns for arrows. Found:\n",
       "  fibroblast -> ", fib_col, "\n",
       "  monocyte   -> ", mon_col, "\n",
       "  malignant  -> ", mal_col, "\n",
       "Available celltype_cols head: ", paste(head(celltype_cols, 25), collapse = ", "))
}

# Spearman stats
spearman_stats <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 10) return(list(rho = NA_real_, p = NA_real_))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  list(rho = unname(ct$estimate), p = ct$p.value)
}

# Nice p formatting for legend
fmt_p <- function(p) {
  p <- as.numeric(p)
  ifelse(
    is.na(p), "NA",
    ifelse(p < 1e-3, "<1e-3", format(signif(p, 2), scientific = TRUE, trim = TRUE))
  )
}

# Compute rho/p for PC1 & PC2
arrow_dt <- lapply(names(sel_cols), function(lbl) {
  col <- sel_cols[[lbl]]
  s1 <- spearman_stats(plot_df$PC1, plot_df[[col]])
  s2 <- spearman_stats(plot_df$PC2, plot_df[[col]])
  data.table(
    label = lbl,
    colname = col,
    rho_pc1 = s1$rho,
    p_pc1   = s1$p,
    rho_pc2 = s2$rho,
    p_pc2   = s2$p
  )
}) |> rbindlist()

# ---- Build arrows in PC space ----
# direction = (rho_pc1, rho_pc2)
# make arrows 2–3x longer than before
xr <- diff(range(plot_df$PC1, na.rm = TRUE))
yr <- diff(range(plot_df$PC2, na.rm = TRUE))

# was 0.22 * min(xr, yr); now ~3x
arrow_scale <- 0.65 * min(xr, yr)

arrow_dt[, `:=`(
  x0 = 0, y0 = 0,
  x1 = rho_pc1 * arrow_scale,
  y1 = rho_pc2 * arrow_scale
)]

# ---- Legend labels: color-coded, multi-line, includes stats ----
# Use a manual scale with "breaks" = labels, but map colors by label.
arrow_dt[, legend_lab := paste0(
  tools::toTitleCase(label), "\n",
  "\u03C1(PC1)=", sprintf("%.2f", rho_pc1), ", p=", fmt_p(p_pc1), "\n",
  "\u03C1(PC2)=", sprintf("%.2f", rho_pc2), ", p=", fmt_p(p_pc2)
)]

# Keep ordering stable (fibroblast, monocyte, malignant)
arrow_dt$label <- factor(arrow_dt$label, levels = c("fibroblast","monocyte","malignant"))
arrow_dt <- arrow_dt[order(arrow_dt$label)]

# Arrow colors (same as your current)
arrow_cols <- c(fibroblast = "#2E7D32", monocyte = "#EF6C00", malignant = "#1565C0")

# Map label -> legend label
legend_map <- setNames(arrow_dt$legend_lab, as.character(arrow_dt$label))

# ---- Plot ----
pB <- ggplot(plot_df, aes(PC1, PC2)) +
  geom_point(color = "grey70", alpha = 0.55, size = 1.8) +

  # arrows: thicker + bigger arrow head
  geom_segment(
    data = arrow_dt,
    aes(x = x0, y = y0, xend = x1, yend = y1, color = label),
    linewidth = 2.4,                         # thicker (~2x)
    arrow = arrow(length = unit(18, "pt"))    # bigger head
  ) +

  scale_color_manual(
    values = arrow_cols,
    breaks = names(legend_map),
    labels = unname(legend_map),
    drop = FALSE
  ) +

  theme_classic(base_size = BASE_PB) +
  theme(
    panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.8),
    axis.line = element_line(linewidth = 0.6, colour = "grey10"),
    axis.ticks = element_line(linewidth = 0.6, colour = "grey10"),
    axis.text  = element_text(size = 18 + BUMP, colour = "grey10"),
    axis.title = element_text(size = 18 + BUMP, colour = "grey10"),

    # put the legend here (you can move it later; combined layout spacer still works)
    legend.position = "none",
    legend.title = element_text(size = 16 + BUMP),
    legend.text  = element_text(size = 13 + BUMP, lineheight = 0.95),
    legend.key.height = unit(18, "pt"),
    legend.key.width  = unit(18, "pt"),

    plot.margin = margin(10, 10, 10, 10)
  ) +
  guides(color = guide_legend(override.aes = list(linewidth = 3.0))) +
  labs(
    x = paste0("PC1 (", round(100 * ve[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve[2], 1), "%)"),
    color = NULL
  )

save_plot_3fmt(
  plot = pB,
  out_dir = out_dir,
  stem = "Fig4B_PCA_PC1_PC2_arrows_selectedCellTypes",
  width = 8.0, height = 6.5,
  dpi_png = 400, dpi_tiff = 400
)

# ============================================================
# Combined 1x2 with matched plot-panel widths
# (p0 keeps its legend; pB gets a blank legend-width spacer)
# ============================================================
suppressPackageStartupMessages({
  library(cowplot)
  library(grid)
})

# Get legend from p0
leg0 <- cowplot::get_legend(p0)

# p0 WITHOUT legend
p0_noleg <- p0 + theme(legend.position = "none")

# Choose the legend column width fraction
LEG_W <- 0.27  # try 0.22–0.30 depending on how wide your legend is

# Left composite: subtype plot + legend column
p0_block <- cowplot::plot_grid(
  p0_noleg, leg0,
  ncol = 2,
  rel_widths = c(1, LEG_W)
)

# Right composite: arrows plot + blank spacer column of same width
pB_block <- cowplot::plot_grid(
  pB, grid::nullGrob(),
  ncol = 2,
  rel_widths = c(1, LEG_W)
)

# Add extra padding BETWEEN the two panels
GAP_W <- 0.06   # horizontal gap; try 0.04–0.08

# Combine
p0_and_pB <- cowplot::plot_grid(
  p0_block,
  grid::nullGrob(),   # spacer
  pB_block,
  ncol = 3,
  rel_widths = c(1, GAP_W, 1),
  align = "hv",
  axis = "tb"
)

save_plot_3fmt(
  plot = p0_and_pB,
  out_dir = out_dir,
  stem = "Fig4B_PCA_PC1_PC2_subtype_plus_arrows_COMBINED",
  width = 15.0, height = 6.5,
  dpi_png = 400, dpi_tiff = 400
)

# ============================================================
# Additional PCA panel: subtype-colored vs black-only dots
#   - matched layout to subtype vs arrows combined
# ============================================================

# Black-only version (same coordinates/labels; no legend)
p0_black <- ggplot(plot_df, aes(PC1, PC2)) +
  geom_point(color = "black", alpha = 0.75, size = 2.6) +
  theme_classic(base_size = BASE_P0) +
  theme(
    panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.8),
    axis.line = element_line(linewidth = 0.6, colour = "grey10"),
    axis.ticks = element_line(linewidth = 0.6, colour = "grey10"),
    axis.text  = element_text(size = 18 + BUMP, colour = "grey10"),
    axis.title = element_text(size = 18 + BUMP, colour = "grey10"),
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10)
  ) +
  labs(
    x = paste0("PC1 (", round(100 * ve[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve[2], 1), "%)")
  )

save_plot_3fmt(
  plot = p0_black,
  out_dir = out_dir,
  stem = "Fig4B_PCA_PC1_PC2_black",
  width = 7.5, height = 6.5,
  dpi_png = 400, dpi_tiff = 400
)

# ---- Combine subtype-colored (with legend column) + black-only (with matching spacer) ----
suppressPackageStartupMessages({
  library(cowplot)
  library(grid)
})

# Get legend from p0 (subtype-colored)
leg0 <- cowplot::get_legend(p0)

# p0 without legend (for the left block)
p0_noleg <- p0 + theme(legend.position = "none")

# keep same legend column width fraction you used already
# (if you want this to EXACTLY match subtype+arrows combined, reuse the same LEG_W and GAP_W)
LEG_W <- 0.27
GAP_W <- 0.06

# Left: subtype plot + legend column
p0_block <- cowplot::plot_grid(
  p0_noleg, leg0,
  ncol = 2,
  rel_widths = c(1, LEG_W)
)

# Right: black plot + blank spacer column (same width as legend column)
p0black_block <- cowplot::plot_grid(
  p0_black, grid::nullGrob(),
  ncol = 2,
  rel_widths = c(1, LEG_W)
)

# Combine side-by-side with gap
p0_and_black <- cowplot::plot_grid(
  p0_block,
  grid::nullGrob(),
  p0black_block,
  ncol = 3,
  rel_widths = c(1, GAP_W, 1),
  align = "hv",
  axis = "tb"
)

save_plot_3fmt(
  plot = p0_and_black,
  out_dir = out_dir,
  stem = "Fig4B_PCA_PC1_PC2_subtype_plus_black_COMBINED",
  width = 15.0, height = 6.5,
  dpi_png = 400, dpi_tiff = 400
)

# ---- Colors ----
# Many cohorts -> use a qualitative palette with enough distinct values
cohorts <- sort(unique(plot_df$dataset))
cohort_pal <- setNames(hue_pal()(length(cohorts)), cohorts)

platform_cols <- c(
  "Microarray"     = "#6A3D9A",
  "RNA-seq"        = "#1F4E79",
  "Other/Unknown"  = "#4D4D4D"
)

cohort_cols7 <- c(
  "#3B5BA5",  # muted royal blue 
  "#6EC1E4",  # soft sky blue 
  "#2E8B57",  # sea green 
  "#8BC34A",  # olive green 
  "#E6B450",  # warm sand / gold 
  "#D17C5A",  # muted coral 
  "#7A7A7A"   # neutral gray 
)

cohorts <- sort(unique(plot_df$dataset))
stopifnot(length(cohorts) == 7)
cohort_pal <- setNames(cohort_cols7, cohorts)

# randomize plotting order
set.seed(1)
plot_df_plot <- plot_df[sample(nrow(plot_df)), ]

# ---- (A) PCA colored by cohort/dataset ----
p_cohort <- ggplot(plot_df_plot, aes(PC1, PC2)) +
  geom_point(aes(color = dataset), alpha = 0.75, size = 2.2) +
  scale_color_manual(values = cohort_pal, drop = FALSE) +
  theme_classic(base_size = BASE_P0) +
  theme(
    panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.8),
    axis.line = element_line(linewidth = 0.6, colour = "grey10"),
    axis.ticks = element_line(linewidth = 0.6, colour = "grey10"),
    axis.text  = element_text(size = 18 + BUMP, colour = "grey10"),
    axis.title = element_text(size = 18 + BUMP, colour = "grey10"),
    legend.position = "right",
    legend.title = element_text(size = 18 + BUMP),
    legend.text  = element_text(size = 16 + BUMP),
    plot.margin = margin(6, 6, 6, 6)
  ) +
  labs(
    x = paste0("PC1 (", round(100 * ve[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve[2], 1), "%)"),
    color = "Cohort"
  )

save_plot_3fmt(
  plot = p_cohort,
  out_dir = out_dir,
  stem = "SuppFigSX_PCA_PC1_PC2_byCohort",
  width = 10.0, height = 6.5,
  dpi_png = 400, dpi_tiff = 400
)

# ---- (B) PCA colored by platform ----
p_platform <- ggplot(plot_df_plot, aes(PC1, PC2)) +
  geom_point(aes(color = platform_simple), alpha = 0.75, size = 2.2) +
  scale_color_manual(values = platform_cols, drop = FALSE) +
  theme_classic(base_size = BASE_P0) +
  theme(
    panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.8),
    axis.line = element_line(linewidth = 0.6, colour = "grey10"),
    axis.ticks = element_line(linewidth = 0.6, colour = "grey10"),
    axis.text  = element_text(size = 18 + BUMP, colour = "grey10"),
    axis.title = element_text(size = 18 + BUMP, colour = "grey10"),
    legend.position = "right",
    legend.title = element_text(size = 18 + BUMP),
    legend.text  = element_text(size = 16 + BUMP),
    plot.margin = margin(6, 6, 6, 6)
  ) +
  labs(
    x = paste0("PC1 (", round(100 * ve[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve[2], 1), "%)"),
    color = "Platform"
  )

save_plot_3fmt(
  plot = p_platform,
  out_dir = out_dir,
  stem = "SuppFigSX_PCA_PC1_PC2_byPlatform",
  width = 10.0, height = 6.5,
  dpi_png = 400, dpi_tiff = 400
)

# ---- Side-by-side composite: cohort+legend  | gap | platform+legend ----
suppressPackageStartupMessages({
  library(cowplot)
  library(grid)
})

# Make borderless versions JUST for legend extraction
p_cohort_leg <- p_cohort +
  theme(
    panel.border = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    legend.background = element_blank(),
    legend.box.background = element_blank()
  )

p_platform_leg <- p_platform +
  theme(
    panel.border = element_blank(),
    plot.background = element_blank(),
    panel.background = element_blank(),
    legend.background = element_blank(),
    legend.box.background = element_blank()
  )

legC <- cowplot::get_legend(p_cohort_leg)
legP <- cowplot::get_legend(p_platform_leg)

# Remove legends from the main panels
pC_noleg <- p_cohort   + theme(legend.position = "none")
pP_noleg <- p_platform + theme(legend.position = "none")

# Put each plot next to its own legend
# (use the SAME legend width so the plot areas match)
LEG_W <- 0.55   # increase if labels are long / font is big
GAP_W <- 0.05

pC_block <- cowplot::plot_grid(
  pC_noleg, legC,
  ncol = 2,
  rel_widths = c(1, LEG_W),
  align = "h"
)

pP_block <- cowplot::plot_grid(
  pP_noleg, legP,
  ncol = 2,
  rel_widths = c(1, LEG_W),
  align = "h"
)

# Combine with a spacer column in the middle
p_cohort_platform <- cowplot::plot_grid(
  pC_block,
  grid::nullGrob(),
  pP_block,
  ncol = 3,
  rel_widths = c(1, GAP_W, 1),
  align = "hv",
  axis = "tb"
)

save_plot_3fmt(
  plot = p_cohort_platform,
  out_dir = out_dir,
  stem = "SuppFigSX_PCA_PC1_PC2_byCohort_plus_byPlatform_COMBINED",
  width = 20.0, height = 6.5,
  dpi_png = 400, dpi_tiff = 400
)

message("[Supp Fig SX] Wrote: SuppFigSX_PCA_PC1_PC2_byCohort_plus_byPlatform_COMBINED.{pdf,png,tiff}")

message("\n✅ Done.")
message("Wrote:")
message(" - Fig4B_PC_subtype_alignment_metrics.csv")
message(" - Fig4B_PCA_PC1_PC2_subtype.{pdf,png}")
message(" - Fig4B_PCA_PC1_PC2_byCellTypeProportion_facet.{pdf,png}")
message(" - Fig4B_PCA_PC1_PC2_arrows_selectedCellTypes.{pdf,png}")
message(" - Fig4B_PCA_PC1_PC2_black.{pdf,png}")
message(" - Fig4B_PCA_PC1_PC2_subtype_plus_black_COMBINED.{pdf,png}")
message("Arrow columns used: fibroblast=", fib_col, " ; monocyte=", mon_col, " ; malignant=", mal_col)
print(arrow_dt)
