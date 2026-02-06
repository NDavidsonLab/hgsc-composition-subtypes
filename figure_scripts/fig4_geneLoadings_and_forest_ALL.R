#!/usr/bin/env Rscript
# ============================================================
# Fig4 (ALL) — Gene loadings + Forest plots ONLY
#   - computes PCA from ALL tumors (expression matrices + merged_ALL.csv)
#   - writes: pca_loadings_with_genes.tsv (+ pca_variance_explained.tsv optional)
#   - writes: per-dataset Spearman + random-effects meta-analysis + forest plots for PC1/PC2
#
# Usage:
#   Rscript fig4_geneLoadings_and_forest_ALL.R <in_dir> <merged_dir> <out_dir> [top_mad_genes] [n_pcs]
#
# Inputs expected in in_dir:
#   bulk_data_<DATASET>.{tsv,csv,txt}[.gz|.bgz]  OR  expression_<DATASET>.{tsv,csv,txt}[.gz|.bgz]
# (meta files bulk_meta_*, expression_meta_* are ignored)
#
# Required in merged_dir:
#   merged_ALL.csv  (must include dataset + sample identifiers and cell-type proportion columns)
#
# Outputs in out_dir:
#   - pca_loadings_with_genes.tsv
#   - pca_variance_explained.tsv
#   - Fig4D_PC_celltype_spearman_by_dataset.tsv
#   - Fig4D_PC_celltype_meta_RE.tsv
#   - Fig4D_Forest_PC1_celltype.pdf/png
#   - Fig4D_Forest_PC2_celltype.pdf/png
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(irlba)
  library(ggplot2)
  library(dplyr)
  library(fgsea)
  library(msigdbr)
})

args <- commandArgs(trailingOnly = TRUE)

in_dir <- ifelse(length(args) >= 1, args[1],
                 "/local/storage/Stephanie/CU/HGSC_subtype_deconvolution/Fig3_Snakemake_TEST/data_local/deconvolution_input")
merged_dir <- ifelse(length(args) >= 2, args[2],
                     "/local/storage/Stephanie/CU/HGSC_subtype_deconvolution/Fig3_Snakemake_TEST/data_local/merged")
out_dir <- ifelse(length(args) >= 3, args[3],
                  "/local/storage/Stephanie/CU/HGSC_subtype_deconvolution/Fig3_Snakemake_TEST/results/Fig4_PCA_expression")

top_mad_genes <- ifelse(length(args) >= 4, as.integer(args[4]), 5000)
n_pcs <- ifelse(length(args) >= 5, as.integer(args[5]), 10)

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

# ---- Save helpers ----
save_3fmt <- function(p, prefix, width, height, dpi = 600) {
  ggsave(paste0(prefix, ".pdf"),  p, width = width, height = height, useDingbats = FALSE)
  ggsave(paste0(prefix, ".png"),  p, width = width, height = height, dpi = dpi)
  ggsave(paste0(prefix, ".tiff"), p, width = width, height = height,
         dpi = dpi, device = "tiff", compression = "lzw")
}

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

message("Loaded merged_ALL rows: ", nrow(merged_all))
message("Merged_ALL datasets (canonical): ", paste(sort(unique(merged_all$dataset)), collapse = ", "))
message("Example merged_ALL keys: ", paste(head(merged_all$sample_key, 5), collapse = ", "))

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
if (!length(data_files)) {
  stop("No expression matrix files found in: ", in_dir, "\n",
       "Expected bulk_data_<DATASET>.tsv or expression_<DATASET>.tsv")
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

message("Detected dataset IDs (raw -> canonical):")
print(data.table(file = basename(data_files), dataset_raw = datasets_raw, dataset_can = datasets))

# ----------------------------
# Read expression, MAD filter, z-score within dataset, combine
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
message("\nCommon genes across datasets (after MAD filter): ", length(common_genes))
if (length(common_genes) < 500) {
  stop("Too few common genes (", length(common_genes), "). Increase top_mad_genes or set top_mad_genes=0.")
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
message("Samples with metadata (intersection): ", length(keep_keys))

if (length(keep_keys) < (n_pcs + 5)) {
  stop("Too few samples after intersecting with merged_ALL metadata.\n",
       "Example expr keys: ", paste(head(colnames(expr_z), 5), collapse = ", "), "\n",
       "Example merged keys: ", paste(head(merged_all$sample_key, 5), collapse = ", "))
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

# Loadings (genes) — this is what you want
loadings <- as.data.frame(pca$rotation)
loadings$gene <- colnames(X)
if (all(grepl("^[0-9]+$", loadings$gene))) stop("Loadings gene names are numeric; colnames(X) are wrong.")

# ---- Export top +/- loadings per PC 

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

    # top positive
    pos <- tmp[order(-loading)][1:min(top_n, .N)]
    pos[, direction := "positive"]

    # top negative (most negative values)
    neg <- tmp[order(loading)][1:min(top_n, .N)]
    neg[, direction := "negative"]

    out_list[[pc]] <- rbind(pos, neg, fill = TRUE)
  }

  out_dt <- rbindlist(out_list, fill = TRUE)
  # Nice ordering in the TSV
  out_dt <- out_dt[order(pc, direction, ifelse(direction == "positive", -loading, loading))]

  fwrite(out_dt, out_file, sep = "\t")
  out_dt
}

pc_all <- paste0("PC", seq_len(n_pcs))
top_loadings_out <- file.path(out_dir, "pca_loadings_top50pos_top50neg_perPC.tsv")
export_top_loadings_per_pc(loadings, pcs = pc_all, top_n = 50, out_file = top_loadings_out)
message("WROTE: ", top_loadings_out)

loadings_out <- file.path(out_dir, "pca_loadings_with_genes.tsv")
loadings$gene <- as.character(loadings$gene)
fwrite(loadings, loadings_out, sep = "\t")


# re-add this (so chk exists)
chk <- fread(loadings_out, nrows = 5)
message("WROTE: ", loadings_out)
message("On-disk gene head: ", paste(chk$gene, collapse = ", "))

# keep variance explained (useful downstream; harmless)
fwrite(data.table(PC = paste0("PC", seq_along(ve)), var_explained = ve),
       file.path(out_dir, "pca_variance_explained.tsv"), sep = "\t")

chk <- fread(loadings_out, nrows = 5)
message("WROTE: ", loadings_out)
message("On-disk gene head: ", paste(chk$gene, collapse = ", "))

# ============================================================
# Forest plots: PC~cell-type proportions (per dataset + meta RE)
# ============================================================

# Scores table for correlations
scores <- as.data.frame(pca$x)
scores$sample_key <- keep_keys
scores$dataset <- meta_use$dataset

pc_cols <- c("PC1","PC2")

# Candidate numeric columns (plus allow character columns that can be coerced)
coerce_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

# Exclude known non-proportion columns
exclude_cols <- unique(c(
  "dataset_raw","sample_raw","dataset","sample","sample_key",
  "subtype","subtype_simple","margin","consensusOV","source",
  "IMR","DIF","PRO","MES",
  paste0("PC", seq_len(n_pcs))
))

# identify prop-like columns in [0,1] (tolerate slight slack)
looks_like_prop <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) < 20) return(FALSE)
  q <- quantile(v, c(0.01, 0.99), na.rm = TRUE)
  (q[[1]] >= -0.05 && q[[2]] <= 1.05)
}

meta_df <- as.data.frame(meta_use)
meta_df$sample_key <- keep_keys

prop_cols <- character(0)
for (cn in setdiff(names(meta_df), exclude_cols)) {
  v <- meta_df[[cn]]
  v <- if (is.numeric(v) || is.integer(v)) v else coerce_numeric(v)
  if (looks_like_prop(v)) prop_cols <- c(prop_cols, cn)
}
prop_cols <- unique(prop_cols)
if (!length(prop_cols)) stop("Fig4D: Could not detect any cell-type proportion columns in merged_ALL/meta_use.")

message("\nFig4D: Using proportion columns (n=", length(prop_cols), "): ", paste(prop_cols, collapse = ", "))

score_df <- as.data.table(scores)[, c("sample_key","dataset", pc_cols), with = FALSE]
meta_prop <- as.data.table(meta_df)[, c("sample_key","dataset", prop_cols), with = FALSE]

dt <- merge(score_df, meta_prop, by = c("sample_key","dataset"), all.x = TRUE)

for (cn in prop_cols) dt[[cn]] <- coerce_numeric(dt[[cn]])

# ----------------------------
# Per-dataset Spearman correlations
# ----------------------------
spearman_by_dataset <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  n <- length(x)
  if (n < 15) return(NULL)

  ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  rho <- as.numeric(ct$estimate)
  p   <- as.numeric(ct$p.value)

  rho_c <- max(min(rho, 0.999999), -0.999999)
  z <- 0.5 * log((1 + rho_c) / (1 - rho_c))
  se_z <- 1 / sqrt(n - 3)

  data.table(n = n, rho = rho, p = p, z = z, se_z = se_z)
}

res_list <- list()
for (pc_label in pc_cols) {
  for (ct_label in prop_cols) {
    tmp <- dt[, {
      out <- spearman_by_dataset(get(pc_label), get(ct_label))
      if (is.null(out)) NULL else out
    }, by = .(dataset)]

    if (!is.null(tmp) && nrow(tmp) > 0) {
      tmp[, pc := pc_label]
      tmp[, cell_type := ct_label]
      res_list[[paste(pc_label, ct_label, sep="::")]] <- tmp
    }
  }
}

res_dt <- rbindlist(res_list, fill = TRUE)
if (!nrow(res_dt)) stop("Fig4D: No per-dataset correlations computed (too few samples per dataset?).")

fwrite(res_dt, file.path(out_dir, "Fig4D_PC_celltype_spearman_by_dataset.tsv"), sep = "\t")

# ----------------------------
# Random-effects meta-analysis (DerSimonian–Laird) on Fisher z
# ----------------------------
meta_RE_DL <- function(z, se) {
  k <- length(z)
  w <- 1 / (se^2)
  z_FE <- sum(w * z) / sum(w)
  Q <- sum(w * (z - z_FE)^2)
  C <- sum(w) - (sum(w^2) / sum(w))
  tau2 <- max(0, (Q - (k - 1)) / C)
  w_RE <- 1 / (se^2 + tau2)
  z_RE <- sum(w_RE * z) / sum(w_RE)
  se_RE <- sqrt(1 / sum(w_RE))
  ci_lo <- z_RE - 1.96 * se_RE
  ci_hi <- z_RE + 1.96 * se_RE

  rho_RE <- (exp(2 * z_RE) - 1) / (exp(2 * z_RE) + 1)
  rho_lo <- (exp(2 * ci_lo) - 1) / (exp(2 * ci_lo) + 1)
  rho_hi <- (exp(2 * ci_hi) - 1) / (exp(2 * ci_hi) + 1)

  data.table(k = k, tau2 = tau2, rho = rho_RE, rho_lo = rho_lo, rho_hi = rho_hi,
             z_RE = z_RE, se_RE = se_RE)
}

meta_list <- list()
for (pc_label in pc_cols) {
  for (ct_label in prop_cols) {
    sub <- res_dt[pc == pc_label & cell_type == ct_label & is.finite(z) & is.finite(se_z)]
    if (nrow(sub) < 2) next
    m <- meta_RE_DL(sub$z, sub$se_z)
    m[, pc := pc_label]
    m[, cell_type := ct_label]
    m[, n_total := sum(sub$n)]
    meta_list[[paste(pc_label, ct_label, sep="::")]] <- m
  }
}
meta_dt <- rbindlist(meta_list, fill = TRUE)
if (!nrow(meta_dt)) stop("Fig4D: No meta-analysis results (need >=2 datasets per cell type).")

fwrite(meta_dt, file.path(out_dir, "Fig4D_PC_celltype_meta_RE.tsv"), sep = "\t")

# ----------------------------
# Forest plot (meta-analysis summary only)
# ----------------------------
make_forest_plot <- function(meta_dt, pc_label, out_prefix,
                             pos_color = "#000000",
                             neg_color = "#000000",
                             cross_color = "black") {

  dfp <- meta_dt[pc == pc_label]
  if (!nrow(dfp)) stop("No meta results for ", pc_label)

  # classify by CI relative to 0
  dfp$ci_class <- dplyr::case_when(
    dfp$rho_lo > 0 ~ "pos",
    dfp$rho_hi < 0 ~ "neg",
    TRUE           ~ "cross"
  )

  # order for plotting
  dfp <- dfp[order(dfp$rho), ]
  dfp$cell_type <- factor(dfp$cell_type, levels = dfp$cell_type)

  # Height scales with number of rows
  H <- max(3.5, 0.35 * nrow(dfp) + 1.5)

  p <- ggplot(dfp, aes(x = rho, y = cell_type)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.85, color = "grey60") +
    geom_errorbarh(
      aes(xmin = rho_lo, xmax = rho_hi, color = ci_class),
      height = 0.20, linewidth = 1.0
    ) +
    geom_point(aes(color = ci_class), size = 3.9) +
    scale_color_manual(
      values = c(pos = pos_color, neg = neg_color, cross = cross_color),
      guide = "none"
    ) +
    theme_bw() +
    theme(
      axis.title.x = element_text(size = 24),
      axis.title.y = element_blank(),
      axis.text.x  = element_text(size = 20),
      axis.text.y  = element_text(size = 20),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1.0),
      axis.line    = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin  = margin(8, 8, 8, 8)
    ) +
    labs(x = paste0(pc_label, " association \n (random-effects Spearman \u03c1)"))

  save_3fmt(p, out_prefix, width = 5.5, height = H, dpi = 600)

  invisible(p)
}

make_forest_plot(meta_dt, "PC1", file.path(out_dir, "Fig4D_Forest_PC1_celltype"))
make_forest_plot(meta_dt, "PC2", file.path(out_dir, "Fig4D_Forest_PC2_celltype"))

message("\n✅ Fig4D complete. Outputs in: ", out_dir)
message(" - Fig4D_PC_celltype_spearman_by_dataset.tsv")
message(" - Fig4D_PC_celltype_meta_RE.tsv")
message(" - Fig4D_Forest_PC1_celltype.pdf/png")
message(" - Fig4D_Forest_PC2_celltype.pdf/png")

# ============================================================
# Fig4C: gene loadings lollipop plots (top/bottom loadings)
#   - uses loadings object from PCA above (or on-disk file)
# ============================================================

loadings_path <- file.path(out_dir, "pca_loadings_with_genes.tsv")
if (!file.exists(loadings_path)) {
  # fallback if you didn't write the "with_genes" version for some reason
  alt <- file.path(out_dir, "pca_loadings.tsv")
  if (file.exists(alt)) {
    message("Loadings-with-genes file missing; using: ", alt)
    loadings2 <- fread(alt)
    # try to recover gene column name if present
    if (!("gene" %in% names(loadings2))) {
      stop("Loadings file lacks 'gene' column. Please ensure you write pca_loadings_with_genes.tsv with gene names.")
    }
  } else {
    stop("Missing loadings file(s):\n - ", loadings_path, "\n - ", alt)
  }
} else {
  loadings2 <- fread(loadings_path)
}

if (!("gene" %in% colnames(loadings2))) {
  stop("Loadings file must contain column 'gene'. Found: ",
       paste(colnames(loadings2), collapse = ", "))
}
loadings2$gene <- as.character(loadings2$gene)

k <- 8

make_loading_lollipop_PC1 <- function(df, pc_col = "PC1", k = 8,
                                      color = "#000000",
                                      out_prefix = file.path(out_dir, "Fig4C_PC1")) {

  if (!(pc_col %in% colnames(df))) {
    stop("Loadings file must contain column '", pc_col, "'. Found: ",
         paste(colnames(df), collapse = ", "))
  }

  tmp <- df[, .(gene, loading = as.numeric(get(pc_col)))]
  tmp <- tmp[is.finite(tmp$loading), ]

  # take top k by absolute magnitude
  tmp <- tmp[order(abs(tmp$loading), decreasing = TRUE), ][1:k]

  # order for plotting (small → large)
  tmp <- tmp[order(tmp$loading), ]
  tmp$gene <- factor(tmp$gene, levels = tmp$gene)

  fwrite(tmp, paste0(out_prefix, "_loadings_top.tsv"), sep = "\t")

  p <- ggplot(tmp, aes(x = loading, y = gene)) +
    geom_vline(xintercept = 0, linetype = "dashed",
               linewidth = 0.85, color = "grey60") +
    geom_segment(aes(x = 0, xend = loading, yend = gene),
                 linewidth = 0.8, color = "grey70") +
    geom_point(size = 5, color = color) +
scale_x_continuous(
  breaks = c(-0.15, -0.05, 0.05)
) +
coord_cartesian(xlim = c(-0.2, 0.1)) +
    theme_bw() +
    theme(
      axis.title.x = element_text(size = 24),
      axis.title.y = element_blank(),
      axis.text.x  = element_text(size = 20),
      axis.text.y  = element_text(size = 18),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1.0),
      axis.line    = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin  = margin(8, 8, 8, 8)
    ) +
    labs(x = "PC1 loading")

  save_3fmt(p, paste0(out_prefix, "_loadings"),
            width = 4.5, height = 3.5, dpi = 600)

  invisible(tmp)
}

make_loading_lollipop <- function(df, pc_col, k = 8,
                                 pos_color = "#000000",
                                 neg_color = "#000000",
                                 out_prefix = file.path(out_dir, paste0("Fig4C_", pc_col))) {
  if (!(pc_col %in% colnames(df))) {
    stop("Loadings file must contain column '", pc_col, "'. Found: ",
         paste(colnames(df), collapse = ", "))
  }

  tmp <- df[, .(gene, loading = as.numeric(get(pc_col)))]
  tmp <- tmp[is.finite(tmp$loading), ]
  if (nrow(tmp) == 0) stop("No finite values found for ", pc_col, " loadings.")

  tmp <- tmp[order(tmp$loading, decreasing = TRUE), ]

  pos <- head(tmp, k)
  neg <- tail(tmp, k)

  out_tbl <- rbind(
    data.frame(direction = "positive", pos),
    data.frame(direction = "negative", neg)
  )

  # Order genes from most negative -> most positive for plotting
  out_tbl <- out_tbl[order(out_tbl$loading), ]
  out_tbl$gene <- factor(out_tbl$gene, levels = out_tbl$gene)

  # Write the table that matches what you plotted
  fwrite(out_tbl, paste0(out_prefix, "_loadings_top_bottom.tsv"), sep = "\t")

  # Lollipop plot
  p <- ggplot(out_tbl, aes(x = loading, y = gene)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.85, color = "grey60") +
    geom_segment(aes(x = 0, xend = loading, yend = gene),
                 linewidth = 0.8, color = "grey70") +
    geom_point(aes(color = direction), size = 5) +
    scale_color_manual(
      values = c(positive = pos_color, negative = neg_color),
      guide = "none"
    ) + 
scale_x_continuous(
  breaks = c(-0.15, -0.05, 0.05)
) +
coord_cartesian(xlim = c(-0.2, 0.1)) +
    theme_bw() +
    theme(
      axis.title.x = element_text(size = 24),
      axis.title.y = element_blank(),
      axis.text.x  = element_text(size = 20),
      axis.text.y  = element_text(size = 18),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1.0),
      axis.line    = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin  = margin(8, 8, 8, 8)
    ) +
    labs(x = paste0(pc_col, " loading"))

  save_3fmt(p, paste0(out_prefix, "_loadings"), width = 4.5, height = 5.5, dpi = 600)

  invisible(out_tbl)
}

make_loading_lollipop_PC1(loadings2, k = 10,
                          out_prefix = file.path(out_dir, "Fig4C_PC1"))
make_loading_lollipop(loadings2, "PC2", k = k, out_prefix = file.path(out_dir, "Fig4C_PC2"))

message("\n✅ Fig4C complete. Outputs in: ", out_dir)
message(" - Fig4C_PC1_loadings.pdf/png + TSV")
message(" - Fig4C_PC2_loadings.pdf/png + TSV")

# ============================================================
# Fig4C-pathways: GSEA on PC loadings (Hallmark + Reactome)
#   - ranks genes by PC loading
#   - outputs TSV + dotplot for PC1/PC2
# ============================================================

if (!requireNamespace("fgsea", quietly = TRUE) ||
    !requireNamespace("msigdbr", quietly = TRUE)) {
  stop("Need packages fgsea + msigdbr for pathway analysis. Install them in the container.")
}

# Build gene ranks (named numeric vector) for a PC column
make_ranks <- function(load_df, pc_col) {
  r <- load_df[[pc_col]]
  names(r) <- load_df$gene
  r <- r[is.finite(r)]
  # if duplicate gene symbols exist, keep the max absolute loading
  r <- tapply(r, names(r), function(v) v[which.max(abs(v))])
  r <- sort(r, decreasing = TRUE)
  r
}

# MSigDB gene sets (human symbols; assumes your loadings genes are symbols)
hallmark <- msigdbr(species = "Homo sapiens", category = "H") |>
  dplyr::select(gs_name, gene_symbol)

reactome <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME") |>
  dplyr::select(gs_name, gene_symbol)

to_pathways <- function(df) split(df$gene_symbol, df$gs_name)

pathways_H <- to_pathways(hallmark)
pathways_R <- to_pathways(reactome)

run_fgsea <- function(ranks, pathways, label, pc_label) {
  fg <- fgsea::fgseaMultilevel(
    pathways = pathways,
    stats    = ranks,
    minSize  = 10,
    maxSize  = 500
  )
  fg <- as.data.table(fg)[order(padj, -abs(NES))]
  out_tsv <- file.path(out_dir, paste0("Fig4C_GSEA_", label, "_", pc_label, ".tsv"))
  fwrite(fg, out_tsv, sep = "\t")
  message("WROTE: ", out_tsv)
  fg
}

plot_fgsea_dot <- function(fg, label, pc_label, top_n = 6) {
  if (!nrow(fg)) return(NULL)
  # take top positive and top negative by padj, then by |NES|
  fg_pos <- fg[NES > 0][order(padj, -NES)][1:min(top_n, .N)]
  fg_neg <- fg[NES < 0][order(padj,  NES)][1:min(top_n, .N)]
  sub <- rbind(fg_pos, fg_neg)
  if (!nrow(sub)) return(NULL)

  # remove Hallmark prefix for nicer labels
  sub[, pathway := gsub("^HALLMARK_", "", pathway)]

  sub[, pathway := factor(pathway, levels = pathway[order(NES)])]
  p <- ggplot(sub, aes(x = NES, y = pathway, size = -log10(padj))) +
    geom_point() +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8, color = "grey60") +
    scale_size_continuous(range = c(2, 8)) +
    theme_bw() +
    theme(
      axis.title.y = element_blank(),
      axis.title.x = element_text(size = 26),
      axis.text.y  = element_text(size = 22),
      axis.text.x  = element_text(size = 22),

      legend.title = element_text(size = 22),
      legend.text  = element_text(size = 20),
      legend.key.size = unit(0.6, "cm"),

      panel.grid.major.y = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1.0),
      panel.grid.minor   = element_blank(),
      plot.margin  = margin(8, 8, 8, 8)
    ) +
    labs(
      x = "NES",
      title = paste0(pc_label, " GSEA: ", label),
      size  = expression(-log[10]("FDR"))
    )

  prefix <- file.path(out_dir, paste0("Fig4C_GSEA_", label, "_", pc_label))
  save_3fmt(p, prefix, width = 12.0, height = 5.5, dpi = 600)
  invisible(p)
}

# ---- Export top pathways tables ----

export_top_pathways <- function(fg, label, pc_label, top_n = 25, out_dir) {
  fg <- as.data.table(fg)
  if (!nrow(fg)) return(invisible(NULL))

  # Keep naming consistent with your dotplot cleanup
  fg[, pathway_clean := if (label == "Hallmark") gsub("^HALLMARK_", "", pathway) else pathway]

  # Top positive and top negative separately (by FDR, then effect size)
  fg_pos <- fg[NES > 0][order(padj, -NES)][1:min(top_n, .N)]
  fg_neg <- fg[NES < 0][order(padj,  NES)][1:min(top_n, .N)]

  out <- rbind(
    fg_pos[, .(label = label, pc = pc_label, direction = "positive",
               pathway = pathway_clean, NES, padj, pval, size, leadingEdge)],
    fg_neg[, .(label = label, pc = pc_label, direction = "negative",
               pathway = pathway_clean, NES, padj, pval, size, leadingEdge)],
    fill = TRUE
  )

  out_file <- file.path(out_dir, paste0("Fig4C_GSEA_TOP", top_n, "_", label, "_", pc_label, ".tsv"))
  fwrite(out, out_file, sep = "\t")
  message("WROTE: ", out_file)
  invisible(out)
}

# ranks from loadings2 (already loaded from disk)
r_PC1 <- make_ranks(loadings2, "PC1")
r_PC2 <- make_ranks(loadings2, "PC2")

fg1H <- run_fgsea(r_PC1, pathways_H, "Hallmark", "PC1")
fg2H <- run_fgsea(r_PC2, pathways_H, "Hallmark", "PC2")
fg1R <- run_fgsea(r_PC1, pathways_R, "Reactome", "PC1")
fg2R <- run_fgsea(r_PC2, pathways_R, "Reactome", "PC2")

# Export compact top-25 tables (in addition to full fgsea TSVs)
export_top_pathways(fg1H, "Hallmark", "PC1", top_n = 25, out_dir = out_dir)
export_top_pathways(fg2H, "Hallmark", "PC2", top_n = 25, out_dir = out_dir)
export_top_pathways(fg1R, "Reactome", "PC1", top_n = 25, out_dir = out_dir)
export_top_pathways(fg2R, "Reactome", "PC2", top_n = 25, out_dir = out_dir)

plot_fgsea_dot(fg1H, "Hallmark", "PC1")
plot_fgsea_dot(fg2H, "Hallmark", "PC2")
plot_fgsea_dot(fg1R, "Reactome", "PC1")
plot_fgsea_dot(fg2R, "Reactome", "PC2")
