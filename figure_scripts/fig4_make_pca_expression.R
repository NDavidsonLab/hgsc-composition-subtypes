#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(irlba)
  library(ggplot2)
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

# If some merged tables store sample IDs like "GSE26712_GSM657529" or "GSE26712.GSM657529"
strip_dataset_prefix <- function(sample, dataset) {
  sample <- as.character(sample)
  dataset <- as.character(dataset)

  s <- trimws(sample)

  # remove "GSE26712_" or "GSE26712." at start (raw dataset)
  s <- sub(paste0("^", dataset, "[_.]"), "", s)

  # also try underscore-canonical dataset (handles dots vs underscores)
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

# Auto-detect delimiter from extension; support gz/bgz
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

# Find required columns by name (case-insensitive)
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

# Prefer `sample`; otherwise parse from sample_global / sample_key if present
if (!is.na(sm_idx)) {
  merged_all$dataset_raw <- merged_all[[ds_idx]]
  merged_all$sample_raw  <- merged_all[[sm_idx]]
} else if (!is.na(sg_idx)) {
  merged_all$dataset_raw <- merged_all[[ds_idx]]
  merged_all$sample_raw  <- sub("^.*::", "", as.character(merged_all[[sg_idx]]))
} else {
  stop("merged_ALL.csv: could not find a sample/tumor column. Need `sample` (preferred) or `sample_global`/`sample_key`.\n",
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
# Discover expression datasets (support bulk_data_* and expression_*)
# Ignore meta files (bulk_meta_*, expression_meta_*)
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
    "Expected something like:\n",
    "  bulk_data_<DATASET>.tsv  OR  expression_<DATASET>.tsv\n",
    "and will ignore:\n",
    "  bulk_meta_<DATASET>.* , expression_meta_<DATASET>.*"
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

# Handle duplicates post-canonicalization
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

  # If samples x genes, transpose (heuristic)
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

  # drop genes with too many NAs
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
    "Likely mismatch between expression column names and merged_ALL sample IDs.\n",
    "Example expr keys: ", paste(head(colnames(expr_z), 5), collapse = ", "), "\n",
    "Example merged keys: ", paste(head(merged_all$sample_key, 5), collapse = ", ")
  )
}

# lock ordering
expr_z <- expr_z[, keep_keys, drop = FALSE]
meta_use <- merged_all[match(keep_keys, merged_all$sample_key), ]
stopifnot(all(meta_use$sample_key == keep_keys))

# ----------------------------
# PCA (attach metadata without joins; meta_use is already aligned)
# ----------------------------

X <- t(expr_z)  # samples x genes

# Ensure gene names are present on PCA input (genes = columns of X)
if (is.null(colnames(X)) || all(grepl("^[0-9]+$", colnames(X)))) {
  colnames(X) <- rownames(expr_z)
}
stopifnot(!is.null(colnames(X)))
message("Example gene names used in PCA: ", paste(head(colnames(X), 5), collapse = ", "))

set.seed(1)
pca <- prcomp_irlba(X, n = n_pcs, center = FALSE, scale. = FALSE)
ve <- (pca$sdev^2) / sum(pca$sdev^2)

# Scores (samples)
scores <- as.data.frame(pca$x)
scores$sample_key <- keep_keys  # enforce correct keys

# Loadings (genes) — robustly assign gene names from colnames(X)
loadings <- as.data.frame(pca$rotation)
loadings$gene <- colnames(X)

# Sanity check: gene names should not be numeric indices
if (all(grepl("^[0-9]+$", loadings$gene))) {
  stop("Loadings gene names are still numeric; colnames(X) look wrong.")
}
message("Example genes in loadings: ", paste(head(loadings$gene, 5), collapse = ", "))

# Attach only the columns we need for plotting/output
meta_keep_cols <- intersect(c("dataset", "sample", "subtype", "subtype_simple"), colnames(meta_use))
meta_keep <- as.data.frame(meta_use)[, meta_keep_cols, drop = FALSE]

# Safety: ensure no duplicate column names after cbind
meta_keep <- meta_keep[, setdiff(colnames(meta_keep), colnames(scores)), drop = FALSE]
scores <- cbind(scores, meta_keep)

dups <- names(scores)[duplicated(names(scores))]
if (length(dups)) stop("Duplicate columns in scores: ", paste(unique(dups), collapse = ", "))

if (!"subtype_simple" %in% colnames(scores)) stop("subtype_simple missing after attaching metadata.")
if (all(is.na(scores$subtype_simple))) stop("subtype_simple is all NA after attaching metadata.")

# ----------------------------
# Save PCA tables
# ----------------------------
fwrite(scores,   file.path(out_dir, "pca_scores.tsv"),   sep = "\t")
fwrite(loadings, file.path(out_dir, "pca_loadings.tsv"), sep = "\t")
fwrite(data.table(PC = paste0("PC", seq_along(ve)), var_explained = ve),
       file.path(out_dir, "pca_variance_explained.tsv"), sep = "\t")

# ---- Write loadings with a unique filename (avoid overwrites from other rules) ----
loadings_out <- file.path(out_dir, "pca_loadings_with_genes.tsv")

loadings$gene <- as.character(loadings$gene)  # just to be safe
fwrite(loadings, loadings_out, sep = "\t")

# ---- Immediately re-read and verify what's on disk ----
chk <- fread(loadings_out, nrows = 5)
message("WROTE: ", loadings_out)
message("On-disk gene head: ", paste(chk$gene, collapse = ", "))

# ----------------------------
# Fig4B: PC1 vs PC2 colored by subtype
# ----------------------------
plot_df <- scores[!is.na(scores$subtype_simple) & is.finite(scores$PC1) & is.finite(scores$PC2), , drop = FALSE]
if (nrow(plot_df) == 0) stop("No rows left to plot after filtering missing subtype_simple.")

subtype_colors <- c(
  IMR = "#6A3D9A",
  DIF = "#4D4D4D",
  PRO = "#1F4E79",
  MES = "#8C2D23"
)

plot_df$subtype_simple <- factor(plot_df$subtype_simple, levels = c("IMR","DIF","PRO","MES"))

p <- ggplot(plot_df, aes(PC1, PC2)) +
  geom_point(aes(color = subtype_simple), alpha = 0.9, size = 2.4) +
  scale_color_manual(values = subtype_colors, drop = FALSE) +
  theme_bw() +
  theme(
    # Text
    axis.title.x = element_text(size = 28),
    axis.title.y = element_text(size = 28),
    axis.text.x  = element_text(size = 22),
    axis.text.y  = element_text(size = 22),
    legend.title = element_text(size = 24),
    legend.text  = element_text(size = 22),

    # Remove grids
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),

    # Uniform plot border
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 1
    ),

    # Turn off axis lines (avoid double border)
    axis.line = element_blank(),

    # Ticks
    axis.ticks = element_line(linewidth = 1.2),

    # Legend
    legend.position = "right",

    # Margins
    plot.margin = margin(10, 10, 10, 10),
    legend.key.size = unit(1.2, "lines")
  ) +
  labs(
    x = paste0("PC1 (", round(100 * ve[1], 1), "%)"),
    y = paste0("PC2 (", round(100 * ve[2], 1), "%)"),
    color = "Subtype"
  ) +
  coord_cartesian(clip = "off", expand = TRUE)


ggsave(file.path(out_dir, "Fig4B_PCA_PC1_PC2_subtype.png"),
       p, width = 8.2, height = 6.8, dpi = 600)

ggsave(
  file.path(out_dir, "Fig4B_PCA_PC1_PC2_subtype.pdf"),
  p,
  width = 7.5,
  height = 6.5,
  useDingbats = FALSE
)

ggsave(
  file.path(out_dir, "Fig4B_PCA_PC1_PC2_subtype.png"),
  p,
  width = 7.5,
  height = 6.5,
  dpi = 400
)

# ----------------------------
# Fig4C: top +/- PC1 and PC2 loadings (readable lollipop)
# ----------------------------

loadings_path <- file.path(out_dir, "pca_loadings_with_genes.tsv")
if (!file.exists(loadings_path)) {
  stop("Missing loadings file: ", loadings_path,
       "\nMake sure PCA wrote pca_loadings_with_genes.tsv before plotting Fig4C.")
}

loadings2 <- fread(loadings_path)

# Ensure gene is character (never factor codes)
if (!("gene" %in% colnames(loadings2))) {
  stop("Loadings file must contain column 'gene'. Found: ",
       paste(colnames(loadings2), collapse = ", "))
}
loadings2$gene <- as.character(loadings2$gene)

k <- 10

make_loading_lollipop <- function(df, pc_col, k = 10,
                                 pos_color = "#6A3D9A",
                                 neg_color = "#1F4E79",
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
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.7, color = "grey60") +
    geom_segment(aes(x = 0, xend = loading, yend = gene),
                 linewidth = 0.8, color = "grey70") +
    geom_point(aes(color = direction), size = 4) +
    scale_color_manual(
      values = c(positive = pos_color, negative = neg_color),
      guide = "none"
    ) +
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

  ggsave(paste0(out_prefix, "_loadings.pdf"),
         p, width = 4, height = 6.5, useDingbats = FALSE)
  ggsave(paste0(out_prefix, "_loadings.png"),
         p, width = 4, height = 6.5, dpi = 600)

  invisible(out_tbl)
}

# Make both plots (and their corresponding TSVs)
make_loading_lollipop(loadings2, "PC1", k = k,
                      out_prefix = file.path(out_dir, "Fig4C_PC1"))
make_loading_lollipop(loadings2, "PC2", k = k,
                      out_prefix = file.path(out_dir, "Fig4C_PC2"))

message("\n✅ Done. Outputs in: ", out_dir)
message(" - Fig4B_PCA_PC1_PC2_subtype.png")
message(" - pca_scores.tsv / pca_loadings.tsv / pca_variance_explained.tsv")
message(" - pca_variance_explained.tsv")
message(" - Fig4C_PC2_loadings_top_bottom.tsv")


# ----------------------------
# Fig4D: Forest plot of association between PC scores and cell-type proportions
#   - per dataset: Spearman correlation (rho) between PCk and each cell type fraction
#   - meta-analysis across datasets: random effects (DerSimonian-Laird) on Fisher z
# ----------------------------

# ---- Build a single analysis table with PCs + proportions + dataset ----
pc_cols <- c("PC1", "PC2")

# meta_use is aligned to keep_keys already
meta_df <- as.data.frame(meta_use)
meta_df$sample_key <- keep_keys

# Candidate numeric columns (plus allow character columns that can be coerced)
coerce_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

# Exclude known non-proportion columns explicitly
exclude_cols <- unique(c(
  "dataset_raw","sample_raw","dataset","sample","sample_key",
  "subtype","subtype_simple","margin",
  # subtype indicator columns that sometimes exist
  "IMR","DIF","PRO","MES",
  # PCs if they somehow exist in meta
  paste0("PC", seq_len(n_pcs))
))

# Identify columns that look like proportions in [0,1]
looks_like_prop <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) < 20) return(FALSE)
  q <- quantile(v, c(0.01, 0.99), na.rm = TRUE)
  (q[[1]] >= -0.05 && q[[2]] <= 1.05)
}

prop_cols <- character(0)
for (cn in setdiff(names(meta_df), exclude_cols)) {
  v <- meta_df[[cn]]
  v <- if (is.numeric(v) || is.integer(v)) v else coerce_numeric(v)
  if (looks_like_prop(v)) prop_cols <- c(prop_cols, cn)
}
prop_cols <- unique(prop_cols)

if (length(prop_cols) == 0) {
  stop("Fig4D: Could not detect any cell-type proportion columns in merged_ALL/meta_use.")
}

message("\nFig4D: Using proportion columns (n=", length(prop_cols), "): ",
        paste(prop_cols, collapse = ", "))

# scores already contains PC1/PC2 and sample_key
score_df <- as.data.frame(scores)[, c("sample_key", pc_cols), drop = FALSE]
meta_prop <- meta_df[, c("sample_key", "dataset", prop_cols), drop = FALSE]

dt <- merge(
  as.data.table(score_df),
  as.data.table(meta_prop),
  by = "sample_key",
  all.x = TRUE
)

# Coerce proportions numeric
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

  # Fisher z transform (for meta-analysis); clamp rho to avoid Inf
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
if (nrow(res_dt) == 0) stop("Fig4D: No per-dataset correlations computed (too few samples per dataset?).")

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
if (nrow(meta_dt) == 0) stop("Fig4D: No meta-analysis results (need >=2 datasets per cell type).")

fwrite(meta_dt, file.path(out_dir, "Fig4D_PC_celltype_meta_RE.tsv"), sep = "\t")

# ----------------------------
# Forest plot (meta-analysis summary only)
# ----------------------------
make_forest_plot <- function(meta_dt, pc_label, out_prefix,
                             pos_color = "#6A3D9A", neg_color = "#1F4E79") {
  dfp <- meta_dt[pc == pc_label]
  if (nrow(dfp) == 0) stop("No meta results for ", pc_label)

  dfp <- dfp[order(rho)]
  dfp$cell_type <- factor(dfp$cell_type, levels = dfp$cell_type)
  dfp$direction <- ifelse(dfp$rho >= 0, "positive", "negative")

  # Height scales with number of rows
  H <- max(3.5, 0.35 * nrow(dfp) + 1.5)

  p <- ggplot(dfp, aes(x = rho, y = cell_type)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.7, color = "grey60") +
    geom_errorbarh(aes(xmin = rho_lo, xmax = rho_hi, color = direction),
                   height = 0.20, linewidth = 1.0) +
    geom_point(aes(color = direction), size = 3.4) +
    scale_color_manual(values = c(positive = pos_color, negative = neg_color), guide = "none") +
    theme_bw() +
    theme(
      axis.title.x = element_text(size = 24),
      axis.title.y = element_blank(),
      axis.text.x  = element_text(size = 18),
      axis.text.y  = element_text(size = 18),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1.0),
      axis.line    = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin  = margin(8, 8, 8, 8)
    ) +
    labs(x = paste0(pc_label, " association \n (random-effects Spearman ρ)"))

  ggsave(paste0(out_prefix, ".pdf"), p, width = 5.5, height = H, useDingbats = FALSE)
  ggsave(paste0(out_prefix, ".png"), p, width = 5.5, height = H, dpi = 600)

  invisible(p)
}

make_forest_plot(meta_dt, "PC1", file.path(out_dir, "Fig4D_Forest_PC1_celltype"))
make_forest_plot(meta_dt, "PC2", file.path(out_dir, "Fig4D_Forest_PC2_celltype"))

message("\n✅ Fig4D complete. Outputs in: ", out_dir)
message(" - Fig4D_PC_celltype_spearman_by_dataset.tsv")
message(" - Fig4D_PC_celltype_meta_RE.tsv")
message(" - Fig4D_Forest_PC1_celltype.pdf/png")
message(" - Fig4D_Forest_PC2_celltype.pdf/png")
