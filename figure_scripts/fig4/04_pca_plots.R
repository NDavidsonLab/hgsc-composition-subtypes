#!/usr/bin/env Rscript
# ============================================================
# Fig4 — PCA PLOTS (ALL panels + supp)
#
# Reads:
#   - <out_dir>/pca_scores.tsv                (from 01_pca_loadings_ALL.R)
#   - <out_dir>/pca_variance_explained.tsv    (from 01_pca_loadings_ALL.R)
#   - <merged_dir>/merged_ALL.csv             (for subtype + cell-type proportions)
#
# Writes (to <out_dir>):
#   Main:
#     - Fig4A_PCA_PC1_PC2_subtype.{pdf,png,tiff}
#     - Fig4B_PCA_PC1_PC2_byCellTypeProportion_3x3.{pdf,png,tiff}
#     - Fig4C_PCA_PC1_PC2_arrows_selectedCellTypes.{pdf,png,tiff}
#     - Fig4C_PC_subtype_alignment_metrics.csv
#
#   Supplement:
#     - FigS4A_PCA_PC1_PC2_byCohort.{pdf,png,tiff}
#     - FigS4B_PCA_PC1_PC2_byPlatform.{pdf,png,tiff}
#     - FigS4AB_PCA_byCohort_plus_byPlatform_COMBINED.{pdf,png,tiff}
#
#   Supplementary tables (PC ~ cell-type proportion Spearman):
#     - Supp_PC_celltype_spearman_raw.tsv/.csv
#     - Supp_PC_celltype_spearman_adj.tsv/.csv
#     - Supp_PC_celltype_spearman_raw_plus_adj.tsv/.csv
#     - Supp_PC_celltype_rho_matrix.tsv
#     - Supp_PC_celltype_rhoAdj_matrix.tsv
#
# Notes:
#   - Fig4B is a strict 3x3 facet grid with this order:
#       T cell, B cell, Monocyte,
#       Dendritic cell, Mast cell, Plasma cell,
#       Endothelial cell, Fibroblast, Malignant cell
#   - Cell-type columns are matched robustly by keyword (no need for exact column names).
#   - Black-only PCA is present but disabled (if(FALSE)).
#
# Usage:
#   Rscript 04_pca_plots.R <merged_dir> <out_dir> [n_pcs_for_spearman]
#
# Example:
#   Rscript 04_pca_plots.R data_local/merged results/Fig4_PCA_expression 10
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
  library(nnet)     # multinom
  library(cowplot)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop(
    "Usage:\n",
    "  Rscript 04_pca_plots.R <merged_dir> <out_dir> [n_pcs_for_spearman]\n",
    "Example:\n",
    "  Rscript 04_pca_plots.R data_local/merged results/Fig4_PCA_expression 10\n"
  )
}

merged_dir <- args[1]
out_dir    <- args[2]
n_pcs_for_spearman <- ifelse(length(args) >= 3, as.integer(args[3]), 10)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(out_dir)) stop("Could not create output directory: ", out_dir)

message("[INFO] merged_dir = ", merged_dir)
message("[INFO] out_dir    = ", out_dir)
message("[INFO] n_pcs_for_spearman = ", n_pcs_for_spearman)

# ----------------------------
# Save helpers: PDF + PNG + TIFF
# ----------------------------
save_plot_3fmt <- function(plot, out_dir, stem,
                           width, height,
                           dpi_png = 400,
                           dpi_tiff = 400,
                           tiff_compression = "lzw") {

  ggsave(
    filename = file.path(out_dir, paste0(stem, ".pdf")),
    plot = plot,
    width = width, height = height,
    useDingbats = FALSE
  )

  ggsave(
    filename = file.path(out_dir, paste0(stem, ".png")),
    plot = plot,
    width = width, height = height,
    dpi = dpi_png
  )

  ggsave(
    filename = file.path(out_dir, paste0(stem, ".tiff")),
    plot = plot,
    width = width, height = height,
    dpi = dpi_tiff,
    compression = tiff_compression
  )
}

# ----------------------------
# Canonicalization helpers (kept for compatibility with other scripts)
# ----------------------------
canon_dataset <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.", "_", x)        # dots -> underscores
  x <- gsub("_eset$", "", x)      # strip trailing _eset
  trimws(x)
}
canon_sample <- function(x) trimws(as.character(x))

strip_dataset_prefix <- function(sample, dataset) {
  sample <- as.character(sample)
  dataset <- as.character(dataset)

  mapply(function(s, d) {
    s <- trimws(s)
    d <- trimws(d)
    if (is.na(s) || is.na(d)) return(trimws(s))

    s <- sub(paste0("^", d, "[_.]"), "", s)
    d_us <- canon_dataset(d)
    s <- sub(paste0("^", d_us, "[_.]"), "", s)
    trimws(s)
  }, sample, dataset, USE.NAMES = FALSE)
}

# ----------------------------
# Load PCA scores + variance explained (from 01 outputs)
# ----------------------------
scores_path <- file.path(out_dir, "pca_scores.tsv")
ve_path     <- file.path(out_dir, "pca_variance_explained.tsv")
merged_path <- file.path(merged_dir, "merged_ALL.csv")

if (!file.exists(scores_path)) stop("Missing PCA scores: ", scores_path, "\nRun 01 first.")
if (!file.exists(ve_path))     stop("Missing variance explained: ", ve_path, "\nRun 01 first.")
if (!file.exists(merged_path)) stop("Missing merged_ALL.csv: ", merged_path)

scores <- fread(scores_path)
ve_dt  <- fread(ve_path)

if (!("sample_key" %in% names(scores))) stop("pca_scores.tsv missing sample_key.")
scores$sample_key <- trimws(as.character(scores$sample_key))

message("[LOAD] scores rows: ", nrow(scores), " cols: ", ncol(scores))
message("[LOAD] variance rows: ", nrow(ve_dt))

if (!all(c("PC", "var_explained") %in% colnames(ve_dt))) {
  stop("pca_variance_explained.tsv missing expected columns.")
}
if (!all(c("PC1","PC2") %in% colnames(scores))) {
  stop("pca_scores.tsv missing PC1/PC2. Columns: ", paste(colnames(scores), collapse = ", "))
}

# Build ve vector indexed by PC name (PC1, PC2, ...)
ve_dt$PC <- as.character(ve_dt$PC)
ve <- setNames(as.numeric(ve_dt$var_explained), ve_dt$PC)
if (!("PC1" %in% names(ve)) || !("PC2" %in% names(ve))) {
  stop("Variance explained file missing PC1/PC2 rows.")
}

# ----------------------------
# Load merged_ALL (auto-detect delimiter robustly)
# ----------------------------
hdr <- readLines(merged_path, n = 1)
sep_guess <- if (grepl("\t", hdr)) "\t" else ","
message("[INFO] merged_ALL delimiter guess: '", sep_guess, "'")

merged_all <- fread(merged_path, sep = sep_guess, header = TRUE)
message("[LOAD] merged_ALL rows: ", nrow(merged_all), " cols: ", ncol(merged_all))

# ----------------------------
# Build sample_key in merged_ALL
# Prefer sample_global if present
# ----------------------------
cols_raw  <- colnames(merged_all)
cols_trim <- trimws(cols_raw)

if ("sample_global" %in% cols_trim) {
  col_sg <- cols_raw[which(cols_trim == "sample_global")[1]]
  merged_all$sample_key <- trimws(as.character(merged_all[[col_sg]]))
} else if (all(c("dataset","sample") %in% cols_trim)) {
  col_ds <- cols_raw[which(cols_trim == "dataset")[1]]
  col_sm <- cols_raw[which(cols_trim == "sample")[1]]
  merged_all$sample_key <- paste(trimws(as.character(merged_all[[col_ds]])),
                                 trimws(as.character(merged_all[[col_sm]])),
                                 sep = "::")
} else {
  stop("merged_ALL.csv missing join columns. Columns: ", paste(cols_raw, collapse = ", "))
}

# ----------------------------
# subtype_simple fix: merged_ALL has `subtype` not `subtype_simple`
# ----------------------------
cols_raw  <- colnames(merged_all)
cols_trim <- trimws(cols_raw)
if (!("subtype" %in% cols_trim)) stop("merged_ALL.csv missing subtype column.")
col_sub <- cols_raw[which(cols_trim == "subtype")[1]]

merged_all$subtype_simple <- factor(trimws(as.character(merged_all[[col_sub]])),
                                    levels = c("IMR","DIF","PRO","MES"))

# ----------------------------
# Canonical join key (THIS is what recovers TCGA RNA-seq)
# - canonicalize DATASET part on BOTH sides
# ----------------------------
make_sample_key_can <- function(sample_key_vec) {
  sk <- trimws(as.character(sample_key_vec))
  parts <- tstrsplit(sk, "::", fixed = TRUE)
  ds <- canon_dataset(parts[[1]])
  sm <- canon_sample(parts[[2]])
  paste(ds, sm, sep = "::")
}

scores$sample_key_can     <- make_sample_key_can(scores$sample_key)
merged_all$sample_key_can <- make_sample_key_can(merged_all$sample_key)

# De-duplicate merged_ALL by canonical key
if (anyDuplicated(merged_all$sample_key_can)) {
  message("[WARN] merged_ALL has duplicate sample_key_can rows; keeping first per key.")
  merged_all <- merged_all[!duplicated(merged_all$sample_key_can), ]
}

# ----------------------------
# Merge on canonical key
# ----------------------------
plot_df <- merge(
  x = scores,
  y = merged_all,
  by = "sample_key_can",
  all.x = TRUE,
  sort = FALSE,
  suffixes = c(".scores", ".merged")
)
plot_df <- as.data.frame(plot_df)

# restore a consistent key name for downstream code
if (!("sample_key" %in% names(plot_df))) {
  if ("sample_key_can" %in% names(plot_df)) {
    plot_df$sample_key <- plot_df$sample_key_can
  } else if ("sample_key.scores" %in% names(plot_df)) {
    plot_df$sample_key <- plot_df$sample_key.scores
  } else if ("sample_key.merged" %in% names(plot_df)) {
    plot_df$sample_key <- plot_df$sample_key.merged
  }
}

# ----------------------------
# Ensure a single `dataset` column exists post-merge
# Prefer merged_ALL dataset if present, otherwise parse from canonical key
# ----------------------------
if ("dataset" %in% names(plot_df)) {
  # nothing
} else if ("dataset.merged" %in% names(plot_df)) {
  plot_df$dataset <- plot_df$dataset.merged
} else if ("dataset.scores" %in% names(plot_df)) {
  plot_df$dataset <- plot_df$dataset.scores
} else {
  plot_df$dataset <- tstrsplit(plot_df$sample_key_can, "::", fixed = TRUE)[[1]]
}

# Also keep an explicit sample id if useful
if (!("sample" %in% names(plot_df))) {
  plot_df$sample <- tstrsplit(plot_df$sample_key_can, "::", fixed = TRUE)[[2]]
}

# Guardrail: subtype_simple must exist + have non-NA
message("[DEBUG] matched subtype_simple: ", sum(!is.na(plot_df$subtype_simple)), " / ", nrow(plot_df))
message("[DEBUG] intersection size (canonical): ",
        length(intersect(scores$sample_key_can, merged_all$sample_key_can)))
message("[DEBUG] subtype_simple counts:")
print(table(plot_df$subtype_simple, useNA = "ifany"))

if (all(is.na(plot_df$subtype_simple))) {
  stop("No rows with subtype_simple after merge. Join failed completely.")
}

# ----------------------------
# Style constants
# ----------------------------
BUMP <- 6
BASE_P0 <- 24 + BUMP   # subtype PCA
BASE_PB <- 24 + BUMP   # arrows PCA
BASE_PA <- 18 + BUMP   # faceted gradient PCA

subtype_colors <- c(
  IMR = "#000000",  # black
  DIF = "#CC2C7A",   # magenta
  PRO = "#00A9A5",  # turquoise
  MES = "#6E6E6E"  # medium gray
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

xlab_pc1 <- paste0("PC1 (", round(100 * ve[["PC1"]], 1), "%)")
ylab_pc2 <- paste0("PC2 (", round(100 * ve[["PC2"]], 1), "%)")

# ============================================================
# Fig 4A — PCA colored by subtype
# ============================================================
dfA <- plot_df[!is.na(plot_df$subtype_simple), , drop = FALSE]
dfA$subtype_simple <- factor(dfA$subtype_simple, levels = c("IMR","DIF","PRO","MES"))
if (nrow(dfA) == 0) stop("No rows with subtype_simple to plot Fig4A.")

p4A <- ggplot(dfA, aes(PC1, PC2)) +
  geom_point(
    aes(fill = subtype_simple),
    shape = 21,
    color = "black",
    stroke = 0.35,
    alpha = 0.9,
    size = 4.2
  ) +
  scale_fill_manual(values = subtype_colors, drop = FALSE) +
  theme_classic(base_size = BASE_PB) +
  theme(
    panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.8),
    axis.line = element_line(linewidth = 0.6, colour = "grey10"),
    axis.ticks = element_line(linewidth = 0.6, colour = "grey10"),
    axis.text  = element_text(size = 18 + BUMP, colour = "grey10"),
    axis.title = element_text(size = 18 + BUMP, colour = "grey10"),

    legend.position = "right",
    legend.title = element_text(size = 18 + BUMP, colour = "grey10"),
    legend.text  = element_text(size = 18 + BUMP, colour = "grey10"),
    legend.margin = margin(l = 8),
    legend.key.width  = unit(0.9, "lines"),
    legend.key.height = unit(0.9, "lines"),

    plot.margin = margin(10, 10, 10, 10)
  ) +
  guides(
    fill = guide_legend(
      override.aes = list(
        shape = 21,
        color = "black",
        stroke = 0.35,
        size = 5,
        alpha = 1
      )
    )
  ) +
  labs(x = xlab_pc1, y = ylab_pc2, fill = "Subtype")

save_plot_3fmt(p4A, out_dir, "Fig4A_PCA_PC1_PC2_subtype", width = 7.5, height = 6.5)

# ============================================================
# Identify cell-type proportion columns robustly
#   - Use keyword matching on merged_ALL columns
#   - KEEP ORIGINAL COLUMN NAMES (with spaces + lowercase) — NO renaming
# ============================================================
find_col_by_any <- function(cols, patterns) {
  cols_l <- tolower(cols)
  for (pat in patterns) {
    hit <- which(grepl(pat, cols_l))
    if (length(hit) > 0) return(cols[hit[1]])
  }
  NA_character_
}

all_cols <- colnames(plot_df)

# Exclude obvious non-proportion columns
excluded_prefix <- c("PC", "dataset", "sample", "subtype", "sample_key")
excluded_exact <- c("dataset_raw","sample_raw","sample_global","margin","consensusOV","source","platform_simple")
candidate_cols <- setdiff(all_cols, c(excluded_exact))
candidate_cols <- candidate_cols[!vapply(candidate_cols, function(x) any(startsWith(x, excluded_prefix)), logical(1))]

# Keep only numeric-ish
is_numish <- function(v) {
  suppressWarnings({
    vv <- as.numeric(v)
    sum(is.finite(vv)) >= 10
  })
}

num_cols <- candidate_cols[vapply(plot_df[, candidate_cols, drop=FALSE], is_numish, logical(1))]

ct_map <- list(
  `T cell`           = c("\\bt\\s*cell\\b", "\\bt_cells?\\b", "tcell"),
  `B cell`           = c("\\bb\\s*cell\\b", "\\bb_cells?\\b", "bcell"),
  `Monocyte`         = c("mono"),
  `Dendritic cell`   = c("dendrit", "\\bdc\\b"),
  `Mast cell`        = c("mast"),
  `Plasma cell`      = c("plasma"),
  `Endothelial cell` = c("endoth", "endo"),
  `Fibroblast`       = c("fibro"),
  `Malignant cell`   = c("malig", "epith", "tumor")
)

ct_cols <- vapply(names(ct_map), function(lbl) {
  find_col_by_any(num_cols, ct_map[[lbl]])
}, character(1))

if (any(is.na(ct_cols))) {
  missing_lbl <- names(ct_cols)[is.na(ct_cols)]
  stop(
    "Could not find required cell-type proportion columns for: ",
    paste(missing_lbl, collapse = ", "),
    "\nNumeric-ish columns available (head): ",
    paste(head(num_cols, 40), collapse = ", ")
  )
}

message("[INFO] Fig4B cell-type columns used:")
print(data.table(label = names(ct_cols), column = unname(ct_cols)))

# ============================================================
# Fig 4B — PCA colored by cell-type proportion (3x3 facets, fixed order)
# ============================================================
dfB <- dfA %>%
  select(any_of(c("PC1","PC2","sample_key","dataset","subtype_simple")),
         any_of(unname(ct_cols))) %>%
  as_tibble()

# IMPORTANT: use any_of() in pivot_longer so we never error if columns change,
# but we already checked above that all ct_cols exist.
longB <- pivot_longer(
  dfB,
  cols = any_of(unname(ct_cols)),
  names_to = "cell_col",
  values_to = "proportion"
) %>%
  filter(is.finite(PC1), is.finite(PC2)) %>%
  mutate(proportion = suppressWarnings(as.numeric(proportion))) %>%
  filter(is.finite(proportion))

# map col -> display label with fixed order
col_to_label <- setNames(names(ct_cols), unname(ct_cols))
longB$cell_type <- col_to_label[longB$cell_col]
facet_levels <- names(ct_map)
longB$cell_type <- factor(longB$cell_type, levels = facet_levels)

# cap to [0,1]
longB$proportion <- pmax(longB$proportion, 0)
longB$proportion <- pmin(longB$proportion, 1)

p4B <- ggplot(longB, aes(PC1, PC2)) +
  geom_point(
    aes(fill = proportion),
    shape = 21,
    color = "grey70",
    stroke = 0.25,
    alpha = 0.95,
    size = 3.0
  ) +
  facet_wrap(~ cell_type, ncol = 3) +
  scale_fill_gradientn(
  colors = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
  limits = c(0, 1),
  values = scales::rescale(c(0, 0.08, 0.20, 0.55, 1)),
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
  labs(x = xlab_pc1, y = ylab_pc2, fill = "Proportion")

save_plot_3fmt(p4B, out_dir, "Fig4B_PCA_PC1_PC2_byCellTypeProportion_3x3",
               width = 12.5, height = 12.0, dpi_png = 350, dpi_tiff = 350)

# ============================================================
# Fig 4C — Quantify subtype alignment with PC structure (CSV)
#         + vectorized PCA arrows for selected cell types
# ============================================================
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

pc_cols <- grep("^PC[0-9]+$", colnames(dfA), value = TRUE)
pc_nums <- suppressWarnings(as.integer(sub("^PC", "", pc_cols)))
pc_cols <- pc_cols[order(pc_nums)]
pc_cols <- head(pc_cols, max(2, min(length(pc_cols), n_pcs_for_spearman)))

eta_dt <- rbindlist(lapply(pc_cols, function(pc) {
  data.table(
    metric = "eta2_subtype_explains_PC",
    target = pc,
    value  = eta2_oneway(dfA[[pc]], dfA$subtype_simple)
  )
}))

df_mn <- dfA[, c("subtype_simple","PC1","PC2")]
df_mn <- df_mn[complete.cases(df_mn), , drop = FALSE]

fit_full <- nnet::multinom(subtype_simple ~ PC1 + PC2, data = df_mn, trace = FALSE)
fit_null <- nnet::multinom(subtype_simple ~ 1,          data = df_mn, trace = FALSE)

ll_full <- as.numeric(stats::logLik(fit_full))
ll_null <- as.numeric(stats::logLik(fit_null))
df_diff <- attr(stats::logLik(fit_full), "df") - attr(stats::logLik(fit_null), "df")
lrt_stat <- 2 * (ll_full - ll_null)
lrt_p <- stats::pchisq(lrt_stat, df = df_diff, lower.tail = FALSE)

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
  target = rep("subtype_simple", 6),
  value  = c(lrt_stat, df_diff, lrt_p, cv$mean, cv$sd, nrow(df_mn))
)

pc_subtype_metrics <- rbind(eta_dt, mn_dt, fill = TRUE)
metrics_out_csv <- file.path(out_dir, "Fig4C_PC_subtype_alignment_metrics.csv")
fwrite(pc_subtype_metrics, metrics_out_csv)
message("[SAVE] ", metrics_out_csv)

# ---- Arrows for selected cell types: fibroblast / monocyte / malignant ----
sel_cols <- c(
  fibroblast = ct_cols[["Fibroblast"]],
  monocyte   = ct_cols[["Monocyte"]],
  malignant  = ct_cols[["Malignant cell"]]
)

spearman_stats <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 10) return(list(rho = NA_real_, p = NA_real_))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  list(rho = unname(ct$estimate), p = ct$p.value)
}

fmt_p <- function(p) {
  p <- as.numeric(p)
  ifelse(
    is.na(p), "NA",
    ifelse(p < 1e-3, "<1e-3", format(signif(p, 2), scientific = TRUE, trim = TRUE))
  )
}

arrow_dt <- lapply(names(sel_cols), function(lbl) {
  col <- sel_cols[[lbl]]
  s1 <- spearman_stats(dfA$PC1, suppressWarnings(as.numeric(dfA[[col]])))
  s2 <- spearman_stats(dfA$PC2, suppressWarnings(as.numeric(dfA[[col]])))
  data.table(
    label = lbl,
    colname = col,
    rho_pc1 = s1$rho,
    p_pc1   = s1$p,
    rho_pc2 = s2$rho,
    p_pc2   = s2$p
  )
}) |> rbindlist()

xr <- diff(range(dfA$PC1, na.rm = TRUE))
yr <- diff(range(dfA$PC2, na.rm = TRUE))
arrow_scale <- 0.65 * min(xr, yr)

arrow_dt[, `:=`(
  x0 = 0, y0 = 0,
  x1 = rho_pc1 * arrow_scale,
  y1 = rho_pc2 * arrow_scale
)]

arrow_dt[, legend_lab := paste0(
  tools::toTitleCase(label), "\n",
  "\u03C1(PC1)=", sprintf("%.2f", rho_pc1), ", p=", fmt_p(p_pc1), "\n",
  "\u03C1(PC2)=", sprintf("%.2f", rho_pc2), ", p=", fmt_p(p_pc2)
)]

arrow_dt$label <- factor(arrow_dt$label, levels = c("fibroblast","monocyte","malignant"))
arrow_dt <- arrow_dt[order(arrow_dt$label)]

arrow_cols <- c(fibroblast = "#C7A02D", monocyte = "#0073B2", malignant = "#CC79A7")
legend_map <- setNames(arrow_dt$legend_lab, as.character(arrow_dt$label))

p4C <- ggplot(dfA, aes(PC1, PC2)) +
  geom_point(color = "grey70", alpha = 0.55, size = 1.8) +
  geom_segment(
    data = arrow_dt,
    aes(x = x0, y = y0, xend = x1, yend = y1, color = label),
    linewidth = 2.4,
    arrow = arrow(length = unit(18, "pt"))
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
    legend.position = "none",
    plot.margin = margin(10, 10, 10, 10)
  ) +
  guides(color = guide_legend(override.aes = list(linewidth = 3.0))) +
  labs(x = xlab_pc1, y = ylab_pc2, color = NULL)

save_plot_3fmt(p4C, out_dir, "Fig4C_PCA_PC1_PC2_arrows_selectedCellTypes", width = 5.5, height = 6.5)

message("[INFO] Arrow columns used: fibroblast=", sel_cols[["fibroblast"]],
        " ; monocyte=", sel_cols[["monocyte"]],
        " ; malignant=", sel_cols[["malignant"]])
print(arrow_dt)

# ---- Disabled black-only plot for later ----
if (FALSE) {
  p_black <- ggplot(dfA, aes(PC1, PC2)) +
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
    labs(x = xlab_pc1, y = ylab_pc2)

  save_plot_3fmt(p_black, out_dir, "Fig4X_PCA_PC1_PC2_black", width = 7.5, height = 6.5)
}

# ============================================================
# Supplementary PC~celltype Spearman tables (raw + adjusted)
# ============================================================
pick_first_present <- function(df, candidates) {
  cand <- candidates[candidates %in% colnames(df)]
  if (length(cand) == 0) return(NA_character_)
  cand[1]
}

platform_col <- pick_first_present(plot_df, c("platform", "technology", "assay", "data_type", "type"))
cohort_col   <- pick_first_present(plot_df, c("cohort", "study", "dataset"))

covar_df <- data.frame(dataset = factor(plot_df$dataset))
if (!is.na(platform_col)) covar_df$platform <- factor(plot_df[[platform_col]])
if (!is.na(cohort_col) && cohort_col != "dataset") covar_df$cohort <- factor(plot_df[[cohort_col]])

message("[Supp tables] Adjustment covariates: ", paste(colnames(covar_df), collapse = ", "),
        if (!is.na(platform_col)) paste0(" (platform column = ", platform_col, ")") else " (no platform column detected)")

pcs_to_export <- paste0("PC", seq_len(max(2, n_pcs_for_spearman)))
pcs_to_export <- pcs_to_export[pcs_to_export %in% colnames(plot_df)]

ct_cols_export <- num_cols
if (length(ct_cols_export) == 0) stop("No numeric-ish columns found for supplementary correlations.")

spearman_stats_vec <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  n  <- sum(ok)
  if (n < 10) return(list(rho = NA_real_, p = NA_real_, n = n))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  list(rho = unname(ct$estimate), p = ct$p.value, n = n)
}

resid_on_covars <- function(y, covars_df) {
  df <- data.frame(y = suppressWarnings(as.numeric(y)), covars_df)
  ok <- is.finite(df$y)
  if (sum(ok) < 10) return(rep(NA_real_, length(y)))
  fit <- stats::lm(y ~ ., data = df[ok, , drop = FALSE])
  r <- rep(NA_real_, length(y))
  r[ok] <- resid(fit)
  r
}

raw_dt <- rbindlist(lapply(ct_cols_export, function(ct) {
  rbindlist(lapply(pcs_to_export, function(pc) {
    st <- spearman_stats_vec(plot_df[[pc]], suppressWarnings(as.numeric(plot_df[[ct]])))
    data.table(pc = pc, cell_type = ct, rho = st$rho, p = st$p, n = st$n)
  }))
}))

adj_dt <- rbindlist(lapply(ct_cols_export, function(ct) {
  ct_res <- resid_on_covars(plot_df[[ct]], covar_df)
  rbindlist(lapply(pcs_to_export, function(pc) {
    pc_res <- resid_on_covars(plot_df[[pc]], covar_df)
    st <- spearman_stats_vec(pc_res, ct_res)
    data.table(pc = pc, cell_type = ct, rho_adj = st$rho, p_adj = st$p, n = st$n)
  }))
}))

supp_long <- merge(raw_dt, adj_dt, by = c("pc","cell_type","n"), all = TRUE)
supp_long[, pc := factor(pc, levels = pcs_to_export)]
supp_long <- supp_long[order(pc, -abs(rho_adj), -abs(rho))]

out_raw_tsv <- file.path(out_dir, "Supp_PC_celltype_spearman_raw.tsv")
out_raw_csv <- file.path(out_dir, "Supp_PC_celltype_spearman_raw.csv")
out_adj_tsv <- file.path(out_dir, "Supp_PC_celltype_spearman_adj.tsv")
out_adj_csv <- file.path(out_dir, "Supp_PC_celltype_spearman_adj.csv")
out_all_tsv <- file.path(out_dir, "Supp_PC_celltype_spearman_raw_plus_adj.tsv")
out_all_csv <- file.path(out_dir, "Supp_PC_celltype_spearman_raw_plus_adj.csv")

fwrite(raw_dt,   out_raw_tsv, sep = "\t")
fwrite(raw_dt,   out_raw_csv)
fwrite(adj_dt,   out_adj_tsv, sep = "\t")
fwrite(adj_dt,   out_adj_csv)
fwrite(supp_long, out_all_tsv, sep = "\t")
fwrite(supp_long, out_all_csv)

rho_wide <- dcast(raw_dt, cell_type ~ pc, value.var = "rho")
rhoadj_wide <- dcast(adj_dt, cell_type ~ pc, value.var = "rho_adj")
fwrite(rho_wide,    file.path(out_dir, "Supp_PC_celltype_rho_matrix.tsv"), sep = "\t")
fwrite(rhoadj_wide, file.path(out_dir, "Supp_PC_celltype_rhoAdj_matrix.tsv"), sep = "\t")

message("[SAVE] Supp PC~celltype correlation tables written.")

# ============================================================
# Fig S4A/B — PCA by Cohort + Platform
# ============================================================
microarray_sets <- c("GSE26712", "GSE32062", "GSE49997", "TCGA_microarray")
rnaseq_sets     <- c("GSE240929", "SCHILDKRAUT", "TCGA.RNASeqV2_eset")

dfS <- dfA
dfS$platform_simple <- ifelse(dfS$dataset %in% microarray_sets, "Microarray", "RNA-seq")
dfS$platform_simple <- factor(dfS$platform_simple, levels = c("Microarray", "RNA-seq"))

message("[DEBUG] unique dfS$dataset:")
print(sort(unique(as.character(dfS$dataset))))

message("[DEBUG] table(dfS$dataset):")
print(table(dfS$dataset, useNA = "ifany"))

message("[DEBUG] TCGA rows in dfS:")
print(table(grepl("TCGA", as.character(dfS$dataset)), useNA = "ifany"))
print(unique(as.character(dfS$dataset)[grepl("TCGA", as.character(dfS$dataset))]))

cohorts <- sort(unique(dfS$dataset))
if (length(cohorts) <= 1) stop("Need >=2 cohorts to plot S4A.")

cohort_pal <- c(
  "GSE26712"        = "#08306B",  # navy blue
  "GSE32062"        = "#006D2C",  # dark green
  "GSE49997"        = "#D55E00",  # orange
  "TCGA_microarray" = "#C9A000",  # mustard yellow
  "GSE240929"       = "#CC79A7",  # magenta
  "SCHILDKRAUT"     = "#BDBDBD",  # gray
  "TCGA.RNASeqV2_eset"   = "#000000"   # black
)

platform_cols <- c(
  "Microarray" = "#CC2C7A",
  "RNA-seq"    = "#00A9A5"
)

set.seed(1)
dfS_plot <- dfS[sample(nrow(dfS)), ]

pS4A <- ggplot(dfS_plot, aes(PC1, PC2)) +
  geom_point(
  aes(fill = dataset),
  shape = 21,
  color = "black",
  stroke = 0.35,
  alpha = 0.9,
  size = 4.0
) +
  scale_fill_manual(values = cohort_pal, drop = FALSE) +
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
  labs(x = xlab_pc1, y = ylab_pc2, fill = "Cohort")

save_plot_3fmt(pS4A, out_dir, "FigS4A_PCA_PC1_PC2_byCohort", width = 10.0, height = 6.5)

pS4B <- ggplot(dfS_plot, aes(PC1, PC2)) +
  geom_point(
  aes(fill = platform_simple),
  shape = 21,
  color = "black",
  stroke = 0.35,
  alpha = 0.9,
  size = 4.0
) +
  scale_fill_manual(values = platform_cols, drop = FALSE) +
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
  labs(x = xlab_pc1, y = ylab_pc2, fill = "Platform")

save_plot_3fmt(pS4B, out_dir, "FigS4B_PCA_PC1_PC2_byPlatform", width = 10.0, height = 6.5)

pS4A_leg <- pS4A + theme(panel.border=element_blank(), plot.background=element_blank(),
                        panel.background=element_blank(), legend.background=element_blank(),
                        legend.box.background=element_blank())
pS4B_leg <- pS4B + theme(panel.border=element_blank(), plot.background=element_blank(),
                        panel.background=element_blank(), legend.background=element_blank(),
                        legend.box.background=element_blank())

legA <- cowplot::get_legend(pS4A_leg)
legB <- cowplot::get_legend(pS4B_leg)

pA_noleg <- pS4A + theme(legend.position="none")
pB_noleg <- pS4B + theme(legend.position="none")

LEG_W <- 0.6
GAP_W <- 0.1

blockA <- cowplot::plot_grid(pA_noleg, legA, ncol=2, rel_widths=c(1, LEG_W), align="h")
blockB <- cowplot::plot_grid(pB_noleg, legB, ncol=2, rel_widths=c(1, LEG_W), align="h")

pS4AB <- cowplot::plot_grid(blockA, grid::nullGrob(), blockB, ncol=3,
                            rel_widths=c(1, GAP_W, 1), align="hv", axis="tb")

save_plot_3fmt(pS4AB, out_dir, "FigS4AB_PCA_byCohort_plus_byPlatform_COMBINED", width = 20.0, height = 6.5)

message("\n✅ 04_pca_plots.R complete.")
message("Wrote main: Fig4A, Fig4B, Fig4C + Fig4C metrics CSV")
message("Wrote supp: FigS4A, FigS4B (+ combined) + supp Spearman tables")
