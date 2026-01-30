#!/usr/bin/env Rscript
# ============================================================
# Fig4E-like residualized scatters using SAVED PCA scores
# - Reads pca_scores.tsv produced by your other script
# - Makes residualized scatterplots for:
#     PCs: PC1, PC2
#     Cell types: malignant, fibroblast, monocyte, T cell
#
# Output:
#   - One 2x2 panel per PC (PC1 and PC2), sized to fit a slide
#   - Also writes single-panel PNG/PDF for each (PC, celltype)
#
# Usage:
#   Rscript scripts/fig4_residualized_scatter_fromSavedPCA_ALL.R \
#     <pca_scores.tsv> <out_dir> [pc1_label] [pc2_label]
#
# Notes:
#   - pca_scores.tsv must include: sample_key, dataset, subtype_simple (or subtype),
#     PC1, PC2, and the requested cell-type proportion columns.
#   - If your cell type column names differ, edit `ct_map` below.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop(
    "Usage:\n",
    "  Rscript fig4_residualized_scatter_fromSavedPCA_ALL.R <pca_scores.tsv> <out_dir>\n",
    "Optional:\n",
    "  [pc1_label] [pc2_label]\n"
  )
}

scores_path <- args[1]
out_dir <- args[2]
pc1_lab_override <- ifelse(length(args) >= 3, args[3], NA_character_)
pc2_lab_override <- ifelse(length(args) >= 4, args[4], NA_character_)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(scores_path)) stop("Missing pca_scores file: ", scores_path)

message("Reading: ", scores_path)
dt <- fread(scores_path)

# ----------------------------
# Required columns
# ----------------------------
need_any <- function(cands) {
  hit <- cands[cands %in% names(dt)]
  if (length(hit)) hit[1] else NA_character_
}

subtype_col <- need_any(c("subtype_simple", "subtype"))
if (is.na(subtype_col)) stop("pca_scores.tsv must contain subtype_simple or subtype.")

for (cn in c("sample_key", "dataset", "PC1", "PC2")) {
  if (!cn %in% names(dt)) stop("pca_scores.tsv missing required column: ", cn)
}

# ----------------------------
# Column mapping for cell types
# Adjust these to match your merged_ALL/pca_scores naming.
# The script will try fuzzy matching if exact names aren't found.
# ----------------------------
find_col <- function(nms, pattern) {
  nms_l <- tolower(nms)
  pat_l <- tolower(pattern)
  hit <- which(grepl(pat_l, nms_l))
  if (!length(hit)) return(NA_character_)
  nms[hit[1]]
}

# Preferred exact names (edit these if yours differ)
ct_map_pref <- c(
  malignant   = "malignant",
  fibroblast = "fibroblast",
  monocyte   = "monocyte",
  tcell      = "t_cell"
)

# Resolve actual columns present in dt
ct_map <- ct_map_pref
for (nm in names(ct_map)) {
  pref <- ct_map[[nm]]
  if (pref %in% names(dt)) next

  # common alternates
  alt <- switch(
    nm,
    malignant   = c("Malignant", "tumor", "tumour", "epithelial", "Epithelial"),
    fibroblast = c("Fibroblast", "fibro", "CAF", "stroma_fibro"),
    monocyte   = c("Monocyte", "mono", "macrophage", "Macro", "myeloid"),
    tcell      = c("Tcell", "T_cell", "T cell", "T.cells", "T", "CD3", "T_CD4", "T_CD8"),
    character(0)
  )

  hit <- NA_character_
  for (a in c(pref, alt)) {
    if (a %in% names(dt)) { hit <- a; break }
    hit2 <- find_col(names(dt), a)
    if (!is.na(hit2)) { hit <- hit2; break }
  }
  if (is.na(hit)) stop("Could not find a column for cell type '", nm,
                       "'. Tried: ", paste(c(pref, alt), collapse=", "))
  ct_map[[nm]] <- hit
}

message("Using cell-type columns:")
print(ct_map)

# ----------------------------
# Normalize subtype labels
# ----------------------------
normalize_subtype <- function(x) {
  x <- as.character(x)
  x[x %in% c("Immunoreactive")] <- "IMR"
  x[x %in% c("Differentiated")] <- "DIF"
  x[x %in% c("Proliferative")]  <- "PRO"
  x[x %in% c("Mesenchymal")]    <- "MES"
  factor(x, levels = c("IMR","DIF","PRO","MES"))
}
dt[, subtype_plot := normalize_subtype(get(subtype_col))]

# ensure numeric for PCs + cell types
for (cn in c("PC1","PC2", unname(ct_map))) {
  dt[[cn]] <- suppressWarnings(as.numeric(dt[[cn]]))
}

# ----------------------------
# Residualization settings
# ----------------------------
bt <- function(x) paste0("`", x, "`")

# covariates to regress out of PC
# Here: all four cell types + dataset (to remove cross-platform shifts)
pc_covars <- c(unname(ct_map), "dataset")

# X residualization: remove dataset effect only (as you did)
x_covar <- "dataset"

# subtype colors
subtype_colors <- c(
  IMR = "#6A3D9A",
  DIF = "#4D4D4D",
  PRO = "#1F4E79",
  MES = "#8C2D23"
)

# ----------------------------
# Make one residualized scatter
# ----------------------------
make_resid_scatter <- function(dt, pc_label, ct_label, pc_covars,
                               x_covar = "dataset",
                               base_size = 20,
                               pt_size = 2.2,
                               lm_size = 1.0) {

  stopifnot(pc_label %in% names(dt), ct_label %in% names(dt))
  df <- dt[is.finite(get(pc_label)) & is.finite(get(ct_label)) &
             !is.na(subtype_plot) & !is.na(dataset)]

  if (nrow(df) < 30) stop("Too few rows after filtering for ", pc_label, " ~ ", ct_label)

  df <- as.data.frame(df)
  df$dataset <- factor(df$dataset)

  # residualize PC on all cell-type covars + dataset
  pc_fml <- as.formula(paste0(bt(pc_label), " ~ ", paste(bt(pc_covars), collapse=" + ")))
  fit_pc <- lm(pc_fml, data = df)
  df$pc_resid <- resid(fit_pc)

  # residualize selected cell type on dataset
  x_fml <- as.formula(paste0(bt(ct_label), " ~ ", bt(x_covar)))
  fit_x <- lm(x_fml, data = df)
  df$x_resid <- resid(fit_x)

  # plot
  ggplot(df, aes(x = x_resid, y = pc_resid, color = subtype_plot)) +
    geom_hline(yintercept = 0, linewidth = 0.7, color = "black") +
    geom_point(alpha = 0.75, size = pt_size) +
    geom_smooth(method = "lm", se = FALSE, linewidth = lm_size, linetype = "dashed") +
    scale_color_manual(values = subtype_colors, drop = FALSE) +
    theme_bw(base_size = base_size) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color="black", fill=NA, linewidth=1.0),
      axis.line = element_blank(),
      legend.position = "none",
      plot.title = element_text(face="plain", hjust = 0.5)
    ) +
    labs(
      x = paste0(ct_label, " (dataset-residualized)"),
      y = paste0(pc_label, " (residualized on cell-type covariates + dataset)")
    )
}

# Pretty labels (optional overrides)
pc_lab <- c(
  PC1 = if (!is.na(pc1_lab_override)) pc1_lab_override else "PC1",
  PC2 = if (!is.na(pc2_lab_override)) pc2_lab_override else "PC2"
)

# ----------------------------
# Build 2x2 panels per PC (slide-friendly)
# ----------------------------
# Order you requested:
ct_order <- c("malignant", "fibroblast", "monocyte", "tcell")

# helper to make nicer display labels (without changing column names)
pretty_ct <- function(key) {
  switch(key,
         malignant = "Malignant",
         fibroblast = "Fibroblast",
         monocyte = "Monocyte",
         tcell = "T cell",
         key)
}

plot_one_pc_panel <- function(pc) {
  plots <- list()
  for (ck in ct_order) {
    ct_col <- ct_map[[ck]]
    p <- make_resid_scatter(
      dt = dt,
      pc_label = pc,
      ct_label = ct_col,
      pc_covars = pc_covars
    ) + ggtitle(paste0(pc_lab[[pc]], " vs ", pretty_ct(ck)))
    plots[[ck]] <- p
  }

  # collect one legend for the whole panel
  legend_plot <- ggplot(
    data.frame(subtype_plot = factor(names(subtype_colors), levels = names(subtype_colors))),
    aes(x = 1, y = subtype_plot, color = subtype_plot)
  ) +
    geom_point(size = 4) +
    scale_color_manual(values = subtype_colors, drop = FALSE) +
    theme_void(base_size = 18) +
    theme(legend.position = "right") +
    guides(color = guide_legend(title = "Subtype", override.aes = list(size = 4))) +
    labs(color = "Subtype")

  # Build 2x2 + legend on right
  p_grid <- (plots[[1]] | plots[[2]]) /
            (plots[[3]] | plots[[4]])

  p_out <- p_grid + plot_layout(guides = "collect") &
    theme(legend.position = "right")

  p_out
}

p_pc1 <- plot_one_pc_panel("PC1")
p_pc2 <- plot_one_pc_panel("PC2")

# ----------------------------
# Save slide-sized outputs
# ----------------------------
# One slide per PC
ggsave(file.path(out_dir, "Fig4E_residualized_PC1_2x2.pdf"),
       p_pc1, width = 13.5, height = 11.8, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig4E_residualized_PC1_2x2.png"),
       p_pc1, width = 13.5, height = 11.8, dpi = 450)

ggsave(file.path(out_dir, "Fig4E_residualized_PC2_2x2.pdf"),
       p_pc2, width = 13.5, height = 11.8, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig4E_residualized_PC2_2x2.png"),
       p_pc2, width = 13.5, height = 11.8, dpi = 450)

# Also save single panels if you want to rearrange later
for (pc in c("PC1","PC2")) {
  for (ck in ct_order) {
    ct_col <- ct_map[[ck]]
    p <- make_resid_scatter(dt, pc, ct_col, pc_covars) +
      ggtitle(paste0(pc_lab[[pc]], " vs ", pretty_ct(ck)))
    fn <- paste0("Fig4E_resid_", pc, "_vs_", ck)
    ggsave(file.path(out_dir, paste0(fn, ".pdf")), p,
           width = 7.2, height = 6.2, useDingbats = FALSE)
    ggsave(file.path(out_dir, paste0(fn, ".png")), p,
           width = 7.2, height = 6.2, dpi = 450)
  }
}

message("\n✅ Done. Wrote residualized scatter panels to: ", out_dir)
message(" - Fig4E_residualized_PC1_2x2.{pdf,png}")
message(" - Fig4E_residualized_PC2_2x2.{pdf,png}")
message(" - Fig4E_resid_<PC>_vs_<celltype>.{pdf,png}")
message("\nCell-type columns used:")
print(ct_map)
