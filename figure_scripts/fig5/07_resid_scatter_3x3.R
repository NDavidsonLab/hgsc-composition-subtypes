# Plots residualized PC1/PC2 scores against cell-type proportions (3x3 panels) to evaluate residual composition effects by subtype.
# scripts/fig5/07_suppFig5_6_resid_scatter_3x3.R

source("scripts/fig5/00_helpers.R")

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]

# Robust to shell splitting on spaces:
celltypes_csv <- paste(args[2:length(args)], collapse = " ")

celltypes_in <- trimws(strsplit(celltypes_csv, ",", fixed = TRUE)[[1]])
if (length(celltypes_in) != 9) {
  stop(
    "Need exactly 9 cell-type labels for 3x3 (got ", length(celltypes_in),
    "). Parsed labels: ", paste(celltypes_in, collapse = " | ")
  )
}

obj <- readRDS(file.path("results", "Fig5_prediction", "objects", "pooled_pca_dtpc.rds"))
dt_pc <- as.data.table(obj$dt_pc)

subtype_colors <- c(
  IMR = "#000000",
  DIF = "#CC2C7A",
  PRO = "#00A9A5",
  MES = "#6E6E6E"
)

# ------------------------------------------------------------
# Robust column matching
# ------------------------------------------------------------
find_col_by_any <- function(cols, patterns) {
  cols_l <- tolower(cols)
  for (pat in patterns) {
    hit <- which(grepl(pat, cols_l))
    if (length(hit) > 0) return(cols[hit[1]])
  }
  NA_character_
}

all_cols <- names(dt_pc)

# Candidate numeric-ish columns only
excluded_prefix <- c("PC", "dataset", "sample", "subtype")
excluded_exact <- c(
  "sample_key", "dataset", "subtype_simple",
  "PC1", "PC2", "PC1_resid", "PC2_resid"
)

candidate_cols <- setdiff(all_cols, excluded_exact)
candidate_cols <- candidate_cols[
  !vapply(candidate_cols, function(x) any(startsWith(x, excluded_prefix)), logical(1))
]

is_numish <- function(v) {
  suppressWarnings({
    vv <- as.numeric(v)
    sum(is.finite(vv)) >= 10
  })
}

num_cols <- candidate_cols[
  vapply(dt_pc[, ..candidate_cols], is_numish, logical(1))
]

ct_map <- list(
  `T cell`           = c("\\bt\\s*cell\\b", "\\bt_cells?\\b", "tcell", "t_cell"),
  `B cell`           = c("\\bb\\s*cell\\b", "\\bb_cells?\\b", "bcell", "b_cell"),
  `Monocyte`         = c("mono"),
  `Dendritic cell`   = c("dendrit", "\\bdc\\b"),
  `Mast cell`        = c("mast"),
  `Plasma cell`      = c("plasma"),
  `Endothelial cell` = c("endoth", "endo"),
  `Fibroblast`       = c("fibro"),
  `Malignant cell`   = c("malig", "epith", "tumor")
)

resolved_cols <- vapply(celltypes_in, function(lbl) {
  if (!lbl %in% names(ct_map)) {
    stop(
      "Unrecognized cell-type label: ", lbl,
      ". Expected one of: ", paste(names(ct_map), collapse = ", ")
    )
  }
  find_col_by_any(num_cols, ct_map[[lbl]])
}, character(1))

if (any(is.na(resolved_cols))) {
  missing_lbl <- celltypes_in[is.na(resolved_cols)]
  stop(
    "Could not find dt_pc columns for: ", paste(missing_lbl, collapse = ", "),
    "\nAvailable numeric-ish columns:\n", paste(num_cols, collapse = ", ")
  )
}

if (anyDuplicated(resolved_cols)) {
  dupes <- unique(resolved_cols[duplicated(resolved_cols)])
  stop(
    "Multiple requested cell types resolved to the same dt_pc column: ",
    paste(dupes, collapse = ", "),
    "\nResolved mapping:\n",
    paste(paste(celltypes_in, "->", resolved_cols), collapse = "\n")
  )
}

label_map <- setNames(celltypes_in, resolved_cols)

message("[INFO] Resolved cell-type columns:")
print(data.table(label = celltypes_in, column = resolved_cols))

plot_3x3 <- function(score_resid_col, out_stub) {
  d0 <- copy(dt_pc)
  d0 <- d0[is.finite(get(score_resid_col)) & !is.na(subtype_simple)]
  d0[, subtype_simple := factor(subtype_simple, levels = c("IMR", "DIF", "PRO", "MES"))]

  long <- melt(
    d0,
    id.vars = c("sample_key", "dataset", "subtype_simple", score_resid_col),
    measure.vars = resolved_cols,
    variable.name = "cell_col",
    value.name = "prop"
  )

  long <- long[is.finite(prop)]
  long[, cell_type := factor(label_map[cell_col], levels = celltypes_in)]

  y_lab <- if (score_resid_col == "PC1_resid") {
    "Residual PC1"
  } else if (score_resid_col == "PC2_resid") {
    "Residual PC2"
  } else {
    score_resid_col
  }

  p <- ggplot(long, aes(x = prop, y = get(score_resid_col))) +
    geom_point(
      aes(fill = subtype_simple),
      shape = 21,
      color = "black",
      stroke = 0.3,
      alpha = 0.85,
      size = 2.0
    ) +
    geom_smooth(
      aes(color = subtype_simple),
      method = "lm",
      se = FALSE,
      linewidth = 0.8,
      alpha = 0.8
    ) +
    facet_wrap(~cell_type, nrow = 3, ncol = 3, scales = "free_x") +
    scale_fill_manual(values = subtype_colors, drop = FALSE) +
    scale_color_manual(values = subtype_colors, drop = FALSE) +
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.15))) +
    theme_bw(base_size = 14) +
    theme(
      axis.title = element_text(size = 16),
      axis.text  = element_text(size = 12),
      strip.text = element_text(size = 12),
      legend.position = "none",
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6),
      plot.margin = margin(5.5, 12, 5.5, 5.5)
    ) +
    labs(
      x = "Cell-type proportion",
      y = y_lab
    )

  ggsave(
    file.path(out_dir, paste0(out_stub, ".pdf")),
    p, width = 10.5, height = 8.2, useDingbats = FALSE
  )
  ggsave(
    file.path(out_dir, paste0(out_stub, ".png")),
    p, width = 10.5, height = 8.2, dpi = 600
  )
  ggsave(
    file.path(out_dir, paste0(out_stub, ".tiff")),
    p, width = 10.5, height = 8.2, units = "in", dpi = 600, compression = "lzw"
  )
}

plot_3x3("PC1_resid", "SuppFig5_PC1_resid_scatter_3x3")
plot_3x3("PC2_resid", "SuppFig6_PC2_resid_scatter_3x3")

message("[SAVE] SuppFig5/6 3x3 residual scatter written to: ", out_dir)