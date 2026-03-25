# Generates subtype-stratified density plots of residualized PC1 and PC2 scores to assess subtype separation after adjustment.
source("scripts/fig5/00_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]

obj <- readRDS(file.path(out_dir, "objects", "pooled_pca_dtpc.rds"))
dt_pc <- obj$dt_pc

subtype_colors <- c(
  IMR = "#000000",  # black
  DIF = "#CC2C7A",  # magenta
  PRO = "#00A9A5",  # turquoise
  MES = "#6E6E6E"   # medium gray
)

# ----------------------------
# Overlaid density plots
# ----------------------------
make_density_by_subtype <- function(
  d,
  score_col,
  out_stub,
  xlab,
  bw_adjust = 1.2,
  x_limits = NULL
) {
  dd <- copy(d)[is.finite(get(score_col)) & !is.na(subtype_simple)]
  dd[, subtype_simple := factor(subtype_simple, levels = c("IMR", "DIF", "PRO", "MES"))]
  if (nrow(dd) < 50) stop("Too few rows for density: ", score_col)

  p <- ggplot(dd, aes(x = .data[[score_col]], color = subtype_simple)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6, alpha = 0.9) +
    geom_density(linewidth = 1.3, adjust = bw_adjust) +
    scale_color_manual(values = subtype_colors, drop = FALSE) +
    theme_bw() +
    theme(
      axis.title.x = element_text(size = 24),
      axis.title.y = element_text(size = 24),
      axis.text    = element_text(size = 20, color = "black"),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.65),
      legend.title = element_blank(),
      legend.text  = element_text(size = 20),
      legend.position = "right"
    ) +
    labs(x = xlab, y = "Density")

  if (!is.null(x_limits)) {
    p <- p + coord_cartesian(xlim = x_limits)
  }

  ggsave(file.path(out_dir, paste0(out_stub, ".pdf")),
         p, width = 8.0, height = 4.0, useDingbats = FALSE)

  ggsave(file.path(out_dir, paste0(out_stub, ".png")),
         p, width = 8.0, height = 4.0, dpi = 800)

  ggsave(file.path(out_dir, paste0(out_stub, ".tiff")),
         p,
         width = 8.0,
         height = 4.0,
         units = "in",
         dpi = 600,
         compression = "lzw",
         bg = "white"
  )
}

# ----------------------------
# Define PC1 full residual range
# ----------------------------
pc1_xlim <- range(dt_pc$PC1_resid[is.finite(dt_pc$PC1_resid)], na.rm = TRUE)

# ----------------------------
# PC1 plot
# ----------------------------
make_density_by_subtype(
  dt_pc, "PC1_resid",
  out_stub = "Fig5C_density_PC1_residualized_by_subtype",
  xlab = "Residual PC1 score"
)

# ----------------------------
# PC2 full-range panel using same x-range as PC1
# ----------------------------
make_density_by_subtype(
  dt_pc, "PC2_resid",
  out_stub = "Fig5D_density_PC2_residualized_by_subtype_fullrange",
  xlab = "Residual PC2 score",
  x_limits = pc1_xlim
)

# ----------------------------
# PC2 zoomed panel
# ----------------------------
make_density_by_subtype(
  dt_pc, "PC2_resid",
  out_stub = "Fig5D_density_PC2_residualized_by_subtype_zoom",
  xlab = "Residual PC2 score",
  x_limits = c(-20, 20)
)

message("[SAVE] Fig5C/Fig5D density plots written to: ", out_dir)