# Generates subtype-stratified density plots of residualized PC1 and PC2 scores to assess subtype separation after adjustment.
source("scripts/fig5/00_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]

obj <- readRDS(file.path(out_dir, "objects", "pooled_pca_dtpc.rds"))
dt_pc <- obj$dt_pc

subtype_colors <- c(IMR="#6A3D9A", DIF="#4D4D4D", PRO="#1F4E79", MES="#8C2D23")

make_density_by_subtype <- function(d, score_col, out_stub, xlab, bw_adjust = 1.2) {
  dd <- d[is.finite(get(score_col)) & !is.na(subtype_simple)]
  dd[, subtype_simple := factor(subtype_simple, levels = c("IMR","DIF","PRO","MES"))]
  if (nrow(dd) < 50) stop("Too few rows for density: ", score_col)

  p <- ggplot(dd, aes(x = get(score_col), fill = subtype_simple, color = subtype_simple)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6, alpha = 0.6) +
    geom_density(linewidth = 0.65, alpha = 0.25, adjust = bw_adjust) +
    scale_fill_manual(values = subtype_colors) +
    scale_color_manual(values = subtype_colors) +
    theme_bw() +
    theme(
      axis.title.x = element_text(size = 24),
      axis.title.y = element_text(size = 24),
      axis.text    = element_text(size = 20),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.65),
      legend.title = element_blank(),
      legend.text  = element_text(size = 20),
      legend.position = "right"
    ) +
    labs(x = xlab, y = "Density")

  ggsave(file.path(out_dir, paste0(out_stub, ".pdf")), p, width = 6.8, height = 4.2, useDingbats = FALSE)
  ggsave(file.path(out_dir, paste0(out_stub, ".png")), p, width = 6.8, height = 4.2, dpi = 600)
}

make_density_by_subtype(dt_pc, "PC1_resid",
  out_stub = "Fig5C_density_PC1_residualized_by_subtype",
  xlab = "Residual PC1 score"
)

make_density_by_subtype(dt_pc, "PC2_resid",
  out_stub = "Fig5D_density_PC2_residualized_by_subtype",
  xlab = "Residual PC2 score"
)

message("[SAVE] Fig5C/Fig5D densities written to: ", out_dir)
