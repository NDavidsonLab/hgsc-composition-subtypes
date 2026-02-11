# scripts/fig5/07_suppFig5_6_resid_scatter_3x3.R
source("scripts/fig5/00_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]
# comma-separated 9 cell types (column names in dt_pc)
celltypes_csv <- args[2]

celltypes <- trimws(strsplit(celltypes_csv, ",", fixed = TRUE)[[1]])
if (length(celltypes) != 9) stop("Need exactly 9 cell-type columns for 3x3 (got ", length(celltypes), ").")

obj <- readRDS(file.path(out_dir, "objects", "pooled_pca_dtpc.rds"))
dt_pc <- obj$dt_pc

subtype_colors <- c(IMR="#6A3D9A", DIF="#4D4D4D", PRO="#1F4E79", MES="#8C2D23")

plot_3x3 <- function(score_resid_col, out_stub, xlab_prefix = "") {
  d0 <- copy(dt_pc)
  d0 <- d0[is.finite(get(score_resid_col)) & !is.na(subtype_simple)]
  d0[, subtype_simple := factor(subtype_simple, levels = c("IMR","DIF","PRO","MES"))]

  miss <- setdiff(celltypes, names(d0))
  if (length(miss)) stop("Missing cell-type columns in dt_pc: ", paste(miss, collapse = ", "))

  # long format: one panel per celltype
  long <- melt(
    d0,
    id.vars = c("sample_key","dataset","subtype_simple", score_resid_col),
    measure.vars = celltypes,
    variable.name = "cell_type",
    value.name = "prop"
  )
  long <- long[is.finite(prop)]

  p <- ggplot(long, aes(x = prop, y = get(score_resid_col), color = subtype_simple)) +
    geom_point(size = 0.9, alpha = 0.55) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.8, alpha = 0.8) +
    facet_wrap(~cell_type, nrow = 3, scales = "free_x") +
    scale_color_manual(values = subtype_colors) +
    theme_bw() +
    theme(
      axis.title = element_text(size = 16),
      axis.text  = element_text(size = 12),
      strip.text = element_text(size = 12),
      legend.position = "none",
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.6)
    ) +
    labs(x = "Cell-type proportion", y = paste0(xlab_prefix, score_resid_col))

  ggsave(file.path(out_dir, paste0(out_stub, ".pdf")), p, width = 10.5, height = 8.2, useDingbats = FALSE)
  ggsave(file.path(out_dir, paste0(out_stub, ".png")), p, width = 10.5, height = 8.2, dpi = 600)
}

plot_3x3("PC1_resid", "SuppFig5_PC1_resid_scatter_3x3", xlab_prefix = "")
plot_3x3("PC2_resid", "SuppFig6_PC2_resid_scatter_3x3", xlab_prefix = "")

message("[SAVE] SuppFig5/6 3x3 residual scatter written to: ", out_dir)
