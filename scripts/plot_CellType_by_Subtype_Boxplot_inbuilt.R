#!/usr/bin/env Rscript
# ============================================================
# Plot: Cell-type proportions by consensusOV subtype (boxplot)
# Works for single dataset or pooled ALL (pass merged_ALL.csv).
#
# Args:
#   1) dataset_label
#   2) merged_csv
#   3) out_pdf
#   4) out_tiff
#   5) out_png
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
script_dir <- get_script_dir()
source(file.path(script_dir, "plot_helpers.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop(
    "Usage:\n",
    "  Rscript plot_CellType_by_Subtype_Boxplot.R <dataset_label> <merged_csv> <out_pdf> <out_tiff> <out_png>\n"
  )
}

dataset_label <- args[[1]]
merged_in     <- args[[2]]
out_pdf       <- args[[3]]
out_tiff      <- args[[4]]
out_png       <- args[[5]]

if (!file.exists(merged_in)) stop("Merged file not found: ", merged_in)
dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_tiff), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)

merged <- data.table::fread(merged_in)

if (!"subtype" %in% colnames(merged)) stop("Column 'subtype' not found in: ", merged_in)

excluded_cols <- c(
  "dataset", "sample", "sample_global", "subtype",
  "Immunoreactive", "Differentiated", "Proliferative", "Mesenchymal",
  "IMR", "DIF", "PRO", "MES", "margin",
  "consensusOV", "source"
)
cell_cols <- setdiff(colnames(merged), excluded_cols)
if (length(cell_cols) == 0) stop("No cell-type columns detected in: ", merged_in)

# facet y-max forcing — keep existing hardwired values
ymax_by_celltype <- c(
  "T cell"           = 0.20,
  "B cell"           = 0.06,
  "monocyte"         = 0.25,
  "dendritic cell"   = 0.06,
  "endothelial cell" = 0.30,
  "fibroblast"       = 0.40,
  "mast cell"        = 0.04,
  "plasma cell"      = 0.12,
  "malignant"        = 0.80
)

# long format
merged_long <- merged |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(cell_cols),
    names_to = "cell_type",
    values_to = "proportion"
  ) |>
  dplyr::filter(!is.na(subtype), !is.na(proportion)) |>
  apply_hgsc_factors(
    subtype_col  = "subtype",
    celltype_col = "cell_type"
  ) |>
  dplyr::filter(!is.na(subtype), !is.na(cell_type))

# ensure subtype order (ConsensusOV)
merged_long <- merged_long |>
  dplyr::mutate(
    subtype = factor(as.character(subtype), levels = subtype_levels)
  ) |>
  dplyr::filter(!is.na(subtype))  # drop anything not IMR/DIF/PRO/MES

# dummy rows for y-max forcing (only for cell types that have a defined ymax)
ct_levels <- levels(merged_long$cell_type)
if (is.null(ct_levels) || length(ct_levels) == 0) {
  ct_levels <- sort(unique(as.character(merged_long$cell_type)))
}

ct_with_ymax <- intersect(as.character(ct_levels), names(ymax_by_celltype))

dummy <- tibble::tibble(
  subtype    = factor(rep(subtype_levels[1], length(ct_with_ymax)), levels = subtype_levels),
  cell_type  = factor(ct_with_ymax, levels = ct_levels),
  proportion = unname(ymax_by_celltype[ct_with_ymax])
)

plot_df <- dplyr::bind_rows(merged_long, dummy)

# ------------------------------------------------------------
# Plot: Cell-type proportions by HGSC subtype
# - Each facet = one cell type
# - X-axis = consensusOV subtype (IMR, DIF, PRO, MES)
# - Y-axis = inferred cell-type proportion
# - Boxplots summarize distributions; jittered points show samples
# ------------------------------------------------------------
set.seed(1)
p <- ggplot(plot_df, aes(x = subtype, y = proportion, fill = subtype)) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.70,
    alpha = 0.88,
    linewidth = 0.55,
    colour = "grey20"
  ) +
  geom_point(
    position = position_jitter(width = 0.14, height = 0, seed = 1),
    alpha = 0.25,
    size = 1.0,
    shape = 16,
    colour = "grey10"
  ) +
  scale_fill_subtype() +
  facet_wrap(~ cell_type, ncol = 3, scales = "free_y") +
  theme_scatter_facets(base_size = 18) +
  theme(
    # you can tune these if you want even tighter facets
    strip.text = element_text(size = 16),
    axis.text.x = element_text(size = 14),
    axis.text.y = element_text(size = 16),
    plot.title  = element_text(hjust = 0.5, face = "plain", size = 6)
  ) +
  labs(title = dataset_label, x = NULL, y = NULL)


ggsave(out_pdf,  p, width = 8, height = 8, units = "in", useDingbats = FALSE)
ggsave(out_tiff, p, width = 8, height = 8, units = "in", dpi = 600, compression = "lzw")
ggsave(out_png,  p, width = 8, height = 8, units = "in", dpi = 300)

message("✅ Saved PDF  → ", out_pdf)
message("✅ Saved TIFF → ", out_tiff)
message("✅ Saved PNG  → ", out_png)
