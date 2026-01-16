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

merged_long <- merged |>
  pivot_longer(cols = all_of(cell_cols), names_to = "cell_type", values_to = "proportion") |>
  filter(!is.na(subtype) & !is.na(proportion))

merged_long <- apply_hgsc_factors(
  merged_long,
  subtype_col  = "subtype",
  celltype_col = "cell_type"
) |>
  filter(!is.na(subtype), !is.na(cell_type))

# (Optional) facet y-max forcing — keep your existing hardwired values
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

# Note: your helper likely defines `celltype_levels`; if not, infer:
ct_levels <- levels(merged_long$cell_type)
if (is.null(ct_levels)) ct_levels <- sort(unique(as.character(merged_long$cell_type)))

dummy <- tibble::tibble(
  subtype    = factor(rep(levels(merged_long$subtype)[1], length(ct_levels)), levels = levels(merged_long$subtype)),
  cell_type  = factor(ct_levels, levels = ct_levels),
  proportion = unname(ymax_by_celltype[ct_levels])
)

plot_df <- bind_rows(merged_long, dummy)

p <- ggplot(plot_df, aes(x = subtype, y = proportion, fill = subtype)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.85, color = "gray30") +
  geom_jitter(width = 0.2, alpha = 0.25, size = 0.6) +
  scale_fill_subtype() +
  facet_wrap(~ cell_type, ncol = 3, scales = "free_y") +
  theme_hgsc_fig(base_size = 16) +
  theme(
    legend.position = "none",
    strip.text = element_text(size = 12, face = "plain"),
    axis.title = element_blank(),
    plot.title = element_text(hjust = 0.5, face = "plain")
  ) +
  labs(title = dataset_label, x = NULL, y = NULL)

ggsave(out_pdf,  p, width = 8, height = 8, units = "in", useDingbats = FALSE)
ggsave(out_tiff, p, width = 8, height = 8, units = "in", dpi = 600, compression = "lzw")
ggsave(out_png,  p, width = 8, height = 8, units = "in", dpi = 300)

message("✅ Saved PDF  → ", out_pdf)
message("✅ Saved TIFF → ", out_tiff)
message("✅ Saved PNG  → ", out_png)
