#!/usr/bin/env Rscript
# ============================================================
# Heatmap: Spearman correlation between subtype signal and cell-type proportions
#
# Input: TSV/CSV with columns:
#   - subtype   (IMR/DIF/PRO/MES)
#   - cell_type (e.g. "T cell", "B cell", "Monocyte", ...)
#   - rho       (Spearman correlation coefficient)
#
# Output: PDF + TIFF + PNG
#
# Usage:
#   Rscript scripts/plot_Subtype_vs_CellType_Spearman_Heatmap.R \
#     <in_table.tsv> <out_pdf> <out_tiff> <out_png>
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(patchwork)
  library(grid)
})

# --------------------------
# Helpers
# --------------------------
read_any_table <- function(path) {
  # auto-detect delimiter by extension; fallback to fread()
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("tsv", "txt")) return(data.table::fread(path, sep = "\t"))
  if (ext %in% c("csv"))       return(data.table::fread(path))
  data.table::fread(path)
}

# --------------------------
# Args
# --------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop(
    "Usage:\n",
    "  Rscript plot_Subtype_vs_CellType_Spearman_Heatmap.R <in_table.tsv> <out_pdf> <out_tiff> <out_png>\n\n",
    "Input must contain columns: subtype, cell_type, rho\n"
  )
}

in_path  <- args[[1]]
out_pdf  <- args[[2]]
out_tiff <- args[[3]]
out_png  <- args[[4]]

if (!file.exists(in_path)) stop("Input not found: ", in_path)
dir.create(dirname(out_pdf),  recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_tiff), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_png),  recursive = TRUE, showWarnings = FALSE)

# --------------------------
# Palette / ordering (match your paper)
# --------------------------
subtype_levels <- c("IMR", "DIF", "PRO", "MES")
subtype_colors <- c(
  IMR = "#6A3D9A",
  DIF = "#4D4D4D",
  PRO = "#1F4E79",
  MES = "#8C2D23"
)

# Cell type order + grouping with "spaces" between groups achieved via faceting
immune_ct <- c("T cell", "B cell", "Monocyte", "Dendritic cell", "Mast cell", "Plasma cell")
stromal_ct <- c("Endothelial cell", "Fibroblast")
eoc_ct <- c("Malignant")

celltype_levels <- c(immune_ct, stromal_ct, eoc_ct)

celltype_group <- c(
  setNames(rep("Immune",  length(immune_ct)),  immune_ct),
  setNames(rep("Stromal", length(stromal_ct)), stromal_ct),
  setNames(rep("EOC",     length(eoc_ct)),     eoc_ct)
)

group_levels <- c("Immune", "Stromal", "EOC")

# --------------------------
# Read + validate
# --------------------------
dt <- read_any_table(in_path)

required <- c("subtype", "cell_type", "rho")
miss <- setdiff(required, names(dt))
if (length(miss) > 0) stop("Missing required columns: ", paste(miss, collapse = ", "))

df <- dt |>
  mutate(
    subtype   = as.character(subtype),
    cell_type = as.character(cell_type),
    rho       = as.numeric(rho)
  ) |>
  filter(!is.na(subtype), !is.na(cell_type)) |>
  mutate(
    subtype = factor(subtype, levels = subtype_levels),
    cell_type = factor(cell_type, levels = celltype_levels),
    group = factor(unname(celltype_group[cell_type]), levels = group_levels)
  ) |>
  filter(!is.na(subtype), !is.na(cell_type), !is.na(group))

# Ensure complete grid so missing combos show as empty tiles
df <- df |>
  tidyr::complete(subtype, cell_type, fill = list(rho = NA_real_)) |>
  mutate(group = factor(unname(celltype_group[as.character(cell_type)]), levels = group_levels))

# --------------------------
# Heatmap panel
# --------------------------
# Diverging scale with midpoint at 0 (adjust limits if you want fixed range)
rho_lim <- max(abs(df$rho), na.rm = TRUE)
if (!is.finite(rho_lim)) rho_lim <- 1
rho_lim <- max(rho_lim, 0.2)  # keep reasonable minimum

p_heat <- ggplot(df, aes(x = cell_type, y = subtype, fill = rho)) +
  geom_tile(color = "white", linewidth = 0.8, na.rm = FALSE) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x", switch = "x") +
  scale_fill_gradient2(
    low = "#3B4CC0",
    mid = "white",
    high = "#B40426",
    midpoint = 0,
    limits = c(-rho_lim, rho_lim),
    oob = scales::squish,
    name = "Spearman ρ"
  ) +
  scale_y_discrete(limits = rev(subtype_levels)) +
  theme_classic(base_size = 22) +
  theme(
    axis.title = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),

    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, color = "grey10", size = 16),
    axis.text.y = element_text(color = "grey10", size = 18),

    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text.x = element_text(face = "plain", size = 18, color = "grey10"),

    panel.spacing.x = unit(0.9, "lines"),     # <- creates the "space" between Immune/Stromal/EOC
    panel.border = element_rect(fill = NA, colour = "grey30", linewidth = 0.8),

    legend.position = "left",
    legend.title = element_text(size = 16, face = "plain"),
    legend.text  = element_text(size = 14),

    plot.margin = margin(6, 6, 6, 6)
  )

# --------------------------
# Left subtype color bar (annotation)
# --------------------------
ann <- tibble::tibble(
  subtype = factor(subtype_levels, levels = subtype_levels),
  x = 1
)

p_ann <- ggplot(ann, aes(x = x, y = subtype, fill = subtype)) +
  geom_tile(color = "grey30", linewidth = 0.8) +
  scale_fill_manual(values = subtype_colors, drop = FALSE) +
  scale_y_discrete(limits = rev(subtype_levels)) +
  coord_cartesian(expand = FALSE) +
  theme_void(base_size = 22) +
  theme(
    legend.position = "none",
    plot.margin = margin(6, 0, 6, 6)
  )

# --------------------------
# Combine with patchwork (narrow annotation + main heatmap)
# --------------------------
p <- p_ann + p_heat + plot_layout(widths = c(0.06, 1))

# --------------------------
# Save
# --------------------------
ggsave(out_pdf,  p, width = 9.2, height = 4.2, units = "in", useDingbats = FALSE)
ggsave(out_tiff, p, width = 9.2, height = 4.2, units = "in", dpi = 600, compression = "lzw")
ggsave(out_png,  p, width = 9.2, height = 4.2, units = "in", dpi = 300)

message("✅ Saved PDF  → ", out_pdf)
message("✅ Saved TIFF → ", out_tiff)
message("✅ Saved PNG  → ", out_png)
