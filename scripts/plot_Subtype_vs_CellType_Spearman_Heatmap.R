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
eoc_ct <- c("Malignant cell")

celltype_levels <- c(immune_ct, stromal_ct, eoc_ct)

celltype_group <- c(
  setNames(rep("Immune",  length(immune_ct)),  immune_ct),
  setNames(rep("Stromal", length(stromal_ct)), stromal_ct),
  setNames(rep("EOC",     length(eoc_ct)),     eoc_ct)
)

group_levels <- c("Immune", "Stromal", "EOC")

# -------------------------
# Helper function to standardize names
# -------------------------
normalize_celltype <- function(x) {
  x <- as.character(x)
  x <- gsub("_", " ", x)
  x <- gsub("\\.", " ", x)
  x <- trimws(x)

  dplyr::case_when(
    grepl("^t\\s*cells?$", x, ignore.case = TRUE) ~ "T cell",
    grepl("^b\\s*cells?$", x, ignore.case = TRUE) ~ "B cell",
    grepl("^mono(cyte|cytes)?$", x, ignore.case = TRUE) ~ "Monocyte",
    grepl("^dend(ritic)?\\s*cells?$|^dc$", x, ignore.case = TRUE) ~ "Dendritic cell",
    grepl("^mast\\s*cells?$", x, ignore.case = TRUE) ~ "Mast cell",
    grepl("^plasma\\s*cells?$", x, ignore.case = TRUE) ~ "Plasma cell",
    grepl("^endo(thelial)?(\\s*cells?)?$", x, ignore.case = TRUE) ~ "Endothelial cell",
    grepl("^fibro(blast)?s?$", x, ignore.case = TRUE) ~ "Fibroblast",
    grepl("^malig(nant)?(\\s*cells?)?$|^tumou?r\\s*cells?$|^cancer\\s*cells?$", x, ignore.case = TRUE) ~ "Malignant cell",
    TRUE ~ x
  )
}

normalize_subtype <- function(x) {
  x <- as.character(x)
  dplyr::case_when(
    grepl("^imr$|^immuno", x, ignore.case = TRUE) ~ "IMR",
    grepl("^dif$|^diff",   x, ignore.case = TRUE) ~ "DIF",
    grepl("^pro$|^prolif", x, ignore.case = TRUE) ~ "PRO",
    grepl("^mes$",         x, ignore.case = TRUE) ~ "MES",
    TRUE ~ x
  )
}

# --------------------------
# Read + validate
# --------------------------
dt <- read_any_table(in_path)

required <- c("subtype", "cell_type", "rho")
miss <- setdiff(required, names(dt))
if (length(miss) > 0) stop("Missing required columns: ", paste(miss, collapse = ", "))

df <- dt |>
  mutate(
    subtype   = normalize_subtype(as.character(subtype)),
    cell_type = normalize_celltype(as.character(cell_type)),
    rho       = as.numeric(rho)
  ) |>
  filter(!is.na(subtype), !is.na(cell_type)) |>
  mutate(
    subtype = factor(subtype, levels = subtype_levels),
    cell_type = factor(cell_type, levels = celltype_levels)
  )

# optional but highly recommended in pipeline scripts
bad_ct <- setdiff(unique(as.character(df$cell_type)), celltype_levels)
bad_ct <- bad_ct[!is.na(bad_ct)]
if (length(bad_ct) > 0) {
  warning("Unmapped cell_type values (will be dropped): ", paste(bad_ct, collapse = ", "))
}

bad_st <- setdiff(unique(as.character(df$subtype)), subtype_levels)
bad_st <- bad_st[!is.na(bad_st)]
if (length(bad_st) > 0) {
  warning("Unmapped subtype values (will be dropped): ", paste(bad_st, collapse = ", "))
}

df <- df |>
  mutate(
    group = factor(unname(celltype_group[as.character(cell_type)]), levels = group_levels)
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
  geom_tile(color = "grey30", linewidth = 0.75, na.rm = FALSE) +
  facet_grid(. ~ group, scales = "free_x", space = "free_x", switch = "x") +
  scale_fill_gradient2(
    low = "#08306B",
    mid = "white",
    high = "#7F1D1D",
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

  axis.text.x = element_text(
    angle = 90, vjust = 0.5, hjust = 1,
    color = "grey10", size = 16
  ),
  axis.text.y = element_text(
    color = "grey10", size = 18
  ),

  strip.background = element_blank(),
  strip.placement = "outside",
  strip.text.x = element_blank(),

  panel.spacing.x = unit(0.6, "lines"),
  panel.border = element_blank(),

  legend.position = "left",
  legend.title = element_text(size = 16, face = "plain", color = "grey10"),
  legend.text  = element_text(size = 14, color = "grey10"),

  plot.margin = margin(8, 8, 8, 8)
)

p <- p_heat

# --------------------------
# Save
# --------------------------
ggsave(out_pdf,  p, width = 9.2, height = 4.2, units = "in", useDingbats = FALSE)
ggsave(out_tiff, p, width = 9.2, height = 4.2, units = "in", dpi = 600, compression = "lzw")
ggsave(out_png,  p, width = 9.2, height = 4.2, units = "in", dpi = 300)

message("✅ Saved PDF  → ", out_pdf)
message("✅ Saved TIFF → ", out_tiff)
message("✅ Saved PNG  → ", out_png)
