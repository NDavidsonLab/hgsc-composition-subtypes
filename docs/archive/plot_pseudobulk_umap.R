#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(uwot)
  library(patchwork)
  library(cowplot)
  library(grid)
})


# -----------------------
# Colors
# -----------------------
subtype_colors <- c(
  IMR = "#000000",  # black
  DIF = "#CC2C7A",   # magenta
  PRO = "#00A9A5",  # turquoise
  MES = "#6E6E6E"  # medium gray
)

celltype_colors <- c(
  "T cell"           = "#0072B2",
  "B cell"           = "#56B4E9",
  "Monocyte"         = "#08306B",
  "Dendritic cell"   = "#009E73",
  "Mast cell"        = "#66A61E",
  "Plasma cell"      = "#1B7837",
  "Endothelial cell" = "#D55E00",
  "Fibroblast"       = "#C9A000",
  "Malignant cell"   = "#CC79A7"
)

# -----------------------
# Inputs / outputs
# -----------------------
expr_file   <- "./data/Table_Buddi_pseudoexpression.csv"
merged_file <- "./data/BuDDI_ConsensusOV_merged.csv"
out_prefix  <- "./results/pseudobulk_umap_panels"  # will write .png .pdf .tiff

# -----------------------
# Helpers
# -----------------------
extract_id <- function(x) as.integer(sub(".*?(\\d+).*", "\\1", as.character(x)))

pick_max_one <- function(dt, group_cols, value_col) {
  dt <- copy(dt)
  setorderv(dt, c(group_cols, value_col), c(rep(1, length(group_cols)), -1))
  dt[, .SD[1], by = group_cols]
}

# -----------------------
# 1) Read expression table
# -----------------------
expr <- fread(expr_file)
if (!"Sample_ID" %in% names(expr)) stop("Expression table must contain 'Sample_ID'.")

drop_cols <- intersect(names(expr), c("Sample_ID", "ConsensusOV"))
gene_cols <- setdiff(names(expr), drop_cols)

expr[, (gene_cols) := lapply(.SD, as.numeric), .SDcols = gene_cols]
expr_one <- expr[, .SD[1], by = Sample_ID]
expr_one[, id := extract_id(Sample_ID)]

# -----------------------
# 2) UMAP
# -----------------------
X <- as.matrix(expr_one[, ..gene_cols])
storage.mode(X) <- "double"

set.seed(1)
emb <- uwot::umap(
  X,
  n_neighbors = 15,
  min_dist = 0.1,
  metric = "cosine",
  verbose = TRUE
)

umap_df <- data.table(
  Sample_ID = expr_one$Sample_ID,
  id        = expr_one$id,
  UMAP1     = emb[, 1],
  UMAP2     = emb[, 2]
)

# -----------------------
# 3) Read mergedch merged file + labels
# -----------------------
m <- fread(merged_file)
need_cols <- c("id", "cell_type", "cell_type_proportion", "subtype", "values_ov")
missing <- setdiff(need_cols, names(m))
if (length(missing)) stop(paste("Merged file missing:", paste(missing, collapse = ", ")))

m[, id := as.integer(id)]
m[, cell_type_proportion := as.numeric(cell_type_proportion)]
m[, values_ov := as.numeric(values_ov)]

called_subtype <- pick_max_one(
  dt = m[, .(id, subtype, values_ov)],
  group_cols = "id",
  value_col  = "values_ov"
)[, .(id, called_subtype = subtype, called_values_ov = values_ov)]

dom_cell <- pick_max_one(
  dt = unique(m[, .(id, cell_type, cell_type_proportion)]),
  group_cols = "id",
  value_col  = "cell_type_proportion"
)[, .(id, dominant_cell_type = cell_type, dominant_cell_prop = cell_type_proportion)]

plot_df <- merge(umap_df, called_subtype, by = "id", all.x = TRUE)
plot_df <- merge(plot_df, dom_cell,      by = "id", all.x = TRUE)

message(sprintf("[INFO] UMAP points: %d", nrow(plot_df)))
message(sprintf("[INFO] Missing called_subtype: %d", sum(is.na(plot_df$called_subtype))))
message(sprintf("[INFO] Missing dominant_cell_type: %d", sum(is.na(plot_df$dominant_cell_type))))

plot_df <- merge(umap_df, called_subtype, by = "id", all.x = TRUE)
plot_df <- merge(plot_df, dom_cell,      by = "id", all.x = TRUE)

message(sprintf("[INFO] UMAP points: %d", nrow(plot_df)))
message(sprintf("[INFO] Missing called_subtype: %d", sum(is.na(plot_df$called_subtype))))
message(sprintf("[INFO] Missing dominant_cell_type: %d", sum(is.na(plot_df$dominant_cell_type))))

# -----------------------
# Clean cell-type labels
# -----------------------
plot_df[, dominant_cell_type := trimws(as.character(dominant_cell_type))]

plot_df[dominant_cell_type %in% c("Monocytes","monocyte","monocytes"), dominant_cell_type := "Monocyte"]

# Check for unexpected labels
bad_levels <- setdiff(unique(plot_df$dominant_cell_type), names(celltype_colors))
bad_levels <- bad_levels[!is.na(bad_levels)]
if (length(bad_levels)) {
  warning("Unmatched dominant_cell_type values: ", paste(bad_levels, collapse = ", "))
}

# -----------------------
# Keep legend order stable
# -----------------------
plot_df[, called_subtype := factor(called_subtype, levels = names(subtype_colors))]
plot_df[, dominant_cell_type := factor(dominant_cell_type, levels = names(celltype_colors))]

# -----------------------
# Styling knobs (match Fig S4 theme)
# -----------------------
BASE_P0 <- 26
BUMP    <- 6

PT_SIZE   <- 4.0
PT_ALPHA  <- 0.85

LEG_W <- 0.40
GAP_W <- 0.05

theme_pub <- theme_classic(base_size = BASE_P0) +
  theme(
    panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.8),
    axis.line    = element_line(linewidth = 0.6, colour = "grey10"),
    axis.ticks   = element_line(linewidth = 0.6, colour = "grey10"),
    axis.text    = element_text(size = 18 + BUMP, colour = "grey10"),
    axis.title   = element_text(size = 18 + BUMP, colour = "grey10"),
    legend.title = element_text(size = 18 + BUMP),
    legend.text  = element_text(size = 16 + BUMP),
    plot.title   = element_blank(),
    plot.margin  = margin(4, 4, 4, 4)
  )

# -----------------------
# Build UMAP plots (with legends; we will extract)
# -----------------------
pA <- ggplot(plot_df, aes(UMAP1, UMAP2)) +
  geom_point(
    shape = 16,
    size  = PT_SIZE + 0.5,
    color = "black",
    alpha = 1
  ) +
  geom_point(
    aes(color = called_subtype),
    shape = 16,
    size  = PT_SIZE,
    alpha = PT_ALPHA
  ) +
  scale_color_manual(values = subtype_colors, drop = FALSE) +
  theme_pub +
  labs(x = "UMAP 1", y = "UMAP 2", color = "Subtype")

pB <- ggplot(plot_df, aes(UMAP1, UMAP2)) +
  geom_point(
    shape = 16,
    size  = PT_SIZE + 0.5,
    color = "black",
    alpha = 1
  ) +
  geom_point(
    aes(color = dominant_cell_type),
    shape = 16,
    size  = PT_SIZE,
    alpha = PT_ALPHA
  ) +
  scale_color_manual(values = celltype_colors, drop = FALSE) +
  theme_pub +
  labs(x = "UMAP 1", y = "UMAP 2", color = "Dominant cell type")

# -----------------------
# Extract legends (S4-style)
# -----------------------
pA_leg <- pA + theme(
  panel.border = element_blank(),
  plot.background = element_blank(),
  panel.background = element_blank(),
  legend.background = element_blank(),
  legend.box.background = element_blank()
)
pB_leg <- pB + theme(
  panel.border = element_blank(),
  plot.background = element_blank(),
  panel.background = element_blank(),
  legend.background = element_blank(),
  legend.box.background = element_blank()
)

legA <- cowplot::get_legend(pA_leg)
legB <- cowplot::get_legend(pB_leg)

pA_noleg <- pA + theme(legend.position = "none")
pB_noleg <- pB + theme(legend.position = "none")

# plot + legend blocks
blockA <- cowplot::plot_grid(pA_noleg, legA, ncol = 2, rel_widths = c(1, LEG_W), align = "h")
blockB <- cowplot::plot_grid(pB_noleg, legB, ncol = 2, rel_widths = c(1, LEG_W), align = "h")

# combined with explicit gap
combo <- cowplot::plot_grid(
  blockA, grid::nullGrob(), blockB,
  ncol = 3,
  rel_widths = c(1, GAP_W, 1),
  align = "hv",
  axis = "tb"
)

# -----------------------
# Save: PNG + PDF + TIFF
# -----------------------
dir.create(dirname(out_prefix), showWarnings = FALSE, recursive = TRUE)

ggsave(paste0(out_prefix, ".png"), combo, width = 22.0, height = 7.5, dpi = 300)
ggsave(paste0(out_prefix, ".pdf"), combo, width = 22.0, height = 7.5, useDingbats = FALSE)

if (requireNamespace("ragg", quietly = TRUE)) {
  ggsave(
    paste0(out_prefix, ".tiff"),
    combo,
    width = 22.0, height = 7.5, units = "in",
    dpi = 300,
    device = ragg::agg_tiff,
    compression = "lzw"
  )
} else {
  ggsave(
    paste0(out_prefix, ".tiff"),
    combo,
    width = 22.0, height = 7.5, units = "in",
    dpi = 300,
    compression = "lzw"
  )
}

print(combo)
