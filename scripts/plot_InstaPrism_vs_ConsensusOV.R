#!/usr/bin/env Rscript
# ============================================================
# Plot: InstaPrism vs ConsensusOV scatter (per subtype, 3x3 cell types)
# Works for single dataset or pooled ALL (just pass merged_ALL.csv).
#
# Args:
#   1) dataset_label (e.g., GSE26712 or ALL)
#   2) merged_csv    (e.g., data_local/merged/merged_GSE26712.csv or merged_ALL.csv)
#   3) out_pdf
#   4) out_tiff
#   5) out_png
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(tools)
})

# robust source for helpers
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", args, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
script_dir <- get_script_dir()
source(file.path(script_dir, "plot_helpers.R"))

# ---- Args ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop(
    "Usage:\n",
    "  Rscript plot_InstaPrism_vs_ConsensusOV.R <dataset_label> <merged_csv> <out_pdf> <out_tiff> <out_png>\n"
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

# ---- Load merged ----
merged <- data.table::fread(merged_in)

# ---- Identify subtype probability columns ----
prob_cols_long  <- c("Immunoreactive", "Differentiated", "Proliferative", "Mesenchymal")
prob_cols_short <- c("IMR", "DIF", "PRO", "MES")

if (all(prob_cols_long %in% colnames(merged))) {
  prob_cols <- prob_cols_long
} else if (all(prob_cols_short %in% colnames(merged))) {
  prob_cols <- prob_cols_short
} else {
  stop(
    "Missing subtype probability columns. Expected either: ",
    paste(prob_cols_long, collapse = ", "),
    " OR ",
    paste(prob_cols_short, collapse = ", ")
  )
}

# ---- Detect cell-type columns ----
excluded_cols <- c("sample", "subtype", "consensusOV", "source", "margin", prob_cols_long, prob_cols_short)
cell_cols <- setdiff(colnames(merged), excluded_cols)
# Worked for all
# excluded_cols <- c(
#  # NEW: metadata columns present in merged_ALL.csv
#  "dataset", "sample_global",
#  # existing exclusions
#  "sample", "subtype", "consensusOV", "source", "margin",
# prob_cols_long, prob_cols_short
#)
cell_cols <- setdiff(colnames(merged), excluded_cols)

if (length(cell_cols) == 0) stop("No cell-type columns detected; check merged file column names.")

# ---- Long format ----
merged_long <- merged |>
  pivot_longer(cols = all_of(cell_cols), names_to = "cell_type", values_to = "proportion") |>
  pivot_longer(cols = all_of(prob_cols), names_to = "subtype_label", values_to = "probability") |>
  filter(!is.na(probability) & !is.na(proportion))

# ---- Harmonize using helpers (subtype/celltype ordering + naming) ----
merged_long <- merged_long |>
  mutate(subtype = subtype_label) |>
  apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") |>
  filter(!is.na(subtype), !is.na(cell_type))

merged_long$subtype <- factor(as.character(merged_long$subtype), levels = c("IMR", "DIF", "PRO", "MES"))

# ---- Theme: classic axes + panel border per facet ----
theme_scatter_facets <- function(base_size = 14) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "plain", size = base_size * 0.70),

      panel.border = element_rect(fill = NA, colour = "grey30", linewidth = 0.6),

      axis.line = element_line(linewidth = 0.6, colour = "grey10"),
      axis.ticks = element_line(linewidth = 0.6, colour = "grey10"),
      axis.ticks.length = unit(2.5, "pt"),
      axis.text = element_text(size = base_size * 0.80, colour = "grey10"),

      axis.title = element_blank(),
      legend.position = "none",
      plot.background = element_rect(fill = NA, colour = NA),

      # IMPORTANT: avoid per-plot margins (causes gaps between the 9 small plots)
      plot.margin = margin(0, 0, 0, 0)
    )
}

# ---- Build one subtype block (3x3 independent x-scales, y fixed 0..1) ----
make_subtype_plot <- function(st) {
  df_st <- merged_long %>% filter(subtype == st)

  cell_levels <- levels(df_st$cell_type)
  if (is.null(cell_levels)) cell_levels <- sort(unique(df_st$cell_type))

  cell_plots <- lapply(cell_levels, function(ct) {
    d <- df_st %>% filter(cell_type == ct)

    # per-cell-type x max, start 0, small headroom
    xmax <- suppressWarnings(max(d$proportion, na.rm = TRUE))
    if (!is.finite(xmax)) xmax <- 1
    xmax <- xmax * 1.02

    # R^2
    r2 <- NA_real_
    if (nrow(d) >= 3 && sd(d$proportion, na.rm = TRUE) > 0 && sd(d$probability, na.rm = TRUE) > 0) {
      r2 <- summary(lm(probability ~ proportion, data = d))$r.squared
    }
    r2_label <- ifelse(is.na(r2), "R\u00B2 = NA", sprintf("R\u00B2 = %.3f", r2))

    ggplot(d, aes(x = proportion, y = probability, color = cell_type)) +
      geom_point(alpha = 0.75, size = 1.5) +
      geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed", linewidth = 0.55) +
      annotate("text", x = Inf, y = Inf, label = r2_label, hjust = 1.08, vjust = 1.15, size = 4.0) +
      coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1), expand = FALSE) +
      scale_x_continuous(expand = c(0, 0)) +
      scale_color_celltype() +
      theme_scatter_facets(base_size = 14) +
      labs(title = ct, x = NULL, y = NULL) +
      theme(
        # cell-type label size (make this small!)
        plot.title = element_text(face = "plain", size = 10, hjust = 0.5)
      )
  })

  wrap_plots(cell_plots, ncol = 3) +
    plot_annotation(
      title = st,
      theme = theme(
        plot.title  = element_text(size = 18, face = "plain", hjust = 0.5),
        # padding around the 3x3 block (NOT between small plots)
        plot.margin = margin(10, 10, 10, 10)
      )
    )
}

plots <- lapply(levels(merged_long$subtype), make_subtype_plot)
plots_named <- setNames(plots, levels(merged_long$subtype))

p_all <- patchwork::wrap_plots(
  list(plots_named[["IMR"]], plots_named[["DIF"]], plots_named[["PRO"]], plots_named[["MES"]]),
  ncol = 2
) + patchwork::plot_layout(heights = c(1, 1), widths = c(1, 1))

# ---- Save ----
ggsave(out_pdf,  p_all, width = 14, height = 13, units = "in", useDingbats = FALSE)
ggsave(out_tiff, p_all, width = 14, height = 13, units = "in", dpi = 600, compression = "lzw")
ggsave(out_png,  p_all, width = 14, height = 13, units = "in", dpi = 600)

message("✅ Saved PDF  → ", out_pdf)
message("✅ Saved TIFF → ", out_tiff)
message("✅ Saved PNG  → ", out_png)
