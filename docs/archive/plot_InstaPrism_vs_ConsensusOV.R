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
#   6) out_stats_csv
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(patchwork)
  library(tools)
  library(scales)
  library(grid)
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
if (length(args) < 6) {
  stop(
    "Usage:\n",
    "  Rscript plot_InstaPrism_vs_ConsensusOV.R <dataset_label> <merged_csv> <out_pdf> <out_tiff> <out_png> <out_stats_csv>\n"
  )
}

dataset_label  <- args[[1]]
merged_in      <- args[[2]]
out_pdf        <- args[[3]]
out_tiff       <- args[[4]]
out_png        <- args[[5]]
out_stats_csv  <- args[[6]]

if (!file.exists(merged_in)) stop("Merged file not found: ", merged_in)
dir.create(dirname(out_pdf),       recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_tiff),      recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_png),       recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_stats_csv), recursive = TRUE, showWarnings = FALSE)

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

# ---- Ensure plain data.frame (avoids data.table column-selection quirks) ----
merged <- as.data.frame(merged)

# ---- Detect cell-type columns robustly ----
excluded_cols <- unique(c(
  "dataset", "sample", "sample_global", "subtype", "consensusOV", "source", "margin",
  prob_cols_long, prob_cols_short, prob_cols
))
excluded_cols <- intersect(excluded_cols, names(merged))

cell_cols <- setdiff(names(merged), excluded_cols)
cell_cols <- cell_cols[vapply(merged[cell_cols], is.numeric, logical(1))]

if (length(cell_cols) == 0) {
  stop("No numeric cell-type columns detected after exclusions. Check merged file column names.")
}

# ---- Long format ----
merged_long <- merged |>
  tidyr::pivot_longer(
    cols = all_of(cell_cols),
    names_to = "cell_type",
    values_to = "proportion"
  ) |>
  tidyr::pivot_longer(
    cols = all_of(prob_cols),
    names_to = "subtype_label",
    values_to = "probability"
  ) |>
  dplyr::filter(is.finite(probability), is.finite(proportion))

# ---- Harmonize using helpers (subtype/celltype ordering + naming) ----
merged_long <- merged_long |>
  dplyr::mutate(subtype = subtype_label) |>
  apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") |>
  dplyr::filter(!is.na(subtype), !is.na(cell_type))

merged_long$subtype <- factor(as.character(merged_long$subtype),
                              levels = c("IMR", "DIF", "PRO", "MES"))

# ---- Stats helper ----
calc_lm_stats <- function(d) {
  d <- d[is.finite(d$proportion) & is.finite(d$probability), , drop = FALSE]

  out <- data.frame(
    n_points        = nrow(d),
    x_min           = if (nrow(d) > 0) min(d$proportion, na.rm = TRUE) else NA_real_,
    x_max           = if (nrow(d) > 0) max(d$proportion, na.rm = TRUE) else NA_real_,
    r2              = NA_real_,
    adj_r2          = NA_real_,
    alpha_intercept = NA_real_,
    beta_slope      = NA_real_,
    slope_se        = NA_real_,
    slope_t_value   = NA_real_,
    slope_p_value   = NA_real_
  )

  if (nrow(d) < 3) return(out)

  if (sd(d$proportion, na.rm = TRUE) == 0 || sd(d$probability, na.rm = TRUE) == 0) {
    return(out)
  }

  fit <- tryCatch(lm(probability ~ proportion, data = d), error = function(e) NULL)
  if (is.null(fit)) return(out)

  sm <- summary(fit)
  coefs <- sm$coefficients

  if (!all(c("(Intercept)", "proportion") %in% rownames(coefs))) {
    return(out)
  }

  out$r2              <- unname(sm$r.squared)
  out$adj_r2          <- unname(sm$adj.r.squared)
  out$alpha_intercept <- unname(coefs["(Intercept)", "Estimate"])
  out$beta_slope      <- unname(coefs["proportion", "Estimate"])
  out$slope_se        <- unname(coefs["proportion", "Std. Error"])
  out$slope_t_value   <- unname(coefs["proportion", "t value"])
  out$slope_p_value   <- unname(coefs["proportion", "Pr(>|t|)"])

  out
}

# ---- Build stats table and write CSV ----
stats_df <- merged_long |>
  dplyr::group_by(subtype, cell_type) |>
  dplyr::group_modify(~ calc_lm_stats(.x)) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    subtype   = as.character(subtype),
    cell_type = as.character(cell_type)
  )

data.table::fwrite(stats_df, out_stats_csv)
message("✅ Saved stats CSV → ", out_stats_csv)

# ---- Theme: classic axes + panel border per facet ----
theme_scatter_facets <- function(base_size = 24) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "plain", size = base_size * 0.70, color = "grey30"),

      panel.border = element_rect(fill = NA, colour = "grey50", linewidth = 0.6),

      axis.line = element_line(linewidth = 0.6, colour = "grey50"),
      axis.ticks = element_line(linewidth = 0.6, colour = "grey50"),
      axis.ticks.length = unit(2.5, "pt"),
      axis.text = element_text(size = base_size * 0.75, colour = "grey30"),

      axis.title = element_blank(),
      legend.position = "none",
      plot.background = element_rect(fill = NA, colour = NA),
      plot.margin = margin(10, 10, 10, 10)
    )
}

round_up <- function(x, step) {
  ceiling(x / step) * step
}

three_ticks <- function(xmax_raw) {
  if (!is.finite(xmax_raw) || xmax_raw <= 0) {
    xmax <- 1
  } else if (xmax_raw <= 0.1) {
    xmax <- round_up(xmax_raw, 0.02)
  } else {
    xmax <- round_up(xmax_raw, 0.05)
  }

  c(0, xmax / 2, xmax)
}

# ---- Build one subtype block (3x3 independent x-scales, y fixed 0..1) ----
make_subtype_plot <- function(st, r2_pop_threshold = 0.195,
                              alpha_pop = 0.9, alpha_fade = 0.35) {
  df_st <- merged_long %>% filter(subtype == st)

  cell_levels <- levels(df_st$cell_type)
  if (is.null(cell_levels)) cell_levels <- sort(unique(df_st$cell_type))

  cell_plots <- lapply(cell_levels, function(ct) {
    d <- df_st %>% filter(cell_type == ct)

    xmax_raw <- suppressWarnings(max(d$proportion, na.rm = TRUE))
    x_breaks <- three_ticks(xmax_raw)
    xmax <- max(x_breaks)

    r2 <- NA_real_
    if (nrow(d) >= 3 &&
        sd(d$proportion, na.rm = TRUE) > 0 &&
        sd(d$probability, na.rm = TRUE) > 0) {
      r2 <- summary(lm(probability ~ proportion, data = d))$r.squared
    }

    is_pop <- !is.na(r2) && r2 > r2_pop_threshold

    point_outline_color <- if (is_pop) "black" else "grey60"
    line_color <- if (is_pop) "black" else "grey60"
    point_alpha <- if (is_pop) alpha_pop else alpha_fade
    r2_label <- ifelse(is.na(r2), "R\u00B2 = NA", sprintf("R\u00B2 = %.3f", r2))

    ggplot(d, aes(x = proportion, y = probability)) +
      geom_point(
        fill = celltype_colors[[as.character(ct)]],
        shape = 21,
        color = point_outline_color,
        stroke = 0.35,
        alpha = point_alpha,
        size = 2.4
      ) +
      geom_smooth(
        method = "lm",
        se = FALSE,
        color = line_color,
        linetype = "dashed",
        linewidth = 0.9,
        alpha = point_alpha
      ) +
      geom_label(
        inherit.aes = FALSE,
        x = Inf, y = Inf,
        label = r2_label,
        hjust = 1.05, vjust = 1.15,
        size = 5.0,
        color = if (is_pop) "black" else "grey40",
        fill = "white",
        alpha = 0.85,
        label.size = 0,
        fontface = if (is_pop) "bold" else "plain"
      ) +
      coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1), expand = FALSE) +
      scale_x_continuous(
        expand = c(0, 0),
        breaks = x_breaks,
        labels = scales::label_number(accuracy = 0.01)
      ) +
      theme_scatter_facets(base_size = 20) +
      labs(title = as.character(ct), x = NULL, y = NULL) +
      theme(
        plot.title = element_text(
          face = "plain",
          size = 16,
          hjust = 0.5,
          color = "black"
        )
      )
  })

  wrap_plots(cell_plots, ncol = 3) +
    plot_annotation(
      title = st,
      theme = theme(
        plot.title = element_text(size = 24, face = "plain", hjust = 0.5),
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
ggsave(out_pdf,  p_all, width = 16, height = 15, units = "in", useDingbats = FALSE)
ggsave(out_tiff, p_all, width = 16, height = 15, units = "in", dpi = 600, compression = "lzw")
ggsave(out_png,  p_all, width = 16, height = 15, units = "in", dpi = 600)

message("✅ Saved PDF  → ", out_pdf)
message("✅ Saved TIFF → ", out_tiff)
message("✅ Saved PNG  → ", out_png)