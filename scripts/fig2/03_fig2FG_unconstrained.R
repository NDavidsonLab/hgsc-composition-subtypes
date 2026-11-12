#!/usr/bin/env Rscript
# ============================================================
# Figure 2F and 2G: all nine compartments varied at once
#
# Pseudobulk mixtures in which every compartment's proportion varies
# together, 1,900 mixtures per sampling scheme, each assigned a subtype
# with consensusOV. The two schemes differ only in where the compositions
# come from:
#
#   uniform    drawn uniformly over the simplex with BuDDI (v0.1.0)
#   empirical  resampled from the inferred compositions of the primary
#              cohorts
#
# Panels:
#
#   Fig2F  uniform scheme: epithelial proportion against each of the four
#          subtype probabilities, one point per mixture
#   Fig2G  the same for the empirical scheme
#
# Dashed lines are ordinary least squares fits. An R2 label is bold, with
# full-opacity points, where R2 > 0.195 (--r2_threshold), and plain grey
# with faded points otherwise, the convention used in every figure. The
# panels follow the scatter style of the Figure 3 primary-tumor panels.
#
# Only the epithelial column of each scheme is drawn here. All nine
# compartments against all four subtypes are drawn in Fig. S7 by
# plot_SuppFig7_unconstrained_grid.R; the statistics for every pair are
# written below.
#
# Outputs, named here for --out_prefix results/Fig2_designs/Fig2:
#
#   Fig2F.png          uniform scheme, PNG at 300 dpi
#   Fig2G.png          empirical scheme, PNG at 300 dpi
#   Fig2F_stats.tsv    uniform scheme, every compartment and subtype pair:
#                      n, x range, R2, adjusted R2, slope, slope p value
#   Fig2G_stats.tsv    the same for the empirical scheme
#
# The console log prints the epithelial R2 values reported in the Results
# text.
#
# Usage, from the repository root (normally run through 99_run_Fig2.R):
#
#   Rscript scripts/fig2/03_fig2FG_unconstrained.R \
#     --uniform    results/simulation/subtypes_baseline.csv \
#     --empirical  results/simulation/subtypes_empirical.csv \
#     --out_prefix results/Fig2_designs/Fig2 \
#     [--focal "Malignant cell"] [--r2_threshold 0.195]
#
# Either scheme may be given alone, and only its panel is drawn.
#
# Input format. Each subtype table is long: one row per mixture per
# compartment per subtype (id, cell_type, cell_type_proportion, subtype,
# values_ov).
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite
  library(dplyr)
  library(ggplot2)
  library(patchwork)    # puts the four subtype panels in a row
  library(scales)       # label_number for axis labels
  library(grid)         # unit()
})

# ------------------------------------------------------------
# 0. Shared helpers
#
# plot_helpers.R holds celltype_colors (point fill), normalize_celltype()
# and apply_hgsc_factors(). It may sit beside this script or one level up
# in scripts/.
# ------------------------------------------------------------
get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
.helpers <- c(file.path(get_script_dir(), "plot_helpers.R"),
              file.path(dirname(get_script_dir()), "plot_helpers.R"))
.hit <- .helpers[file.exists(.helpers)]
if (!length(.hit))
  stop("plot_helpers.R not found in ",
       paste(unique(dirname(.helpers)), collapse = " or "))
source(.hit[1])

# ------------------------------------------------------------
# 1. Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

# Value following --<name>, or the default if the flag is absent.
opt <- function(name, default = NULL) {
  i <- which(args == paste0("--", name))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else default
}

uni_file   <- opt("uniform")
emp_file   <- opt("empirical")
focal_in   <- opt("focal", "Malignant cell")
out_prefix <- opt("out_prefix", "Fig2")
r2_thresh  <- as.numeric(opt("r2_threshold", 0.195))

if (is.null(uni_file) && is.null(emp_file))
  stop("Give at least one of --uniform or --empirical.")
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# The compartment on x, in the names apply_hgsc_factors() produces. The
# epithelial compartment is "Malignant cell" there.
focal <- normalize_celltype(focal_in)

# ------------------------------------------------------------
# 2. Theme
#
# The scatter theme of the Figure 3 primary-tumor panels, kept here so
# these panels match them. It is named differently from the
# theme_scatter_facets() in plot_helpers.R, which uses darker greys.
# ------------------------------------------------------------
theme_fig3_scatter <- function(base_size = 24) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "plain", size = base_size * 0.70,
                                colour = "grey20"),
      panel.border = element_rect(fill = NA, colour = "grey40", linewidth = 0.6),
      axis.line  = element_line(linewidth = 0.6, colour = "grey40"),
      axis.ticks = element_line(linewidth = 0.6, colour = "grey40"),
      axis.ticks.length = unit(2.5, "pt"),
      axis.text  = element_text(size = base_size * 0.75, colour = "grey20"),
      axis.title = element_blank(),
      legend.position = "none",
      plot.background = element_rect(fill = NA, colour = NA),
      plot.margin = margin(10, 10, 10, 10)
    )
}

# ------------------------------------------------------------
# 3. Load
# ------------------------------------------------------------
load_long <- function(path, label) {
  if (is.null(path)) return(NULL)
  if (!file.exists(path)) stop("Not found: ", path)
  d <- as.data.frame(fread(path))

  miss <- setdiff(c("id", "cell_type", "cell_type_proportion",
                    "subtype", "values_ov"), names(d))
  if (length(miss)) stop(label, " is missing: ", paste(miss, collapse = ", "))

  d <- d %>%
    transmute(id, cell_type,
              proportion  = suppressWarnings(as.numeric(cell_type_proportion)),
              subtype,
              probability = suppressWarnings(as.numeric(values_ov))) %>%
    filter(is.finite(proportion), is.finite(probability)) %>%
    apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
    filter(!is.na(subtype), !is.na(cell_type))

  message("[LOAD] ", label, ": ", length(unique(d$id)), " mixtures, ",
          length(unique(as.character(d$cell_type))), " compartments")
  d
}

# ------------------------------------------------------------
# 4. Regression of probability on proportion, every pair
# ------------------------------------------------------------
calc_lm_stats <- function(d) {
  out <- data.frame(n_points = nrow(d),
                    x_min = if (nrow(d)) min(d$proportion) else NA_real_,
                    x_max = if (nrow(d)) max(d$proportion) else NA_real_,
                    r2 = NA_real_, adj_r2 = NA_real_,
                    beta_slope = NA_real_, slope_p_value = NA_real_)
  if (nrow(d) < 3 || sd(d$proportion) == 0 || sd(d$probability) == 0)
    return(out)
  sm <- summary(lm(probability ~ proportion, data = d))
  co <- sm$coefficients
  out$r2            <- sm$r.squared
  out$adj_r2        <- sm$adj.r.squared
  out$beta_slope    <- co["proportion", "Estimate"]
  out$slope_p_value <- co["proportion", "Pr(>|t|)"]
  out
}

# ------------------------------------------------------------
# 5. One scatter panel
# ------------------------------------------------------------

# x axis: 0, the midpoint and a top value rounded up to 0.02 (small
# ranges) or 0.05, so the last label sits at the panel edge.
round_up <- function(x, step) ceiling(x / step) * step
three_ticks <- function(xmax_raw) {
  xmax <- if (!is.finite(xmax_raw) || xmax_raw <= 0) 1 else
          if (xmax_raw <= 0.1) round_up(xmax_raw, 0.02) else
          round_up(xmax_raw, 0.05)
  c(0, xmax / 2, xmax)
}

one_scatter <- function(d, ct, panel_title) {
  x_breaks <- three_ticks(max(d$proportion, na.rm = TRUE))
  xmax <- max(x_breaks)

  r2 <- calc_lm_stats(d)$r2
  above <- !is.na(r2) && r2 > r2_thresh

  # Panels above the threshold are drawn dark and opaque, the rest faded.
  outline  <- if (above) "black" else "grey60"
  alpha_pt <- if (above) 0.9 else 0.35
  r2_label <- if (is.na(r2)) "R² = NA" else sprintf("R² = %.3f", r2)

  fill_col <- celltype_colors[[as.character(ct)]]
  if (is.null(fill_col) || is.na(fill_col)) fill_col <- "grey60"

  ggplot(d, aes(x = proportion, y = probability)) +
    geom_point(fill = fill_col, shape = 21, colour = outline,
               stroke = 0.35, alpha = alpha_pt, size = 2.0) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = outline,
                linetype = "dashed", linewidth = 0.9) +
    geom_label(inherit.aes = FALSE, x = Inf, y = Inf, label = r2_label,
               hjust = 1.05, vjust = 1.15, size = 5.2,
               colour = if (above) "black" else "grey40",
               fill = "white", alpha = 0.85, label.size = 0,
               fontface = if (above) "bold" else "plain") +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(expand = c(0, 0), breaks = x_breaks,
                       labels = label_number(accuracy = 0.01)) +
    theme_fig3_scatter(base_size = 22) +
    labs(title = panel_title, x = NULL, y = NULL) +
    theme(plot.title = element_text(face = "plain", size = 18,
                                    hjust = 0.5, colour = "black"))
}

# ------------------------------------------------------------
# 6. One scheme: stats for every pair, then the four focal panels in a row
# ------------------------------------------------------------
run_scheme <- function(path, design_label, letter) {
  d <- load_long(path, design_label)
  if (is.null(d)) return(invisible(NULL))

  stats_df <- d %>%
    group_by(subtype, cell_type) %>%
    group_modify(~ calc_lm_stats(.x)) %>%
    ungroup() %>%
    mutate(design = design_label,
           subtype = as.character(subtype),
           cell_type = as.character(cell_type)) %>%
    relocate(design)
  fwrite(stats_df, paste0(out_prefix, letter, "_stats.tsv"), sep = "\t")

  cat("\n=== ", design_label, ": ", focal, " against each subtype ===\n", sep = "")
  print(as.data.frame(stats_df %>%
          filter(cell_type == focal) %>%
          transmute(subtype, n = n_points, r2 = round(r2, 3),
                    x_range = sprintf("%.3f-%.3f", x_min, x_max))),
        row.names = FALSE)

  dd <- d %>% filter(as.character(cell_type) == focal)
  if (!nrow(dd)) stop(design_label, ": no rows for '", focal, "'")

  panels <- lapply(subtype_levels, function(st)
    one_scatter(dd %>% filter(subtype == st), focal, panel_title = st))

  g <- wrap_plots(panels, nrow = 1) +
    plot_annotation(title = design_label,
      theme = theme(plot.title = element_text(size = 22, face = "plain",
                                              hjust = 0, colour = "grey20"),
                    plot.margin = margin(6, 10, 6, 10)))

  ggsave(paste0(out_prefix, letter, ".png"), g, width = 10.5, height = 3.2,
         units = "in", dpi = 300)
  message("[SAVE] ", out_prefix, letter, ".png")
}

run_scheme(uni_file, "Uniform composition",   "F")
run_scheme(emp_file, "Empirical composition", "G")