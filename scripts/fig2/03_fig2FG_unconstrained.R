#!/usr/bin/env Rscript
# ============================================================
# Figure 2: subtype probability vs cell-type proportion, simulated designs
#
# Adapted from plot_InstaPrism_vs_ConsensusOV.R so the simulated panels
# use the same conventions as the real-tumour panels in Figure 3: shape 21
# points filled by cell type, black outline and a bold R2 label where the
# association clears the threshold, grey and faded where it does not,
# three x ticks scaled to the observed range, y fixed 0-1, expand = FALSE.
#
# Only the loader differs. consensous_snake.Rmd writes the simulated
# results in LONG form (id, cell_type, cell_type_proportion, subtype,
# values_ov) rather than the wide merged_ALL.csv the Figure 3 script reads.
#
# Produces:
#
#   <prefix>_empirical_full.*   nine cell types x four subtypes
#   <prefix>_uniform_full.*     the same, for the original design
#   <prefix>_<focal>_2row.*     one cell type across four subtypes, the
#                               two designs stacked
#
# The designs differ only in how composition was drawn:
#
#   empirical  resampled from the real tumour cohorts
#   uniform    drawn over the simplex, the original BuDDI design
#
# Only about 6 in 1,000 uniform mixtures fall inside the compositional
# range primary HGSC tumours occupy, so the stacked panel shows what that
# costs rather than leaving it as a caveat in the text.
#
# Usage:
#   Rscript plot_Fig2_scatter.R \
#     --empirical results/merged_empirical.csv \
#     --uniform   results/merged_baseline.csv \
#     --focal "Malignant cell" \
#     --out_prefix results/Fig2_scatter
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
source(file.path(get_script_dir(), "plot_helpers.R"))

# Local theme override, copied from plot_InstaPrism_vs_ConsensusOV.R so
# these panels match Figure 3 exactly rather than inheriting whatever
# plot_helpers.R currently defines.
theme_scatter_facets <- function(base_size = 24) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "plain", size = base_size * 0.70,
                                color = "grey20"),
      panel.border = element_rect(fill = NA, colour = "grey40", linewidth = 0.6),
      axis.line = element_line(linewidth = 0.6, colour = "grey40"),
      axis.ticks = element_line(linewidth = 0.6, colour = "grey40"),
      axis.ticks.length = unit(2.5, "pt"),
      axis.text = element_text(size = base_size * 0.75, colour = "grey20"),
      axis.title = element_blank(),
      legend.position = "none",
      plot.background = element_rect(fill = NA, colour = NA),
      plot.margin = margin(10, 10, 10, 10)
    )
}

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}

emp_file   <- opt("empirical", NULL)
uni_file   <- opt("uniform", NULL)
focal_in   <- opt("focal", "Malignant cell")
out_prefix <- opt("out_prefix", "Fig2_scatter")
r2_thresh  <- as.numeric(opt("r2_threshold", 0.195))

if (is.null(emp_file) && is.null(uni_file))
  stop("Give at least one of --empirical or --uniform")
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

focal <- normalize_celltype(focal_in)

# ------------------------------------------------------------
# Load: long format from consensous_snake.Rmd
# ------------------------------------------------------------
load_long <- function(path, label) {
  if (is.null(path)) return(NULL)
  if (!file.exists(path)) stop("Not found: ", path)
  d <- as.data.frame(fread(path))
  req <- c("id", "cell_type", "cell_type_proportion", "subtype", "values_ov")
  miss <- setdiff(req, names(d))
  if (length(miss)) stop(label, " is missing: ", paste(miss, collapse = ", "))

  d <- d %>%
    transmute(id, cell_type,
              proportion  = suppressWarnings(as.numeric(cell_type_proportion)),
              subtype,
              probability = suppressWarnings(as.numeric(values_ov))) %>%
    filter(is.finite(proportion), is.finite(probability)) %>%
    apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
    filter(!is.na(subtype), !is.na(cell_type))

  d$subtype <- factor(as.character(d$subtype),
                      levels = c("IMR", "DIF", "PRO", "MES"))
  d$design <- label
  message("[LOAD] ", label, ": ", length(unique(d$id)), " pseudobulks, ",
          length(unique(as.character(d$cell_type))), " cell types")
  d
}

emp <- load_long(emp_file, "Empirical composition")
uni <- load_long(uni_file, "Uniform composition")

# ------------------------------------------------------------
# Stats, as in the Figure 3 script
# ------------------------------------------------------------
calc_lm_stats <- function(d) {
  d <- d[is.finite(d$proportion) & is.finite(d$probability), , drop = FALSE]
  out <- data.frame(n_points = nrow(d),
                    x_min = if (nrow(d)) min(d$proportion) else NA_real_,
                    x_max = if (nrow(d)) max(d$proportion) else NA_real_,
                    r2 = NA_real_, adj_r2 = NA_real_,
                    beta_slope = NA_real_, slope_p_value = NA_real_)
  if (nrow(d) < 3) return(out)
  if (sd(d$proportion) == 0 || sd(d$probability) == 0) return(out)
  fit <- tryCatch(lm(probability ~ proportion, data = d), error = function(e) NULL)
  if (is.null(fit)) return(out)
  sm <- summary(fit); co <- sm$coefficients
  if (!all(c("(Intercept)", "proportion") %in% rownames(co))) return(out)
  out$r2 <- unname(sm$r.squared)
  out$adj_r2 <- unname(sm$adj.r.squared)
  out$beta_slope <- unname(co["proportion", "Estimate"])
  out$slope_p_value <- unname(co["proportion", "Pr(>|t|)"])
  out
}

all_long <- bind_rows(Filter(Negate(is.null), list(emp, uni)))
stats_df <- all_long %>%
  group_by(design, subtype, cell_type) %>%
  group_modify(~ calc_lm_stats(.x)) %>%
  ungroup() %>%
  mutate(subtype = as.character(subtype), cell_type = as.character(cell_type))

fwrite(stats_df, paste0(out_prefix, "_stats.csv"))
message("[SAVE] ", out_prefix, "_stats.csv")

cat("\n=== ", toupper(focal), ": R2 BY DESIGN ===\n", sep = "")
print(as.data.frame(stats_df %>%
        filter(cell_type == focal) %>%
        transmute(design, subtype, n = n_points, r2 = round(r2, 3),
                  x_range = sprintf("%.3f-%.3f", x_min, x_max))),
      row.names = FALSE)
cat("\n  The designs differ only in how composition was drawn, so a\n")
cat("  difference in R2 reflects the compositional space sampled rather\n")
cat("  than the underlying relationship.\n\n")

# ------------------------------------------------------------
# Panel machinery, carried over from the Figure 3 script
# ------------------------------------------------------------
round_up <- function(x, step) ceiling(x / step) * step

three_ticks <- function(xmax_raw) {
  if (!is.finite(xmax_raw) || xmax_raw <= 0) xmax <- 1
  else if (xmax_raw <= 0.1) xmax <- round_up(xmax_raw, 0.02)
  else xmax <- round_up(xmax_raw, 0.05)
  c(0, xmax / 2, xmax)
}

one_scatter <- function(d, ct, panel_title = NULL, title_size = 16,
                        pt_size = 2.4, lab_size = 5.0, base = 20) {
  x_breaks <- three_ticks(suppressWarnings(max(d$proportion, na.rm = TRUE)))
  xmax <- max(x_breaks)

  r2 <- NA_real_
  if (nrow(d) >= 3 && sd(d$proportion) > 0 && sd(d$probability) > 0)
    r2 <- summary(lm(probability ~ proportion, data = d))$r.squared

  is_pop  <- !is.na(r2) && r2 > r2_thresh
  outline <- if (is_pop) "black" else "grey60"
  line_col <- if (is_pop) "black" else "grey60"
  alpha_pt <- if (is_pop) 0.9 else 0.35
  r2_label <- ifelse(is.na(r2), "R\u00B2 = NA", sprintf("R\u00B2 = %.3f", r2))

  fill_col <- celltype_colors[[as.character(ct)]]
  if (is.null(fill_col) || is.na(fill_col)) fill_col <- "grey60"

  ggplot(d, aes(x = proportion, y = probability)) +
    geom_point(fill = fill_col, shape = 21, color = outline,
               stroke = 0.35, alpha = alpha_pt, size = pt_size) +
    geom_smooth(method = "lm", se = FALSE, color = line_col,
                linetype = "dashed", linewidth = 0.9, alpha = alpha_pt) +
    geom_label(inherit.aes = FALSE, x = Inf, y = Inf, label = r2_label,
               hjust = 1.05, vjust = 1.15, size = lab_size,
               color = if (is_pop) "black" else "grey40",
               fill = "white", alpha = 0.85, label.size = 0,
               fontface = if (is_pop) "bold" else "plain") +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(expand = c(0, 0), breaks = x_breaks,
                       labels = scales::label_number(accuracy = 0.01)) +
    theme_scatter_facets(base_size = base) +
    labs(title = if (is.null(panel_title)) as.character(ct) else panel_title,
         x = NULL, y = NULL) +
    theme(plot.title = element_text(face = "plain", size = title_size,
                                    hjust = 0.5, color = "black"))
}

# ------------------------------------------------------------
# Full grid: nine cell types x four subtypes, one file per design
# ------------------------------------------------------------
make_full <- function(d, design_label, out_base) {
  blocks <- lapply(levels(d$subtype), function(st) {
    dst <- d %>% filter(subtype == st)
    cts <- levels(dst$cell_type)
    if (is.null(cts)) cts <- sort(unique(as.character(dst$cell_type)))
    cts <- cts[cts %in% unique(as.character(dst$cell_type))]

    panels <- lapply(cts, function(ct)
      one_scatter(dst %>% filter(cell_type == ct), ct))

    wrap_plots(panels, ncol = 3) +
      plot_annotation(title = st,
        theme = theme(plot.title = element_text(size = 24, face = "plain",
                                                hjust = 0.5),
                      plot.margin = margin(10, 10, 10, 10)))
  })
  names(blocks) <- levels(d$subtype)

  p <- wrap_plots(list(blocks[["IMR"]], blocks[["DIF"]],
                       blocks[["PRO"]], blocks[["MES"]]), ncol = 2) +
    plot_layout(heights = c(1, 1), widths = c(1, 1))

  message("[SAVE] ", out_base, ".png  (", design_label, ")")
}

if (!is.null(emp)) make_full(emp, "Empirical composition",
                             paste0(out_prefix, "_empirical_full"))
if (!is.null(uni)) make_full(uni, "Uniform composition",
                             paste0(out_prefix, "_uniform_full"))

# ------------------------------------------------------------
# Focal cell type: four subtypes across, the two designs stacked
# ------------------------------------------------------------
make_row <- function(d, design_label) {
  dd <- d %>% filter(as.character(cell_type) == focal)
  if (!nrow(dd)) stop(design_label, ": no rows for '", focal, "'")

  panels <- lapply(levels(dd$subtype), function(st)
    one_scatter(dd %>% filter(subtype == st), focal, panel_title = st,
                title_size = 18, pt_size = 2.0, lab_size = 5.2, base = 22))

  wrap_plots(panels, nrow = 1) +
    plot_annotation(title = design_label,
      theme = theme(plot.title = element_text(size = 22, face = "plain",
                                              hjust = 0, colour = "grey20"),
                    plot.margin = margin(6, 10, 6, 10)))
}

rows <- list()
if (!is.null(emp)) rows[["E"]] <- make_row(emp, "Empirical composition")
if (!is.null(uni)) rows[["F"]] <- make_row(uni, "Uniform composition")

if (length(rows)) {
  g  <- if (length(rows) == 2) wrap_plots(rows, ncol = 1) else rows[[1]]
  hh <- if (length(rows) == 2) 5.8 else 3.2
  base2 <- paste0(out_prefix, "_", gsub(" ", "-", tolower(focal)), "_2row")
  ggsave(paste0(base2, ".png"), g, width = 10.5, height = hh,
         units = "in", dpi = 300)
  message("[SAVE] ", base2, ".png  (", focal, ", designs stacked)")
}