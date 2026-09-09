#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 9: every compartment against every subtype in the
# primary tumors
#
# One idea: Figure 3B and 3C show three compartment and subtype pairings
# in primary tumors, and this shows all thirty-six, so the selection is
# checkable. The inferred-composition counterpart of Fig. S2.
#
# Two grids in the grammar of Fig. S2 and S7: nine compartments against
# four subtype probabilities, R2 annotated, panels clearing the threshold
# in the compartment colour and the rest faded.
#
#   A  all cohorts pooled
#   B  Schildkraut alone, the cohort carrying the survival analysis and
#      the expanded-reference comparison in Fig. S10
#
# Fig. 3E and 3F show the pooled and Schildkraut versions of the epithelial
# cell column; these are the other thirty-three pairings.
#
# Composition here is inferred rather than counted or set, and the
# proportions and the subtype probabilities come from one expression
# matrix, so the magnitudes are expected to exceed those in Fig. S2.
#
# Usage:
#   Rscript plot_SuppFig9_primary_grid.R \
#     --merged     data_local/merged/merged_ALL.csv \
#     --out_prefix results/SuppFig9 \
#     [--cohort SCHILDKRAUT] [--cohort_col dataset] \
#     [--r2_threshold 0.195]
#
# --cohort names the single cohort drawn in panel B; pass an empty string
# to draw panel A only.
#
# Inputs are wide: one row per tumor, with a subtype column, the four
# subtype probability columns, and one column per compartment.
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
.helpers <- c(file.path(get_script_dir(), "plot_helpers.R"),
              file.path(dirname(get_script_dir()), "plot_helpers.R"))
.hit <- .helpers[file.exists(.helpers)]
if (!length(.hit))
  stop("plot_helpers.R not found in ",
       paste(unique(dirname(.helpers)), collapse = " or "))
source(.hit[1])

INK <- "grey20"

FOCAL_DISPLAY <- c(
  "Fibroblast"          = "Fibroblast",
  "Myeloid.cell"        = "Monocyte",
  "Ovarian.cancer.cell" = "Epithelial cell",
  "Malignant cell"      = "Epithelial cell",
  "Monocytes"           = "Monocyte",
  "T.cell"              = "T cell",
  "B.cell"              = "B cell",
  "Endothelial.cell"    = "Endothelial cell",
  "Plasma.cell"         = "Plasma cell",
  "Dendritic.cell"      = "Dendritic cell",
  "Mast.cell"           = "Mast cell"
)
display_focal <- function(x) {
  out <- unname(FOCAL_DISPLAY[as.character(x)])
  ifelse(is.na(out), as.character(x), out)
}

CT_ORDER <- c("Epithelial cell", "Fibroblast", "Endothelial cell",
              "Monocyte", "T cell", "B cell", "Plasma cell",
              "Dendritic cell", "Mast cell")

if (!is.null(celltype_colors) && "Malignant cell" %in% names(celltype_colors))
  celltype_colors[["Epithelial cell"]] <- celltype_colors[["Malignant cell"]]

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
merged_in   <- opt("merged")
cohort_pick <- opt("cohort", "SCHILDKRAUT")
cohort_col  <- opt("cohort_col", "dataset")
out_prefix <- opt("out_prefix", "SuppFig9")
r2_thresh  <- as.numeric(opt("r2_threshold", 0.195))

if (is.null(merged_in)) stop("--merged is required")
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# column name in the merged file -> the name used in the paper
BULK_DISPLAY <- c(
  "malignant"        = "Epithelial cell",
  "fibroblast"       = "Fibroblast",
  "monocyte"         = "Monocyte",
  "T cell"           = "T cell",
  "endothelial cell" = "Endothelial cell",
  "B cell"           = "B cell",
  "plasma cell"      = "Plasma cell",
  "dendritic cell"   = "Dendritic cell",
  "mast cell"        = "Mast cell"
)
SUB_COLS <- c("IMR", "DIF", "PRO", "MES")

base_theme <- function(base = 22) {
  theme_classic(base_size = base) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text  = element_text(size = base * 1.05, colour = INK,
                                 margin = margin(2, 4, 8, 4)),
      axis.text   = element_text(size = base * 0.95, colour = INK),
      axis.title  = element_blank(),
      axis.line   = element_line(linewidth = 0.6, colour = INK),
      axis.ticks  = element_line(linewidth = 0.6, colour = INK),
      axis.ticks.length = unit(2.5, "pt"),
      panel.border = element_rect(fill = NA, colour = INK, linewidth = 0.6),
      panel.spacing = unit(1.6, "lines"),
      plot.title  = element_text(size = base * 1.1, hjust = 0.5,
                                 face = "plain", colour = INK),
      plot.margin = margin(10, 14, 10, 12)
    )
}

save_all <- function(p, base, w, h) {
  ggsave(paste0(base, ".pdf"),  p, width = w, height = h,
         units = "in", useDingbats = FALSE)
  ggsave(paste0(base, ".png"),  p, width = w, height = h,
         units = "in", dpi = 300)
  ggsave(paste0(base, ".tiff"), p, width = w, height = h,
         units = "in", dpi = 600, compression = "lzw")
  message("[SAVE] ", base, ".pdf / .png / .tiff")
}

build_grid <- function(m, label, tag) {
  ct_cols <- intersect(names(BULK_DISPLAY), names(m))
  if (!length(ct_cols))
    stop(label, ": no compartment columns. Have: ",
         paste(names(m), collapse = ", "))
  have_sub <- intersect(SUB_COLS, names(m))
  if (length(have_sub) < 4)
    stop(label, ": needs the four subtype probability columns, found ",
         paste(have_sub, collapse = ", "))

  message("[", label, "] ", nrow(m), " tumors, ", length(ct_cols),
          " compartments")

  # one row per tumor, compartment and subtype
  long <- m %>%
    mutate(.row = row_number()) %>%
    select(.row, all_of(ct_cols), all_of(SUB_COLS)) %>%
    pivot_longer(all_of(ct_cols), names_to = "col",
                 values_to = "proportion") %>%
    pivot_longer(all_of(SUB_COLS), names_to = "subtype", values_to = "prob") %>%
    mutate(ct = factor(unname(BULK_DISPLAY[col]), levels = CT_ORDER),
           subtype = factor(subtype, levels = subtype_levels)) %>%
    filter(is.finite(proportion), is.finite(prob), !is.na(ct))

  stats <- long %>% group_by(ct, subtype) %>%
    summarise(n = n(),
              r2 = summary(lm(prob ~ proportion))$r.squared,
              slope = coef(lm(prob ~ proportion))[2],
              rho = suppressWarnings(cor(proportion, prob,
                                         method = "spearman")),
              p = summary(lm(prob ~ proportion))$coefficients[2, 4],
              .groups = "drop") %>%
    mutate(p_adj = p.adjust(p, method = "BH"),
           lab = sprintf("R\u00B2 = %.3f", r2),
           pass = r2 > r2_thresh)

  cat("\n=== ", toupper(label), " ===\n", sep = "")
  print(as.data.frame(stats %>% arrange(desc(r2)) %>%
          transmute(compartment = ct, subtype, n, r2 = round(r2, 3),
                    rho = round(rho, 3), p_adj = signif(p_adj, 3))),
        row.names = FALSE)
  fwrite(stats, paste0(out_prefix, tag, "_stats.tsv"), sep = "\t")

# ------------------------------------------------------------
# The grid, built panel by panel
#
# facet_grid cannot give each panel its own x limit and its own R2
# styling at once, so each of the 36 panels is a plot and they are
# assembled with patchwork, exactly as the Figure 2F and 2G grid is
# built. That also keeps the three-tick x axis scaled to each
# compartment's own range.
# ------------------------------------------------------------
round_up <- function(x, step) ceiling(x / step) * step
# Two labelled ticks per panel, the midpoint and the top. Zero is dropped:
# with nine columns the 0.00 labels collide with the panel to their left,
# and the panel border already marks the origin.
three_ticks <- function(xmax_raw) {
  if (!is.finite(xmax_raw) || xmax_raw <= 0) xmax <- 1
  else if (xmax_raw <= 0.1) xmax <- round_up(xmax_raw, 0.02)
  else xmax <- round_up(xmax_raw, 0.05)
  c(xmax / 2, xmax)
}

one_panel <- function(ct, st, show_y) {
  d <- long %>% filter(ct == !!ct, subtype == !!st)
  srow <- stats %>% filter(ct == !!ct, subtype == !!st)

  x_breaks <- three_ticks(suppressWarnings(max(d$proportion, na.rm = TRUE)))
  xmax <- max(x_breaks)   # panel still spans 0 to xmax; only the label is gone

  is_pop  <- isTRUE(srow$pass[1])
  # Fig. S2 draws 39 points per panel; these are 1,900, so the weights come
  # from Fig. 2F and 2G instead: small translucent points whose density
  # carries the shape, with a grey outline and fit line where the panel is
  # faded
  outline <- if (is_pop) "black" else "grey60"
  line_col <- if (is_pop) "black" else "grey60"
  alpha_pt <- if (is_pop) 0.75 else 0.35

  fill_col <- celltype_colors[[as.character(ct)]]
  if (is.null(fill_col) || is.na(fill_col)) fill_col <- "grey60"
  # panels clearing the threshold get a darker version of the compartment
  # colour and larger points, so the ones the text calls out are legible
  # from across the page rather than only on inspection
  darken <- function(hex, f = 0.78) {
    v <- col2rgb(hex)[, 1] * f
    rgb(v[1], v[2], v[3], maxColorValue = 255)
  }
  if (is_pop) fill_col <- darken(fill_col)
  pt_size <- if (is_pop) 7.6 else 5.8

  ggplot(d, aes(proportion, prob)) +
    geom_point(fill = fill_col, shape = 21, colour = outline,
               stroke = 0.7, alpha = alpha_pt, size = pt_size) +
    geom_smooth(method = "lm", se = FALSE, colour = line_col,
                linetype = "dashed", linewidth = 1.6) +
    geom_label(inherit.aes = FALSE, x = Inf, y = Inf,
               label = srow$lab[1], hjust = 1.05, vjust = 1.15, size = 10.5,
               colour = if (is_pop) INK else "grey40",
               fill = "white", alpha = 0.85, label.size = 0,
               fontface = if (is_pop) "bold" else "plain") +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(expand = c(0, 0), breaks = x_breaks,
                       labels = label_number(accuracy = 0.01)) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1),
                       labels = label_number(accuracy = 0.01)) +
    theme_scatter_facets(base_size = 20) +
    # compartment titles are added by hand on the assembled figure
    labs(x = NULL, y = NULL) +
    theme(panel.border = element_rect(fill = NA, colour = "black",
                                      linewidth = 1),
          axis.line = element_line(linewidth = 1, colour = "black"),
          axis.ticks = element_line(linewidth = 1.2, colour = "black"),
          axis.text.y = if (show_y) element_text(size = 31, colour = INK)
                        else element_blank(),
          axis.ticks.y = if (show_y) element_line(linewidth = 1.2,
                                                  colour = "black")
                         else element_blank(),
          axis.text.x = element_text(size = 31, colour = INK),
          # space between panels comes from the per-plot margin, since
          # patchwork lays these out as separate plots rather than facets
          plot.margin = margin(16, 34, 16, 26))
}

# four rows, one per subtype, nine columns, one per compartment
panels <- list()
for (i in seq_along(subtype_levels)) {
  st <- subtype_levels[i]
  for (j in seq_along(CT_ORDER)) {
    panels[[length(panels) + 1]] <-
      one_panel(CT_ORDER[j], st, show_y = (j == 1))
  }
}

pA <- wrap_plots(panels, nrow = length(subtype_levels),
                 ncol = length(CT_ORDER))


  pA
}

if (!file.exists(merged_in)) stop("Not found: ", merged_in)
full <- as.data.frame(fread(merged_in))

save_all(build_grid(full, "All cohorts", "A_all"),
         paste0(out_prefix, "A_all"), 40.0, 19.0)

if (!is.null(cohort_pick) && nzchar(cohort_pick)) {
  if (!(cohort_col %in% names(full)))
    stop("No '", cohort_col, "' column, so panel B cannot be subset.")
  one <- full[toupper(as.character(full[[cohort_col]])) ==
              toupper(cohort_pick), ]
  if (!nrow(one))
    stop("No tumors with ", cohort_col, " == ", cohort_pick, ". Values: ",
         paste(unique(full[[cohort_col]]), collapse = ", "))
  save_all(build_grid(one, cohort_pick, "B_cohort"),
           paste0(out_prefix, "B_", tolower(cohort_pick)), 40.0, 19.0)
}