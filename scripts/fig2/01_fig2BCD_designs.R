#!/usr/bin/env Rscript
# ============================================================
# Figure 2B, 2C and 2D: composition set by design
#
# Draws three panels from two simulation designs. In both, tumors are
# pseudobulk mixtures built from annotated single cells
# (Vazquez-Garcia et al., GSE180661), so composition is set rather than
# inferred, and each mixture is assigned a subtype with consensusOV.
#
#   titration    one compartment stepped from 0 to 1 in 20 steps while the
#                ratios among the other eight are held at the median
#                primary tumor, 30 replicate mixtures per step
#   specificity  composition held fixed while the patient supplying the
#                epithelial compartment varies (24 patients with at least
#                1,500 epithelial cells), run at three epithelial fractions:
#                the 25th percentile, median and 75th percentile of the
#                primary cohorts (0.633, 0.712, 0.783)
#
# Panels:
#
#   Fig2B  titration of fibroblast, monocyte and epithelial cell over the
#          full 0 to 1 range, with the range primary tumors occupy shaded
#          (zero to the 99th percentile of that compartment across the
#          2,161 primary profiles)
#   Fig2C  the same curves restricted to that range
#   Fig2D  subtype probability per donor at fixed composition, one row per
#          epithelial fraction, shaded for donors whose call is the same at
#          all three fractions with a margin of at least 0.5
#
# B and C are written as one stacked image so their axes cannot drift
# apart; they are split when the figure is assembled. All nine titrated
# compartments are drawn in Fig. S5 by plot_SuppFig5_titration_all.R.
#
# Outputs, named here for --out_prefix results/Fig2_designs/Fig2:
#
#   Fig2BC.png                B above C, PNG at 300 dpi
#   Fig2D.png                 panel D, PNG at 300 dpi
#   Fig2BC_values.tsv         per compartment, step and subtype: mean
#                             probability and interquartile range
#   Fig2BC_crossovers.tsv     where the highest-probability subtype changes,
#                             against the observed maximum of that
#                             compartment in primary tumors
#   Fig2D_values.tsv          per epithelial fraction, donor and subtype:
#                             mean probability and 95% CI
#   Fig2D_stable_donors.tsv   the donors shaded in panel D
#   Fig2_design_spans.tsv     min, max and span of mean probability per
#                             design and subtype
#
# The console log prints the crossover positions and the shaded donors
# reported in the Results text for Figure 2.
#
# Usage, from the repository root (normally run through 99_run_Fig2.R):
#
#   Rscript scripts/fig2/01_fig2BCD_designs.R \
#     --titration_merged   results/simulation/subtypes_titration_all.csv \
#     --specificity_merged results/simulation/subtypes_specificity_q25.csv,results/simulation/subtypes_specificity_q50.csv,results/simulation/subtypes_specificity_q75.csv \
#     --specificity_labels "25th pct malignant,Median malignant,75th pct malignant" \
#     --focal              Fibroblast,Myeloid.cell,Ovarian.cancer.cell \
#     --limits_from        data_local/deconvolution/merged/merged_ALL.csv \
#     --out_prefix         results/Fig2_designs/Fig2
#
# Optional:
#   --limit_q              quantile of primary tumors that ends the shaded
#                          range (default 0.99)
#   --confident_threshold  minimum call margin for a donor to be shaded in
#                          panel D (default 0.5)
#
# Input format. Each subtype table is self-contained: one row per mixture
# per compartment per subtype, carrying the mixture id, what was varied to
# build it (focal_cell_type and step_value for the titration, donor for the
# specificity runs), the consensusOV subtype and its probability.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite
  library(dplyr)
  library(ggplot2)
  library(patchwork)    # stacks B above C
  library(scales)       # label_number for axis labels
})

# ------------------------------------------------------------
# 0. Shared helpers
#
# plot_helpers.R holds the subtype palette (subtype_colors,
# subtype_levels, scale_fill_subtype), theme_scatter_facets(), and
# apply_hgsc_factors(), which harmonizes subtype and cell type names and
# sets their factor order. It may sit beside this script or one level up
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

# plot_helpers.R has a fill scale for subtypes but no color scale, which
# the titration lines need.
scale_color_subtype <- function(...) {
  scale_color_manual(values = subtype_colors, breaks = subtype_levels,
                     drop = FALSE, ...)
}

# ------------------------------------------------------------
# 1. Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

# Value following --<name>, or the default if the flag is absent.
opt <- function(name, default = NULL) {
  i <- which(args == paste0("--", name))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else default
}

tit_merged  <- opt("titration_merged")
spec_merged <- opt("specificity_merged")   # comma-separated, one per fraction
spec_labels <- opt("specificity_labels")   # comma-separated, same order
focal_want  <- opt("focal")                # comma-separated reference labels
limits_from <- opt("limits_from")          # primary-tumor proportions
limit_q     <- as.numeric(opt("limit_q", 0.99))
conf_thresh <- as.numeric(opt("confident_threshold", 0.5))
out_prefix  <- opt("out_prefix", "Fig2")

if (is.null(tit_merged) || is.null(spec_merged) || is.null(limits_from))
  stop("--titration_merged, --specificity_merged and --limits_from are ",
       "all required.")
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Constants
# ------------------------------------------------------------

# One grey for every line, outline and piece of text, so the subtype
# colors are the only saturated thing in the panels.
INK <- "grey30"

# Shading for the observed range (B) and the stable donors (D), the same
# as in Fig. 1D and 2E.
SHADE_FILL  <- "grey50"
SHADE_ALPHA <- 0.12

# focal_cell_type carries the single-cell reference's own labels, which
# apply_hgsc_factors() does not touch. These are the names used in the
# paper.
FOCAL_DISPLAY <- c(
  "Fibroblast"          = "Fibroblast",
  "Myeloid.cell"        = "Monocyte",
  "Ovarian.cancer.cell" = "Epithelial cell",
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

# Reference label -> column in the primary-tumor proportions file.
SC_TO_BULK <- c(
  "Ovarian.cancer.cell" = "malignant",
  "Fibroblast"          = "fibroblast",
  "T.cell"              = "T cell",
  "Endothelial.cell"    = "endothelial cell",
  "Plasma.cell"         = "plasma cell",
  "B.cell"              = "B cell",
  "Dendritic.cell"      = "dendritic cell",
  "Mast.cell"           = "mast cell",
  "Myeloid.cell"        = "monocyte"
)

# ------------------------------------------------------------
# 3. Theme
#
# Built on theme_scatter_facets() from plot_helpers.R. Axis titles are
# blank because they are added when the figure is assembled.
# ------------------------------------------------------------
base_theme <- function() {
  theme_scatter_facets(base_size = 30) +
    theme(
      legend.position = "none",
      axis.text  = element_text(size = 24, colour = INK),
      axis.title = element_blank(),
      axis.line  = element_line(linewidth = 0.6, colour = INK),
      axis.ticks = element_line(linewidth = 0.6, colour = INK),
      panel.border = element_rect(fill = NA, colour = INK, linewidth = 0.6),
      plot.title = element_text(size = 27, hjust = 0.5, face = "plain",
                                colour = INK)
    )
}

# ------------------------------------------------------------
# 4. Load the designs
# ------------------------------------------------------------
load_design <- function(path, label, extra_cols) {
  if (!file.exists(path)) stop("Not found: ", path)
  m <- as.data.frame(fread(path))

  miss <- setdiff(c("id", "subtype", "values_ov", "cell_type", extra_cols),
                  names(m))
  if (length(miss))
    stop(label, " is missing: ", paste(miss, collapse = ", "),
         ". Rebuild it with the current run_consensusov.R, which carries ",
         "the design metadata into the output.")

  message("[", label, "] ", length(unique(m$id)), " pseudobulks")

  m %>%
    mutate(values_ov = suppressWarnings(as.numeric(values_ov))) %>%
    filter(is.finite(values_ov)) %>%
    apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
    filter(!is.na(subtype))
}

tit <- load_design(tit_merged, "titration",
                   c("focal_cell_type", "step_value"))

# The specificity runs, one per epithelial fraction, stacked into one
# table with spec_set naming the run. Its labels become the row titles of
# panel D.
spec_files <- trimws(strsplit(spec_merged, ",")[[1]])
spec_sets  <- if (!is.null(spec_labels)) trimws(strsplit(spec_labels, ",")[[1]]) else
  sub("\\.csv$", "", basename(spec_files))
if (length(spec_sets) != length(spec_files))
  stop("--specificity_labels must name every --specificity_merged file.")

spec <- bind_rows(lapply(seq_along(spec_files), function(i) {
  d <- load_design(spec_files[i], paste0("specificity: ", spec_sets[i]),
                   "donor")
  d$spec_set <- spec_sets[i]
  d
}))
spec$spec_set <- factor(spec$spec_set, levels = spec_sets)

# ------------------------------------------------------------
# 5. Range primary tumors occupy
#
# Zero to the limit_q quantile of each compartment across the primary
# tumors. It is the shaded band in panel B and the x range of panel C, so
# the two agree by construction.
# ------------------------------------------------------------
if (!file.exists(limits_from)) stop("Not found: ", limits_from)
mm <- as.data.frame(fread(limits_from))
obs_limits <- sapply(names(SC_TO_BULK), function(sc) {
  col <- SC_TO_BULK[[sc]]
  if (col %in% names(mm)) unname(quantile(mm[[col]], limit_q, na.rm = TRUE))
  else NA_real_
})
message("[LIMITS] observed range, 0 to quantile ", limit_q, ":")
for (k in names(obs_limits))
  if (is.finite(obs_limits[[k]]))
    message(sprintf("   %-22s %.3f", display_focal(k), obs_limits[[k]]))

# ------------------------------------------------------------
# 6. Titration: mean subtype probability per step
#
# step_value is the requested fraction of the focal compartment. Every
# compartment is floored at 0.002 upstream and renormalized, so the
# realized fraction differs slightly at the ends; the requested value is
# what is plotted and reported.
# ------------------------------------------------------------
focals <- unique(tit$focal_cell_type)
if (!is.null(focal_want)) {
  want <- trimws(strsplit(focal_want, ",")[[1]])
  unknown <- setdiff(want, focals)
  if (length(unknown))
    stop("--focal not in this run: ", paste(unknown, collapse = ", "),
         "\nAvailable: ", paste(focals, collapse = ", "))
  focals <- want
}
message("[titration] focal compartments: ",
        paste(display_focal(focals), collapse = ", "))

# The table repeats each probability once per compartment, so distinct()
# keeps one row per mixture and subtype before summarizing. The ribbon is
# the interquartile range across the 30 replicates: composition is fixed
# within a step, so the standard error of the mean is near zero and a CI
# ribbon would be invisible.
tit_agg <- tit %>%
  filter(focal_cell_type %in% focals) %>%
  distinct(id, subtype, .keep_all = TRUE) %>%
  group_by(focal_cell_type, subtype, step_value) %>%
  summarise(n    = n(),
            mean = mean(values_ov),
            lo   = quantile(values_ov, 0.25),
            hi   = quantile(values_ov, 0.75),
            .groups = "drop") %>%
  mutate(focal_label = factor(display_focal(focal_cell_type),
                              levels = display_focal(focals)))

message("[titration] ", length(unique(tit_agg$step_value)), " steps, ",
        "median n per step per subtype = ", median(tit_agg$n))
fwrite(tit_agg, paste0(out_prefix, "BC_values.tsv"), sep = "\t")

# Crossovers: the step at which the subtype with the highest mean
# probability changes. Adjacent steps are 0.053 apart, so a crossover is
# located to within one step.
crossovers <- bind_rows(lapply(focals, function(fc) {
  top <- tit_agg %>%
    filter(focal_cell_type == fc) %>%
    group_by(step_value) %>%
    slice_max(mean, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    arrange(step_value)
  tops <- as.character(top$subtype)
  sw <- which(tops[-1] != tops[-length(tops)])
  if (!length(sw)) return(NULL)
  data.frame(focal_cell_type = fc,
             cell_type = display_focal(fc),
             switch    = paste(tops[sw], "->", tops[sw + 1]),
             crossover = top$step_value[sw + 1],
             stringsAsFactors = FALSE)
}))

if (nrow(crossovers)) {
  crossovers$observed_max <- unname(obs_limits[crossovers$focal_cell_type])
  crossovers$within_range <- ifelse(crossovers$crossover <= crossovers$observed_max,
                                    "yes", "no")

  cat("\n=== CROSSOVER POINTS ===\n")
  cat("  proportion at which the highest-probability subtype changes;\n")
  cat("  observed_max is the", format(100 * limit_q),
      "th percentile of that compartment in primary tumors\n\n")
  print(crossovers %>%
          transmute(cell_type, switch, crossover = round(crossover, 3),
                    observed_max = round(observed_max, 3), within_range),
        row.names = FALSE, right = FALSE)
  fwrite(crossovers, paste0(out_prefix, "BC_crossovers.tsv"), sep = "\t")
} else {
  cat("\n=== CROSSOVER POINTS ===\n  none: the top subtype never changes\n")
}

# ============================================================
# Panels B and C: titration curves
# ============================================================

# Shaded band per compartment for panel B.
band <- data.frame(
  focal_cell_type = focals,
  focal_label = factor(display_focal(focals), levels = display_focal(focals)),
  xmin = 0,
  xmax = unname(obs_limits[focals]))
band <- band[is.finite(band$xmax), , drop = FALSE]

# One row of titration panels, one facet per compartment. bandf is the
# shading to draw, or NULL for none.
make_tit_panel <- function(dat, bandf) {
  p <- ggplot(dat, aes(step_value, mean, colour = subtype, fill = subtype))
  if (!is.null(bandf) && nrow(bandf))
    p <- p + geom_rect(data = bandf, inherit.aes = FALSE,
                       aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1),
                       fill = SHADE_FILL, alpha = SHADE_ALPHA)
  p +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.22, colour = NA) +
    geom_line(linewidth = 1.0) +
    geom_point(size = 1.5, shape = 16) +
    scale_color_subtype() + scale_fill_subtype() +
    # Three x ticks per facet, 0, the midpoint and a round top value, so
    # the last label sits at the panel border.
    scale_x_continuous(
      labels = label_number(accuracy = 0.01),
      breaks = function(lims) {
        hi <- max(lims, na.rm = TRUE)
        if (!is.finite(hi) || hi <= 0) return(c(0, 0.5, 1))
        top <- if (hi > 0.9) 1.0 else
               if (hi > 0.4) signif(hi, 1) else
               ceiling(hi * 20) / 20
        c(0, top / 2, top)
      },
      expand = expansion(mult = c(0.035, 0.035))) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1),
                       labels = label_number(accuracy = 0.01),
                       limits = c(0, 1), expand = c(0, 0)) +
    coord_cartesian(ylim = c(0, 1)) +
    # scales = "free" gives every facet its own axes, so each draws its
    # 0.00 to 1.00 labels; the y limits are pinned above, so they do not
    # drift.
    facet_wrap(~ focal_label, scales = "free", ncol = length(focals)) +
    base_theme() +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(size = 27, colour = INK,
                                margin = margin(2, 4, 10, 4)),
      axis.text.y = element_text(size = 24, colour = INK),
      panel.spacing.x = unit(2.6, "lines"),
      panel.spacing.y = unit(2.2, "lines"),
      plot.margin = margin(12, 22, 12, 16),
      # square facets regardless of the saved image size
      aspect.ratio = 1
    ) +
    labs(x = NULL, y = NULL)
}

# B: full range, observed window shaded.
p_B <- make_tit_panel(tit_agg, band)

# C: the same curves, restricted to steps inside the observed window.
zoom_dat <- tit_agg %>%
  left_join(band[, c("focal_cell_type", "xmax")], by = "focal_cell_type") %>%
  filter(is.finite(xmax), step_value <= xmax)
p_C <- make_tit_panel(zoom_dat, NULL)

ggsave(paste0(out_prefix, "BC.png"), (p_B / p_C) + plot_layout(heights = c(1, 1)),
       width = 4.8 * length(focals), height = 8.4, units = "in", dpi = 300)
message("[SAVE] ", out_prefix, "BC.png")

# ============================================================
# Panel D: epithelial donor varied at fixed composition
# ============================================================

# Mean probability per fraction, donor and subtype, with a normal 95% CI
# across replicates.
spec_agg <- spec %>%
  distinct(spec_set, id, subtype, .keep_all = TRUE) %>%
  group_by(spec_set, subtype, donor) %>%
  summarise(n = n(), mean = mean(values_ov),
            se = sd(values_ov) / sqrt(n()), .groups = "drop") %>%
  mutate(lo = pmax(0, mean - 1.96 * se),
         hi = pmin(1, mean + 1.96 * se))

message("[specificity] ", length(unique(spec_agg$donor)), " donors, ",
        "median n per donor per subtype = ", median(spec_agg$n))

# Donor order: by highest subtype probability in the first run (25th
# percentile fraction), held across all rows so a donor's position can be
# compared between fractions.
ord <- spec_agg %>%
  filter(spec_set == levels(spec_agg$spec_set)[1]) %>%
  group_by(donor) %>%
  summarise(m = max(mean), .groups = "drop") %>%
  arrange(desc(m)) %>%
  pull(donor)
ord <- c(ord, setdiff(unique(spec_agg$donor), ord))
spec_agg$donor <- factor(spec_agg$donor, levels = ord)
fwrite(spec_agg, paste0(out_prefix, "D_values.tsv"), sep = "\t")

# Stable donors: the same top subtype at every fraction, with a margin
# over the runner-up of at least conf_thresh at each.
calls <- spec_agg %>%
  group_by(spec_set, donor) %>%
  summarise(top = as.character(subtype)[which.max(mean)],
            margin = max(mean) - sort(mean, decreasing = TRUE)[2],
            .groups = "drop")

n_sets <- nlevels(spec_agg$spec_set)
stable <- calls %>%
  group_by(donor) %>%
  summarise(n_seen = n(), same_call = n_distinct(top) == 1,
            call = first(top), min_margin = min(margin), .groups = "drop") %>%
  filter(n_seen == n_sets, same_call, min_margin >= conf_thresh) %>%
  arrange(desc(min_margin))

cat("\n=== DONORS WITH THE SAME CALL AT EVERY EPITHELIAL FRACTION ===\n")
cat(sprintf("  same top subtype at all %d fractions, margin >= %.2f\n\n",
            n_sets, conf_thresh))
if (nrow(stable)) {
  print(as.data.frame(stable %>%
          transmute(donor, call, min_margin = round(min_margin, 3))),
        row.names = FALSE)
} else cat("  none\n")
cat(sprintf("\n  %d of %d donors\n\n", nrow(stable), nlevels(spec_agg$donor)))
fwrite(stable, paste0(out_prefix, "D_stable_donors.tsv"), sep = "\t")

# Shading for the stable donors. They usually sit together at the left,
# since donors are ordered by top probability; then one band is drawn. If
# an unstable donor falls between them, each stable donor is shaded on its
# own so no unstable donor is marked.
pos <- sort(match(stable$donor, levels(spec_agg$donor)))
shade <- NULL
if (length(pos)) {
  if (identical(pos, seq_along(pos))) {
    shade <- data.frame(xmin = 0.4, xmax = max(pos) + 0.5)
  } else {
    message("[specificity] stable donors are not contiguous; shading each.")
    shade <- data.frame(xmin = pos - 0.5, xmax = pos + 0.5)
  }
}

# The discrete x scale is declared first so the numeric positions of the
# shading are read as donor positions; otherwise the shading, drawn
# first, would make x continuous and the donors would not fit on it.
p_D <- ggplot(spec_agg, aes(donor, mean, colour = subtype, fill = subtype)) +
  scale_x_discrete()
if (!is.null(shade))
  p_D <- p_D + annotate("rect", xmin = shade$xmin, xmax = shade$xmax,
                        ymin = 0, ymax = 1,
                        fill = SHADE_FILL, alpha = SHADE_ALPHA)
p_D <- p_D +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, linewidth = 0.55) +
  geom_point(size = 3.0, shape = 21, stroke = 0.45, colour = INK) +
  scale_color_subtype() + scale_fill_subtype() +
  coord_cartesian(ylim = c(0, 1)) +
  scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0)) +
  # one row per epithelial fraction, titled by --specificity_labels
  facet_wrap(~ spec_set, ncol = 1, scales = "fixed") +
  base_theme() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                   size = 17, colour = INK),
        axis.text.y = element_text(size = 22, colour = INK),
        strip.background = element_blank(),
        strip.text = element_text(size = 22, colour = INK,
                                  margin = margin(2, 4, 8, 4)),
        panel.spacing.y = unit(2.0, "lines")) +
  labs(x = NULL, y = NULL)

# Height scales with the number of rows.
ggsave(paste0(out_prefix, "D.png"), p_D,
       width = 7.4, height = 4.6 * n_sets, units = "in", dpi = 300)
message("[SAVE] ", out_prefix, "D.png")

# ------------------------------------------------------------
# Probability span per design (no panel)
#
# How far each subtype's mean probability travels in each design: across
# titration steps for a compartment, or across donors at one fraction.
# ------------------------------------------------------------
span_tab <- bind_rows(
  tit_agg %>%
    group_by(design = paste0("titration: ", display_focal(focal_cell_type)),
             subtype) %>%
    summarise(min_prob = min(mean), max_prob = max(mean), .groups = "drop"),
  spec_agg %>%
    group_by(design = paste0("donor: ", spec_set), subtype) %>%
    summarise(min_prob = min(mean), max_prob = max(mean), .groups = "drop")
) %>%
  mutate(span = max_prob - min_prob) %>%
  mutate(across(c(min_prob, max_prob, span), ~ round(.x, 3)))

cat("\n=== PROBABILITY RANGE SPANNED BY EACH DESIGN ===\n")
print(as.data.frame(span_tab), row.names = FALSE)
fwrite(span_tab, paste0(out_prefix, "_design_spans.tsv"), sep = "\t")