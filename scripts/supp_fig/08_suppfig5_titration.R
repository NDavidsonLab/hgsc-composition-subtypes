#!/usr/bin/env Rscript
# ============================================================
# 08  Supplementary Figure 5: all nine compartments, titrated, and the
#     result's stability to the simulation's inputs
#
# Figure 2 shows three compartments titrated; this shows all nine, so the
# choice is checkable, and then shows that where the call changes does
# not depend on the background tumour content, the single-cell reference
# or the number of mixtures.
#
# Panels:
#   A  one panel per compartment: that compartment stepped across its
#      range with the epithelial fraction and the ratios among the rest
#      held fixed, the four consensusOV probabilities plotted, and the
#      window primary tumours occupy shaded as in Fig. 2B. Beneath each,
#      a strip coloured by the highest-probability subtype at each step,
#      one row per run: the base titration, the same titration at the
#      25th, 50th and 75th percentile epithelial fraction, and the base
#      titration built from a second single-cell reference (GSE217517).
#      The curves show the probabilities moving; the strips show the call
#      changing, and whether it changes at the same place in every run.
#   B  variance explained against the number of mixtures, subsampled from
#      the empirical design, drawn as the deviation from the full-set
#      value. A spread that collapses is the saturation claim.
#
# The crossover tables printed to the console give, per compartment, the
# proportion at which the top subtype changes, whether that falls inside
# the observed window, and how far it moves across runs. The base
# crossovers are the numbers Fig. 3B tests against primary tumours.
#
# Inputs:
#   results/simulation/subtypes_titration_all.csv       base titration
#   results/simulation/subtypes_<anchor>.csv            one per strip row
#   results/simulation/subtypes_empirical.csv           panel B
#   data_local/deconvolution/merged/merged_ALL.csv      observed window
#
# Anchor runs that do not exist are named and left out; the figure is
# drawn with the rows that do. Only the base titration is required.
#
# Outputs (results/supp_fig):
#   SuppFig5A.png  SuppFig5B.png
#   SuppFig5A_crossovers.tsv  SuppFig5A_values.tsv  SuppFig5A_argmax.tsv
#   SuppFig5A_anchor_spread.tsv  SuppFig5B_saturation.tsv
#
# Usage (from the repo root):
#   Rscript scripts/supp_fig/08_suppfig5_titration.R \
#     [--titration titration_all] \
#     [--anchors "titration_q25_all,titration_q50_all,titration_q75_all,titration_gse217517"] \
#     [--anchor_labels "25th pct,Median,75th pct,GSE217517"] \
#     [--empirical empirical] \
#     [--primary data_local/deconvolution/merged/merged_ALL.csv] [--limit_q 0.99] \
#     [--sub_sizes "100,250,500,1000,1500,1900"] [--sub_draws 20] \
#     [--out_dir results/supp_fig]
#
# --titration, --anchors and --empirical take design names, read from
# results/simulation/subtypes_<design>.csv. Pass --anchors none for
# single-row strips, --empirical none to skip panel B.
#
# Seed 302 fixes the subsampling in panel B.
# ============================================================

suppressPackageStartupMessages({
  library(tidyr)
  library(patchwork)
  library(grid)
})
.here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
source(file.path(.here, "00_helpers.R"))

tit_design    <- opt("titration", "titration_all")
anchor_arg    <- opt("anchors", "titration_q25_all,titration_q50_all,titration_q75_all,titration_gse217517")
anchor_lab_in <- opt("anchor_labels", "25th pct,Median,75th pct,GSE217517")
emp_design    <- opt("empirical", "empirical")
primary_f     <- opt("primary", PATHS$merged_all)
limit_q       <- as.numeric(opt("limit_q", 0.99))
sub_sizes     <- opt("sub_sizes", "100,250,500,1000,1500,1900")
sub_draws     <- as.integer(opt("sub_draws", 20))
out_dir       <- opt("out_dir", PATHS$out_dir)

BASE_LABEL  <- "Base"

# x axis of the strips: quarter ticks, with trailing zeros dropped
# ("0", "0.25", "0.5", "0.75", "1") so five labels fit under one panel
X_BREAKS <- c(0, 0.25, 0.5, 0.75, 1)
lab_x    <- label_number(accuracy = 0.01, drop0trailing = TRUE)
PANEL_ORDER <- c("Fibroblast", "Monocyte", "Epithelial cell",
                 "T cell", "Endothelial cell", "B cell",
                 "Plasma cell", "Dendritic cell", "Mast cell")

scale_color_subtype <- function(...)
  ggplot2::scale_color_manual(values = subtype_colors,
                              breaks = subtype_levels, drop = FALSE, ...)

base_theme <- function(base = 46) {
  theme_classic(base_size = base) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      axis.title  = element_blank(),
      axis.text   = element_text(size = base, colour = INK),
      axis.line   = element_line(linewidth = 1, colour = "black"),
      axis.ticks  = element_line(linewidth = 1, colour = "black"),
      axis.ticks.length = unit(3, "pt"),
      panel.border = element_rect(fill = NA, colour = "black", linewidth = 1),
      # titles at the axis-text size, so the longest ("Endothelial cell")
      # fits over its panel without clipping
      plot.title  = element_text(size = base, hjust = 0.5,
                                 face = "plain", colour = INK,
                                 margin = margin(0, 0, 2, 0)),
      plot.margin = margin(14, 26, 14, 22)
    )
}

# ------------------------------------------------------------
# Load a titration: one row per mixture per subtype, with the stepped
# compartment in the paper's vocabulary
# ------------------------------------------------------------
load_titration <- function(design, label) {
  load_subtypes(subtypes_path(design), label,
                need = c("id", "cell_type", "subtype", "values_ov",
                         "focal_cell_type", "step_value")) %>%
    distinct(id, subtype, .keep_all = TRUE) %>%
    mutate(focal = to_display(focal_cell_type),
           step_value = as.numeric(step_value)) %>%
    filter(!is.na(focal))
}

argmax_of <- function(a, run) {
  a %>% group_by(focal, step_value) %>%
    slice_max(mean, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    transmute(run = run, focal, step_value,
              call = factor(as.character(subtype), levels = subtype_levels))
}

d <- load_titration(tit_design, tit_design)

focals <- unique(d$focal)
message("[DATA] compartments titrated: ", paste(focals, collapse = ", "))
missing <- setdiff(PANEL_ORDER, focals)
if (length(missing))
  message("[NOTE] not in this run: ", paste(missing, collapse = ", "))

agg <- d %>%
  group_by(focal, subtype, step_value) %>%
  summarise(n = n(), mean = mean(values_ov),
            lo = quantile(values_ov, 0.25),
            hi = quantile(values_ov, 0.75), .groups = "drop")

# ------------------------------------------------------------
# Observed window: the given quantile of each compartment in the
# primary cohorts, so the band follows the cohort set
# ------------------------------------------------------------
obs <- NULL
if (file.exists(primary_f)) {
  mm <- as.data.frame(fread(primary_f))
  obs <- sapply(PANEL_ORDER, function(ct) {
    b <- BULK_COL[[ct]]
    if (b %in% names(mm)) unname(quantile(mm[[b]], limit_q, na.rm = TRUE))
    else NA_real_
  })
  message("[LIMITS] observed window at q = ", limit_q)
} else {
  message("[LIMITS] ", primary_f, " not found; no band drawn")
}

# ------------------------------------------------------------
# Crossovers in the base titration
# ------------------------------------------------------------
cx <- bind_rows(lapply(focals, function(fc) {
  top <- agg %>% filter(focal == fc) %>%
    group_by(step_value) %>% slice_max(mean, n = 1, with_ties = FALSE) %>%
    ungroup() %>% arrange(step_value)
  if (nrow(top) < 2) return(NULL)
  sw <- which(as.character(top$subtype)[-1] !=
              as.character(top$subtype)[-nrow(top)])
  if (!length(sw)) return(NULL)
  data.frame(compartment = fc,
             x = top$step_value[sw + 1],
             from = as.character(top$subtype)[sw],
             to   = as.character(top$subtype)[sw + 1])
}))

if (nrow(cx)) {
  cx$observed_max <- if (!is.null(obs)) unname(obs[cx$compartment]) else NA_real_
  cx$within_range <- ifelse(is.na(cx$observed_max), NA,
                            ifelse(cx$x <= cx$observed_max, "yes", "no"))
  cat("\n=== CROSSOVER POINTS ===\n")
  cat("  proportion at which the highest-probability subtype changes\n\n")
  print(as.data.frame(cx %>%
          transmute(compartment, switch = paste(from, "->", to),
                    crossover = round(x, 3),
                    observed_max = round(observed_max, 3), within_range)),
        row.names = FALSE)
  save_tsv(cx, "SuppFig5A_crossovers", out_dir)
} else {
  cat("\n=== CROSSOVERS ===\n  none: the top subtype does not change\n")
}
save_tsv(agg, "SuppFig5A_values", out_dir)

# ------------------------------------------------------------
# Argmax strips: base, then every anchor run that exists
# ------------------------------------------------------------
argmax_df  <- argmax_of(agg, BASE_LABEL)
run_levels <- BASE_LABEL

if (!identical(tolower(anchor_arg), "none")) {
  a_designs <- trimws(strsplit(anchor_arg, ",")[[1]])
  a_labels  <- trimws(strsplit(anchor_lab_in, ",")[[1]])
  if (length(a_labels) != length(a_designs))
    stop("--anchor_labels must name every run in --anchors")

  present <- file.exists(vapply(a_designs, subtypes_path, character(1)))
  if (any(!present))
    message("[ANCHOR] not built, left out: ",
            paste(a_designs[!present], collapse = ", "))

  for (i in which(present)) {
    ad <- load_titration(a_designs[i], a_labels[i]) %>%
      group_by(focal, subtype, step_value) %>%
      summarise(mean = mean(values_ov), .groups = "drop")
    argmax_df <- bind_rows(argmax_df, argmax_of(ad, a_labels[i]))
    run_levels <- c(run_levels, a_labels[i])
  }
}
argmax_df$run <- factor(argmax_df$run, levels = run_levels)
save_tsv(argmax_df, "SuppFig5A_argmax", out_dir)

# crossover per run, so the spread across runs is a number and not a
# thing the reader has to measure off the strip
if (length(run_levels) > 1) {
  cx_runs <- argmax_df %>% arrange(run, focal, step_value) %>%
    group_by(run, focal) %>%
    filter(n() > 1) %>%
    summarise(x = list(step_value[-1][as.character(call)[-1] !=
                                      as.character(call)[-n()]]),
              sw = list(paste(as.character(call)[-n()], "->",
                              as.character(call)[-1])[
                          as.character(call)[-1] != as.character(call)[-n()]]),
              .groups = "drop") %>%
    tidyr::unnest(c(x, sw))

  if (nrow(cx_runs)) {
    spread <- cx_runs %>%
      group_by(compartment = focal, sw) %>%
      summarise(n_runs = n_distinct(run),
                runs = paste(sort(unique(as.character(run))), collapse = ", "),
                min = min(x), max = max(x),
                range = max(x) - min(x), .groups = "drop") %>%
      arrange(desc(range))
    cat("\n=== CROSSOVER ACROSS RUNS ===\n")
    print(as.data.frame(spread %>%
            transmute(compartment, switch = sw, n_runs,
                      min = round(min, 3), max = round(max, 3),
                      range = round(range, 3))), row.names = FALSE)
    save_tsv(spread, "SuppFig5A_anchor_spread", out_dir)
  }
}

strip_one <- function(fc) {
  a <- argmax_df %>% filter(focal == fc) %>% droplevels()
  step <- if (nrow(a) > 1) min(diff(sort(unique(a$step_value)))) else 0.05

  ggplot(a, aes(step_value, run, fill = call)) +
    geom_tile(width = step, height = 0.82, colour = NA) +
    scale_fill_subtype() +
    # same x expansion as the curve panel above, so the strip lines up
    # with it instead of overhanging at both ends
    scale_x_continuous(breaks = X_BREAKS[X_BREAKS <= max(a$step_value)],
                       labels = lab_x,
                       expand = expansion(mult = c(0.03, 0.05))) +
    scale_y_discrete(limits = rev(levels(a$run))) +
    base_theme() +
    theme(axis.text.y = if (nlevels(a$run) > 1)
                          element_text(size = 32, colour = INK)
                        else element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.x = element_text(size = 36, colour = INK),
          plot.title = element_blank(),
          # the border would enclose the expanded x range, drawing a box
          # wider than the tiles; the tiles are their own outline
          panel.border = element_blank(),
          axis.line = element_blank(),
          plot.margin = margin(8, 26, 8, 22)) +
    labs(x = NULL, y = NULL)
}

# ------------------------------------------------------------
# A: one panel per compartment, strip beneath
# ------------------------------------------------------------
one_panel <- function(fc, show_y) {
  a <- agg %>% filter(focal == fc)
  xmax <- max(a$step_value)
  band <- if (!is.null(obs) && is.finite(obs[[fc]]))
    data.frame(xmin = 0, xmax = min(obs[[fc]], xmax)) else NULL

  p <- ggplot(a, aes(step_value, mean, colour = subtype, fill = subtype))
  if (!is.null(band))
    p <- p + geom_rect(data = band, inherit.aes = FALSE,
                       aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1),
                       fill = "grey50", alpha = 0.14)
  p +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.22, colour = NA) +
    geom_line(linewidth = 2.6) +
    geom_point(size = 3.6, shape = 16) +
    scale_color_subtype() + scale_fill_subtype() +
    scale_x_continuous(breaks = X_BREAKS[X_BREAKS <= xmax],
                       labels = lab_x,
                       expand = expansion(mult = c(0.03, 0.05))) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1), limits = c(0, 1),
                       expand = c(0, 0),
                       labels = lab_x) +
    coord_cartesian(ylim = c(0, 1)) +
    # the name is drawn as a facet strip, not a plot title: a title sits
    # at the top of the plot area, and with a square panel the spare
    # height opens a gap beneath it, while a strip stays on the panel
    facet_wrap(~ focal) +
    base_theme() +
    theme(aspect.ratio = 1,
          strip.text = element_text(size = 46, colour = INK,
                                    margin = margin(0, 0, 8, 0)),
          strip.clip = "off",
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = if (show_y) element_text(size = 36, colour = INK)
                        else element_blank(),
          axis.ticks.y = if (show_y) element_line(linewidth = 1,
                                                  colour = "black")
                         else element_blank(),
          plot.margin = margin(4, 26, 10, 22)) +
    labs(title = NULL)
}

ord <- PANEL_ORDER[PANEL_ORDER %in% focals]
blocks <- lapply(seq_along(ord), function(i) {
  fc <- ord[i]
  (one_panel(fc, show_y = ((i - 1) %% 3) == 0) / strip_one(fc)) +
    plot_layout(heights = c(1, 0.085 * max(1, nlevels(argmax_df$run))))
})

g <- wrap_plots(blocks, ncol = 3)
# height grows with the number of strip rows; the curve panels are square
# and fixed, so the extra inches all go to the strips
save_png(g, "SuppFig5A", 24.0,
         25.0 + 1.7 * max(0, nlevels(argmax_df$run) - 1), out_dir)

# ------------------------------------------------------------
# B: saturation
#
# Whether the associations depend on how many mixtures were generated.
# The empirical design is subsampled to smaller sets and the variance
# explained recomputed. Fixing y to 0-1 hides the point, since every
# curve is already flat at that scale by 250 mixtures, so the panel plots
# each estimate's distance from its full-set value and the reader sees
# the spread collapse.
# ------------------------------------------------------------
if (identical(tolower(emp_design), "none")) quit(save = "no", status = 0)
emp_f <- subtypes_path(emp_design)
if (!file.exists(emp_f)) {
  message("[SKIP] B: ", emp_f, " not found")
  quit(save = "no", status = 0)
}

emp <- load_subtypes(emp_f, emp_design,
                     need = c("id", "cell_type", "cell_type_proportion",
                              "subtype", "values_ov")) %>%
  filter(is.finite(cell_type_proportion), !is.na(ct)) %>%
  mutate(subtype = factor(as.character(subtype), levels = subtype_levels))

SUB_CTS <- c("Fibroblast", "Monocyte", "Epithelial cell")
sub_cts <- intersect(SUB_CTS, unique(emp$ct))

ids <- unique(emp$id)
sizes <- as.integer(trimws(strsplit(sub_sizes, ",")[[1]]))
sizes <- sizes[sizes <= length(ids)]
if (!length(sizes) || max(sizes) < length(ids)) sizes <- c(sizes, length(ids))
message("[SUB] ", length(ids), " mixtures; sizes ",
        paste(sizes, collapse = ", "), "; ", sub_draws, " draws each")

r2_of <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) return(NA_real_)
  summary(lm(y ~ x))$r.squared
}

emp_sub <- emp %>% filter(ct %in% sub_cts) %>%
  select(id, ct, subtype, proportion = cell_type_proportion,
         probability = values_ov)

set.seed(SEED)
sub <- bind_rows(lapply(sizes, function(k) {
  reps <- if (k == length(ids)) 1L else sub_draws
  bind_rows(lapply(seq_len(reps), function(j) {
    keep <- if (k == length(ids)) ids else sample(ids, k)
    emp_sub %>% filter(id %in% keep) %>%
      group_by(ct, subtype) %>%
      summarise(r2 = r2_of(proportion, probability), .groups = "drop") %>%
      mutate(size = k)
  }))
}))

sub_s <- sub %>% group_by(ct, subtype, size) %>%
  summarise(mean = mean(r2, na.rm = TRUE),
            lo = quantile(r2, 0.05, na.rm = TRUE),
            hi = quantile(r2, 0.95, na.rm = TRUE), .groups = "drop") %>%
  mutate(ct = factor(ct, levels = SUB_CTS))

full <- sub_s %>% filter(size == max(sizes)) %>%
  select(ct, subtype, full = mean)
conv <- sub_s %>% left_join(full, by = c("ct", "subtype")) %>%
  group_by(size) %>%
  summarise(max_dev = max(abs(mean - full), na.rm = TRUE), .groups = "drop")

cat("\n=== SATURATION ===\n")
cat("  largest deviation in R2 from the full set, across all pairs\n\n")
print(as.data.frame(conv %>% transmute(size, max_dev = round(max_dev, 4))),
      row.names = FALSE)
save_tsv(sub_s, "SuppFig5B_saturation", out_dir)

sub_d <- sub_s %>% left_join(full, by = c("ct", "subtype")) %>%
  mutate(dev = mean - full, lo_d = lo - full, hi_d = hi - full)
ylim_d <- max(abs(c(sub_d$lo_d, sub_d$hi_d)), na.rm = TRUE) * 1.05

pB <- ggplot(sub_d, aes(size, dev, colour = subtype, fill = subtype)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60",
             linewidth = 0.8) +
  geom_ribbon(aes(ymin = lo_d, ymax = hi_d), alpha = 0.22, colour = NA) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 1.5, shape = 16) +
  scale_color_subtype() + scale_fill_subtype() +
  facet_wrap(~ ct, ncol = 1) +
  scale_y_continuous(labels = label_number(accuracy = 0.01)) +
  # 250 sits too close to 100 to label at this width
  scale_x_continuous(breaks = setdiff(sizes, 250),
                     labels = label_number(big.mark = ",", accuracy = 1),
                     expand = expansion(mult = c(0.035, 0.035))) +
  coord_cartesian(ylim = c(-ylim_d, ylim_d)) +
  theme_scatter_facets(base_size = 30) +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(size = 40, colour = INK,
                                  margin = margin(2, 4, 10, 4)),
        axis.text = element_text(size = 34, colour = INK),
        axis.title = element_blank(),
        axis.line = element_line(linewidth = 0.6, colour = INK),
        axis.ticks = element_line(linewidth = 0.6, colour = INK),
        panel.border = element_rect(fill = NA, colour = INK,
                                    linewidth = 0.6),
        panel.spacing.y = unit(2.4, "lines"),
        plot.margin = margin(12, 22, 12, 16)) +
  labs(x = NULL, y = NULL)

save_png(pB, "SuppFig5B", 9.0, 15.0, out_dir)