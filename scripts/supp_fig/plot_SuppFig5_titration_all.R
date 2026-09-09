#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 5: all nine compartments, titrated
#
# One idea: Figure 2B shows three compartments, and this shows the other
# six, so the choice is checkable rather than taken on trust.
#
# Each panel carries a strip beneath it coloured by the maximum-probability
# subtype at that step, in the grammar of the composition strip in Fig. 1C.
# The strip is what makes the claim visible rather than asserted: the
# curves show the probabilities moving, the strip shows the call changing.
#
# Where titration runs at other malignant fractions are supplied, the
# strip becomes one row per run, so the crossover can be read at three
# anchors without repeating six curve panels that would look identical.
# That is the base-composition robustness check, folded in rather than
# given a figure of its own.
#
# Each panel steps one compartment across its range while the malignant
# fraction and the ratios among the remaining compartments are held
# fixed, and plots the four consensusOV probabilities. The shaded band is
# the compositional window primary tumors occupy, drawn the same way as
# in Fig. 2B, so the reader can see which transitions are reachable in
# real tumors and which are not.
#
# The crossover table printed to the console gives, per compartment, the
# proportion at which the highest-probability subtype changes and whether
# that falls inside the observed window. Those are the numbers Fig. 3B
# tests against primary tumors.
#
# Usage:
#   Rscript plot_SuppFig5_titration_all.R \
#     --titration_merged results/BuDDI_ConsensusOV_merged_titration.csv \
#     --titration_meta   2_outputs/titration/metadata_df.csv \
#     --out_prefix       results/SuppFig5 \
#     [--limits_from     data_local/merged/merged_ALL.csv] [--limit_q 0.99] \
#     [--anchor_merged "results/..._q25.csv,..._q50.csv,..._q75.csv"] \
#     [--anchor_meta   "2_outputs/titration_q25/metadata_df.csv,..."] \
#     [--anchor_labels "25th pct,Median,75th pct"] \
#     [--empirical_merged results/merged_empirical.csv] \
#     [--sub_sizes "100,250,500,1000,1500,1900"] [--sub_draws 20]
#
# The anchor runs need only cover the compartments they were run for;
# compartments absent from them keep their single strip.
#
# --limits_from is the primary merged file; the given quantile of each
# compartment sets the shaded window, so it updates with the cohort set
# rather than being frozen. Omit it and no band is drawn.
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

# reference label -> the name used in the paper, and -> the column in the
# primary merged file
FOCAL_DISPLAY <- c(
  "Ovarian.cancer.cell" = "Epithelial cell", "Fibroblast" = "Fibroblast",
  "Myeloid.cell" = "Monocyte", "T.cell" = "T cell", "B.cell" = "B cell",
  "Endothelial.cell" = "Endothelial cell", "Plasma.cell" = "Plasma cell",
  "Dendritic.cell" = "Dendritic cell", "Mast.cell" = "Mast cell"
)
SC_TO_BULK <- c(
  "Ovarian.cancer.cell" = "malignant", "Fibroblast" = "fibroblast",
  "Myeloid.cell" = "monocyte", "T.cell" = "T cell", "B.cell" = "B cell",
  "Endothelial.cell" = "endothelial cell", "Plasma.cell" = "plasma cell",
  "Dendritic.cell" = "dendritic cell", "Mast.cell" = "mast cell"
)
PANEL_ORDER <- c("Fibroblast", "Myeloid.cell", "Ovarian.cancer.cell",
                 "T.cell", "Endothelial.cell", "B.cell",
                 "Plasma.cell", "Dendritic.cell", "Mast.cell")

scale_color_subtype <- function(...)
  ggplot2::scale_color_manual(values = subtype_colors,
                              breaks = subtype_levels, drop = FALSE, ...)

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
tit_merged  <- opt("titration_merged")
tit_meta    <- opt("titration_meta")
limits_from <- opt("limits_from", NULL)
anchor_merged <- opt("anchor_merged", NULL)
anchor_meta   <- opt("anchor_meta", NULL)
anchor_labels <- opt("anchor_labels", NULL)
emp_f      <- opt("empirical_merged", NULL)
sub_sizes  <- opt("sub_sizes", "100,250,500,1000,1500,1900")
sub_draws  <- as.integer(opt("sub_draws", 20))
limit_q     <- as.numeric(opt("limit_q", 0.99))
out_prefix  <- opt("out_prefix", "SuppFig5")

if (is.null(tit_merged) || is.null(tit_meta))
  stop("--titration_merged and --titration_meta are required")
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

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
      plot.title  = element_text(size = base * 1.25, hjust = 0.5,
                                 face = "plain", colour = INK,
                                 margin = margin(0, 0, 2, 0)),
      plot.margin = margin(14, 26, 14, 22)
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

# ------------------------------------------------------------
# Load, joining design metadata by position
# ------------------------------------------------------------
m  <- as.data.frame(fread(tit_merged))
md <- as.data.frame(fread(tit_meta)); md$id <- seq_len(nrow(md))
if (length(unique(m$id)) != nrow(md))
  stop(length(unique(m$id)), " pseudobulks but ", nrow(md),
       " metadata rows; the positional join is not safe.")
if (!all(c("focal_cell_type", "step_value") %in% names(md)))
  stop("titration metadata needs focal_cell_type and step_value")

d <- m %>%
  mutate(values_ov = suppressWarnings(as.numeric(values_ov))) %>%
  filter(is.finite(values_ov)) %>%
  left_join(md, by = "id") %>%
  apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
  filter(!is.na(subtype)) %>%
  distinct(id, subtype, .keep_all = TRUE)

focals <- unique(as.character(d$focal_cell_type))
message("[DATA] focal compartments present: ", paste(focals, collapse = ", "))
missing <- setdiff(names(FOCAL_DISPLAY), focals)
if (length(missing))
  message("[NOTE] not in this run: ", paste(missing, collapse = ", "),
          "\n       re-run simulate_designs.py --design titration without ",
          "--cell_types to cover all nine.")

agg <- d %>%
  group_by(focal_cell_type, subtype, step_value) %>%
  summarise(n = n(), mean = mean(values_ov),
            lo = quantile(values_ov, 0.25),
            hi = quantile(values_ov, 0.75), .groups = "drop")

# ------------------------------------------------------------
# Observed window
# ------------------------------------------------------------
obs <- NULL
if (!is.null(limits_from) && file.exists(limits_from)) {
  mm <- as.data.frame(fread(limits_from))
  obs <- sapply(names(SC_TO_BULK), function(sc) {
    b <- SC_TO_BULK[[sc]]
    if (b %in% names(mm)) unname(quantile(mm[[b]], limit_q, na.rm = TRUE))
    else NA_real_
  })
  message("[LIMITS] observed window at q = ", limit_q)
} else if (!is.null(limits_from)) {
  message("[LIMITS] ", limits_from, " not found; no band drawn.")
}

# ------------------------------------------------------------
# Crossovers
# ------------------------------------------------------------
cx <- bind_rows(lapply(focals, function(fc) {
  top <- agg %>% filter(focal_cell_type == fc) %>%
    group_by(step_value) %>% slice_max(mean, n = 1, with_ties = FALSE) %>%
    ungroup() %>% arrange(step_value)
  if (nrow(top) < 2) return(NULL)
  sw <- which(as.character(top$subtype)[-1] !=
              as.character(top$subtype)[-nrow(top)])
  if (!length(sw)) return(NULL)
  data.frame(focal_cell_type = fc,
             x = top$step_value[sw + 1],
             from = as.character(top$subtype)[sw],
             to   = as.character(top$subtype)[sw + 1])
}))

if (nrow(cx)) {
  cx$compartment <- unname(FOCAL_DISPLAY[cx$focal_cell_type])
  cx$observed_max <- if (!is.null(obs)) unname(obs[cx$focal_cell_type]) else NA_real_
  cx$within_range <- ifelse(is.na(cx$observed_max), NA,
                            ifelse(cx$x <= cx$observed_max, "yes", "no"))
  cat("\n=== CROSSOVER POINTS ===\n")
  cat("  proportion at which the highest-probability subtype changes\n\n")
  print(as.data.frame(cx %>%
          transmute(compartment, switch = paste(from, "->", to),
                    crossover = round(x, 3),
                    observed_max = round(observed_max, 3), within_range)),
        row.names = FALSE)
  fwrite(cx, paste0(out_prefix, "_crossovers.tsv"), sep = "\t")
} else {
  cat("\n=== CROSSOVERS ===\n  none: the top subtype does not change\n")
}
fwrite(agg, paste0(out_prefix, "_values.tsv"), sep = "\t")

# ------------------------------------------------------------
# Argmax strip
#
# One tile per titration step, filled by whichever subtype holds the
# highest probability there. Drawn under its own panel so the colour
# boundary sits directly beneath the curves that cross.
# ------------------------------------------------------------
BASE_LABEL <- "Base"

argmax_df <- agg %>%
  group_by(focal_cell_type, step_value) %>%
  slice_max(mean, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  transmute(run = BASE_LABEL, focal_cell_type, step_value,
            call = factor(as.character(subtype), levels = subtype_levels))

# additional titration runs at other malignant fractions, if given
run_levels <- BASE_LABEL
if (!is.null(anchor_merged) && !is.null(anchor_meta)) {
  amf <- trimws(strsplit(anchor_merged, ",")[[1]])
  adf <- trimws(strsplit(anchor_meta, ",")[[1]])
  if (length(amf) != length(adf))
    stop("--anchor_merged and --anchor_meta must list the same number of files")
  albs <- if (!is.null(anchor_labels)) {
    trimws(strsplit(anchor_labels, ",")[[1]])
  } else {
    sub("\\.csv$", "", basename(amf))
  }
  if (length(albs) != length(amf)) stop("--anchor_labels must name every run")

  anchors <- bind_rows(lapply(seq_along(amf), function(i) {
    for (f in c(amf[i], adf[i])) if (!file.exists(f)) stop("Not found: ", f)
    mm2 <- as.data.frame(fread(amf[i]))
    dd2 <- as.data.frame(fread(adf[i])); dd2$id <- seq_len(nrow(dd2))
    if (length(unique(mm2$id)) != nrow(dd2))
      stop(albs[i], ": ", length(unique(mm2$id)), " pseudobulks but ",
           nrow(dd2), " metadata rows; the positional join is not safe.")
    message("[ANCHOR] ", albs[i], ": ", length(unique(mm2$id)), " pseudobulks")
    mm2 %>%
      mutate(values_ov = suppressWarnings(as.numeric(values_ov))) %>%
      filter(is.finite(values_ov)) %>%
      left_join(dd2, by = "id") %>%
      apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
      filter(!is.na(subtype)) %>%
      distinct(id, subtype, .keep_all = TRUE) %>%
      group_by(focal_cell_type, subtype, step_value) %>%
      summarise(mean = mean(values_ov), .groups = "drop") %>%
      group_by(focal_cell_type, step_value) %>%
      slice_max(mean, n = 1, with_ties = FALSE) %>%
      ungroup() %>%
      transmute(run = albs[i], focal_cell_type, step_value,
                call = factor(as.character(subtype), levels = subtype_levels))
  }))
  argmax_df <- bind_rows(argmax_df, anchors)
  run_levels <- c(BASE_LABEL, albs)
}
argmax_df$run <- factor(argmax_df$run, levels = run_levels)

fwrite(argmax_df, paste0(out_prefix, "_argmax.tsv"), sep = "\t")

# crossover per run, so the spread across anchors is a number and not a
# thing the reader has to measure off the strip
cx_runs <- argmax_df %>% arrange(run, focal_cell_type, step_value) %>%
  group_by(run, focal_cell_type) %>%
  filter(n() > 1) %>%
  summarise(x = list(step_value[-1][as.character(call)[-1] !=
                                    as.character(call)[-n()]]),
            sw = list(paste(as.character(call)[-n()], "->",
                            as.character(call)[-1])[
                        as.character(call)[-1] != as.character(call)[-n()]]),
            .groups = "drop") %>%
  tidyr::unnest(c(x, sw))

if (nrow(cx_runs) && length(run_levels) > 1) {
  spread <- cx_runs %>%
    mutate(compartment = unname(FOCAL_DISPLAY[focal_cell_type])) %>%
    group_by(compartment, sw) %>%
    summarise(n_runs = n_distinct(run), min = min(x), max = max(x),
              range = max(x) - min(x), .groups = "drop") %>%
    arrange(desc(range))
  cat("\n=== CROSSOVER ACROSS MALIGNANT-FRACTION ANCHORS ===\n")
  print(as.data.frame(spread %>%
          transmute(compartment, switch = sw, n_runs,
                    min = round(min, 3), max = round(max, 3),
                    range = round(range, 3))), row.names = FALSE)
  fwrite(spread, paste0(out_prefix, "_anchor_spread.tsv"), sep = "\t")
}

strip_one <- function(fc) {
  a <- argmax_df %>% filter(focal_cell_type == fc) %>% droplevels()
  step <- if (nrow(a) > 1) min(diff(sort(unique(a$step_value)))) else 0.05

  ggplot(a, aes(step_value, run, fill = call)) +
    geom_tile(width = step, height = 0.82, colour = NA) +
    scale_fill_subtype() +
    # same x expansion as the curve panel above, so the strip lines up with
    # it instead of overhanging at both ends
    scale_x_continuous(breaks = c(max(a$step_value) / 2, max(a$step_value)),
                       labels = label_number(accuracy = 0.01),
                       expand = expansion(mult = c(0.03, 0.05))) +
    scale_y_discrete(limits = rev(levels(a$run))) +
    base_theme() +
    theme(axis.text.y = if (nlevels(a$run) > 1)
                          element_text(size = 32, colour = INK)
                        else element_blank(),
          axis.ticks.y = element_blank(),
          axis.text.x = element_text(size = 46, colour = INK),
          plot.title = element_blank(),
          # the border would enclose the expanded x range, drawing a box
          # wider than the tiles; the tiles are their own outline
          panel.border = element_blank(),
          axis.line = element_blank(),
          plot.margin = margin(8, 26, 8, 22)) +
    labs(x = NULL, y = NULL)
}

# ------------------------------------------------------------
# One panel per compartment
# ------------------------------------------------------------
one_panel <- function(fc, show_y) {
  a <- agg %>% filter(focal_cell_type == fc)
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
    scale_x_continuous(breaks = c(xmax / 2, xmax),
                       labels = label_number(accuracy = 0.01),
                       expand = expansion(mult = c(0.03, 0.05))) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1), limits = c(0, 1),
                       expand = c(0, 0),
                       labels = label_number(accuracy = 0.01)) +
    coord_cartesian(ylim = c(0, 1)) +
    base_theme() +
    theme(aspect.ratio = 1,
          axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.text.y = if (show_y) element_text(size = 46, colour = INK)
                        else element_blank(),
          axis.ticks.y = if (show_y) element_line(linewidth = 1,
                                                  colour = "black")
                         else element_blank(),
          plot.margin = margin(4, 26, 10, 22)) +
    labs(title = unname(FOCAL_DISPLAY[fc]))
}

# ------------------------------------------------------------
# Saturation
#
# Whether the associations depend on how many mixtures were generated.
# The empirical design is subsampled to smaller sets and the variance
# explained recomputed, so a curve that flattens is the claim that 1,900
# mixtures is past the point where the answer changes. Drawn only when
# --empirical_merged is given.
# ------------------------------------------------------------
p_sub <- NULL
if (!is.null(emp_f)) {
  if (!file.exists(emp_f)) stop("Not found: ", emp_f)
  set.seed(1)
  emp <- as.data.frame(fread(emp_f)) %>%
    mutate(proportion  = suppressWarnings(as.numeric(cell_type_proportion)),
           probability = suppressWarnings(as.numeric(values_ov))) %>%
    filter(is.finite(proportion), is.finite(probability)) %>%
    apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
    filter(!is.na(subtype), !is.na(cell_type)) %>%
    mutate(ct = as.character(cell_type),
           subtype = factor(as.character(subtype), levels = subtype_levels))

  ids <- unique(emp$id)
  sizes <- as.integer(trimws(strsplit(sub_sizes, ",")[[1]]))
  sizes <- sizes[sizes <= length(ids)]
  if (max(sizes) < length(ids)) sizes <- c(sizes, length(ids))
  message("[SUB] ", length(ids), " pseudobulks; sizes ",
          paste(sizes, collapse = ", "), "; ", sub_draws, " draws each")

  sub_cts <- intersect(c("Malignant cell", "Fibroblast", "Monocyte"),
                       unique(emp$ct))

  r2_of <- function(x, y) {
    ok <- is.finite(x) & is.finite(y)
    x <- x[ok]; y <- y[ok]
    if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) return(NA_real_)
    summary(lm(y ~ x))$r.squared
  }

  sub <- bind_rows(lapply(sizes, function(k) {
    reps <- if (k == length(ids)) 1L else sub_draws
    bind_rows(lapply(seq_len(reps), function(j) {
      keep <- if (k == length(ids)) ids else sample(ids, k)
      emp %>% filter(id %in% keep, ct %in% sub_cts) %>%
        group_by(ct, subtype) %>%
        summarise(r2 = r2_of(proportion, probability), .groups = "drop") %>%
        mutate(size = k)
    }))
  }))

  sub_s <- sub %>% group_by(ct, subtype, size) %>%
    summarise(mean = mean(r2, na.rm = TRUE),
              lo = quantile(r2, 0.05, na.rm = TRUE),
              hi = quantile(r2, 0.95, na.rm = TRUE), .groups = "drop") %>%
    # the empirical merged file already carries display names, so only the
    # malignant compartment needs renaming to the paper's vocabulary
    mutate(ct = ifelse(ct == "Malignant cell", "Epithelial cell", ct),
           ct = factor(ct, levels = c("Fibroblast", "Monocyte",
                                      "Epithelial cell")))

  full <- sub_s %>% filter(size == max(sizes)) %>%
    select(ct, subtype, full = mean)
  conv <- sub_s %>% left_join(full, by = c("ct", "subtype")) %>%
    group_by(size) %>%
    summarise(max_dev = max(abs(mean - full), na.rm = TRUE), .groups = "drop")

  cat("\n=== SATURATION ===\n")
  cat("  largest deviation in R2 from the full set, across all pairs\n\n")
  print(as.data.frame(conv %>% transmute(size, max_dev = round(max_dev, 4))),
        row.names = FALSE)
  fwrite(sub_s, paste0(out_prefix, "_saturation.tsv"), sep = "\t")

  # Fixing y to 0-1 hides the point: every curve is already flat at that
  # scale by 250 mixtures. The panel is about how far each estimate is from
  # its final value, so it plots that difference instead, and the reader
  # sees the spread collapse rather than four flat lines.
  sub_d <- sub_s %>% left_join(full, by = c("ct", "subtype")) %>%
    mutate(dev = mean - full,
           lo_d = lo - full, hi_d = hi - full)
  ylim_d <- max(abs(c(sub_d$lo_d, sub_d$hi_d)), na.rm = TRUE) * 1.05

  p_sub <- ggplot(sub_d, aes(size, dev, colour = subtype, fill = subtype)) +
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

  save_all(p_sub, paste0(out_prefix, "_saturation"), 9.0, 15.0)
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
save_all(g, paste0(out_prefix, "_titration_all"),
         24.0, 25.0 + 1.7 * max(0, nlevels(argmax_df$run) - 1))