#!/usr/bin/env Rscript
# ============================================================
# Figure 3: do the simulated thresholds hold in primary tumours?
#
# Figure 2B gives the proportion at which the highest-probability subtype
# changes, derived from simulations in which composition was SET. Primary
# tumours either cross near that point or they do not. Because the
# prediction never touched the expression matrix that produced these
# subtype calls, this is an out-of-sample test: the shared-input
# dependency affecting the scatter panels does not apply to it.
#
# Three panels:
#
#   A  OBSERVED    real tumours binned by inferred proportion
#   B  RECOVERY    inferred vs true proportion, from deconvolving the
#                  simulated pseudobulks where the truth is known. A slope
#                  below 1 means the compartment is compressed, so an
#                  inferred value understates the true one.
#   C  CORRECTED   the same tumours with x put back on the true scale by
#                  inverting B's fit. If the crossovers move toward the
#                  prediction, measurement error explained the gap; if they
#                  barely move, it did not.
#
# The correction is first-order: it assumes linear compression and that
# the simulated and real deconvolutions behave alike. Describe it as a
# correction, not a calibration.
#
# Panels A and C use the same compartment order, axis ranges and break
# rule as the Figure 2 titration, so the two figures can be read as one
# relationship measured two ways. Predicted crossovers are reported in the
# table but NOT drawn, because most of them fall outside the range primary
# tumours reach and a line at the panel edge misleads.
#
# Naming: Figure 2 calls the tumour compartment "Epithelial cell" (BuDDI's
# label) while merged_ALL.csv calls it "malignant" (InstaPrism's). Both map
# to one compartment here, displayed as "Epithelial cell".
#
# Usage:
#   Rscript plot_Fig3_predictions.R \
#     --merged data_local/merged/merged_ALL.csv \
#     --crossovers      <F2>/Fig2_crossovers.tsv \
#     --recovery        <F2>/Fig2_recovery_metrics.tsv \
#     --recovery_points <F2>/Fig2_recovery_proportions.tsv \
#     --out_prefix results/Fig3_threshold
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

INK  <- "grey20"
RULE <- "grey40"

# ------------------------------------------------------------
# Panel order and axes, fixed to match Figure 2
# ------------------------------------------------------------
PANEL_ORDER <- c("Fibroblast", "Monocyte", "Epithelial cell")

# range = how far the axis runs; breaks = which values get a label
PANEL_MIN <- list(
  "Fibroblast"      = 0.00,
  "Monocyte"        = 0.00,
  "Epithelial cell" = 0.40
)
PANEL_RANGE <- list(
  "Fibroblast"      = 0.25,
  "Monocyte"        = 0.15,
  "Epithelial cell" = 1.00
)
PANEL_BREAKS <- list(
  "Fibroblast"      = c(0, 0.18),
  "Monocyte"        = c(0, 0.10),
  "Epithelial cell" = c(0.40, 0.80)
)

theme_fig3 <- function(base_size = 26) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "plain", size = 27, colour = INK),
      panel.border = element_rect(fill = NA, colour = RULE, linewidth = 0.6),
      axis.line = element_line(linewidth = 0.6, colour = RULE),
      axis.ticks = element_line(linewidth = 0.6, colour = RULE),
      axis.text = element_text(size = 24, colour = INK),
      axis.title = element_blank(),
      legend.position = "none",
      panel.spacing.x = unit(1.8, "lines"),
      plot.title = element_blank(),
      plot.margin = margin(10, 16, 10, 12)
    )
}

# ------------------------------------------------------------
# Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}

merged_file <- opt("merged", "data_local/merged/merged_ALL.csv")
cx_file     <- opt("crossovers", NULL)
rec_file    <- opt("recovery", NULL)
recpt_file  <- opt("recovery_points", NULL)
out_prefix  <- opt("out_prefix", "results/Fig3_threshold")
n_bins      <- as.integer(opt("nbins", 20))
min_n       <- as.integer(opt("min_n", 20))

if (!file.exists(merged_file)) stop("Not found: ", merged_file)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# One display name per compartment, whichever label the source used
harmonise_ct <- function(x) {
  x <- as.character(x)
  x <- sub("^Malignant cell$",      "Epithelial cell", x)
  x <- sub("^malignant$",           "Epithelial cell", x)
  x <- sub("^Ovarian.cancer.cell$", "Epithelial cell", x)
  x <- sub("^Myeloid.cell$",        "Monocyte", x)
  x <- sub("^Monocytes$",           "Monocyte", x)
  x
}

# ------------------------------------------------------------
# Real tumours, wide -> long
# ------------------------------------------------------------
mm <- as.data.frame(fread(merged_file))
sub_cols <- intersect(c("IMR", "DIF", "PRO", "MES"), names(mm))
if (length(sub_cols) < 4) stop("Expected IMR/DIF/PRO/MES columns")

drop_cols <- unique(c("dataset", "sample", "sample_global", "subtype",
                      "margin", "consensusOV", "source", sub_cols))
ct_cols <- setdiff(names(mm), drop_cols)
ct_cols <- ct_cols[vapply(mm[ct_cols], is.numeric, logical(1))]

message("[DATA] ", nrow(mm), " tumours, ", length(ct_cols), " cell types, ",
        length(unique(mm$dataset)), " cohorts")

long <- mm %>%
  mutate(.row = row_number()) %>%
  # merged_ALL.csv already has a `subtype` column (the argmax call); drop
  # it before pivoting the probability columns into that name
  select(-any_of(c("subtype", "margin"))) %>%
  pivot_longer(all_of(ct_cols), names_to = "cell_type", values_to = "proportion") %>%
  pivot_longer(all_of(sub_cols), names_to = "subtype", values_to = "probability") %>%
  filter(is.finite(proportion), is.finite(probability)) %>%
  apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
  filter(!is.na(subtype), !is.na(cell_type))

long$subtype   <- factor(as.character(long$subtype), levels = subtype_levels)
long$cell_type <- harmonise_ct(long$cell_type)

avail <- unique(long$cell_type)
focal_cts <- PANEL_ORDER[PANEL_ORDER %in% avail]
if (!length(focal_cts))
  stop("None of ", paste(PANEL_ORDER, collapse = ", "),
       " found. Available: ", paste(sort(avail), collapse = ", "))
if (length(focal_cts) < length(PANEL_ORDER))
  message("[PANELS] not found in the merged file: ",
          paste(setdiff(PANEL_ORDER, focal_cts), collapse = ", "))

real <- long %>% filter(cell_type %in% focal_cts)
real$cell_type <- factor(real$cell_type, levels = focal_cts)

# ------------------------------------------------------------
# Predicted crossovers - reported, not drawn
# ------------------------------------------------------------
pred <- NULL
if (!is.null(cx_file) && file.exists(cx_file)) {
  cx <- as.data.frame(fread(cx_file))
  ct_col <- intersect(c("cell_type", "focal_label", "focal_cell_type"), names(cx))[1]
  x_col  <- intersect(c("crossover", "x"), names(cx))[1]
  if (!is.na(ct_col) && !is.na(x_col)) {
    pred <- data.frame(
      cell_type = harmonise_ct(cx[[ct_col]]),
      predicted = as.numeric(cx[[x_col]]),
      switch    = if ("switch" %in% names(cx)) as.character(cx[["switch"]])
                  else NA_character_,
      stringsAsFactors = FALSE) %>%
      filter(cell_type %in% focal_cts) %>%
      arrange(match(cell_type, focal_cts), predicted)

    message("[PREDICTED] ", nrow(pred), " crossover(s) from Figure 2:")
    for (i in seq_len(nrow(pred)))
      message(sprintf("   %-16s %-14s %.3f", pred$cell_type[i],
                      ifelse(is.na(pred$switch[i]), "", pred$switch[i]),
                      pred$predicted[i]))
  }
}

# ------------------------------------------------------------
# Recovery fit: inferred = a + b * true
# ------------------------------------------------------------
recpt <- NULL
if (!is.null(recpt_file) && file.exists(recpt_file)) {
  recpt <- as.data.frame(fread(recpt_file))
  recpt$cell_type <- harmonise_ct(recpt$cell_type)
  recpt <- recpt %>% filter(cell_type %in% focal_cts,
                            is.finite(true), is.finite(inferred))
  message("[RECOVERY] ", nrow(recpt), " simulated points across ",
          length(unique(recpt$cell_type)), " cell type(s)")
}

fits <- NULL
if (!is.null(recpt) && nrow(recpt)) {
  fits <- recpt %>% group_by(cell_type) %>%
    summarise(a = unname(coef(lm(inferred ~ true))[1]),
              b = unname(coef(lm(inferred ~ true))[2]),
              r2 = summary(lm(inferred ~ true))$r.squared,
              .groups = "drop")
} else if (!is.null(rec_file) && file.exists(rec_file)) {
  rec <- as.data.frame(fread(rec_file))
  rec$cell_type <- harmonise_ct(rec$cell_type)
  fits <- rec %>% filter(cell_type %in% focal_cts) %>%
    transmute(cell_type, a = 0, b = slope, r2 = NA_real_)
}

if (!is.null(fits) && nrow(fits)) {
  cat("\n=== DECONVOLUTION RECOVERY FIT (inferred = a + b x true) ===\n")
  print(as.data.frame(fits %>% mutate(across(where(is.numeric), ~ round(.x, 3)))),
        row.names = FALSE)
  cat("\n  b < 1 means the compartment is compressed toward the mean, so an\n")
  cat("  inferred proportion understates the true one.\n\n")
  fwrite(fits, paste0(out_prefix, "_recovery_fit.tsv"), sep = "\t")
} else {
  message("[RECOVERY] no recovery data; panels B and C will be skipped")
}

# ------------------------------------------------------------
# Binning and crossover detection
#
# ntile() bins by quantile rather than equal width, so every bin holds a
# comparable number of tumours and the sparse upper tail survives min_n.
# ------------------------------------------------------------
bin_and_agg <- function(d, xcol) {
  d %>%
    rename(xval = all_of(xcol)) %>%
    filter(is.finite(xval)) %>%
    group_by(cell_type) %>%
    mutate(bin = ntile(xval, n_bins)) %>%
    group_by(cell_type, bin) %>%
    mutate(bin_mid = median(xval)) %>%
    group_by(cell_type, subtype, bin_mid) %>%
    summarise(n = n(), mean = mean(probability),
              se = sd(probability) / sqrt(n()), .groups = "drop") %>%
    filter(n >= min_n) %>%
    mutate(lo = pmax(0, mean - 1.96 * se), hi = pmin(1, mean + 1.96 * se))
}

find_cross <- function(agg) {
  agg %>%
    group_by(cell_type, bin_mid) %>%
    slice_max(mean, n = 1, with_ties = FALSE) %>%
    ungroup() %>% arrange(cell_type, bin_mid) %>%
    group_by(cell_type) %>%
    summarise(observed = {
      sw <- which(as.character(subtype)[-1] != as.character(subtype)[-n()])
      if (length(sw)) bin_mid[sw[1] + 1] else NA_real_
    },
    n_switches = {
      sw <- which(as.character(subtype)[-1] != as.character(subtype)[-n()])
      length(sw)
    },
    x_max_seen = max(bin_mid), .groups = "drop")
}

# ------------------------------------------------------------
# Panel builder: fixed range and breaks per compartment
# ------------------------------------------------------------
build_panel <- function(agg, title, xlab) {
  agg$cell_type <- factor(as.character(agg$cell_type), levels = focal_cts)

  # a blank point at each panel's fixed maximum forces the axis out even
  # when the binned data stops short of it
  blank <- data.frame(
    cell_type = factor(rep(focal_cts, each = 2), levels = focal_cts),
    bin_mid   = as.numeric(rbind(unlist(PANEL_MIN[focal_cts]),
                                 unlist(PANEL_RANGE[focal_cts]))),
    mean = NA_real_, lo = NA_real_, hi = NA_real_,
    subtype = factor(subtype_levels[1], levels = subtype_levels))

  ggplot(agg, aes(bin_mid, mean, colour = subtype, fill = subtype)) +
    geom_blank(data = blank) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.22, colour = NA) +
    geom_line(linewidth = 1.0) +
    geom_point(size = 1.5, shape = 16) +
    scale_color_manual(values = subtype_colors, breaks = subtype_levels,
                       drop = FALSE) +
    scale_fill_manual(values = subtype_colors, breaks = subtype_levels,
                      drop = FALSE) +
    facet_wrap(~ cell_type, nrow = 1, scales = "free") +
    coord_cartesian(ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(
      labels = label_number(accuracy = 0.01),
      # break values are set per compartment; the axis still runs to the
      # fixed maximum above, so the last stretch is unlabelled by design
      # lims comes back expanded, so match on the NEAREST configured range
      # rather than an exact equality that the expansion always defeats
      breaks = function(lims) {
        hi <- max(lims, na.rm = TRUE)
        rng <- unlist(PANEL_RANGE)
        hit <- which.min(abs(rng - hi))
        if (length(hit) && abs(rng[hit] - hi) < 0.12)
          PANEL_BREAKS[[names(rng)[hit]]]
        else pretty(c(0, hi), 3)
      },
      expand = expansion(mult = c(0.035, 0.035))) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1), limits = c(0, 1),
                       labels = label_number(accuracy = 0.01),
                       expand = c(0, 0)) +
    theme_fig3() +
    labs(x = xlab, y = "Subtype probability (consensusOV)", title = title)
}

# ------------------------------------------------------------
# PANEL A - observed, inferred scale
# ------------------------------------------------------------
aggA   <- bin_and_agg(real, "proportion")
crossA <- find_cross(aggA)
pA <- build_panel(aggA, "Primary tumours, inferred composition",
                  "Inferred cell-type proportion")

# ------------------------------------------------------------
# PANEL C - corrected onto the true scale
# ------------------------------------------------------------
pC <- NULL; crossC <- NULL
if (!is.null(fits) && nrow(fits)) {
  corr <- real %>% left_join(fits, by = "cell_type") %>%
    mutate(true_hat = ifelse(is.finite(b) & b != 0,
                             (proportion - a) / b, NA_real_)) %>%
    filter(is.finite(true_hat), true_hat >= 0, true_hat <= 1)

  if (nrow(corr)) {
    aggC   <- bin_and_agg(corr, "true_hat")
    crossC <- find_cross(aggC)
    pC <- build_panel(aggC, "Corrected for deconvolution compression",
                      "Estimated true cell-type proportion")
  }
}

# ------------------------------------------------------------
# PANEL B - the recovery fit
# ------------------------------------------------------------
pB <- NULL
if (!is.null(recpt) && nrow(recpt) && !is.null(fits)) {
  set.seed(1)
  # slice_sample() will not take n() as its size, so thin by row index
  rp <- recpt %>% group_by(cell_type) %>%
    mutate(.k = sample(n())) %>% filter(.k <= 1500) %>%
    select(-.k) %>% ungroup()
  rp$cell_type <- factor(rp$cell_type, levels = focal_cts)

  lab <- fits %>%
    mutate(cell_type = factor(cell_type, levels = focal_cts),
           txt = sprintf("slope = %.2f", b)) %>%
    filter(!is.na(cell_type))

  pB <- ggplot(rp, aes(true, inferred)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dotted",
                colour = RULE, linewidth = 0.6) +
    geom_point(aes(colour = cell_type), size = 1.0, alpha = 0.25, shape = 16) +
    geom_smooth(method = "lm", se = FALSE, colour = INK, linewidth = 0.8) +
    geom_text(data = lab, inherit.aes = FALSE,
              aes(x = 0.03, y = 0.96, label = txt),
              hjust = 0, vjust = 1, size = 5.6, colour = INK) +
    scale_color_manual(values = celltype_colors, drop = FALSE) +
    facet_wrap(~ cell_type, nrow = 1) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
    scale_x_continuous(breaks = c(0, 0.5, 1)) +
    scale_y_continuous(breaks = c(0, 0.5, 1)) +
    theme_fig3() +
    labs(x = "True proportion (set in simulation)",
         y = "Inferred proportion",
         title = "Deconvolution compresses proportions toward the mean")
}

# ------------------------------------------------------------
# Report
# ------------------------------------------------------------
tbl <- crossA %>%
  transmute(cell_type, observed_inferred = observed,
            n_switches_inferred = n_switches, max_inferred = x_max_seen)
if (!is.null(crossC))
  tbl <- tbl %>% left_join(crossC %>% transmute(cell_type,
                                                observed_corrected = observed,
                                                max_corrected = x_max_seen),
                           by = "cell_type")
if (!is.null(pred))
  tbl <- pred %>% left_join(tbl, by = "cell_type")

tbl <- tbl %>% arrange(match(cell_type, focal_cts))

cat("\n=== THRESHOLD TEST ===\n")
print(as.data.frame(tbl %>% mutate(across(where(is.numeric), ~ round(.x, 3)))),
      row.names = FALSE)
cat("\n  predicted           where the simulation says the top subtype changes\n")
cat("  observed_inferred   where it changes in primary tumours, as measured\n")
if (!is.null(crossC))
  cat("  observed_corrected  the same, after undoing the compression in B\n")
cat("  max_*               the largest binned proportion reached; a\n")
cat("                      prediction beyond it cannot be tested here\n")
cat("\n  Predictions are reported but not drawn: most fall outside the range\n")
cat("  primary tumours reach, and a line at the panel edge would suggest a\n")
cat("  comparison the data cannot support.\n\n")

fwrite(tbl, paste0(out_prefix, "_threshold_test.tsv"), sep = "\t")

# ------------------------------------------------------------
# Save
# ------------------------------------------------------------
save3 <- function(p, base, w, h) {
  # PNG only: the PDF and TIFF versions were never opened
  # PNG only: the PDF and TIFF versions were never opened
  ggsave(paste0(base, ".png"),  p, width = w, height = h,
         units = "in", dpi = 300)
  message("[SAVE] ", base, ".pdf / .png / .tiff")
}

wid <- max(9, 4.0 * length(focal_cts))
save3(pA, out_prefix, wid, 4.2)

if (!is.null(pB) && !is.null(pC))
  save3(pA / pB / pC, paste0(out_prefix, "_COMBINED"), wid, 11)