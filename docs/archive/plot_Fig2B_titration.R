#!/usr/bin/env Rscript
# ============================================================
# Figure 2: subtype probability as a function of cell-type proportion
# Produces titration panels for ALL NINE cell types, in two ranges:
#
#   full      the whole simulated compositional space
#   observed  restricted to the range primary HGSC tumors occupy
#
# The observed range is the interesting one. If the crossover point —
# where the highest-probability subtype changes — falls INSIDE the
# observed window, then the compositional switch happens where real
# tumors live. That is a stronger statement than the attenuated-R2
# framing, and it is the number worth quoting.
#
# WHAT THIS IS, AND IS NOT
# ------------------------
#   --mode binned (default)
#     Bins the existing pseudobulks by the cell type's proportion and
#     plots the mean subtype probability per bin. The other eight
#     compartments still vary within each bin, so this is a MARGINAL
#     relationship. Say "binned across simulated mixtures", NOT
#     "holding other compartments constant".
#
#   --mode titration
#     For a purpose-built sweep (one compartment stepped, others
#     rescaled proportionally, n replicates per step). Only this mode
#     supports controlled language.
#
# Observed limits: taken from --limits_from (a merged_ALL.csv, using the
# given upper quantile of each cell type's real distribution) or from
# the built-in defaults, which match the existing supplementary figure.
#
# Usage:
#   Rscript plot_Fig2_titration_all.R \
#     data/BuDDI_ConsensusOV_merged.csv \
#     results/Fig2_titration \
#     [--mode binned|titration] [--nbins 20] [--min_n 15] \
#     [--limits_from data_local/merged/merged_ALL.csv] [--limit_q 0.99]
#
# Outputs (<prefix>...):
#   _full.pdf/.tiff/.png        3x3 grid, all nine, full range
#   _observed.pdf/.tiff/.png    3x3 grid, all nine, observed range
#   _<celltype>_full.pdf        individual panels (for figure assembly)
#   _<celltype>_observed.pdf
#   _summary.tsv                span + crossover per cell type per range
#   _values.tsv                 the plotted means and CIs
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
source(file.path(get_script_dir(), "plot_helpers.R"))

# plot_helpers.R has no colour scale for subtype lines; build one from
# the same palette so these panels match every other figure.
scale_color_subtype <- function(...) {
  ggplot2::scale_color_manual(values = subtype_colors,
                              breaks = subtype_levels, drop = FALSE, ...)
}

# --------------------------
# Args
# --------------------------
args <- commandArgs(trailingOnly = TRUE)
get_opt <- function(name, default) {
  i <- which(args == paste0("--", name))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else default
}
flagged <- unlist(lapply(which(grepl("^--", args)), function(i) c(i, i + 1)))
pos <- args[setdiff(seq_along(args), flagged)]

if (length(pos) < 2) {
  stop("Usage:\n  Rscript plot_Fig2_titration_all.R <in_long.csv> <out_prefix> ",
       "[--mode binned|titration] [--nbins N] [--min_n N] ",
       "[--limits_from merged_ALL.csv] [--limit_q 0.99]\n")
}

in_file    <- pos[1]
out_prefix <- pos[2]
mode       <- get_opt("mode", "binned")
nbins      <- as.integer(get_opt("nbins", 20))
min_n      <- as.integer(get_opt("min_n", 15))
limits_from <- get_opt("limits_from", NA_character_)
limit_q    <- as.numeric(get_opt("limit_q", 0.99))

if (!mode %in% c("binned", "titration")) stop("--mode must be 'binned' or 'titration'")
if (!file.exists(in_file)) stop("Input not found: ", in_file)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# --------------------------
# Observed compositional limits
# --------------------------
default_limits <- c(
  "T cell" = 0.35, "B cell" = 0.25, "Monocyte" = 0.40,
  "Dendritic cell" = 0.08, "Mast cell" = 0.06, "Plasma cell" = 0.20,
  "Endothelial cell" = 0.55, "Fibroblast" = 0.70, "Malignant cell" = 1.00
)

if (!is.na(limits_from) && file.exists(limits_from)) {
  message("[LIMITS] Deriving observed ranges from ", limits_from,
          " (q = ", limit_q, ")")
  m <- as.data.frame(fread(limits_from))
  drop <- c("dataset", "sample", "sample_global", "subtype", "margin",
            "IMR", "DIF", "PRO", "MES")
  ct_raw <- setdiff(names(m), drop)
  ct_raw <- ct_raw[vapply(m[ct_raw], is.numeric, logical(1))]
  obs_limits <- setNames(
    vapply(ct_raw, function(cc) unname(quantile(m[[cc]], limit_q, na.rm = TRUE)), numeric(1)),
    normalize_celltype(ct_raw)
  )
  obs_limits <- obs_limits[names(obs_limits) %in% celltype_levels]
  for (nm in setdiff(celltype_levels, names(obs_limits))) {
    obs_limits[nm] <- default_limits[nm]
    message("[LIMITS] ", nm, " not in merged file; using default ", default_limits[nm])
  }
  message("[LIMITS] Observed upper bounds:")
  for (nm in celltype_levels) message(sprintf("   %-18s %.3f", nm, obs_limits[nm]))
} else {
  if (!is.na(limits_from)) message("[LIMITS] ", limits_from, " not found; using defaults.")
  obs_limits <- default_limits
}

# --------------------------
# Read + harmonise
# --------------------------
dat <- as.data.frame(fread(in_file))
req <- c("id", "cell_type", "cell_type_proportion", "subtype", "values_ov")
miss <- setdiff(req, names(dat))
if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "))

dat <- dat %>%
  mutate(cell_type_proportion = suppressWarnings(as.numeric(cell_type_proportion)),
         values_ov = suppressWarnings(as.numeric(values_ov))) %>%
  filter(is.finite(cell_type_proportion), is.finite(values_ov)) %>%
  apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
  filter(!is.na(subtype), !is.na(cell_type))

present <- intersect(celltype_levels, unique(as.character(dat$cell_type)))
message("[INFO] ", length(unique(dat$id)), " pseudobulks; ",
        length(present), " cell types present.")

# --------------------------
# Aggregation for one cell type within one range
# --------------------------
aggregate_ct <- function(ct, xmax) {
  d <- dat %>%
    filter(as.character(cell_type) == ct, cell_type_proportion <= xmax)
  if (!nrow(d)) return(NULL)

  if (mode == "binned") {
    brks <- seq(0, xmax, length.out = nbins + 1)
    b <- cut(d$cell_type_proportion, breaks = brks, include.lowest = TRUE)
    d$x <- (brks[as.integer(b)] + brks[as.integer(b) + 1]) / 2
  } else {
    d$x <- d$cell_type_proportion
  }

  d %>%
    group_by(subtype, x) %>%
    summarise(n = n(), mean = mean(values_ov),
              se = sd(values_ov) / sqrt(n()), .groups = "drop") %>%
    filter(n >= min_n) %>%
    mutate(lo = pmax(0, mean - 1.96 * se),
           hi = pmin(1, mean + 1.96 * se),
           cell_type = ct)
}

# --------------------------
# Crossover detection
# --------------------------
find_crossovers <- function(agg) {
  if (is.null(agg) || !nrow(agg)) return(NULL)
  top <- agg %>% group_by(x) %>% slice_max(mean, n = 1, with_ties = FALSE) %>%
    ungroup() %>% arrange(x)
  if (nrow(top) < 2) return(NULL)
  sw <- which(as.character(top$subtype)[-1] != as.character(top$subtype)[-nrow(top)])
  if (!length(sw)) return(NULL)
  data.frame(
    from = as.character(top$subtype)[sw],
    to   = as.character(top$subtype)[sw + 1],
    at   = round(top$x[sw + 1], 4)
  )
}

# --------------------------
# Panel builder
# --------------------------
make_panel <- function(agg, ct, xmax, shade_to = NA, show_legend = FALSE,
                       show_y = TRUE) {
  x_brk <- if (xmax <= 0.1) c(0, xmax / 2, xmax) else
    c(0, round(xmax / 2, 2), round(xmax, 2))

  p <- ggplot(agg, aes(x = x, y = mean, colour = subtype, fill = subtype))

  # shaded band marking the observed window on full-range panels, so the
  # reader can see the zoomed panel below is a magnification of it
  if (is.finite(shade_to) && shade_to < xmax) {
    p <- p + annotate("rect", xmin = 0, xmax = shade_to, ymin = 0, ymax = 1,
                      fill = "grey50", alpha = 0.10)
  }

  p <- p +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 1.0) +
    geom_point(size = 1.5, shape = 16) +
    scale_color_subtype() +
    scale_fill_subtype() +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(breaks = x_brk, labels = label_number(accuracy = 0.01)) +
    scale_y_continuous(breaks = c(0, 0.25, 0.50, 0.75, 1.00)) +
    theme_scatter_facets(base_size = 18) +
    theme(
      legend.position = if (show_legend) "right" else "none",
      legend.title = element_blank(),
      legend.text = element_text(size = 13, colour = "grey10"),
      legend.key = element_blank(),
      axis.title = element_blank(),
      axis.text.y = if (show_y) element_text(size = 13, colour = "grey10")
                    else element_blank(),
      plot.title = element_text(size = 15, hjust = 0.5, face = "plain",
                                colour = "black")
    ) +
    labs(title = ct)
  p
}

# --------------------------
# Build everything
# --------------------------
all_vals <- list()
all_summary <- list()
panels <- list(full = list(), observed = list())

for (ct in present) {
  ct_max <- max(dat$cell_type_proportion[as.character(dat$cell_type) == ct])
  obs_max <- min(obs_limits[[ct]], ct_max)

  for (rng in c("full", "observed")) {
    xmax <- if (rng == "full") ct_max else obs_max
    agg <- aggregate_ct(ct, xmax)
    if (is.null(agg) || !nrow(agg)) {
      message("[SKIP] ", ct, " / ", rng, ": no bins at min_n = ", min_n)
      next
    }

    agg$range <- rng
    all_vals[[paste(ct, rng)]] <- agg

    sp <- agg %>% group_by(subtype) %>%
      summarise(min_prob = round(min(mean), 3),
                max_prob = round(max(mean), 3),
                span = round(max(mean) - min(mean), 3), .groups = "drop")

    cx <- find_crossovers(agg)
    cx_txt <- if (is.null(cx)) NA_character_ else
      paste(sprintf("%s>%s@%.3f", cx$from, cx$to, cx$at), collapse = "; ")

    all_summary[[paste(ct, rng)]] <- sp %>%
      mutate(cell_type = ct, range = rng, x_max = round(xmax, 4),
             n_steps = length(unique(agg$x)), crossovers = cx_txt)

    panels[[rng]][[ct]] <- make_panel(
      agg, ct, xmax,
      shade_to = if (rng == "full") obs_max else NA,
      show_legend = FALSE, show_y = TRUE
    )

    # individual panel files, for assembling the figure by hand
    ggsave(sprintf("%s_%s_%s.pdf", out_prefix,
                   gsub(" ", "-", tolower(ct)), rng),
           panels[[rng]][[ct]], width = 4.2, height = 3.4,
           units = "in", useDingbats = FALSE)
  }
}

vals <- rbindlist(all_vals, fill = TRUE)
summ <- rbindlist(all_summary, fill = TRUE)
setcolorder(summ, c("cell_type", "range", "x_max", "n_steps", "subtype",
                    "min_prob", "max_prob", "span", "crossovers"))
summ <- summ[order(range, -span)]

fwrite(vals, paste0(out_prefix, "_values.tsv"), sep = "\t")
fwrite(summ, paste0(out_prefix, "_summary.tsv"), sep = "\t")

# --------------------------
# Combined 3x3 grids, one per range, single shared legend
# --------------------------
for (rng in c("full", "observed")) {
  ps <- panels[[rng]]
  if (!length(ps)) next
  ordered <- ps[intersect(celltype_levels, names(ps))]
  # rebuild the first panel with a legend so patchwork can collect one
  first_ct <- names(ordered)[1]
  agg1 <- vals[cell_type == first_ct & range == rng]
  xm <- max(agg1$x)
  ordered[[first_ct]] <- make_panel(as.data.frame(agg1), first_ct, xm,
                                    shade_to = NA, show_legend = TRUE)

  g <- wrap_plots(ordered, ncol = 3) +
    plot_layout(guides = "collect") &
    theme(legend.position = "right")

  ggsave(sprintf("%s_%s.pdf", out_prefix, rng), g,
         width = 13, height = 11, units = "in", useDingbats = FALSE)
  ggsave(sprintf("%s_%s.tiff", out_prefix, rng), g,
         width = 13, height = 11, units = "in", dpi = 600, compression = "lzw")
  ggsave(sprintf("%s_%s.png", out_prefix, rng), g,
         width = 13, height = 11, units = "in", dpi = 300)
  message("[SAVE] ", sprintf("%s_%s.pdf", out_prefix, rng))
}

# --------------------------
# Console report
# --------------------------
cat("\n=== CROSSOVERS ===\n")
cx_tab <- unique(summ[!is.na(crossovers), .(cell_type, range, x_max, crossovers)])
if (nrow(cx_tab)) print(as.data.frame(cx_tab)) else
  cat("None: the highest-probability subtype does not change in any panel.\n")

cat("\n=== LARGEST SPANS (observed range) ===\n")
print(head(as.data.frame(summ[range == "observed", .(cell_type, subtype, span)][order(-span)]), 12))

cat("\n[SAVE] ", out_prefix, "_summary.tsv\n", sep = "")
cat("[SAVE] ", out_prefix, "_values.tsv\n", sep = "")

if (mode == "binned") {
  message("\n[NOTE] mode = binned: other compartments vary within each bin.")
  message("[NOTE] This is a marginal relationship, not a controlled titration.")
}