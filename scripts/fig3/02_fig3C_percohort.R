#!/usr/bin/env Rscript
# ============================================================
# Figure 3: is the association driven by any one cohort?
#
# The pooled estimate rests on 2,178 tumours, but two cohorts supply
# nearly half of them. A pooled R2 is therefore compatible with a strong
# relationship in a couple of large cohorts and none in the rest. This
# panel separates those cases: one row per cohort, the association
# measured within it, against the pooled value as a reference line.
#
# What to read from it. Points on both sides of the pooled line with
# overlapping intervals means the relationship holds throughout. Points
# consistently ABOVE the line - which is what these data show - means
# pooling dilutes the association, because it adds platform and batch
# variation absent within any single cohort. Either pattern supports
# pooling; points below the line in the small cohorts would not.
#
# Intervals are bootstrap percentile intervals rather than an analytic
# formula, because R2 is bounded at zero and its sampling distribution is
# skewed in the small cohorts, which is exactly where the question bites.
#
# All strips share one x range so their relative strengths are
# comparable: scaling each to its own maximum made a weak association
# look as strong as the strongest one.
#
# Usage:
#   Rscript plot_Fig3_percohort.R \
#     --merged data_local/merged/merged_ALL.csv \
#     --pairs "Fibroblast:MES,Monocyte:IMR,malignant:DIF" \
#     --out_prefix results/Fig3_percohort
#
#   single strip:
#     --focal malignant --subtype MES
#
#   optional:
#     --metric r2 | rho     default r2, to match the scatter panels
#     --x_max 1.0           shared upper limit
#     --n_boot 2000
#     --min_n 30            cohorts below this are dropped, and named
#     --short_names no      keep the accessions instead of author labels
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

INK  <- "black"
RULE <- "grey15"

# How the field refers to these cohorts, and shorter than the accessions
NICE_NAMES <- c(
  "SCHILDKRAUT"        = "Schildkraut",
  "TCGA_microarray"    = "TCGA (array)",
  "TCGA.RNASeqV2_eset" = "TCGA (RNA-seq)",
  "GSE140082"          = "ICON7",
  "GSE26712"           = "Bonome",
  "GSE9891"            = "Tothill",
  "E.MTAB.386"         = "Bentink",
  "PMID17290060"       = "Dressman",
  "GSE18520"           = "Mok",
  "GSE240929"          = "GSE240929"
)

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}

merged_in  <- opt("merged", "data_local/merged/merged_ALL.csv")
focal_in   <- opt("focal", "malignant")
want_sub   <- opt("subtype", "MES")
pairs_in   <- opt("pairs", NULL)
out_prefix <- opt("out_prefix", "results/Fig3_percohort")
metric     <- opt("metric", "r2")
n_boot     <- as.integer(opt("n_boot", 2000))
min_n      <- as.integer(opt("min_n", 30))
X_MAX      <- as.numeric(opt("x_max", 1.0))
short_nm   <- !identical(opt("short_names", NULL), "no")

if (!file.exists(merged_in)) stop("Not found: ", merged_in)
if (!metric %in% c("r2", "rho")) stop("--metric must be r2 or rho")
if (!is.finite(X_MAX) || X_MAX <= 0) X_MAX <- 1.0
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Load
# ------------------------------------------------------------
m <- as.data.frame(fread(merged_in))
sub_cols <- intersect(c("IMR", "DIF", "PRO", "MES"), names(m))
if (length(sub_cols) < 4) stop("Expected IMR/DIF/PRO/MES columns")

drop_cols <- unique(c("dataset", "sample", "sample_global", "subtype",
                      "margin", "consensusOV", "source", "platform", sub_cols))
ct_cols <- setdiff(names(m), drop_cols)
ct_cols <- ct_cols[vapply(m[ct_cols], is.numeric, logical(1))]

message("[DATA] ", nrow(m), " tumours, ", length(unique(m$dataset)),
        " cohorts, ", length(ct_cols), " cell types")
message("[SCALE] shared x range: 0 to ", X_MAX)

# ------------------------------------------------------------
# Statistic and bootstrap
# ------------------------------------------------------------
calc <- function(x, y) {
  if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) return(NA_real_)
  if (metric == "r2") summary(lm(y ~ x))$r.squared
  else suppressWarnings(cor(x, y, method = "spearman"))
}

boot_ci <- function(x, y, B = n_boot) {
  n <- length(x)
  if (n < 10) return(c(NA_real_, NA_real_))
  vals <- vapply(seq_len(B), function(i) {
    k <- sample.int(n, n, replace = TRUE)
    calc(x[k], y[k])
  }, numeric(1))
  vals <- vals[is.finite(vals)]
  if (!length(vals)) return(c(NA_real_, NA_real_))
  unname(quantile(vals, c(0.025, 0.975)))
}

# ------------------------------------------------------------
# One strip
# ------------------------------------------------------------
one_strip <- function(focal_raw, sub_raw, show_labels, panel_title) {
  focal <- normalize_celltype(focal_raw)
  ct_match <- ct_cols[normalize_celltype(ct_cols) == focal]
  if (!length(ct_match))
    stop("'", focal, "' not found. Available: ",
         paste(sort(normalize_celltype(ct_cols)), collapse = ", "))
  if (!sub_raw %in% sub_cols)
    stop("subtype must be one of ", paste(sub_cols, collapse = ", "))

  d <- data.frame(dataset = as.character(m$dataset),
                  proportion = as.numeric(m[[ct_match[1]]]),
                  probability = as.numeric(m[[sub_raw]])) %>%
    filter(is.finite(proportion), is.finite(probability))

  pooled <- calc(d$proportion, d$probability)
  pci <- boot_ci(d$proportion, d$probability)

  per <- d %>% group_by(dataset) %>%
    summarise(n = n(), est = calc(proportion, probability), .groups = "drop")

  cis <- lapply(per$dataset, function(ds) {
    ss <- d[d$dataset == ds, ]
    boot_ci(ss$proportion, ss$probability)
  })
  per$lo <- vapply(cis, function(z) z[1], numeric(1))
  per$hi <- vapply(cis, function(z) z[2], numeric(1))

  small <- per$dataset[per$n < min_n]
  if (length(small))
    message("[DROP] ", focal, ": below n = ", min_n, ": ",
            paste(small, collapse = ", "))

  per <- per %>% filter(n >= min_n) %>% arrange(n)
  per$covers <- is.finite(per$lo) & per$lo <= pooled & per$hi >= pooled
  per$above  <- is.finite(per$lo) & per$lo > pooled

  cat(sprintf("\n=== %s vs %s ===\n", toupper(focal), sub_raw))
  print(as.data.frame(per %>%
          transmute(dataset, n, est = round(est, 3),
                    ci = sprintf("%.3f-%.3f", lo, hi),
                    vs_pooled = ifelse(covers, "covers",
                                ifelse(above, "above", "below")))),
        row.names = FALSE)
  cat(sprintf("  pooled %s = %.3f [%.3f, %.3f] across %d tumours\n",
              toupper(metric), pooled, pci[1], pci[2], nrow(d)))
  cat(sprintf("  %d cover the pooled value, %d sit above it, %d below\n",
              sum(per$covers, na.rm = TRUE), sum(per$above, na.rm = TRUE),
              sum(!per$covers & !per$above, na.rm = TRUE)))

  lab <- if (short_nm)
    unname(ifelse(per$dataset %in% names(NICE_NAMES),
                  NICE_NAMES[per$dataset], per$dataset))
  else per$dataset
  per$label <- factor(lab, levels = lab)

  sub_col <- unname(subtype_colors[sub_raw])
  if (is.na(sub_col)) sub_col <- "grey40"

  p <- ggplot(per, aes(x = est, y = label)) +
    # the pooled estimate and its interval, as the reference the cohorts
    # are read against
    annotate("rect", xmin = pci[1], xmax = pci[2], ymin = -Inf, ymax = Inf,
             fill = "grey50", alpha = 0.12) +
    geom_vline(xintercept = pooled, linetype = "dashed",
               colour = RULE, linewidth = 1.0) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y",
                  width = 0.24, colour = INK, linewidth = 0.9) +
    # cohorts whose interval excludes the pooled value carry the subtype
    # colour; those consistent with it stay grey, so the eye goes to the
    # departures rather than to ten identical dots
    geom_point(aes(size = n, fill = covers), shape = 21,
               colour = INK, stroke = 0.8) +
    scale_fill_manual(values = c(`TRUE` = "grey78", `FALSE` = sub_col),
                      guide = "none") +
    scale_size_continuous(range = c(3.6, 9), guide = "none",
                          limits = c(0, max(per$n))) +
    scale_x_continuous(limits = c(0, X_MAX),
                       breaks = c(0, X_MAX / 2, X_MAX),
                       labels = label_number(accuracy = 0.01),
                       expand = expansion(mult = c(0.02, 0.03))) +
    theme_classic(base_size = 26) +
    theme(
      panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.0),
      axis.line = element_line(linewidth = 1.0, colour = RULE),
      axis.ticks = element_line(linewidth = 1.0, colour = RULE),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(size = 23, colour = INK),
      axis.text.y = if (show_labels) element_text(size = 23, colour = INK)
                    else element_blank(),
      axis.title = element_blank(),
      legend.position = "none",
      plot.title = element_text(size = 22, hjust = 0.5, colour = INK,
                                face = "plain"),
      plot.margin = margin(10, 22, 10, if (show_labels) 4 else 22)
    ) +
    labs(title = panel_title)

  list(plot = p,
       table = per %>% mutate(focal = focal, subtype = sub_raw,
                              pooled = pooled,
                              pooled_lo = pci[1], pooled_hi = pci[2]))
}

# ------------------------------------------------------------
# Build one strip, or a row of them
# ------------------------------------------------------------
set.seed(1)

specs <- if (is.null(pairs_in)) {
  list(c(focal_in, want_sub))
} else {
  lapply(strsplit(trimws(strsplit(pairs_in, ",")[[1]]), ":"), trimws)
}
message("[STRIPS] ", length(specs), ": ",
        paste(vapply(specs, function(s) paste(s, collapse = " vs "),
                     character(1)), collapse = "; "))

built <- lapply(seq_along(specs), function(i) {
  sp <- specs[[i]]
  one_strip(sp[1], sp[2], show_labels = (i == 1),
            panel_title = paste0(normalize_celltype(sp[1]), " \u2013 ", sp[2]))
})

fwrite(bind_rows(lapply(built, function(b) b$table)),
       paste0(out_prefix, "_values.tsv"), sep = "\t")

plots <- lapply(built, function(b) b$plot)

# Equal widths: giving the first strip more space to fit its labels made
# its PANEL wider too, so the three were not comparable. The label column
# lives in the left margin instead.
g <- if (length(plots) > 1) {
  wrap_plots(plots, nrow = 1) + plot_layout(widths = rep(1, length(plots)))
} else plots[[1]]

# taller than wide per strip, so each reads as a stout rectangle
n_rows <- nrow(built[[1]]$table)
h <- max(6.0, 0.56 * n_rows + 2.0)
w <- if (length(plots) > 1) 3.4 * length(plots) + 2.0 else 7.0

ggsave(paste0(out_prefix, ".png"),  g, width = w, height = h,
       units = "in", dpi = 300)

message("[SAVE] ", out_prefix, ".pdf / .png / .tiff  (", w, " x ",
        round(h, 1), " in)")
message("[SAVE] ", out_prefix, "_values.tsv")