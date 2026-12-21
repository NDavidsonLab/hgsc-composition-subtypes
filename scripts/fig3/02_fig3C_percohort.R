#!/usr/bin/env Rscript
# ============================================================
# Figure 3C: the three Fig. 3B pairings within each cohort
#
# For fibroblast with MES, monocyte with IMR and epithelial cell with DIF,
# the variance in subtype probability explained by compartment proportion
# (R2 from ordinary least squares) is computed within each of the ten
# cohorts and across all 2,161 tumors pooled.
#
# Panel:
#
#   Fig3C  one strip per pairing, one row per cohort, largest cohort at
#          the top. Points are the within-cohort R2, sized by cohort, with
#          bars spanning a 95% bootstrap percentile interval. The dashed
#          line and shaded band are the pooled R2 and its bootstrap
#          interval. Points are filled with the subtype color where the
#          cohort interval excludes the pooled value, and gray where it
#          includes it.
#
# Percentile intervals are used rather than an analytic formula because R2
# is bounded at zero and its sampling distribution is skewed in the small
# cohorts. All strips share one x range (0 to 1) so their strengths can be
# compared directly.
#
# Outputs, named here for --out_prefix results/Fig3_composition/Fig3C:
#
#   Fig3C.png          the panel, PNG at 300 dpi
#   Fig3C_values.tsv   per pairing and cohort: n, R2, bootstrap interval,
#                      and the pooled R2 with its interval
#
# The console log prints the within-cohort ranges reported in the Results
# text.
#
# Usage, from the repository root (normally run through 99_run_Fig3.R):
#
#   Rscript scripts/fig3/02_fig3C_percohort.R \
#     --merged     data_local/deconvolution/merged/merged_ALL.csv \
#     --pairs      "fibroblast:MES,monocyte:IMR,malignant:DIF" \
#     --out_prefix results/Fig3_composition/Fig3C \
#     [--n_boot 2000] [--min_n 30]
#
#   --pairs   compartment:subtype, compartments named as in merged_ALL.csv
#   --n_boot  bootstrap resamples per interval
#   --min_n   cohorts with fewer tumors are left out and named in the log
#
# Input format. merged_ALL.csv, one row per tumor (see 01_fig3B_binned.R).
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite
  library(dplyr)
  library(ggplot2)
  library(patchwork)    # puts the strips in a row
  library(scales)       # label_number for axis labels
  library(grid)         # unit()
})

# ------------------------------------------------------------
# 0. Shared helpers
#
# plot_helpers.R holds the subtype palette (subtype_colors) and
# normalize_celltype(). It may sit beside this script or one level up in
# scripts/.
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

merged_in  <- opt("merged")
pairs_in   <- opt("pairs", "fibroblast:MES,monocyte:IMR,malignant:DIF")
out_prefix <- opt("out_prefix", "Fig3C")
n_boot     <- as.integer(opt("n_boot", 2000))
min_n      <- as.integer(opt("min_n", 30))

if (is.null(merged_in)) stop("--merged is required.")
if (!file.exists(merged_in)) stop("Not found: ", merged_in)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Constants
# ------------------------------------------------------------
INK  <- "black"    # text and point outlines
RULE <- "gray15"   # axis lines, ticks, border, pooled line
X_MAX <- 1.0       # shared x range, 0 to X_MAX

# Cohort labels as in Fig. 3A; any dataset not listed keeps its accession.
COHORT_LABELS <- c(
  "SCHILDKRAUT"        = "Schildkraut",
  "TCGA_microarray"    = "TCGA (array)",
  "TCGA.RNASeqV2_eset" = "TCGA (RNA-seq)"
)

# normalize_celltype() calls the epithelial compartment "Malignant cell";
# the paper calls it "Epithelial cell".
to_display <- function(x) ifelse(x == "Malignant cell", "Epithelial cell", x)

# ------------------------------------------------------------
# 3. Load
# ------------------------------------------------------------
m <- as.data.frame(fread(merged_in))
sub_cols <- intersect(subtype_levels, names(m))
if (length(sub_cols) < 4) stop("Expected IMR, DIF, PRO and MES columns.")

non_ct  <- c("dataset", "sample", "sample_global", "subtype", "margin",
             "consensusOV", "source", "platform", sub_cols)
ct_cols <- setdiff(names(m), non_ct)
ct_cols <- ct_cols[vapply(m[ct_cols], is.numeric, logical(1))]

message("[DATA] ", nrow(m), " tumors, ", length(unique(m$dataset)),
        " cohorts, ", length(ct_cols), " compartments")

# ------------------------------------------------------------
# 4. R2 and its bootstrap interval
# ------------------------------------------------------------
r2_of <- function(x, y) {
  if (length(x) < 3 || sd(x) == 0 || sd(y) == 0) return(NA_real_)
  summary(lm(y ~ x))$r.squared
}

boot_ci <- function(x, y) {
  n <- length(x)
  if (n < 10) return(c(NA_real_, NA_real_))
  vals <- vapply(seq_len(n_boot), function(i) {
    k <- sample.int(n, n, replace = TRUE)
    r2_of(x[k], y[k])
  }, numeric(1))
  vals <- vals[is.finite(vals)]
  if (!length(vals)) return(c(NA_real_, NA_real_))
  unname(quantile(vals, c(0.025, 0.975)))
}

# ------------------------------------------------------------
# 5. One strip: one compartment and subtype, every cohort
# ------------------------------------------------------------
one_strip <- function(ct_raw, st, show_labels) {
  ct <- normalize_celltype(ct_raw)
  ct_match <- ct_cols[normalize_celltype(ct_cols) == ct]
  if (!length(ct_match))
    stop("'", ct_raw, "' not found. Available: ", paste(sort(ct_cols), collapse = ", "))
  if (!st %in% sub_cols)
    stop("Subtype must be one of ", paste(sub_cols, collapse = ", "))

  d <- data.frame(dataset     = as.character(m$dataset),
                  proportion  = as.numeric(m[[ct_match[1]]]),
                  probability = as.numeric(m[[st]])) %>%
    filter(is.finite(proportion), is.finite(probability))

  # pooled across every tumor
  pooled <- r2_of(d$proportion, d$probability)
  pci    <- boot_ci(d$proportion, d$probability)

  # within each cohort
  per <- d %>%
    group_by(dataset) %>%
    summarize(n = n(), r2 = r2_of(proportion, probability), .groups = "drop")
  cis <- lapply(per$dataset, function(ds) {
    s <- d[d$dataset == ds, ]
    boot_ci(s$proportion, s$probability)
  })
  per$lo <- vapply(cis, `[`, numeric(1), 1)
  per$hi <- vapply(cis, `[`, numeric(1), 2)

  small <- per$dataset[per$n < min_n]
  if (length(small))
    message("[DROP] ", ct, ": fewer than ", min_n, " tumors in ",
            paste(small, collapse = ", "))

  # smallest cohort first, which ggplot draws at the bottom
  per <- per %>%
    filter(n >= min_n) %>%
    arrange(n) %>%
    mutate(covers = is.finite(lo) & lo <= pooled & hi >= pooled,
           above  = is.finite(lo) & lo > pooled,
           label  = ifelse(dataset %in% names(COHORT_LABELS),
                           COHORT_LABELS[dataset], dataset))
  per$label <- factor(per$label, levels = per$label)

  title <- paste0(to_display(ct), " – ", st)
  cat(sprintf("\n=== %s ===\n", title))
  print(as.data.frame(per %>%
          transmute(cohort = label, n, r2 = round(r2, 3),
                    ci = sprintf("%.3f-%.3f", lo, hi),
                    vs_pooled = ifelse(covers, "covers",
                                       ifelse(above, "above", "below")))),
        row.names = FALSE)
  cat(sprintf("  pooled R2 = %.3f [%.3f, %.3f] across %d tumors\n",
              pooled, pci[1], pci[2], nrow(d)))
  cat(sprintf("  within-cohort range %.3f to %.3f\n",
              min(per$r2, na.rm = TRUE), max(per$r2, na.rm = TRUE)))

  sub_col <- unname(subtype_colors[st])

  p <- ggplot(per, aes(x = r2, y = label)) +
    # pooled value and its interval, the reference each cohort is read against
    annotate("rect", xmin = pci[1], xmax = pci[2], ymin = -Inf, ymax = Inf,
             fill = "gray50", alpha = 0.12) +
    geom_vline(xintercept = pooled, linetype = "dashed",
               color = RULE, linewidth = 1.0) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y",
                  width = 0.24, color = INK, linewidth = 0.9) +
    # subtype color where the cohort interval excludes the pooled value
    geom_point(aes(size = n, fill = covers), shape = 21,
               color = INK, stroke = 0.8) +
    scale_fill_manual(values = c(`TRUE` = "gray78", `FALSE` = sub_col),
                      guide = "none") +
    scale_size_continuous(range = c(3.6, 9), guide = "none",
                          limits = c(0, max(per$n))) +
    scale_x_continuous(limits = c(0, X_MAX),
                       breaks = c(0, X_MAX / 2, X_MAX),
                       labels = label_number(accuracy = 0.01),
                       expand = expansion(mult = c(0.02, 0.03))) +
    theme_classic(base_size = 26) +
    theme(
      panel.border = element_rect(fill = NA, color = RULE, linewidth = 1.0),
      axis.line  = element_line(linewidth = 1.0, color = RULE),
      axis.ticks = element_line(linewidth = 1.0, color = RULE),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(size = 23, color = INK),
      # cohort names only on the first strip
      axis.text.y = if (show_labels) element_text(size = 23, color = INK)
                    else element_blank(),
      axis.title = element_blank(),
      legend.position = "none",
      plot.title = element_text(size = 22, hjust = 0.5, color = INK,
                                face = "plain"),
      plot.margin = margin(10, 22, 10, if (show_labels) 4 else 22)
    ) +
    labs(title = title)

  list(plot = p,
       table = per %>%
         select(-label) %>%
         mutate(compartment = to_display(ct), subtype = st,
                pooled = pooled, pooled_lo = pci[1], pooled_hi = pci[2]))
}

# ------------------------------------------------------------
# 6. Build the strips
# ------------------------------------------------------------
set.seed(1)   # bootstrap intervals are the same on every run

specs <- lapply(strsplit(trimws(strsplit(pairs_in, ",")[[1]]), ":"), trimws)
built <- lapply(seq_along(specs), function(i)
  one_strip(specs[[i]][1], specs[[i]][2], show_labels = (i == 1)))

fwrite(bind_rows(lapply(built, `[[`, "table")),
       paste0(out_prefix, "_values.tsv"), sep = "\t")

# Equal widths, so the strips' panels are the same size; the cohort names
# on the first strip sit in its left margin.
g <- wrap_plots(lapply(built, `[[`, "plot"), nrow = 1) +
  plot_layout(widths = rep(1, length(built)))

h <- max(6.0, 0.56 * nrow(built[[1]]$table) + 2.0)
w <- 3.4 * length(built) + 2.0
ggsave(paste0(out_prefix, ".png"), g, width = w, height = h,
       units = "in", dpi = 300)
message("[SAVE] ", out_prefix, ".png  (", w, " x ", round(h, 1), " in)")
