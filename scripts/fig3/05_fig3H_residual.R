#!/usr/bin/env Rscript
# ============================================================
# Figure 3: what composition leaves unexplained
#
# Every panel before this one measures how much of subtype probability
# composition accounts for. This one measures what is left. For each
# tumour, subtype probability is regressed on all cell-type proportions
# at once, and the residual is what composition does not explain.
#
# Two things make the residual worth a panel rather than a footnote.
#
# Its size. If composition determined subtype assignment outright the
# residuals would be small and unstructured. They are neither, and the
# spread is reported here rather than left implicit in an R2 below one.
#
# Its structure. The residual is computed per subtype, so a subtype whose
# probability is well explained by composition has residuals tight around
# zero, while one carrying information composition cannot reach has a
# wide distribution. That difference is the question Figure 4 takes up:
# the residual is not noise, it is a second axis of expression variation,
# and subtype labels read it poorly.
#
# The model includes every compartment simultaneously rather than one at
# a time, so the residual is what NO compartment explains - not what a
# single chosen one misses. One compartment is dropped as a reference
# because proportions sum to one and the full set is singular.
#
# Drawn to match the residual density panels in Figure 5: outlined curves
# with no fill, a light grid, no legend, and both axes to two decimals.
#
# Usage:
#   Rscript plot_Fig3_residual.R \
#     --merged data_local/merged/merged_ALL.csv \
#     --out_prefix results/Fig3_residual
#
#   optional:
#     --style density | box | violin     default density
#     --by_cohort yes                    fit within cohort, then pool the
#                                        residuals, so between-cohort
#                                        differences are not counted as
#                                        unexplained variation
#     --width 7.6 --height 6.2
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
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

INK  <- "grey10"
RULE <- "grey15"
GRID <- "grey92"

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}

merged_in  <- opt("merged", "data_local/merged/merged_ALL.csv")
out_prefix <- opt("out_prefix", "results/Fig3_residual")
style      <- opt("style", "density")
by_cohort  <- identical(opt("by_cohort", NULL), "yes")
w_in       <- as.numeric(opt("width", 7.6))
h_in       <- as.numeric(opt("height", 6.2))

if (!file.exists(merged_in)) stop("Not found: ", merged_in)
if (!style %in% c("density", "box", "violin"))
  stop("--style must be density, box or violin")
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

message("[DATA] ", nrow(m), " tumours, ", length(ct_cols), " compartments, ",
        length(unique(m$dataset)), " cohorts")

# proportions sum to one, so one compartment is dropped to keep the design
# matrix non-singular; endothelial is used, matching the Figure 5 model
ref_ct <- if (any(normalize_celltype(ct_cols) == "Endothelial cell")) {
  ct_cols[normalize_celltype(ct_cols) == "Endothelial cell"][1]
} else {
  ct_cols[length(ct_cols)]
}
pred_ct <- setdiff(ct_cols, ref_ct)
message("[MODEL] reference compartment dropped: ", normalize_celltype(ref_ct))

# ------------------------------------------------------------
# Residuals
# ------------------------------------------------------------
fit_resid <- function(df, st) {
  f <- as.formula(paste0("`", st, "` ~ ",
                         paste0("`", pred_ct, "`", collapse = " + ")))
  fit <- lm(f, data = df)
  data.frame(subtype = st,
             fitted = unname(fitted(fit)),
             resid = unname(residuals(fit)),
             r2 = summary(fit)$r.squared,
             stringsAsFactors = FALSE)
}

res <- if (by_cohort) {
  # fitting within cohort keeps between-cohort differences out of the
  # residual, which would otherwise inflate it
  bind_rows(lapply(unique(m$dataset), function(ds) {
    sub <- m[m$dataset == ds, ]
    if (nrow(sub) < (length(pred_ct) + 5)) {
      message("[SKIP] ", ds, ": too few tumours for a ", length(pred_ct),
              "-term fit")
      return(NULL)
    }
    bind_rows(lapply(sub_cols, function(st) fit_resid(sub, st))) %>%
      mutate(dataset = ds)
  }))
} else {
  bind_rows(lapply(sub_cols, function(st) fit_resid(m, st)))
}

res$subtype <- factor(res$subtype, levels = subtype_levels)

# ------------------------------------------------------------
# Report
# ------------------------------------------------------------
summ <- res %>% group_by(subtype) %>%
  summarise(n = n(),
            r2 = first(r2),
            mean_resid = mean(resid),
            sd_resid = sd(resid),
            iqr_resid = IQR(resid),
            pct_over_0.1 = 100 * mean(abs(resid) > 0.1),
            pct_over_0.2 = 100 * mean(abs(resid) > 0.2),
            .groups = "drop")

cat("\n=== WHAT COMPOSITION LEAVES UNEXPLAINED ===\n")
print(as.data.frame(summ %>%
        mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
cat("\n  r2            variance in subtype probability explained by all\n")
cat("                compartments together\n")
cat("  mean_resid    should be ~0; a non-zero value would mean the fit is\n")
cat("                being pulled by the bounded outcome\n")
cat("  sd_resid      spread of what is left\n")
cat("  pct_over_0.1  tumours whose probability is off by more than 0.1\n")
cat("                after accounting for composition\n")
cat("\n  A subtype with a wide residual carries information no compartment\n")
cat("  reaches. Figure 4 asks what that is.\n\n")

fwrite(summ, paste0(out_prefix, "_summary.tsv"), sep = "\t")
fwrite(res %>% select(subtype, resid), paste0(out_prefix, "_residuals.tsv"),
       sep = "\t")

# ------------------------------------------------------------
# Plot
#
# Matching the Figure 5 residual panels: outlined curves rather than
# filled ones, so four overlapping distributions stay legible; a light
# grid; no legend; and two decimals on both axes.
# ------------------------------------------------------------
base_theme <- theme_classic(base_size = 32) +
  theme(
    panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.0),
    panel.grid.major = element_line(colour = GRID, linewidth = 0.5),
    panel.grid.minor = element_blank(),
    axis.line = element_line(linewidth = 1.0, colour = RULE),
    axis.ticks = element_line(linewidth = 1.0, colour = RULE),
    axis.text = element_text(size = 28, colour = INK),
    axis.title = element_text(size = 30, colour = INK),
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(size = 28, colour = INK),
    plot.margin = margin(14, 20, 14, 14)
  )

xlim_r <- as.numeric(quantile(abs(res$resid), 0.995))

if (style == "density") {
  # compute the densities first so the y breaks can be set explicitly to
  # two decimals rather than left to the default labeller
  dens <- res %>% group_by(subtype) %>%
    group_modify(~ {
      d <- density(.x$resid, adjust = 1.1,
                   from = -xlim_r * 1.05, to = xlim_r * 1.05, n = 512)
      data.frame(x = d$x, y = d$y)
    }) %>% ungroup()

  ymax <- max(dens$y)
  y_brk <- pretty(c(0, ymax), 4)
  y_brk <- y_brk[y_brk <= ymax * 1.02]

  p <- ggplot(dens, aes(x, y, colour = subtype)) +
    geom_vline(xintercept = 0, linetype = "dashed",
               colour = RULE, linewidth = 0.9) +
    geom_line(linewidth = 1.4) +
    scale_colour_manual(values = subtype_colors, breaks = subtype_levels,
                        drop = FALSE) +
    coord_cartesian(xlim = c(-xlim_r, xlim_r), ylim = c(0, ymax * 1.04),
                    expand = FALSE) +
    scale_x_continuous(breaks = c(-round(xlim_r, 1), 0, round(xlim_r, 1)),
                       labels = label_number(accuracy = 0.01)) +
    scale_y_continuous(breaks = y_brk,
                       labels = label_number(accuracy = 0.01)) +
    base_theme +
    labs(x = "Residual subtype probability", y = "Density")

} else {
  p <- ggplot(res, aes(subtype, resid, colour = subtype)) +
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = RULE, linewidth = 0.9)
  p <- if (style == "box") {
    p + geom_boxplot(width = 0.6, outlier.size = 0.5, outlier.alpha = 0.25,
                     fill = NA, linewidth = 1.0)
  } else {
    p + geom_violin(width = 0.85, fill = NA, linewidth = 1.0, trim = TRUE)
  }
  p <- p +
    scale_colour_manual(values = subtype_colors, breaks = subtype_levels,
                        drop = FALSE) +
    coord_cartesian(ylim = c(-xlim_r, xlim_r)) +
    scale_y_continuous(labels = label_number(accuracy = 0.01)) +
    base_theme +
    labs(x = NULL, y = "Residual subtype probability")
}

ggsave(paste0(out_prefix, ".png"),  p, width = w_in, height = h_in,
       units = "in", dpi = 300)

message("[SAVE] ", out_prefix, ".pdf / .png / .tiff  (", w_in, " x ", h_in, " in)")
message("[SAVE] ", out_prefix, "_summary.tsv")