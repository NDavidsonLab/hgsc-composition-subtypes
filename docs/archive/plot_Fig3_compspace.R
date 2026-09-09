#!/usr/bin/env Rscript
# ============================================================
# Figure 3: subtype calls in compositional space
#
# Every other panel in this figure takes one compartment at a time. This
# one puts two on the axes at once and colours each tumour by the subtype
# it was called, so the question becomes whether the four labels occupy
# distinct compositional territory rather than whether any single
# compartment correlates with any single probability.
#
# Why fibroblast and monocyte, and not fibroblast and malignant. The
# proportions sum to one and the malignant compartment dominates, so
# fibroblast and malignant correlate at about -0.82: plotted against each
# other they collapse onto a diagonal and the panel would look like a
# compositional artefact whatever it actually showed. Fibroblast and
# monocyte correlate at about 0.22, so the two axes carry largely
# independent information. They also drive the two subtypes composition
# explains best - MES and IMR.
#
# On the drawing. At 2,178 tumours the four clouds overlap heavily, and
# opaque points read as a single smear. The points are therefore drawn
# faintly, to show where the mass sits, with the summary carrying the
# signal: a crossbar spanning each subtype's interquartile range on both
# axes, and a filled marker at its median. The overlap is real and the
# panel should not hide it - the claim is that the medians separate, not
# that the groups are disjoint.
#
# What it hands to Figure 4: the reader arrives at the expression PCA
# having already seen subtype labels sorted across a two-dimensional
# space, so the two-axis model there reads as a continuation rather than
# a new idea.
#
# Usage:
#   Rscript plot_Fig3_compspace.R \
#     --merged data_local/merged/merged_ALL.csv \
#     --x monocyte --y fibroblast \
#     --out_prefix results/Fig3_compspace
#
#   optional:
#     --alpha 0.15       point transparency
#     --pt_size 1.4      point size
#     --facet yes        one small panel per subtype
#     --qmax 0.99        axis limits, as a quantile of each compartment
#     --no_points yes    crossbars only
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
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

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}

merged_in  <- opt("merged", "data_local/merged/merged_ALL.csv")
x_in       <- opt("x", "monocyte")
y_in       <- opt("y", "fibroblast")
out_prefix <- opt("out_prefix", "results/Fig3_compspace")
pt_alpha   <- as.numeric(opt("alpha", 0.15))
pt_size    <- as.numeric(opt("pt_size", 1.4))
do_facet   <- identical(opt("facet", NULL), "yes")
no_points  <- identical(opt("no_points", NULL), "yes")
qmax       <- as.numeric(opt("qmax", 0.99))

if (!file.exists(merged_in)) stop("Not found: ", merged_in)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Load
# ------------------------------------------------------------
m <- as.data.frame(fread(merged_in))
sub_cols <- intersect(c("IMR", "DIF", "PRO", "MES"), names(m))
if (length(sub_cols) < 4) stop("Expected IMR/DIF/PRO/MES columns")

find_col <- function(want) {
  drop_cols <- unique(c("dataset", "sample", "sample_global", "subtype",
                        "margin", "consensusOV", "source", "platform", sub_cols))
  ct <- setdiff(names(m), drop_cols)
  ct <- ct[vapply(m[ct], is.numeric, logical(1))]
  hit <- ct[normalize_celltype(ct) == normalize_celltype(want)]
  if (!length(hit))
    stop("'", want, "' not found. Available: ",
         paste(sort(normalize_celltype(ct)), collapse = ", "))
  hit[1]
}

x_col <- find_col(x_in); y_col <- find_col(y_in)
x_lab <- normalize_celltype(x_col); y_lab <- normalize_celltype(y_col)

# the argmax call, taken from the file if present so it matches every
# other panel, otherwise recomputed
call_vec <- if ("subtype" %in% names(m)) {
  as.character(m$subtype)
} else {
  sub_cols[max.col(as.matrix(m[, sub_cols]), ties.method = "first")]
}

d <- data.frame(x = as.numeric(m[[x_col]]),
                y = as.numeric(m[[y_col]]),
                call = call_vec) %>%
  filter(is.finite(x), is.finite(y), call %in% sub_cols)
d$call <- factor(d$call, levels = subtype_levels)

message("[DATA] ", nrow(d), " tumours; x = ", x_lab, ", y = ", y_lab)
message("[CORR] axes correlate at ", round(cor(d$x, d$y), 3),
        " (a strongly negative value would make the panel a diagonal)")

# ------------------------------------------------------------
# Where does each subtype sit?
# ------------------------------------------------------------
cent <- d %>% group_by(call) %>%
  summarise(n = n(),
            x_med = median(x), y_med = median(y),
            x_q1 = quantile(x, 0.25), x_q3 = quantile(x, 0.75),
            y_q1 = quantile(y, 0.25), y_q3 = quantile(y, 0.75),
            .groups = "drop")

cat("\n=== SUBTYPE POSITION IN COMPOSITIONAL SPACE ===\n")
print(as.data.frame(cent %>%
        transmute(call, n,
                  x = sprintf("%.3f (%.3f-%.3f)", x_med, x_q1, x_q3),
                  y = sprintf("%.3f (%.3f-%.3f)", y_med, y_q1, y_q3))),
      row.names = FALSE)
cat(sprintf("\n  x = %s, y = %s; median (interquartile range) by called subtype\n\n",
            x_lab, y_lab))

fwrite(cent, paste0(out_prefix, "_centroids.tsv"), sep = "\t")

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------
xm <- as.numeric(quantile(d$x, qmax))
ym <- as.numeric(quantile(d$y, qmax))

set.seed(1)
dp <- d[sample(nrow(d)), ]   # shuffle so no subtype is drawn last on top

p <- ggplot(dp, aes(x, y))

if (!no_points)
  p <- p + geom_point(aes(colour = call), shape = 16,
                      size = pt_size, alpha = pt_alpha)

p <- p +
  # interquartile range on each axis, then the median
  geom_linerange(data = cent, inherit.aes = FALSE,
                 aes(y = y_med, xmin = x_q1, xmax = x_q3, colour = call),
                 linewidth = 1.7) +
  geom_linerange(data = cent, inherit.aes = FALSE,
                 aes(x = x_med, ymin = y_q1, ymax = y_q3, colour = call),
                 linewidth = 1.7) +
  geom_point(data = cent, inherit.aes = FALSE,
             aes(x_med, y_med, fill = call), shape = 21,
             size = 6.5, stroke = 1.2, colour = INK) +
  scale_fill_manual(values = subtype_colors, breaks = subtype_levels,
                    drop = FALSE) +
  scale_colour_manual(values = subtype_colors, breaks = subtype_levels,
                      drop = FALSE, guide = "none") +
  coord_cartesian(xlim = c(0, xm), ylim = c(0, ym), expand = FALSE) +
  scale_x_continuous(breaks = c(0, xm / 2, xm),
                     labels = label_number(accuracy = 0.01)) +
  scale_y_continuous(breaks = c(0, ym / 2, ym),
                     labels = label_number(accuracy = 0.01)) +
  theme_classic(base_size = 26) +
  theme(
    panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.0),
    axis.line = element_line(linewidth = 1.0, colour = RULE),
    axis.ticks = element_line(linewidth = 1.0, colour = RULE),
    axis.text = element_text(size = 23, colour = INK),
    axis.title = element_text(size = 23, colour = INK),
    legend.position = if (do_facet) "none" else "right",
    legend.title = element_blank(),
    legend.text = element_text(size = 21, colour = INK),
    legend.key = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size = 23, colour = INK),
    plot.margin = margin(12, 16, 12, 12)
  ) +
  guides(fill = guide_legend(override.aes = list(size = 5.5))) +
  labs(x = paste0(x_lab, " proportion"), y = paste0(y_lab, " proportion"))

if (do_facet) p <- p + facet_wrap(~ call, nrow = 1)

w <- if (do_facet) 16 else 8.2
h <- if (do_facet) 5.0 else 6.4

ggsave(paste0(out_prefix, ".pdf"),  p, width = w, height = h,
       units = "in", useDingbats = FALSE)
ggsave(paste0(out_prefix, ".png"),  p, width = w, height = h,
       units = "in", dpi = 300)
ggsave(paste0(out_prefix, ".tiff"), p, width = w, height = h,
       units = "in", dpi = 600, compression = "lzw")

message("[SAVE] ", out_prefix, ".pdf / .png / .tiff")
message("[SAVE] ", out_prefix, "_centroids.tsv")