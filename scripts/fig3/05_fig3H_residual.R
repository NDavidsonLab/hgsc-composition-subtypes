#!/usr/bin/env Rscript
# ============================================================
# Figure 3H: subtype probability left unexplained by composition
#
# For each subtype, probability is regressed on all nine inferred
# proportions at once across the 2,161 primary tumors, and the residual is
# what that model leaves. Proportions sum to one, so one compartment
# (endothelial cell) is dropped as the reference and eight enter the model.
#
# Panel:
#
#   Fig3H  density of the residuals, one outlined curve per subtype, with
#          a dashed line at zero
#
# The variance each model explains and the residual standard deviations
# are given in the Fig. 3H legend and the Results text.
#
# Outputs, named here for --out_prefix results/Fig3_composition/Fig3H:
#
#   Fig3H.png              the panel, PNG at 300 dpi
#   Fig3H_summary.tsv      per subtype: n, R2, residual mean, SD and IQR,
#                          and the percentage of tumors off by more than
#                          0.1 and 0.2
#   Fig3H_residuals.tsv    every residual, by subtype
#
# Usage, from the repository root (normally run through 99_run_Fig3.R):
#
#   Rscript scripts/fig3/05_fig3H_residual.R \
#     --merged     data_local/deconvolution/merged/merged_ALL.csv \
#     --out_prefix results/Fig3_composition/Fig3H
#
# Input format. merged_ALL.csv, one row per tumor (see 01_fig3B_binned.R).
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite
  library(dplyr)
  library(ggplot2)
  library(scales)       # label_number for axis labels
  library(grid)         # unit()
})

# ------------------------------------------------------------
# 0. Shared helpers
#
# plot_helpers.R holds the subtype palette (subtype_colors,
# subtype_levels) and normalize_celltype(). It may sit beside this script
# or one level up in scripts/.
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
out_prefix <- opt("out_prefix", "Fig3H")

if (is.null(merged_in)) stop("--merged is required.")
if (!file.exists(merged_in)) stop("Not found: ", merged_in)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Constants
# ------------------------------------------------------------
INK  <- "gray10"   # text
RULE <- "gray15"   # axis lines, ticks, border, zero line
GRID <- "gray92"   # background grid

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

message("[DATA] ", nrow(m), " tumors, ", length(ct_cols), " compartments, ",
        length(unique(m$dataset)), " cohorts")

# Endothelial cell is the dropped reference compartment, as in the
# Fig. 5A model.
ref_ct <- ct_cols[normalize_celltype(ct_cols) == "Endothelial cell"][1]
if (is.na(ref_ct)) stop("No endothelial compartment to use as the reference.")
pred_ct <- setdiff(ct_cols, ref_ct)
message("[MODEL] reference compartment dropped: ", ref_ct,
        "; predictors: ", paste(pred_ct, collapse = ", "))

# ------------------------------------------------------------
# 4. Residuals, one model per subtype
# ------------------------------------------------------------
fit_resid <- function(st) {
  f <- as.formula(paste0("`", st, "` ~ ", paste0("`", pred_ct, "`", collapse = " + ")))
  fit <- lm(f, data = m)
  data.frame(subtype = st, resid = unname(residuals(fit)),
             r2 = summary(fit)$r.squared)
}
res <- bind_rows(lapply(sub_cols, fit_resid))
res$subtype <- factor(res$subtype, levels = subtype_levels)

summ <- res %>%
  group_by(subtype) %>%
  summarize(n = n(),
            r2 = first(r2),
            mean_resid = mean(resid),
            sd_resid = sd(resid),
            iqr_resid = IQR(resid),
            pct_over_0.1 = 100 * mean(abs(resid) > 0.1),
            pct_over_0.2 = 100 * mean(abs(resid) > 0.2),
            .groups = "drop")

cat("\n=== SUBTYPE PROBABILITY ON ALL COMPARTMENTS: R2 AND RESIDUALS ===\n")
print(as.data.frame(summ %>% mutate(across(where(is.numeric), ~ round(.x, 3)))),
      row.names = FALSE)
cat("\n  r2            variance in subtype probability explained by the model\n")
cat("  sd_resid      spread of the residuals\n")
cat("  pct_over_0.1  tumors whose probability is off by more than 0.1\n\n")

fwrite(summ, paste0(out_prefix, "_summary.tsv"), sep = "\t")
fwrite(res %>% select(subtype, resid), paste0(out_prefix, "_residuals.tsv"), sep = "\t")

# ============================================================
# Panel H
# ============================================================

# x range: symmetric, out to the 99.5th percentile of |residual|.
xlim_r <- as.numeric(quantile(abs(res$resid), 0.995))

# Densities computed here rather than by ggplot so the y breaks can be set
# explicitly.
dens <- res %>%
  group_by(subtype) %>%
  group_modify(~ {
    d <- density(.x$resid, adjust = 1.1,
                 from = -xlim_r * 1.05, to = xlim_r * 1.05, n = 512)
    data.frame(x = d$x, y = d$y)
  }) %>%
  ungroup()

ymax  <- max(dens$y)
y_brk <- pretty(c(0, ymax), 4)
y_brk <- y_brk[y_brk <= ymax * 1.02]

p <- ggplot(dens, aes(x, y, color = subtype)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = RULE, linewidth = 0.9) +
  geom_line(linewidth = 1.4) +
  scale_color_manual(values = subtype_colors, breaks = subtype_levels, drop = FALSE) +
  coord_cartesian(xlim = c(-xlim_r, xlim_r), ylim = c(0, ymax * 1.04), expand = FALSE) +
  scale_x_continuous(breaks = c(-round(xlim_r, 1), 0, round(xlim_r, 1)),
                     labels = label_number(accuracy = 0.01)) +
  scale_y_continuous(breaks = y_brk, labels = label_number(accuracy = 0.01)) +
  theme_classic(base_size = 32) +
  theme(
    panel.border = element_rect(fill = NA, color = RULE, linewidth = 1.0),
    panel.grid.major = element_line(color = GRID, linewidth = 0.5),
    panel.grid.minor = element_blank(),
    axis.line  = element_line(linewidth = 1.0, color = RULE),
    axis.ticks = element_line(linewidth = 1.0, color = RULE),
    axis.text  = element_text(size = 28, color = INK),
    axis.title = element_text(size = 30, color = INK),
    legend.position = "none",
    plot.margin = margin(14, 20, 14, 14)
  ) +
  labs(x = "Residual subtype probability", y = "Density")

ggsave(paste0(out_prefix, ".png"), p, width = 7.6, height = 6.2,
       units = "in", dpi = 300)
message("[SAVE] ", out_prefix, ".png")
