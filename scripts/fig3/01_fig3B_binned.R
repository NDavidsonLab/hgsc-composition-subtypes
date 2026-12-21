#!/usr/bin/env Rscript
# ============================================================
# Figure 3B: subtype probability against inferred proportion, binned
#
# The primary-tumor counterpart of the titration curves in Fig. 2C. For
# fibroblast, monocyte and epithelial cell, tumors are binned by their
# inferred proportion of that compartment and the mean probability of
# each subtype is drawn per bin, so the curves can be read against the
# simulated ones on the same terms.
#
# Panel:
#
#   Fig3B  one facet per compartment. Twenty bins by quantile of the
#          inferred proportion, so every bin holds a similar number of
#          tumors; bins with fewer than 20 tumors are dropped. Points are
#          bin means of subtype probability, ribbons the 95% confidence
#          interval of the mean.
#
# Inferred proportions and subtype probabilities come from the same
# expression matrix, so they are not independent measurements.
#
# Outputs, named here for --out_prefix results/Fig3_composition/Fig3B:
#
#   Fig3B.png              the panel, PNG at 300 dpi
#   Fig3B_values.tsv       per compartment, bin and subtype: bin midpoint,
#                          n, mean probability and 95% CI
#   Fig3B_crossovers.tsv   per compartment: where the highest-probability
#                          subtype first changes across bins, next to the
#                          crossover from the Fig. 2 titration
#
# The console log prints the observed crossovers reported in the Results
# text (fibroblast, monocyte and epithelial transitions in primary tumors)
# beside the simulated ones.
#
# Usage, from the repository root (normally run through 99_run_Fig3.R):
#
#   Rscript scripts/fig3/01_fig3B_binned.R \
#     --merged     data_local/deconvolution/merged/merged_ALL.csv \
#     --crossovers results/Fig2_designs/Fig2BC_crossovers.tsv \
#     --out_prefix results/Fig3_composition/Fig3B \
#     [--nbins 20] [--min_n 20]
#
# --crossovers is optional; without it the observed crossovers are
# reported alone.
#
# Input format. merged_ALL.csv has one row per tumor: dataset, sample, the
# consensusOV call and margin, the four subtype probabilities (IMR, DIF,
# PRO, MES), and one numeric column per inferred compartment, named as in
# the deconvolution reference (the epithelial compartment is "malignant").
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite
  library(dplyr)
  library(tidyr)        # pivot_longer
  library(ggplot2)
  library(scales)       # label_number for axis labels
  library(grid)         # unit()
})

# ------------------------------------------------------------
# 0. Shared helpers
#
# plot_helpers.R holds the subtype palette (subtype_colors,
# subtype_levels) and apply_hgsc_factors(), which harmonizes subtype and
# cell type names. It may sit beside this script or one level up in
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

merged_file <- opt("merged")
cx_file     <- opt("crossovers")
out_prefix  <- opt("out_prefix", "Fig3B")
n_bins      <- as.integer(opt("nbins", 20))
min_n       <- as.integer(opt("min_n", 20))

if (is.null(merged_file)) stop("--merged is required.")
if (!file.exists(merged_file)) stop("Not found: ", merged_file)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Constants
# ------------------------------------------------------------
INK  <- "gray20"   # text
RULE <- "gray40"   # axis lines, ticks and panel border

# Facet order, the same as Fig. 2B and 2C.
PANEL_ORDER <- c("Fibroblast", "Monocyte", "Epithelial cell")

# Fixed x axis per compartment, so the panel lines up with Fig. 2C. The
# axis runs from PANEL_MIN to at least PANEL_MAX (further if the binned
# data reach beyond it), and only PANEL_BREAKS are labeled.
PANEL_MIN    <- c("Fibroblast" = 0.00, "Monocyte" = 0.00, "Epithelial cell" = 0.40)
PANEL_MAX    <- c("Fibroblast" = 0.25, "Monocyte" = 0.15, "Epithelial cell" = 1.00)
PANEL_BREAKS <- list("Fibroblast"      = c(0, 0.18),
                     "Monocyte"        = c(0, 0.10),
                     "Epithelial cell" = c(0.40, 0.80))

# apply_hgsc_factors() calls the epithelial compartment "Malignant cell";
# the paper calls it "Epithelial cell". The Fig. 2 crossover table may use
# either name, or the single-cell reference's own labels.
to_display <- function(x) {
  x <- as.character(x)
  x[x %in% c("Malignant cell", "malignant", "Ovarian.cancer.cell")] <- "Epithelial cell"
  x[x %in% c("Myeloid.cell", "Monocytes")] <- "Monocyte"
  x
}

theme_fig3 <- function(base_size = 26) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "plain", size = 27, color = INK),
      panel.border = element_rect(fill = NA, color = RULE, linewidth = 0.6),
      axis.line  = element_line(linewidth = 0.6, color = RULE),
      axis.ticks = element_line(linewidth = 0.6, color = RULE),
      axis.text  = element_text(size = 24, color = INK),
      # axis titles are added when the figure is assembled
      axis.title = element_blank(),
      legend.position = "none",
      panel.spacing.x = unit(1.8, "lines"),
      plot.title = element_blank(),
      plot.margin = margin(10, 16, 10, 12)
    )
}

# ------------------------------------------------------------
# 3. Load primary tumors and reshape to one row per tumor, compartment
#    and subtype
# ------------------------------------------------------------
mm <- as.data.frame(fread(merged_file))
sub_cols <- intersect(subtype_levels, names(mm))
if (length(sub_cols) < 4) stop("Expected IMR, DIF, PRO and MES columns.")

# Every numeric column that is not an identifier or a subtype column is a
# compartment.
non_ct  <- c("dataset", "sample", "sample_global", "subtype", "margin",
             "consensusOV", "source", "platform", sub_cols)
ct_cols <- setdiff(names(mm), non_ct)
ct_cols <- ct_cols[vapply(mm[ct_cols], is.numeric, logical(1))]

message("[DATA] ", nrow(mm), " tumors, ", length(ct_cols), " compartments, ",
        length(unique(mm$dataset)), " cohorts")

# merged_ALL.csv has a `subtype` column (the call); it is dropped before
# the probability columns are pivoted into a column of that name.
long <- mm %>%
  select(-any_of(c("subtype", "margin"))) %>%
  pivot_longer(all_of(ct_cols), names_to = "cell_type", values_to = "proportion") %>%
  pivot_longer(all_of(sub_cols), names_to = "subtype", values_to = "probability") %>%
  filter(is.finite(proportion), is.finite(probability)) %>%
  apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
  filter(!is.na(subtype), !is.na(cell_type)) %>%
  mutate(cell_type = to_display(cell_type))

real <- long %>% filter(cell_type %in% PANEL_ORDER)
missing_ct <- setdiff(PANEL_ORDER, unique(real$cell_type))
if (length(missing_ct))
  stop("Not found in ", merged_file, ": ", paste(missing_ct, collapse = ", "))

# ------------------------------------------------------------
# 4. Bin by inferred proportion
#
# ntile() bins by quantile rather than by equal width, so the sparse upper
# tail of each compartment still forms bins that pass min_n.
# ------------------------------------------------------------
agg <- real %>%
  group_by(cell_type) %>%
  mutate(bin = ntile(proportion, n_bins)) %>%
  group_by(cell_type, bin) %>%
  mutate(bin_mid = median(proportion)) %>%
  group_by(cell_type, subtype, bin_mid) %>%
  summarize(n = n(), mean = mean(probability),
            se = sd(probability) / sqrt(n()), .groups = "drop") %>%
  filter(n >= min_n) %>%
  mutate(lo = pmax(0, mean - 1.96 * se),
         hi = pmin(1, mean + 1.96 * se),
         cell_type = factor(cell_type, levels = PANEL_ORDER))
fwrite(agg, paste0(out_prefix, "_values.tsv"), sep = "\t")

# ------------------------------------------------------------
# 5. Observed crossovers, against the simulated ones
#
# The first bin at which the subtype with the highest mean probability
# changes. n_switches counts every change, since binned primary tumors can
# switch back and forth where curves run close together.
# ------------------------------------------------------------
observed <- agg %>%
  group_by(cell_type, bin_mid) %>%
  slice_max(mean, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(cell_type, bin_mid) %>%
  group_by(cell_type) %>%
  summarize(
    switches   = list(which(as.character(subtype)[-1] !=
                            as.character(subtype)[-n()])),
    observed   = if (length(switches[[1]])) bin_mid[switches[[1]][1] + 1] else NA_real_,
    observed_switch = if (length(switches[[1]]))
      paste(as.character(subtype)[switches[[1]][1]], "->",
            as.character(subtype)[switches[[1]][1] + 1]) else NA_character_,
    n_switches = length(switches[[1]]),
    max_binned = max(bin_mid),
    .groups = "drop") %>%
  select(-switches) %>%
  mutate(cell_type = as.character(cell_type))

tbl <- observed
if (!is.null(cx_file)) {
  if (!file.exists(cx_file)) stop("Not found: ", cx_file)
  cx <- as.data.frame(fread(cx_file))
  ct_col <- intersect(c("cell_type", "focal_label", "focal_cell_type"), names(cx))[1]
  if (is.na(ct_col) || !"crossover" %in% names(cx))
    stop(cx_file, " needs a cell_type and a crossover column.")
  simulated <- data.frame(cell_type = to_display(cx[[ct_col]]),
                          simulated_switch = if ("switch" %in% names(cx))
                            as.character(cx$switch) else NA_character_,
                          simulated = as.numeric(cx$crossover)) %>%
    filter(cell_type %in% PANEL_ORDER)
  tbl <- simulated %>% left_join(observed, by = "cell_type")
}
tbl <- tbl %>% arrange(match(cell_type, PANEL_ORDER))

cat("\n=== CROSSOVERS, SIMULATED vs PRIMARY TUMORS ===\n")
print(as.data.frame(tbl %>% mutate(across(where(is.numeric), ~ round(.x, 3)))),
      row.names = FALSE)
cat("\n  simulated   where the Fig. 2 titration's top subtype changes\n")
cat("  observed    first bin where it changes in primary tumors\n")
cat("  max_binned  the largest bin midpoint reached; a simulated crossover\n")
cat("              beyond it has no primary tumors to compare with\n\n")
fwrite(tbl, paste0(out_prefix, "_crossovers.tsv"), sep = "\t")

# ============================================================
# Panel B
# ============================================================

# Invisible points at each facet's fixed minimum and maximum, which force
# the axis out to that range even where the bins stop short of it.
blank <- data.frame(
  cell_type = factor(rep(PANEL_ORDER, each = 2), levels = PANEL_ORDER),
  bin_mid   = as.numeric(rbind(PANEL_MIN[PANEL_ORDER], PANEL_MAX[PANEL_ORDER])),
  mean = NA_real_, lo = NA_real_, hi = NA_real_,
  subtype = factor(subtype_levels[1], levels = subtype_levels))

# Labeled ticks per facet. ggplot passes each facet's (expanded) limits,
# so the facet is identified by the nearest configured maximum.
facet_breaks <- function(lims) {
  hi <- max(lims, na.rm = TRUE)
  hit <- which.min(abs(PANEL_MAX - hi))
  if (abs(PANEL_MAX[hit] - hi) < 0.12) PANEL_BREAKS[[names(PANEL_MAX)[hit]]]
  else pretty(c(0, hi), 3)
}

p <- ggplot(agg, aes(bin_mid, mean, color = subtype, fill = subtype)) +
  geom_blank(data = blank) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.22, color = NA) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 1.5, shape = 16) +
  scale_color_manual(values = subtype_colors, breaks = subtype_levels, drop = FALSE) +
  scale_fill_manual(values = subtype_colors, breaks = subtype_levels, drop = FALSE) +
  facet_wrap(~ cell_type, nrow = 1, scales = "free") +
  coord_cartesian(ylim = c(0, 1), expand = FALSE) +
  scale_x_continuous(labels = label_number(accuracy = 0.01),
                     breaks = facet_breaks,
                     expand = expansion(mult = c(0.035, 0.035))) +
  scale_y_continuous(breaks = c(0, .25, .5, .75, 1), limits = c(0, 1),
                     labels = label_number(accuracy = 0.01), expand = c(0, 0)) +
  theme_fig3() +
  labs(x = NULL, y = NULL)

ggsave(paste0(out_prefix, ".png"), p,
       width = max(9, 4.0 * length(PANEL_ORDER)), height = 4.2,
       units = "in", dpi = 300)
message("[SAVE] ", out_prefix, ".png")
