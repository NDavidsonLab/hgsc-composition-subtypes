#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 7: every compartment against every subtype in the
# unconstrained simulated mixtures
#
# Fig. 2F and 2G plot subtype probability against epithelial fraction;
# this shows all nine compartments. Composition is set by design, so
# nothing here depends on deconvolution.
#
# Panels, each a 4 x 9 grid as in Fig. S2, one point per mixture:
#
#   S7A  uniform composition (the baseline design)
#   S7B  empirical composition, resampled from primary tumors
#
# Outputs, written to [--out_dir] (default results/supp_fig):
#
#   SuppFig7A.png, SuppFig7B.png             PNG at 300 dpi
#   SuppFig7A_stats.tsv, SuppFig7B_stats.tsv per pair: n, R2, slope,
#                                            Spearman rho, p, BH p
#
# Usage, from the repository root (normally run through 99_run_SuppFigs.R):
#
#   Rscript scripts/supp_fig/10_suppfig7_unconstrained_grid.R \
#     [--uniform baseline] [--empirical empirical] \
#     [--out_dir results/supp_fig] [--r2_threshold 0.195]
#
# Inputs: design names, read from results/simulation/subtypes_<design>.csv.
# Either may be passed as none.
# ============================================================

suppressPackageStartupMessages({
  library(tidyr)
  library(grid)
})
.here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
source(file.path(.here, "00_helpers.R"))

uni_design <- opt("uniform", "baseline")
emp_design <- opt("empirical", "empirical")
out_dir    <- opt("out_dir", PATHS$out_dir)
r2_thresh  <- as.numeric(opt("r2_threshold", 0.195))

draw_design <- function(design, label, panel) {
  d <- load_subtypes(subtypes_path(design), label,
                     need = c("id", "cell_type", "cell_type_proportion",
                              "subtype", "values_ov"))
  long <- d %>%
    filter(!is.na(ct), is.finite(cell_type_proportion)) %>%
    distinct(id, cell_type_raw, subtype, .keep_all = TRUE) %>%
    transmute(id, ct, subtype = factor(as.character(subtype), levels = subtype_levels),
              proportion = cell_type_proportion, prob = values_ov)
  message("[", label, "] ", length(unique(long$id)), " mixtures, ",
          length(unique(long$ct)), " compartments")

  stats <- grid_stats(long, r2_thresh, label)
  save_tsv(stats, paste0("SuppFig7", panel, "_stats"), out_dir)
  save_png(compartment_grid(long, stats, dense = TRUE),
           paste0("SuppFig7", panel), 40.0, 19.0, out_dir)
}

if (!identical(tolower(uni_design), "none"))
  draw_design(uni_design, "Uniform composition", "A")
if (!identical(tolower(emp_design), "none"))
  draw_design(emp_design, "Empirical composition", "B")
