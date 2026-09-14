#!/usr/bin/env Rscript
# ============================================================
# 12  Supplementary Figure 9: every compartment against every subtype in
#     the primary tumors
#
# Figure 3 shows three compartment and subtype pairings in primary
# tumors; this shows all thirty-six, so the selection is checkable. It is
# the inferred-composition counterpart of Fig. S2.
#
# Panels, in the grammar of Fig. S2 and S7:
#   A  all cohorts pooled
#   B  Schildkraut alone, the cohort carrying the survival analysis and
#      the expanded-reference comparison in Fig. S10
#
# Composition here is inferred rather than counted or set, and the
# proportions and the subtype probabilities come from one expression
# matrix, so the magnitudes are expected to exceed those in Fig. S2.
#
# Input:
#   data_local/deconvolution/merged/merged_ALL.csv   one row per tumor,
#   the four subtype probability columns and one column per compartment
#
# Outputs (results/supp_fig):
#   SuppFig9A.png  SuppFig9B.png
#   SuppFig9A_stats.tsv  SuppFig9B_stats.tsv
#
# Usage (from the repo root):
#   Rscript scripts/supp_fig/12_suppfig9_primary_grid.R \
#     [--merged data_local/deconvolution/merged/merged_ALL.csv] \
#     [--cohort SCHILDKRAUT] [--cohort_col dataset] \
#     [--out_dir results/supp_fig] [--r2_threshold 0.195]
#
# --cohort names the cohort drawn in panel B; pass none for A only.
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

merged_in   <- opt("merged", PATHS$merged_all)
cohort_pick <- opt("cohort", "SCHILDKRAUT")
cohort_col  <- opt("cohort_col", "dataset")
out_dir     <- opt("out_dir", PATHS$out_dir)
r2_thresh   <- as.numeric(opt("r2_threshold", 0.195))

need_file(merged_in, "the deconvolution pipeline (deconvolution/)")
SUB_COLS <- c("IMR", "DIF", "PRO", "MES")
BULK_DISPLAY <- setNames(names(BULK_COL), unname(BULK_COL))

to_long <- function(m, label) {
  ct_cols <- intersect(names(BULK_DISPLAY), names(m))
  if (!length(ct_cols))
    stop(label, ": no compartment columns. Have: ", paste(names(m), collapse = ", "))
  have_sub <- intersect(SUB_COLS, names(m))
  if (length(have_sub) < 4)
    stop(label, ": needs the four subtype probability columns, found ",
         paste(have_sub, collapse = ", "))
  message("[", label, "] ", nrow(m), " tumors, ", length(ct_cols), " compartments")

  m %>%
    mutate(.row = row_number()) %>%
    select(.row, all_of(ct_cols), all_of(SUB_COLS)) %>%
    pivot_longer(all_of(ct_cols), names_to = "col", values_to = "proportion") %>%
    pivot_longer(all_of(SUB_COLS), names_to = "subtype", values_to = "prob") %>%
    mutate(ct = unname(BULK_DISPLAY[col]),
           subtype = factor(subtype, levels = subtype_levels)) %>%
    filter(is.finite(proportion), is.finite(prob), !is.na(ct))
}

draw <- function(m, label, panel) {
  long  <- to_long(m, label)
  stats <- grid_stats(long, r2_thresh, label)
  save_tsv(stats, paste0("SuppFig9", panel, "_stats"), out_dir)
  save_png(compartment_grid(long, stats, dense = TRUE),
           paste0("SuppFig9", panel), 40.0, 19.0, out_dir)
}

full <- as.data.frame(fread(merged_in))
draw(full, "All cohorts", "A")

if (!identical(tolower(cohort_pick), "none") && nzchar(cohort_pick)) {
  if (!(cohort_col %in% names(full)))
    stop("No '", cohort_col, "' column, so panel B cannot be subset.")
  one <- full[toupper(as.character(full[[cohort_col]])) == toupper(cohort_pick), ]
  if (!nrow(one))
    stop("No tumors with ", cohort_col, " == ", cohort_pick, ". Values: ",
         paste(unique(full[[cohort_col]]), collapse = ", "))
  draw(one, cohort_pick, "B")
}
