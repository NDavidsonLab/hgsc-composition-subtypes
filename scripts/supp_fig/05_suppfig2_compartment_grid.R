#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 2: every compartment against every subtype in the
# reconstituted tumors
#
# Nine counted compartment proportions against the four consensusOV
# probabilities, one point per patient (the mean over that patient's
# replicate mixtures). Figure 1C shows three of these 36 pairings.
#
# Panel:
#
#   S2  4 x 9 grid (subtype rows, compartment columns), R2 of a least
#       squares fit printed in each panel. Panels with R2 > 0.195 are drawn
#       in the darker compartment color with a black outline, fit line and
#       bold label; the rest are faded. Drawn by compartment_grid() in
#       00_helpers.R.
#
# Outputs, written to [--out_dir] (default results/supp_fig):
#
#   SuppFig2.png          PNG at 300 dpi
#   SuppFig2_stats.tsv    per pair: n, R2, slope, Spearman rho, p, BH p
#   SuppFig2_values.tsv   per patient and pair: proportion and probability
#
# Usage, from the repository root (normally run through 99_run_SuppFigs.R):
#
#   Rscript scripts/supp_fig/05_suppfig2_compartment_grid.R \
#     [--native results/simulation/subtypes_native.csv] \
#     [--donor_subset results/simulation/subtypes_epithelial.csv] \
#     [--out_dir results/supp_fig] [--r2_threshold 0.195]
#
# Inputs: the native and epithelial subtype tables from the simulation
# pipeline. --donor_subset restricts to the patients present in the
# epithelial-only build, the set Figure 1 uses; pass none to keep every
# native patient.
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

native_f     <- opt("native", subtypes_path("native"))
donor_subset <- opt("donor_subset", subtypes_path("epithelial"))
out_dir      <- opt("out_dir", PATHS$out_dir)
r2_thresh    <- as.numeric(opt("r2_threshold", 0.195))

# ------------------------------------------------------------
# Load
# ------------------------------------------------------------
d <- load_subtypes(native_f, "native",
                   need = c("id", "cell_type", "cell_type_proportion",
                            "subtype", "values_ov", "donor"))

if (!identical(tolower(donor_subset), "none")) {
  need_file(donor_subset, "the simulation pipeline (simulation/snakemake)")
  keep <- unique(as.character(fread(donor_subset, select = "donor")$donor))
  before <- length(unique(d$donor))
  d <- d %>% filter(donor %in% keep)
  message("[SUBSET] ", length(unique(d$donor)), " of ", before,
          " patients retained")
}

prob <- d %>% distinct(id, subtype, .keep_all = TRUE) %>%
  group_by(donor, subtype) %>%
  summarize(prob = mean(values_ov), .groups = "drop") %>%
  mutate(subtype = factor(as.character(subtype), levels = subtype_levels))

comp <- d %>% filter(!is.na(ct)) %>%
  distinct(id, cell_type_raw, .keep_all = TRUE) %>%
  group_by(donor, cell_type_raw, ct) %>%
  summarize(proportion = mean(cell_type_proportion), .groups = "drop") %>%
  filter(is.finite(proportion)) %>%
  group_by(donor, ct) %>%
  summarize(proportion = sum(proportion), .groups = "drop")

message("[DATA] ", length(unique(prob$donor)), " patients, ",
        length(unique(comp$ct)), " compartments")

comp$ct <- factor(comp$ct, levels = GRID_ORDER)

long <- comp %>% inner_join(prob, by = "donor",
                            relationship = "many-to-many") %>%
  filter(is.finite(proportion), is.finite(prob))

stats <- grid_stats(long, r2_thresh, "counted compartment vs subtype probability")
save_tsv(stats, "SuppFig2_stats", out_dir)
save_tsv(long,  "SuppFig2_values", out_dir)

# 39 points per panel, so the heavier point weights (dense = FALSE)
g <- compartment_grid(long, stats, dense = FALSE)
save_png(g, "SuppFig2", 40.0, 19.0, out_dir)