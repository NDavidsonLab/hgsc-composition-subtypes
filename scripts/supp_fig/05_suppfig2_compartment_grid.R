#!/usr/bin/env Rscript
# ============================================================
# 05  Supplementary Figure 2: every compartment against every subtype in
#     the reconstituted tumours
#
# The three pairings shown in Figure 1 are the ones that carry signal;
# this shows the other thirty-three so the selection is not taken on
# trust.
#
# Nine compartments against four subtype probabilities, one point per
# patient, R2 annotated. Panels clearing the threshold are drawn in the
# compartment colour with a black outline, fit line and bold label; the
# rest are grey and faded, in the grammar of Fig. 2F and 2G. The grid is
# drawn by compartment_grid() in 00_helpers.R, shared with S7, S9 and S10.
#
# Composition is counted from the cell annotations, not inferred, so
# nothing here depends on deconvolution.
#
# Inputs:
#   results/simulation/subtypes_native.csv       the whole-tumour build
#   results/simulation/subtypes_epithelial.csv   defines the patient set
#
# Outputs (results/supp_fig):
#   SuppFig2.png  SuppFig2_stats.tsv  SuppFig2_values.tsv
#
# Usage (from the repo root):
#   Rscript scripts/supp_fig/05_suppfig2_compartment_grid.R \
#     [--native results/simulation/subtypes_native.csv] \
#     [--donor_subset results/simulation/subtypes_epithelial.csv] \
#     [--out_dir results/supp_fig] [--r2_threshold 0.195]
#
# --donor_subset restricts to the patients Figure 1 uses, so the two
# figures describe the same tumours. Pass "none" to use every native
# patient.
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
  summarise(prob = mean(values_ov), .groups = "drop") %>%
  mutate(subtype = factor(as.character(subtype), levels = subtype_levels))

comp <- d %>% filter(!is.na(ct)) %>%
  distinct(id, cell_type_raw, .keep_all = TRUE) %>%
  group_by(donor, cell_type_raw, ct) %>%
  summarise(proportion = mean(cell_type_proportion), .groups = "drop") %>%
  filter(is.finite(proportion)) %>%
  group_by(donor, ct) %>%
  summarise(proportion = sum(proportion), .groups = "drop")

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