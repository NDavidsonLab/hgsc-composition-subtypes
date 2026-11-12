#!/usr/bin/env Rscript
# ============================================================
# Driver: Figure 5
#
# Runs the five Figure 5 scripts. Each step reads what the one before it
# wrote, so the order is fixed; any step can be rerun alone once the
# steps above it have run.
#
#   01_build_inputs.R                 analysis table and expression matrix
#   02_fig5A_variance_explained.R  A  variance in subtype probability
#                                     explained by composition
#   03_lodo_models.R                  leave-one-dataset-out classifiers
#   04_fig5BCDE_performance.R  B-E    held-out AUC, per cohort, confusion
#                                     matrix, set against inferred
#                                     composition
#   06_survival_meta.R         F-H    per-cohort Cox models and
#                                     random-effects pooling
#
# Figure 4 must run first: 01 reads its PCA scores and feature genes.
#
# Usage:
#   Rscript scripts/fig5/99_run_Fig5.R \
#     <merged_ALL.csv> <expr_dir> <fig4_dir> <out_dir> \
#     <n_expr_pcs> <sce_dir> <epidata.csv>
#
# Example, from the repository root:
#   Rscript scripts/fig5/99_run_Fig5.R \
#     data_local/merged/merged_ALL.csv \
#     data_local/deconvolution_input \
#     results/Fig4_PCA_expression \
#     results/Fig5_prediction \
#     10 \
#     0_data/sce_objects \
#     data/tissuegrant_epidata_07212023.csv
#
# Two further inputs default to the paths below and can be changed
# without editing this file:
#
#   FIG5_SIM        simulated tumors for panel E
#                   default results/simulation/subtypes_empirical.csv
#   FIG5_GSE140082  GSE140082 survival metadata
#                   default data_local/deconvolution/deconvolution_input/expression_meta_GSE140082.tsv
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7) {
  cat("\nUsage:\n",
      "  Rscript 99_run_Fig5.R <merged_ALL.csv> <expr_dir> <fig4_dir> ",
      "<out_dir> <n_expr_pcs> <sce_dir> <epidata.csv>\n\n", sep = "")
  quit(status = 2, save = "no")
}

merged_all <- args[1]
expr_dir   <- args[2]
fig4_dir   <- args[3]
out_dir    <- args[4]
n_expr_pcs <- args[5]
sce_dir    <- args[6]
epidata    <- args[7]

sim_csv  <- Sys.getenv("FIG5_SIM", "results/simulation/subtypes_empirical.csv")
g140     <- Sys.getenv("FIG5_GSE140082",
                       "data_local/deconvolution/deconvolution_input/expression_meta_GSE140082.tsv")
surv_dir <- file.path(out_dir, "survival")

# Find the scripts beside this driver, so it works from any working
# directory (input paths are still relative to where it is run).
get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
script <- function(name) {
  p <- file.path(get_script_dir(), name)
  if (!file.exists(p)) stop("Not found: ", p)
  p
}

# ------------------------------------------------------------
# Check inputs
# ------------------------------------------------------------
need <- c(merged_all  = merged_all,
          expr_dir    = expr_dir,
          fig4_scores = file.path(fig4_dir, "pca_scores.tsv"),
          fig4_genes  = file.path(fig4_dir, "pca_feature_genes_common.tsv"),
          sce_dir     = sce_dir,
          epidata     = epidata,
          gse140082   = g140,
          simulated   = sim_csv)
missing <- need[!file.exists(need)]
if (length(missing)) {
  message("\n[ERROR] Figure 5 is missing inputs.\n")
  for (n in names(missing)) message("  missing (", n, "): ", missing[[n]])
  message("\n  The Figure 4 tables come from scripts/fig4/99_run_Fig4.R. The simulated")
  message("  tumors and GSE140082 metadata can be pointed elsewhere with FIG5_SIM and")
  message("  FIG5_GSE140082.\n")
  quit(status = 1, save = "no")
}

dir.create(surv_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Run
# ------------------------------------------------------------
step <- function(label, ...) {
  a <- c(...)
  message("\n", strrep("=", 64))
  message("[STEP] ", label)
  message("[RUN]  Rscript ", paste(a, collapse = " "))
  message(strrep("=", 64))
  st <- system2("Rscript", shQuote(a), stdout = "", stderr = "")
  if (!identical(st, 0L)) stop("Failed at: ", label, " (exit ", st, ")")
}

step("01  analysis table and expression matrix",
     script("01_build_inputs.R"), merged_all, fig4_dir, out_dir, n_expr_pcs, expr_dir)

step("02  Fig 5A: variance in subtype probability explained by composition",
     script("02_fig5A_variance_explained.R"), out_dir)

step("03  leave-one-dataset-out classifiers",
     script("03_lodo_models.R"), out_dir)

step("04  Figs 5B-5E: held-out performance",
     script("04_fig5BCDE_performance.R"), out_dir, sim_csv)

step("06  Figs 5F-5H: survival across cohorts",
     script("06_survival_meta.R"), out_dir, sce_dir, epidata, surv_dir,
     "--gse140082_meta", g140)

message("\nFigure 5 complete.")
message("  panels B-E and tables: ", out_dir)
message("  panels F-H and tables: ", surv_dir)
message("\nThe supplementary figures that read this output are run separately:")
message("  Rscript scripts/supp_fig/plot_SuppFig13_prediction_robustness.R \\")
message("    --fig5_dir ", out_dir, " --out_prefix results/SuppFig13 --n_perm 200")
message("  Rscript scripts/supp_fig/plot_SuppFig14_survival_robustness.R \\")
message("    --surv_dir ", surv_dir, " --out_prefix results/SuppFig14")
