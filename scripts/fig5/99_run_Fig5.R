#!/usr/bin/env Rscript
# ============================================================
# Driver: Figure 5 and its supplementary figures
#
# Replaces 99_driver_Fig5_optionA.R, which called the residualized-PC
# pipeline (02, 06, 07, 08 in the old numbering) and never ran the
# survival half. Those steps are deleted; the survival scripts are here.
#
# Each step reads what the one before it wrote, so the order is fixed.
# Any step can be re-run alone once the ones above it have run.
#
# Usage:
#   Rscript scripts/fig5/99_run_Fig5.R \
#     <merged_ALL.csv> <expr_dir> <fig4_dir> <out_dir> \
#     <n_expr_pcs> <sce_dir> <epidata.csv>
#
# Example:
#   Rscript scripts/fig5/99_run_Fig5.R \
#     data_local/merged/merged_ALL.csv \
#     data_local/deconvolution_input \
#     results/Fig4_PCA_expression \
#     results/Fig5_prediction \
#     10 \
#     0_data/sce_objects \
#     data/tissuegrant_epidata_07212023.csv \
#     200
#
# The top-MAD gene count is not an argument here: the feature set is the
# one Figure 4 selected, read from fig4_dir, so the two figures cannot
# diverge.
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

surv_dir <- file.path(out_dir, "survival")

for (d in c(out_dir, file.path(out_dir, "objects"), surv_dir))
  dir.create(d, recursive = TRUE, showWarnings = FALSE)

step <- function(label, script, ...) {
  a <- c(script, ...)
  message("\n", strrep("=", 64))
  message("[STEP] ", label)
  message("[RUN]  Rscript ", paste(a, collapse = " "))
  message(strrep("=", 64))
  st <- system2("Rscript", a, stdout = "", stderr = "")
  if (!identical(st, 0L)) stop("Failed at: ", label, " (exit ", st, ")")
}

# ---- Figure 5 ----
step("01  inputs: expression matrix, proportions, sample table",
     "scripts/fig5/01_build_inputs.R",
     merged_all, fig4_dir, out_dir, n_expr_pcs, expr_dir)

step("02  Fig 5A: variance in subtype probability explained by composition",
     "scripts/fig5/02_fig5A_variance_explained.R", out_dir)

step("03  leave-one-dataset-out model fits",
     "scripts/fig5/03_lodo_models.R", out_dir)

step("04  Figs 5B-5E: performance, per cohort, confusion, ceiling",
     # panel E needs a design whose composition is set rather than
     # inferred, to fit the same model on known proportions
     "scripts/fig5/04_fig5BCDE_performance.R", out_dir,
     "results/simulation/subtypes_empirical.csv")

step("05  Schildkraut survival models",
     "scripts/fig5/05_survival_schildkraut.R", out_dir, epidata, surv_dir)

step("06  Figs 5F and 5H: per-cohort Cox and random-effects pooling",
     "scripts/fig5/06_survival_meta.R", out_dir, sce_dir, epidata, surv_dir)

message("\nFigure 5 complete.")
message("  panels and tables: ", out_dir)
message("  survival:          ", surv_dir)
message("")
message("The two supplementary figures that read this output are run")
message("separately, once they are wanted:")
message("  Rscript scripts/supp_fig/plot_SuppFig13_prediction_robustness.R \\")
message("    --fig5_dir ", out_dir, " --out_prefix results/SuppFig13 \\")
message("    --n_perm 200")
message("")
message("  Rscript scripts/supp_fig/plot_SuppFig14_survival_robustness.R \\")
message("    --surv_dir ", surv_dir, " --out_prefix results/SuppFig14")
