#!/usr/bin/env Rscript
# scripts/fig5/99_driver_Fig5_optionA.R

args <- commandArgs(trailingOnly = TRUE)

merged_all_path <- args[1]
in_dir          <- args[2]
out_dir         <- args[3]
top_mad_genes   <- as.integer(args[4])
n_expr_pcs      <- as.integer(args[5])

# 9 cell-type columns for the 3x3 supp scatters (comma-separated)
# Example: "T_cell,B_cell,Monocyte,Dendritic_cell,Mast_cell,Plasma_cell,Endothelial_cell,Fibroblast,Malignant_cell"
celltypes_csv   <- args[6]

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cmd <- function(script, ...) {
  a <- c(script, ...)
  message("\n[RUN] Rscript ", paste(a, collapse = " "))
  system2("Rscript", a, stdout = "", stderr = "")
}

cmd("scripts/fig5/01_load_and_build_exprz.R",
    merged_all_path, in_dir, out_dir,
    as.character(top_mad_genes), as.character(n_expr_pcs))

cmd("scripts/fig5/02_pooled_pca_and_residualize.R", out_dir)

cmd("scripts/fig5/03_fig5A_adjR2_probs_by_props.R", out_dir)

cmd("scripts/fig5/04_lodo_models_and_perf_tables.R", out_dir)

cmd("scripts/fig5/05_fig5B_roc_meanSD_and_SuppTableS8.R", out_dir)

cmd("scripts/fig5/06_fig5C_5D_density_PCresid.R", out_dir)

cmd("scripts/fig5/07_suppFig5_6_resid_scatter_3x3.R", out_dir, celltypes_csv)

message("\n✅ Fig5 driver complete. Outputs in: ", out_dir)
