#!/usr/bin/env Rscript
# ============================================================
# Fig5 — DRIVER (run pooled PCA, residualization, LODO, ROC,
# density plots, and supplementary residual scatter panels)
#   - runs Fig5 scripts in the correct order:
#       (1) 01_load_and_build_exprz.R
#       (2) 02_pooled_pca_and_residualize.R
#       (3) 03_fig5A_adjR2_probs_by_props.R
#       (4) 04_lodo_models_and_perf_tables.R
#       (5) 05_fig5B_roc_meanSD_and_SuppTableS8.R
#       (6) 06_fig5C_5D_density_PCresid.R
#       (7) 07_resid_scatter_3x3.R
#       (4b) 04b_lodo_gene_sets.R
#       (5b) 05b_roc_gene_sets_meanSD.R
#   - passes through common paths + parameters
#
# Usage:
#   Rscript 99_run_Fig5_ALL.R <merged_all_path> <in_dir> <out_dir> <top_mad_genes> <n_expr_pcs> <celltypes_csv>
#
# Example:
#   Rscript 99_run_Fig5_ALL.R data_local/merged/merged_ALL.csv data_local/deconvolution_input results/Fig5_prediction 5000 10 "T cell,B cell,Monocyte,Dendritic cell,Mast cell,Plasma cell,Endothelial cell,Fibroblast,Malignant cell"
#
# Inputs:
#   - merged_all_path:
#       merged_ALL.csv
#   - in_dir:
#       bulk_data_<DATASET>.{tsv,csv,txt}[.gz|.bgz] OR
#       expression_<DATASET>.{tsv,csv,txt}[.gz|.bgz]
#
# Outputs in out_dir:
#   - objects/inputs_exprz_dt.rds
#   - objects/pooled_pca_dtpc.rds
#   - PC_subtype_partial_eta2.tsv
#   - Fig5A_subtypeprob_R2_by_props.tsv + Fig5A pdf/png
#   - LODO_performance_multinom_and_RF.tsv
#   - LODO_all_probabilities.tsv
#   - Fig5B ROC/AUC tables + SuppTable S8 + ROC pdf/png/tiff
#   - Fig5C/Fig5D density plots pdf/png/tiff
#   - SuppFig5/SuppFig6 residual scatter 3x3 pdf/png/tiff
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

usage_and_quit <- function(exit_code = 1L) {
  cat(
    "\n",
    "Usage:\n",
    "  Rscript 99_run_Fig5_ALL.R <merged_all_path> <in_dir> <out_dir> <top_mad_genes> <n_expr_pcs> <celltypes_csv>\n\n",
    "Example:\n",
    "  Rscript 99_run_Fig5_ALL.R data_local/merged/merged_ALL.csv data_local/deconvolution_input results/Fig5_prediction 5000 10 \"T cell,B cell,Monocyte,Dendritic cell,Mast cell,Plasma cell,Endothelial cell,Fibroblast,Malignant cell\"\n\n",
    sep = ""
  )
  quit(status = exit_code, save = "no")
}

if (length(args) < 6) {
  message("[ERROR] Missing required arguments.")
  usage_and_quit(2L)
}

merged_all_path <- args[1]
in_dir          <- args[2]
out_dir         <- args[3]
top_mad_genes   <- as.integer(args[4])
n_expr_pcs      <- as.integer(args[5])

# Robust to shell splitting on spaces:
celltypes_csv   <- paste(args[6:length(args)], collapse = " ")
# Robust to shell splitting on spaces:
celltypes_csv <- paste(args[6:length(args)], collapse = " ")

# Make input robust to underscores vs spaces
celltypes_csv <- gsub("_", " ", celltypes_csv)

if (is.na(top_mad_genes) || is.na(n_expr_pcs)) {
  stop("top_mad_genes and n_expr_pcs must be integers.")
}

# Assumes driver lives in same folder as the numbered scripts.
this_file <- tryCatch(normalizePath(sys.frames()[[1]]$ofile), error = function(e) NA_character_)
script_dir <- if (!is.na(this_file)) dirname(this_file) else "scripts/fig5"

s01 <- file.path(script_dir, "01_load_and_build_exprz.R")
s02 <- file.path(script_dir, "02_pooled_pca_and_residualize.R")
s03 <- file.path(script_dir, "03_fig5A_adjR2_probs_by_props.R")
s04 <- file.path(script_dir, "04_lodo_models_and_perf_tables.R")
s05 <- file.path(script_dir, "05_fig5B_roc_meanSD_and_SuppTableS8.R")
s06 <- file.path(script_dir, "06_fig5C_5D_density_PCresid.R")
s07 <- file.path(script_dir, "07_resid_scatter_3x3.R")
s04b <- file.path(script_dir, "04b_lodo_gene_sets.R")
s05b <- file.path(script_dir, "05b_roc_gene_sets_meanSD.R")

for (s in c(s01, s02, s03, s04, s04b, s05, s05b, s06, s07)) {
  if (!file.exists(s)) {
    stop(
      "Driver cannot find script: ", s,
      "\nWorking dir: ", getwd(),
      "\nLooked in: ", script_dir
    )
  }
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "objects"), recursive = TRUE, showWarnings = FALSE)

message("[INFO] Fig5 DRIVER starting")
message("[INFO] merged_all_path = ", merged_all_path)
message("[INFO] in_dir          = ", in_dir)
message("[INFO] out_dir         = ", out_dir)
message("[INFO] top_mad_genes   = ", top_mad_genes)
message("[INFO] n_expr_pcs      = ", n_expr_pcs)
message("[INFO] celltypes_csv   = ", celltypes_csv)
message("[INFO] script_dir      = ", script_dir)

run_step <- function(cmd) {
  message("\n[INFO] Running: ", paste(cmd, collapse = " "))
  ret <- system2(command = cmd[1], args = cmd[-1])
  if (!identical(ret, 0L)) {
    stop("Step failed (exit code ", ret, "): ", paste(cmd, collapse = " "))
  }
  invisible(TRUE)
}

# ============================================================
# Step 1: Load inputs and build pooled expression / metadata
# ============================================================
run_step(c(
  "Rscript", s01,
  merged_all_path, in_dir, out_dir,
  as.character(top_mad_genes), as.character(n_expr_pcs)
))

inputs_path <- file.path(out_dir, "objects", "inputs_exprz_dt.rds")
if (!file.exists(inputs_path)) {
  stop("Missing expected output after Step 1: ", inputs_path)
}

# ============================================================
# Step 2: Pooled PCA + residualization + partial eta^2
# ============================================================
run_step(c("Rscript", s02, out_dir))

pooled_pca_path <- file.path(out_dir, "objects", "pooled_pca_dtpc.rds")
if (!file.exists(pooled_pca_path)) {
  stop("Missing expected output after Step 2: ", pooled_pca_path)
}

# ============================================================
# Step 3: Fig5A — adjusted R² of subtype probabilities
# ============================================================
run_step(c("Rscript", s03, out_dir))

# ============================================================
# Step 4: LODO models + performance / probability tables
# ============================================================
run_step(c("Rscript", s04, out_dir))

lodo_path <- file.path(out_dir, "objects", "lodo_perf_prob.rds")
if (!file.exists(lodo_path)) {
  stop("Missing expected output after Step 4: ", lodo_path)
}

# ============================================================
# Step 4b: LODO gene-set benchmarking (Supp Fig S7)
# ============================================================
run_step(c("Rscript", s04b, out_dir))

lodo_gene_sets_path <- file.path(out_dir, "objects", "S7_lodo_gene_sets_perf_prob.rds")
if (!file.exists(lodo_gene_sets_path)) {
  stop("Missing expected output after Step 4b: ", lodo_gene_sets_path)
}

# ============================================================
# Step 5: Fig5B + SuppTable S8 — ROC/AUC summaries
# ============================================================
run_step(c("Rscript", s05, out_dir))

# ============================================================
# Step 5b: ROC/AUC for gene-set LODO (Supp Fig S7)
# ============================================================
run_step(c("Rscript", s05b, out_dir))

# ============================================================
# Step 6: Fig5C/Fig5D — density plots of residual PCs
# ============================================================
run_step(c("Rscript", s06, out_dir))

# ============================================================
# Step 7: SuppFig5/SuppFig6 — 3x3 residual scatter panels
# ============================================================
run_step(c("Rscript", s07, out_dir, celltypes_csv))

message("\n✅ Fig5 DRIVER complete. Outputs in: ", out_dir)
