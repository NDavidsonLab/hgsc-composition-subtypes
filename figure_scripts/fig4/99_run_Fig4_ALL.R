#!/usr/bin/env Rscript
# ============================================================
# Fig4 — DRIVER (run PCA tables + lollipops + Hallmark GSEA)
#   - runs Fig4 scripts in the correct order:
#       (1)   01_pca_loadings_ALL.R
#       (1.5) 04_pca_plots.R
#       (2)   02_lollipop_loadings.R
#       (3)   03_gsea_hallmark_loadings.R
#
#   - passes through common paths + parameters
#
# Usage:
#   Rscript 00_run_Fig4_ALL.R <in_dir> <merged_dir> <out_dir> [top_mad_genes] [n_pcs] [k_lollipop] [top_n_dot] [top_n_table]
#
# Inputs expected in in_dir:
#   bulk_data_<DATASET>.{tsv,csv,txt}[.gz|.bgz]  OR  expression_<DATASET>.{tsv,csv,txt}[.gz|.bgz]
#
# Required in merged_dir:
#   merged_ALL.csv
#
# Outputs in out_dir:
#   - pca_loadings_with_genes.tsv
#   - pca_variance_explained.tsv
#   - pca_loadings_top50pos_top50neg_perPC.tsv
#   - Fig4D_PC1_loadings.pdf/png/tiff + TSV
#   - Fig4F_PC2_loadings.pdf/png/tiff + TSV
#   - Fig4E_GSEA_Hallmark_PC1.tsv + TOP table + dotplot pdf/png/tiff
#   - Fig4G_GSEA_Hallmark_PC2.tsv + TOP table + dotplot pdf/png/tiff
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

usage_and_quit <- function(exit_code = 1L) {
  cat(
    "\n",
    "Usage:\n",
    "  Rscript 00_run_Fig4_ALL.R <in_dir> <merged_dir> <out_dir> [top_mad_genes] [n_pcs] [k_lollipop] [top_n_dot] [top_n_table]\n\n",
    "Example:\n",
    "  Rscript 00_run_Fig4_ALL.R data_local/deconvolution_input data_local/merged results/Fig4_PCA_expression 5000 10 10 6 25\n\n",
    sep = ""
  )
  quit(status = exit_code, save = "no")
}

if (length(args) < 3) {
  message("[ERROR] Missing required arguments.")
  usage_and_quit(2L)
}

in_dir <- args[1]
merged_dir <- args[2]
out_dir <- args[3]

top_mad_genes <- ifelse(length(args) >= 4, as.integer(args[4]), 5000)
n_pcs <- ifelse(length(args) >= 5, as.integer(args[5]), 10)
k_lollipop <- ifelse(length(args) >= 6, as.integer(args[6]), 10)
top_n_dot <- ifelse(length(args) >= 7, as.integer(args[7]), 6)
top_n_table <- ifelse(length(args) >= 8, as.integer(args[8]), 25)

# Assumes driver lives in same folder as the numbered scripts.
this_file <- tryCatch(normalizePath(sys.frames()[[1]]$ofile), error = function(e) NA_character_)
script_dir <- if (!is.na(this_file)) dirname(this_file) else "scripts/fig4"

s01 <- file.path(script_dir, "01_pca_loadings_ALL.R")
s02 <- file.path(script_dir, "02_lollipop_loadings.R")
s03 <- file.path(script_dir, "03_gsea_hallmark_loadings.R")
s04 <- file.path(script_dir, "04_pca_plots.R")

for (s in c(s01, s02, s03, s04)) {
  if (!file.exists(s)) stop("Driver cannot find script: ", s,
                            "\nWorking dir: ", getwd(),
                            "\nLooked in: ", script_dir)
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] Fig4 DRIVER starting")
message("[INFO] in_dir        = ", in_dir)
message("[INFO] merged_dir    = ", merged_dir)
message("[INFO] out_dir       = ", out_dir)
message("[INFO] top_mad_genes = ", top_mad_genes)
message("[INFO] n_pcs         = ", n_pcs)
message("[INFO] k_lollipop    = ", k_lollipop)
message("[INFO] top_n_dot     = ", top_n_dot)
message("[INFO] top_n_table   = ", top_n_table)
message("[INFO] script_dir    = ", script_dir)

run_step <- function(cmd) {
  message("\n[INFO] Running: ", paste(cmd, collapse = " "))
  ret <- system2(command = cmd[1], args = cmd[-1])
  if (!identical(ret, 0L)) stop("Step failed (exit code ", ret, "): ", paste(cmd, collapse = " "))
  invisible(TRUE)
}

# ============================================================
# Step 1: PCA loadings tables
# ============================================================
run_step(c("Rscript", s01, in_dir, merged_dir, out_dir, top_mad_genes, n_pcs))

loadings_path <- file.path(out_dir, "pca_loadings_with_genes.tsv")
if (!file.exists(loadings_path)) stop("Missing expected output after Step 1: ", loadings_path)

# ============================================================
# Step 1.5: PCA plots (Fig4A-C + FigS4 + supp tables)
# ============================================================
run_step(c("Rscript", s04, merged_dir, out_dir, n_pcs))

# ============================================================
# Step 2: Lollipop plots (PC1/PC2)
# ============================================================
run_step(c("Rscript", s02, out_dir, k_lollipop))

# ============================================================
# Step 3: Hallmark GSEA (PC1/PC2)
# ============================================================
run_step(c("Rscript", s03, out_dir, top_n_dot, top_n_table))

message("\n✅ Fig4 DRIVER complete. Outputs in: ", out_dir)
