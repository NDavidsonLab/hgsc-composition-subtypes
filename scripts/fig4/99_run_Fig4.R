#!/usr/bin/env Rscript
# ============================================================
# Driver: Figure 4
#
# Runs the PCA and the five Figure 4 plotting scripts. Each step reads
# what the one before it wrote, so the order is fixed; any step can be
# rerun alone once the steps above it have run.
#
#   01_pca.R                       the PCA tables every panel reads
#   02_fig4A_pca_subtype.R     A   tumors on PC1 and PC2 by subtype
#   03_fig4B_celltype_heatmap.R B  first five PCs against composition
#                                  and subtype
#   04_fig4C_reproducibility.R C   each PC refitted within each cohort
#   05_fig4D_arrows.R          D   compartment directions in PC space
#   06_fig4EF_projection.R     E,F the Figure 2 designs projected in
#
# Figure 5 reads the feature gene list 01_pca.R writes, so Figure 4 runs
# first.
#
# Usage:
#   Rscript scripts/fig4/99_run_Fig4.R <expr_dir> <merged_dir> <out_dir> \
#     [top_mad_genes] [n_pcs]
#
# Example, from the repository root:
#   Rscript scripts/fig4/99_run_Fig4.R \
#     data_local/deconvolution_input data_local/merged \
#     results/Fig4_PCA_expression 5000 10
#
# Arguments:
#   expr_dir       per-cohort expression matrices
#   merged_dir     the folder holding merged_ALL.csv
#   out_dir        where the PCA tables and the panels are written
#   top_mad_genes  feature genes (default 5000)
#   n_pcs          components computed (default 10)
#
# Step 06 also reads the simulation's pseudobulk matrices and a gene map.
# Their locations default to the paths below and can be changed without
# editing this file:
#
#   FIG4_SIM_DIR   default data_local/simulation
#   FIG4_GENE_MAP  default data_local/GSE180661/gene_map.tsv
#   FIG4_SPEC_DIR  default <FIG4_SIM_DIR>/specificity_q50
#   FIG4_TITR_DIR  default <FIG4_SIM_DIR>/titration_all
#
# FIG4_EXCLUDE (default GSE32062,GSE49997) names the cohorts on disk left
# out of the PCA and the within-cohort refits: the two without
# composition and subtype calls.
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("\nUsage:\n",
      "  Rscript 99_run_Fig4.R <expr_dir> <merged_dir> <out_dir> [top_mad_genes] [n_pcs]\n\n",
      sep = "")
  quit(status = 2, save = "no")
}

expr_dir      <- args[1]
merged_dir    <- args[2]
out_dir       <- args[3]
top_mad_genes <- if (length(args) >= 4) args[4] else "5000"
n_pcs         <- if (length(args) >= 5) args[5] else "10"

sim_dir  <- Sys.getenv("FIG4_SIM_DIR",  "data_local/simulation")
gene_map <- Sys.getenv("FIG4_GENE_MAP", "data_local/GSE180661/gene_map.tsv")
spec_dir <- Sys.getenv("FIG4_SPEC_DIR", file.path(sim_dir, "specificity_q50"))
titr_dir <- Sys.getenv("FIG4_TITR_DIR", file.path(sim_dir, "titration_all"))
exclude  <- Sys.getenv("FIG4_EXCLUDE",  "GSE32062,GSE49997")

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
need <- c(expr_dir   = expr_dir,
          merged     = file.path(merged_dir, "merged_ALL.csv"),
          gene_map   = gene_map,
          spec_pseudo = file.path(spec_dir, "pseudobulks_df.csv"),
          spec_meta   = file.path(spec_dir, "metadata_df.csv"),
          titr_pseudo = file.path(titr_dir, "pseudobulks_df.csv"),
          titr_meta   = file.path(titr_dir, "metadata_df.csv"))
missing <- need[!file.exists(need)]
if (length(missing)) {
  message("\n[ERROR] Figure 4 is missing inputs.\n")
  for (n in names(missing)) message("  missing (", n, "): ", missing[[n]])
  message("\n  The simulation inputs can be pointed elsewhere with FIG4_SIM_DIR,")
  message("  FIG4_SPEC_DIR, FIG4_TITR_DIR and FIG4_GENE_MAP.\n")
  quit(status = 1, save = "no")
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Run
# ------------------------------------------------------------
step <- function(label, ...) {
  a <- c(...)
  message("\n", strrep("=", 64))
  message("[STEP] ", label)
  message("[RUN]  Rscript ", paste(a, collapse = " "))
  message(strrep("=", 64))
  st <- system2("Rscript", a, stdout = "", stderr = "")
  if (!identical(st, 0L)) stop("Failed at: ", label, " (exit ", st, ")")
}

step("01  PCA tables",
     script("01_pca.R"), expr_dir, merged_dir, out_dir, top_mad_genes, n_pcs,
     "--exclude", exclude)

step("02  Fig 4A: tumors on PC1 and PC2 by subtype",
     script("02_fig4A_pca_subtype.R"), merged_dir, out_dir)

# five rows: PC6 onward each explain under 7%
step("03  Fig 4B: components against composition and subtype",
     script("03_fig4B_celltype_heatmap.R"), merged_dir, out_dir, "5")

step("04  Fig 4C: within-cohort reproducibility",
     script("04_fig4C_reproducibility.R"), expr_dir, out_dir, "3",
     "--exclude", exclude)

step("05  Fig 4D: compartment directions",
     script("05_fig4D_arrows.R"), merged_dir, out_dir)

# Panel E shows the three compartments the rest of the paper focuses on;
# the titration design varies all nine.
step("06  Figs 4E and 4F: simulated tumors projected in",
     script("06_fig4EF_projection.R"),
     "--pca_loadings", file.path(out_dir, "pca_loadings_with_genes.tsv"),
     "--pca_genes",    file.path(out_dir, "pca_feature_genes_common.tsv"),
     "--pca_scores",   file.path(out_dir, "pca_scores.tsv"),
     "--pca_variance", file.path(out_dir, "pca_variance_explained.tsv"),
     "--gene_map",     gene_map,
     "--specificity_pseudo", need[["spec_pseudo"]],
     "--specificity_meta",   need[["spec_meta"]],
     "--titration_pseudo",   need[["titr_pseudo"]],
     "--titration_meta",     need[["titr_meta"]],
     "--titr_focal",   "Fibroblast,Myeloid.cell,Ovarian.cancer.cell",
     "--primary",      need[["merged"]],
     "--out_prefix",   file.path(out_dir, "Fig4"))

message("\nFigure 4 complete. Panels and tables in: ", out_dir)
message("\nThe supplementary figures that read this output are run separately:")
message("  Rscript scripts/supp_fig/plot_SuppFig11_pca_structure.R \\")
message("    --pca_scores ",   file.path(out_dir, "pca_scores.tsv"), " \\")
message("    --pca_variance ", file.path(out_dir, "pca_variance_explained.tsv"), " \\")
message("    --repro ",        file.path(out_dir, "Fig4C_values.tsv"), " \\")
message("    --merged ",       need[["merged"]], " \\")
message("    --out_prefix results/SuppFig11")
message("  Rscript scripts/supp_fig/plot_SuppFig12_axis_content.R ", out_dir, " results 10 6 25")
