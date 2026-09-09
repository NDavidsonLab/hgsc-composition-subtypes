#!/usr/bin/env Rscript
# ============================================================
# Driver: Figure 4 and its supplementary figures
#
# Replaces 99_run_Fig4_ALL.R, which ran the PCA tables, the loadings
# lollipops and the Hallmark GSEA and stopped there. The lollipops and
# GSEA are now Fig. S12 and are drawn by one script in the supplementary
# directory; the panels Fig. 4 actually uses were being run by hand.
#
# Each step reads what the one before it wrote, so the order is fixed.
# Any step can be re-run alone once the ones above it have run.
#
# Usage:
#   Rscript scripts/fig4/99_run_Fig4.R \
#     <expr_dir> <merged_dir> <out_dir> [top_mad_genes] [n_pcs]
#
# Example:
#   Rscript scripts/fig4/99_run_Fig4.R \
#     data_local/deconvolution_input data_local/merged \
#     results/Fig4_PCA_expression 5000 10
#
# Step 06 needs the simulation outputs. Their locations default to the
# Fig 2 tree and can be overridden without editing this file:
#
#   FIG4_SIM_DIR    default /work/Fig2_BuDDI_simulation/snakemake
#   FIG4_GENE_MAP   default <sim>/../0_data/part_3/features.tsv.gz
#   FIG4_SPEC_DIR   default <sim>/2_outputs/specificity_q50
#   FIG4_TITR_DIR   default <sim>/2_outputs/titration_3
#
# Step 04 excludes two cohorts from the within-cohort refits and names
# the TCGA pair whose patients overlap; override with FIG4_REPRO_EXCLUDE
# and FIG4_REPRO_DEDUP.
#
# Figure 5 reads this output's feature gene list, so Figure 4 runs first.
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  cat("\nUsage:\n",
      "  Rscript 99_run_Fig4.R <expr_dir> <merged_dir> <out_dir> ",
      "[top_mad_genes] [n_pcs]\n\n",
      sep = "")
  quit(status = 2, save = "no")
}

expr_dir      <- args[1]
merged_dir    <- args[2]
out_dir       <- args[3]
top_mad_genes <- if (length(args) >= 4) args[4] else "5000"
n_pcs         <- if (length(args) >= 5) args[5] else "10"

# Step 06 projects the simulated tumors into this coordinate system, so
# it needs the simulation outputs and the gene map that translates them
# into the identifiers the loadings use.
sim_dir   <- Sys.getenv("FIG4_SIM_DIR",
                        "data_local/simulation")
gene_map  <- Sys.getenv("FIG4_GENE_MAP",
                        "data_local/GSE180661/gene_map.tsv")
spec_dir  <- Sys.getenv("FIG4_SPEC_DIR",  file.path(sim_dir, "specificity_q50"))
titr_dir  <- Sys.getenv("FIG4_TITR_DIR",  file.path(sim_dir, "titration_all"))

# cohorts excluded from the within-cohort refits, and the pair whose
# patients overlap, both passed through to step 04
repro_exclude <- Sys.getenv("FIG4_REPRO_EXCLUDE", "GSE32062,GSE49997")
repro_dedup   <- Sys.getenv("FIG4_REPRO_DEDUP",
                            "TCGA.RNASeqV2_eset,TCGA_microarray")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

step <- function(label, script, ...) {
  a <- c(script, ...)
  message("\n", strrep("=", 64))
  message("[STEP] ", label)
  message("[RUN]  Rscript ", paste(a, collapse = " "))
  message(strrep("=", 64))
  st <- system2("Rscript", a, stdout = "", stderr = "")
  if (!identical(st, 0L)) stop("Failed at: ", label, " (exit ", st, ")")
}

# ---- Figure 4 ----
step("01  PCA: loadings, variance explained, feature gene set",
     "scripts/fig4/01_pca.R", expr_dir, merged_dir, out_dir,
     top_mad_genes, n_pcs)

step("02  Fig 4A: tumors in PC space, colored by subtype",
     "scripts/fig4/02_fig4A_pca_subtype.R", merged_dir, out_dir, n_pcs)

step("03  Fig 4B: components against cell type proportions and subtype",
     # five rows, not ten: the panel shows where the compositional
     # structure is, and PC6 onward explain under 7% each
     "scripts/fig4/03_fig4B_celltype_heatmap.R", merged_dir, out_dir, "5")

step("04  Fig 4C: within-cohort loading reproducibility",
     "scripts/fig4/04_fig4C_reproducibility.R", expr_dir, out_dir, "3",
     "--exclude", repro_exclude,
     "--dedup_group", repro_dedup,
     "--top_mad_genes", top_mad_genes)

step("05  Fig 4D: compartment directions in PC space",
     "scripts/fig4/05_fig4D_arrows.R", merged_dir, out_dir)

step("06  Figs 4E and 4F: simulated tumors projected in",
     "scripts/fig4/06_fig4EF_projection.R",
     "--pca_loadings", file.path(out_dir, "pca_loadings_with_genes.tsv"),
     "--pca_genes",    file.path(out_dir, "pca_feature_genes_common.tsv"),
     "--pca_scores",   file.path(out_dir, "pca_scores.tsv"),
     "--gene_map",     gene_map,
     "--specificity_pseudo", file.path(spec_dir, "pseudobulks_df.csv"),
     "--specificity_meta",   file.path(spec_dir, "metadata_df.csv"),
     "--titration_pseudo",   file.path(titr_dir, "pseudobulks_df.csv"),
     "--titration_meta",     file.path(titr_dir, "metadata_df.csv"),
     # panel E shows the three compartments the rest of Fig 4 focuses on;
     # the titration design varies all nine
     "--titr_focal", "Fibroblast,Myeloid.cell,Ovarian.cancer.cell",
     "--out_prefix",   file.path(out_dir, "Fig4EF"))

message("\nFigure 4 complete. Panels and tables: ", out_dir)
message("")
message("The two supplementary figures that read this output are run")
message("separately, once they are wanted:")
message("  Rscript scripts/supp_fig/plot_SuppFig11_pca_structure.R \\")
message("    --pca_scores ", file.path(out_dir, "pca_scores.tsv"), " \\")
message("    --pca_variance ", file.path(out_dir, "pca_variance_explained.tsv"),
        " \\")
message("    --repro ", file.path(out_dir, "Fig4_PC_reproducibility_values.tsv"),
        " \\")
message("    --merged ", file.path(merged_dir, "merged_ALL.csv"), " \\")
message("    --out_prefix results/SuppFig11")
message("")
message("  Rscript scripts/supp_fig/plot_SuppFig12_axis_content.R \\")
message("    ", out_dir, " results 10 6 25")