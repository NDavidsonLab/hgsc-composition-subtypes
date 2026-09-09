#!/usr/bin/env Rscript
# ============================================================
# Driver: Figure 1
#
# Figure 1 has one plotting script and one hand-drawn panel, so this
# driver exists mainly to check its inputs. Both plotted panels read the
# native and epithelial designs, which the simulation pipeline builds;
# running this does not rebuild them, and a missing one otherwise
# surfaces as a file-not-found partway through.
#
# Usage:
#   Rscript scripts/fig1/99_run_Fig1.R <out_dir> [primary_merged] [sim_results]
#
# Example, from the repository root:
#   Rscript scripts/fig1/99_run_Fig1.R \
#     results/Fig1_mixture \
#     data_local/deconvolution/merged/merged_ALL.csv
#
# out_dir is a directory, created if absent. Panels are written inside it
# as Fig1A2_scatter, Fig1BC_per_patient and so on.
#
# sim_results defaults to results/simulation, where the simulation
# pipeline writes. Pass it only if that pipeline was run elsewhere.
#
# Panel 1A is drawn by hand and is not produced here.
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("\nUsage:\n",
      "  Rscript 99_run_Fig1.R <out_dir> [primary_merged] [sim_results]\n\n",
      "Example:\n",
      "  Rscript 99_run_Fig1.R results/Fig1_mixture ",
      "data_local/deconvolution/merged/merged_ALL.csv\n\n", sep = "")
  quit(status = 2, save = "no")
}

out_dir <- args[1]
primary <- if (length(args) >= 2) args[2] else NA_character_
sim_res <- if (length(args) >= 3) args[3] else "results/simulation"

# out_dir is a directory; the plotting script takes a prefix, so the
# panels land inside it as <out_dir>/Fig1A2_scatter and so on
out_prefix <- file.path(out_dir, "Fig1")

# Each subtype table is self-contained, carrying the design metadata
# alongside the composition and the call, so there is one file per design
# rather than two joined on a positional id.
needed <- c(
  native_merged     = file.path(sim_res, "subtypes_native.csv"),
  epithelial_merged = file.path(sim_res, "subtypes_epithelial.csv"))

missing <- needed[!file.exists(needed)]
if (length(missing)) {
  message("\n[ERROR] Figure 1 needs the reconstituted-tumor designs, which ",
          "the simulation pipeline builds.\n")
  for (n in names(missing)) message("  missing: ", missing[[n]])
  message("\nBuild them:\n")
  message("  cd simulation/snakemake")
  message("  snakemake -j 1 ../../", sim_res, "/subtypes_native.csv \\")
  message("                 ../../", sim_res, "/subtypes_epithelial.csv")
  message("")
  message("  One core: each design holds the whole annotated matrix in")
  message("  memory, so two at once exhausts RAM.")
  message("")
  quit(status = 1, save = "no")
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

a <- c("scripts/fig1/01_fig1_mixture.R",
       "--native_merged",     needed[["native_merged"]],
       "--epithelial_merged", needed[["epithelial_merged"]],
       "--out_prefix",        out_prefix)
# the range table is written only when the primary cohorts are given; it
# is supplementary material rather than a Figure 1 panel
if (!is.na(primary)) a <- c(a, "--primary_merged", primary)

message("\n", strrep("=", 64))
message("[STEP] Figs 1B, 1C and 1D: reconstituted tumors, both builds")
message("[RUN]  Rscript ", paste(a, collapse = " "))
message(strrep("=", 64))

st <- system2("Rscript", a, stdout = "", stderr = "")
if (!identical(st, 0L)) stop("Figure 1 failed (exit ", st, ")")

message("\nFigure 1 complete. Panels written to: ", out_dir)
message("Panel 1A is drawn by hand.")