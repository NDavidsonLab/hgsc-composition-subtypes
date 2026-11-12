#!/usr/bin/env Rscript
# ============================================================
# Driver: Figure 1
#
# Runs 01_fig1_mixture.R, which draws panels B, C and D. Panel A is drawn
# by hand and is not produced here.
#
# All three plotted panels read the native and epithelial-only designs,
# which the simulation pipeline builds. This driver does not rebuild
# them. Its main job is to check they exist before anything is plotted,
# since a missing one would otherwise surface as a file-not-found partway
# through.
#
# Usage:
#   Rscript scripts/fig1/99_run_Fig1.R <out_dir> [primary_merged] [sim_results]
#
# Example, from the repository root:
#   Rscript scripts/fig1/99_run_Fig1.R \
#     results/Fig1_mixture \
#     data_local/deconvolution/merged/merged_ALL.csv
#
# Arguments:
#   out_dir         directory for panels and tables, created if absent.
#                   Panels are written inside it as Fig1B.png, Fig1C.png
#                   and Fig1D.png, with their tables alongside.
#   primary_merged  optional. The merged primary-tumor proportions; adds
#                   the compositional range table (Fig1_range.tsv).
#   sim_results     optional. Where the simulation pipeline wrote its
#                   outputs; defaults to results/simulation.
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

# The plotting script takes a filename prefix rather than a directory, so
# panels land inside out_dir as Fig1B.png and so on.
out_prefix <- file.path(out_dir, "Fig1")

# Find the plotting script beside this driver, so the driver works from
# any working directory (input paths are still relative to where it is
# run, normally the repository root).
get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
plot_script <- file.path(get_script_dir(), "01_fig1_mixture.R")
if (!file.exists(plot_script)) stop("Not found: ", plot_script)

# ------------------------------------------------------------
# Check inputs
#
# Each subtype table is self-contained, carrying the design metadata
# alongside the composition and the call, so there is one file per
# design rather than two joined on a positional id.
# ------------------------------------------------------------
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

if (!is.na(primary) && !file.exists(primary))
  message("[WARN] ", primary, " not found; the range table will be skipped.")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Run
# ------------------------------------------------------------
a <- c(plot_script,
       "--native_merged",     needed[["native_merged"]],
       "--epithelial_merged", needed[["epithelial_merged"]],
       "--out_prefix",        out_prefix)
# The range table is supplementary material, not a Figure 1 panel, so it
# is written only when the primary cohorts are given.
if (!is.na(primary)) a <- c(a, "--primary_merged", primary)

message("\n", strrep("=", 64))
message("[STEP] Figs 1B, 1C and 1D: reconstituted tumors, both builds")
message("[RUN]  Rscript ", paste(a, collapse = " "))
message(strrep("=", 64))

st <- system2("Rscript", a, stdout = "", stderr = "")
if (!identical(st, 0L)) stop("Figure 1 failed (exit ", st, ")")

message("\nFigure 1 complete. Panels written to: ", out_dir)
message("Panel 1A is drawn by hand.")