#!/usr/bin/env Rscript
# ============================================================
# Driver: Figure 3
#
# Runs the five Figure 3 plotting scripts. Panel A, the cohort table, is
# drawn by hand and is not produced here.
#
#   01_fig3B_binned.R       B      subtype probability against inferred
#                                  proportion, binned, for fibroblast,
#                                  monocyte and epithelial cell
#   02_fig3C_percohort.R    C      the same three pairings as R2 within
#                                  each cohort, with bootstrap intervals
#   03_fig3D_heatmap.R      D      every compartment against every
#                                  subtype, simulated and primary tumors
#   04_fig3EFG_scatter.R    E,F,G  epithelial proportion against each
#                                  subtype: all cohorts, Schildkraut, and
#                                  Schildkraut on the expanded reference
#   05_fig3H_residual.R     H      residuals from a model of subtype
#                                  probability on all nine proportions
#
# Inputs, checked before anything is plotted:
#   merged_ALL.csv     primary tumors, from the deconvolution pipeline
#   Fig2BC_crossovers  the Fig. 2 titration crossovers, so Figure 2 runs
#                      first
#   subtypes_empirical the simulated design panel D compares against
#   the expanded reference of Ivich et al., provided rather than produced
#                      by either pipeline
#
# Usage:
#   Rscript scripts/fig3/99_run_Fig3.R <out_dir> [merged_ALL] [fig2_dir] [sim_results]
#
# Example, from the repository root:
#   Rscript scripts/fig3/99_run_Fig3.R results/Fig3_composition
#
# Arguments:
#   out_dir      directory for panels and tables, created if absent.
#                Panels are written inside it as Fig3B.png, Fig3C.png,
#                Fig3D.png, Fig3EFG.png and Fig3H.png.
#   merged_ALL   optional; defaults to
#                data_local/deconvolution/merged/merged_ALL.csv
#   fig2_dir     optional; where Figure 2 was written, defaults to
#                results/Fig2_designs
#   sim_results  optional; defaults to results/simulation
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("\nUsage:\n",
      "  Rscript 99_run_Fig3.R <out_dir> [merged_ALL] [fig2_dir] [sim_results]\n\n",
      "Example:\n",
      "  Rscript 99_run_Fig3.R results/Fig3_composition\n\n", sep = "")
  quit(status = 2, save = "no")
}

out_dir  <- args[1]
merged   <- if (length(args) >= 2) args[2] else
  "data_local/deconvolution/merged/merged_ALL.csv"
fig2_dir <- if (length(args) >= 3) args[3] else "results/Fig2_designs"
sim_res  <- if (length(args) >= 4) args[4] else "results/simulation"
prefix   <- file.path(out_dir, "Fig3")

# Find the plotting scripts beside this driver, so the driver works from
# any working directory (input paths are still relative to where it is
# run, normally the repository root).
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
# The Schildkraut cohort deconvolved against the fourteen-population
# reference of Ivich et al. Not produced by either pipeline: it was
# provided, and lives with the other inputs.
ivich <- "data_local/deconvolution/instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx"

need <- c(
  merged     = merged,
  crossovers = file.path(fig2_dir, "Fig2BC_crossovers.tsv"),
  simulated  = file.path(sim_res, "subtypes_empirical.csv"),
  ivich      = ivich)

missing <- need[!file.exists(need)]
if (length(missing)) {
  message("\n[ERROR] Figure 3 is missing inputs.\n")
  for (n in names(missing)) message("  missing (", n, "): ", missing[[n]])
  message("")
  if ("merged" %in% names(missing))
    message("  merged_ALL.csv: cd deconvolution && snakemake -j 4")
  if ("crossovers" %in% names(missing))
    message("  crossovers: Rscript scripts/fig2/99_run_Fig2.R ", fig2_dir)
  if ("simulated" %in% names(missing))
    message("  simulated designs: cd simulation/snakemake && snakemake -j 1")
  if ("ivich" %in% names(missing))
    message("  the expanded reference is not produced by either pipeline; ",
            "copy it into data_local/deconvolution/")
  message("")
  quit(status = 1, save = "no")
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Run
#
# system2 joins arguments into one command line, so any value containing a
# space is quoted with q(); otherwise "All cohorts" would arrive as two
# arguments.
# ------------------------------------------------------------
q <- function(x) shQuote(x)

step <- function(label, ...) {
  a <- c(...)
  message("\n", strrep("=", 64))
  message("[STEP] ", label)
  message("[RUN]  Rscript ", paste(a, collapse = " "))
  message(strrep("=", 64))
  st <- system2("Rscript", a, stdout = "", stderr = "")
  if (!identical(st, 0L)) stop("Failed at: ", label, " (exit ", st, ")")
}

step("Fig 3B: subtype probability against inferred proportion",
     script("01_fig3B_binned.R"),
     "--merged",     merged,
     "--crossovers", need[["crossovers"]],
     "--out_prefix", paste0(prefix, "B"))

# Compartments are named as in merged_ALL.csv, where the epithelial
# compartment is "malignant".
step("Fig 3C: the same pairings within each cohort",
     script("02_fig3C_percohort.R"),
     "--merged",     merged,
     "--pairs",      "fibroblast:MES,monocyte:IMR,malignant:DIF",
     "--out_prefix", paste0(prefix, "C"))

# Both heatmaps in one call, so they share one color scale.
step("Fig 3D: every compartment against every subtype",
     script("03_fig3D_heatmap.R"),
     "--in1",     need[["simulated"]],
     "--label1",  q("Simulated Tumors"),
     "--in2",     merged,
     "--label2",  q("Primary Tumors"),
     "--out_png", paste0(prefix, "D.png"))

# E, F and G in one call, written as three rows of one image. The script
# adds n to the titles of the first two rows.
step("Figs 3E, 3F and 3G: epithelial proportion against subtype",
     script("04_fig3EFG_scatter.R"),
     "--merged",         merged,
     "--focal",          "malignant",
     "--label",          q("All cohorts"),
     "--alt_cohort",     "SCHILDKRAUT",
     "--cohort_label",   q("Schildkraut"),
     "--alt_instaprism", ivich,
     "--alt_label",      q("Schildkraut, expanded reference (Ivich et al.)"),
     "--out_prefix",     paste0(prefix, "EFG"))

step("Fig 3H: residuals from the composition model",
     script("05_fig3H_residual.R"),
     "--merged",     merged,
     "--out_prefix", paste0(prefix, "H"))

message("\nFigure 3 complete. Panels written to: ", out_dir)
message("Panel 3A, the cohort table, is drawn by hand.")
