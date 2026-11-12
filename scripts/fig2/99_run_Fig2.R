#!/usr/bin/env Rscript
# ============================================================
# Driver: Figure 2
#
# Runs the three Figure 2 plotting scripts. Panel A, the design table, is
# drawn by hand and is not produced here.
#
#   01_fig2BCD_designs.R       B, C  titration of one compartment, full
#                                    range and restricted to the range
#                                    primary tumors occupy
#                              D     epithelial donor varied at three
#                                    fixed compositions
#   02_fig2E_site.R            E     anatomical site varied at fixed
#                                    composition and patient
#   03_fig2FG_unconstrained.R  F, G  all nine compartments varied at once,
#                                    drawn uniformly and from primary tumors
#
# Every panel reads designs the simulation pipeline builds. This driver
# does not rebuild them; it checks they exist before anything is plotted,
# since a missing one would otherwise surface as a file-not-found partway
# through.
#
# Usage:
#   Rscript scripts/fig2/99_run_Fig2.R <out_dir> [sim_results] [primary_merged]
#
# Example, from the repository root:
#   Rscript scripts/fig2/99_run_Fig2.R results/Fig2_designs
#
# Arguments:
#   out_dir         directory for panels and tables, created if absent.
#                   Panels are written inside it as Fig2BC.png, Fig2D.png,
#                   Fig2E.png, Fig2F.png and Fig2G.png.
#   sim_results     optional. Where the simulation pipeline wrote its
#                   outputs; defaults to results/simulation.
#   primary_merged  optional. The merged primary-tumor proportions, which
#                   set the shaded range in B and the x range of C;
#                   defaults to data_local/deconvolution/merged/merged_ALL.csv.
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("\nUsage:\n",
      "  Rscript 99_run_Fig2.R <out_dir> [sim_results] [primary_merged]\n\n",
      "Example:\n",
      "  Rscript 99_run_Fig2.R results/Fig2_designs\n\n", sep = "")
  quit(status = 2, save = "no")
}

out_dir <- args[1]
sim_res <- if (length(args) >= 2) args[2] else "results/simulation"
primary <- if (length(args) >= 3) args[3] else
  "data_local/deconvolution/merged/merged_ALL.csv"

# The plotting scripts take a filename prefix rather than a directory, so
# panels land inside out_dir as Fig2BC.png and so on.
prefix <- file.path(out_dir, "Fig2")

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
#
# Each subtype table is self-contained, carrying the composition every
# mixture was built at and what was varied to build it, so there is one
# file per design.
# ------------------------------------------------------------
if (!file.exists(primary))
  stop("Not found: ", primary,
       "\n  Panels B and C shade the range primary tumors occupy, which is ",
       "read from this file.")

needed <- c(
  titration = file.path(sim_res, "subtypes_titration_all.csv"),
  spec_q25  = file.path(sim_res, "subtypes_specificity_q25.csv"),
  spec_q50  = file.path(sim_res, "subtypes_specificity_q50.csv"),
  spec_q75  = file.path(sim_res, "subtypes_specificity_q75.csv"),
  site      = file.path(sim_res, "subtypes_site.csv"),
  uniform   = file.path(sim_res, "subtypes_baseline.csv"),
  empirical = file.path(sim_res, "subtypes_empirical.csv"))

missing <- needed[!file.exists(needed)]
if (length(missing)) {
  message("\n[ERROR] Figure 2 needs designs the simulation pipeline builds.\n")
  for (n in names(missing)) message("  missing: ", missing[[n]])
  message("\nBuild them:\n")
  message("  cd simulation/snakemake")
  message("  snakemake -j 1")
  message("")
  message("  One core: each design holds the whole annotated matrix in")
  message("  memory, so two at once exhausts RAM.")
  message("")
  quit(status = 1, save = "no")
}

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Run
#
# system2 joins arguments into one command line, so any value containing a
# space is quoted with q(); otherwise "Malignant cell" would arrive as two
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

# B, C and D. The three specificity runs are passed together so panel D
# stacks them, one row per epithelial fraction; the labels are the row
# titles, in the same order as the files. --focal uses the single-cell
# reference's own labels (Myeloid.cell is monocyte, Ovarian.cancer.cell is
# epithelial cell); the script relabels them for the panel. All nine
# compartments are Fig. S5.
step("Figs 2B, 2C and 2D: titration and donor identity",
     script("01_fig2BCD_designs.R"),
     "--titration_merged",   needed[["titration"]],
     "--specificity_merged", paste(needed[c("spec_q25", "spec_q50", "spec_q75")],
                                   collapse = ","),
     "--specificity_labels", q("25th pct malignant,Median malignant,75th pct malignant"),
     "--focal",              "Fibroblast,Myeloid.cell,Ovarian.cancer.cell",
     "--limits_from",        primary,
     "--out_prefix",         prefix)

# E. Four patients whose call is the same at every site on the top row,
# four whose call changes with site below.
step("Fig 2E: anatomical site",
     script("02_fig2E_site.R"),
     "--site_merged", needed[["site"]],
     "--out_prefix",  prefix,
     "--n_each", "4", "--nrow", "2", "--ncol", "4")

# F and G, one call: F from the uniform scheme, G from the empirical.
step("Figs 2F and 2G: all compartments varied at once",
     script("03_fig2FG_unconstrained.R"),
     "--uniform",    needed[["uniform"]],
     "--empirical",  needed[["empirical"]],
     "--focal",      q("Malignant cell"),
     "--out_prefix", prefix)

message("\nFigure 2 complete. Panels written to: ", out_dir)
message("Panel 2A, the design table, is drawn by hand.")