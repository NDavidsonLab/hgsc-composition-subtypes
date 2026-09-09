#!/usr/bin/env Rscript
# ============================================================
# Driver: Figure 2
#
# Six plotted panels from three scripts, all reading designs the
# simulation pipeline built. Panel A, the design table, is drawn by hand.
#
#   B, C  titration of one compartment: the full range with the range
#         primary tumours occupy shaded, and the same restricted to it
#   D     epithelial donor varied at three fixed compositions
#   E     anatomical site varied at fixed composition and patient
#   F, G  all nine compartments at once, drawn uniformly and drawn from
#         primary tumour compositions
#
# Usage:
#   Rscript scripts/fig2/99_run_Fig2.R <out_dir> [sim_results] [primary_merged]
#
# Example, from the repository root:
#   Rscript scripts/fig2/99_run_Fig2.R results/Fig2_designs
#
# sim_results defaults to results/simulation, primary_merged to the
# deconvolution pipeline's merged_ALL.csv, which panels B and C read to
# shade the range primary tumors occupy.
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
prefix  <- file.path(out_dir, "Fig2")

if (!file.exists(primary))
  stop("Not found: ", primary,
       "\n  Panels B and C shade the range primary tumors occupy, which is ",
       "read from this file.")

# Each subtype table is self-contained, carrying the composition every
# mixture was built at and what was varied to build it, so there is one
# file per design rather than two joined on a positional id.
needed <- c(
  titration   = file.path(sim_res, "subtypes_titration_all.csv"),
  spec_q25    = file.path(sim_res, "subtypes_specificity_q25.csv"),
  spec_q50    = file.path(sim_res, "subtypes_specificity_q50.csv"),
  spec_q75    = file.path(sim_res, "subtypes_specificity_q75.csv"),
  site        = file.path(sim_res, "subtypes_site.csv"),
  uniform     = file.path(sim_res, "subtypes_baseline.csv"),
  empirical   = file.path(sim_res, "subtypes_empirical.csv"))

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

# system2 joins these into a command string, so a value containing a
# space arrives as two arguments. --focal "Epithelial cell" would be read
# as --focal Epithelial, with "cell" as a positional argument.
q <- function(x) shQuote(x)

step <- function(label, script, ...) {
  a <- c(script, ...)
  message("\n", strrep("=", 64))
  message("[STEP] ", label)
  message("[RUN]  Rscript ", paste(a, collapse = " "))
  message(strrep("=", 64))
  st <- system2("Rscript", a, stdout = "", stderr = "")
  if (!identical(st, 0L)) stop("Failed at: ", label, " (exit ", st, ")")
}

# ---- B, C, D ----
# The three specificity runs are passed together so panel D stacks them,
# one row per epithelial fraction.
# --limits_from is what shades the range primary tumors occupy in panel
# B and defines the window panel C zooms to, so the two panels agree by
# construction rather than by both being set to the same number.
step("Figs 2B, 2C and 2D: titration and donor identity",
     "scripts/fig2/01_fig2BCD_designs.R",
     "--titration_merged",   needed[["titration"]],
     "--specificity_merged", paste(needed[c("spec_q25","spec_q50","spec_q75")],
                                   collapse = ","),
     # no spaces: system2 splits arguments on whitespace, so "25th pct"
     # would arrive as two arguments and the label count would not match
     # the file count
     "--specificity_labels", "25th,Median,75th",
     # Panels B and C show the three compartments Fig 3 and Fig 4 also
     # focus on; all nine are Fig S5. --focal matches the reference's own
     # labels rather than the names used in the paper, so Myeloid.cell is
     # Monocyte and Ovarian.cancer.cell is Epithelial cell. The script
     # relabels them for the panel.
     "--focal",              "Fibroblast,Myeloid.cell,Ovarian.cancer.cell",
     "--limits_from",        primary,
     "--out_prefix",         prefix)

# ---- E ----
# four patients whose call is the same at every site on the top row,
# four whose call depends on the site below, the most-sampled patients
# first
step("Fig 2E: anatomical site",
     "scripts/fig2/02_fig2E_site.R",
     needed[["site"]],
     prefix,
     "--n_each", "4", "--nrow", "2", "--ncol", "4")

# ---- F and G ----
# One call per scheme. The letter comes from the prefix, since the script
# draws the same panel from whichever table it is given.
step("Fig 2F: uniform composition",
     "scripts/fig2/03_fig2FG_unconstrained.R",
     "--uniform",     needed[["uniform"]],
     "--focal",       q("Malignant cell"),
     "--out_prefix",  paste0(prefix, "F"))

step("Fig 2G: empirical composition",
     "scripts/fig2/03_fig2FG_unconstrained.R",
     "--empirical",   needed[["empirical"]],
     "--focal",       q("Malignant cell"),
     "--out_prefix",  paste0(prefix, "G"))

message("\nFigure 2 complete. Panels written to: ", out_dir)
message("Panel A, the design table, is drawn by hand.")