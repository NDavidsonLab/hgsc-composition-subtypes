#!/usr/bin/env Rscript
# ============================================================
# Driver: Figure 3
#
# Seven plotted panels from five scripts, all reading merged_ALL.csv.
# Panel A, the cohort table, is drawn by hand.
#
#   B      subtype probability against inferred proportion, binned, for
#          the three compartments Figs 2 and 4 also focus on
#   C      the same three pairings as a Spearman correlation within each
#          cohort, with a bootstrap interval
#   D      every compartment against every subtype, in the simulated and
#          the primary tumours
#   E,F,G  epithelial proportion against all four subtypes: pooled, in
#          Schildkraut, and in Schildkraut against the expanded reference
#   H      residuals from a model of subtype probability on all nine
#          proportions
#
# Usage:
#   Rscript scripts/fig3/99_run_Fig3.R <out_dir> [merged_ALL] [fig2_dir]
#
# Example, from the repository root:
#   Rscript scripts/fig3/99_run_Fig3.R results/Fig3_composition
#
# Panel B reads the crossover positions Figure 2 wrote, so Figure 2 runs
# first. Panel D reads a simulated design as well as the primary tumours.
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  cat("\nUsage:\n",
      "  Rscript 99_run_Fig3.R <out_dir> [merged_ALL] [fig2_dir]\n\n",
      "Example:\n",
      "  Rscript 99_run_Fig3.R results/Fig3_composition\n\n", sep = "")
  quit(status = 2, save = "no")
}

out_dir  <- args[1]
merged   <- if (length(args) >= 2) args[2] else
  "data_local/deconvolution/merged/merged_ALL.csv"
fig2_dir <- if (length(args) >= 3) args[3] else "results/Fig2_designs"
sim_res  <- "results/simulation"
prefix   <- file.path(out_dir, "Fig3")

# The expanded reference, deconvolved by Ivich et al. Not produced by
# either pipeline: it was provided, and lives with the other inputs.
ivich <- "data_local/deconvolution/instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx"

need <- c(
  merged      = merged,
  crossovers  = file.path(fig2_dir, "Fig2_crossovers.tsv"),
  simulated   = file.path(sim_res, "subtypes_empirical.csv"),
  ivich       = ivich)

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

# system2 joins these into a command string, so a value containing a
# space arrives as two arguments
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

# ---- B ----
step("Fig 3B: subtype probability against inferred proportion",
     "scripts/fig3/01_fig3B_binned.R",
     "--merged",     merged,
     "--crossovers", need[["crossovers"]],
     "--out_prefix", paste0(prefix, "B"))

# ---- C ----
# The pairings name the compartment as it appears in merged_ALL.csv,
# where the epithelial compartment is still called malignant.
step("Fig 3C: the same pairings within each cohort",
     "scripts/fig3/02_fig3C_percohort.R",
     "--merged",     merged,
     "--pairs",      q("Fibroblast:MES,Monocyte:IMR,malignant:DIF"),
     "--out_prefix", paste0(prefix, "C"))

# ---- D ----
# Both panels are drawn by one call so the colour scale is shared,
# computed from max(|rho|) across the two. Drawn separately they would
# each get their own scale and could not be compared.
step("Fig 3D: every compartment against every subtype",
     "scripts/fig3/03_fig3D_heatmap.R",
     "--in1",     need[["simulated"]],
     "--label1",  q("Simulated tumors"),
     "--in2",     merged,
     "--label2",  q("Real-world tumors"),
     "--out_png", paste0(prefix, "D.png"))

# ---- E, F, G ----
#
# One call, three rows. The script builds them as a single figure with a
# shared axis because that is what makes them readable: row 2 differs
# from row 1 by cohort only, and row 3 from row 2 by reference only, so
# each row isolates one thing. Drawn separately they would each get their
# own scale and the comparison would be by eye.
step("Figs 3E, 3F and 3G: epithelial proportion against subtype",
     "scripts/fig3/04_fig3EFG_scatter.R",
     "--merged",         merged,
     "--focal",          "malignant",
     "--label",          q("All cohorts"),
     "--alt_cohort",     "SCHILDKRAUT",
     "--cohort_label",   q("Schildkraut"),
     "--alt_instaprism", ivich,
     "--alt_label",      q("Schildkraut, expanded reference"),
     "--out_prefix",     paste0(prefix, "EFG"))

# ---- H ----
step("Fig 3H: residuals from the composition model",
     "scripts/fig3/05_fig3H_residual.R",
     "--merged",     merged,
     "--out_prefix", paste0(prefix, "H"))

message("\nFigure 3 complete. Panels written to: ", out_dir)
message("Panel A, the cohort table, is drawn by hand.")