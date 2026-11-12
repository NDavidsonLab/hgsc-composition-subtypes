#!/usr/bin/env Rscript
# ============================================================
# Driver: Supplementary Figures S1 to S14
#
# Runs the three preparation steps where their outputs are missing or
# older than their inputs, then every plotting script:
#
#   01_build_h5ad_GSE217517.py            GSE217517 h5ad and titration, for
#                                         the S5A strip row (opt-in, hours)
#   02_extract_sc_metadata.py             cell metadata, for S1
#   03_deconvolution_recovery.R           InstaPrism recovery, for S4C, S4D
#   04_suppfig1_reference.R               S1   the single-cell reference
#   05_suppfig2_compartment_grid.R        S2   36 pairings, reconstituted tumors
#   06_suppfig3_margins.R                 S3   call margin, two builds
#   07_suppfig4_range.R                   S4   composition range and recovery
#   08_suppfig5_titration.R               S5   nine titrations, saturation
#   09_suppfig6_malignant_identity.R      S6   donor and site at fixed composition
#   10_suppfig7_unconstrained_grid.R      S7   36 pairings, uniform and empirical
#   11_suppfig8_cohorts.R                 S8   the primary cohorts
#   12_suppfig9_primary_grid.R            S9   36 pairings, primary tumors
#   13_suppfig10_ivich.R                  S10  the expanded reference
#   14_suppfig11_pca_structure.R          S11  cohort and platform in the PCA
#   15_suppfig12_axis_content.R           S12  loadings and Hallmark GSEA
#   16_suppfig13_prediction_robustness.R  S13  prediction robustness
#   17_suppfig14_survival_robustness.R    S14  survival robustness
#
# Each figure is independent: a figure missing a required input is skipped
# with the reason, a failure is recorded and the run carries on. The
# summary at the end lists each step as ok, skipped or FAILED, and the exit
# status is non-zero if anything failed. Outputs go to results/supp_fig.
#
# This does not build the simulation designs, the deconvolution merge, or
# the Figure 4 and 5 outputs; missing ones are named before anything runs.
#
# Usage, from the repository root, inside the analysis image:
#
#   Rscript scripts/supp_fig/99_run_SuppFigs.R \
#     [--only 1,4,5]          plot only these figures, and run only the
#                             preparation steps they need
#     [--force]               rerun 02 and 03 even if their outputs are
#                             current
#     [--build_gse217517]     build the GSE217517 h5ad, titration and
#                             subtype table where missing (hours)
#     [--gse217517_dir /refs/GSE217517]
#     [--n_perm 200]          permutations for S13C
#
# See supp_fig_run.txt for what each figure reads.
# ============================================================

if (!dir.exists("scripts/supp_fig"))
  stop("Run this from the repository root (the directory holding scripts/).")

args <- commandArgs(trailingOnly = TRUE)
opt  <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args) && !startsWith(args[i[1] + 1], "--"))
    args[i[1] + 1] else d
}
flag <- function(n) any(args == paste0("--", n))

only      <- opt("only", NULL)
force     <- flag("force")
build_gse <- flag("build_gse217517")
gse_dir   <- opt("gse217517_dir", "/refs/GSE217517")
n_perm    <- opt("n_perm", "200")

FIGS <- if (is.null(only)) 1:14 else as.integer(trimws(strsplit(only, ",")[[1]]))
want <- function(fig) fig %in% FIGS

SD  <- "scripts/supp_fig"
SIM <- "data_local/simulation"
RES <- "results/simulation"
MERGED <- "data_local/deconvolution/merged/merged_ALL.csv"
IVICH  <- "data_local/deconvolution/instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx"
F4  <- "results/Fig4_PCA_expression"
F5  <- "results/Fig5_prediction"
subtypes <- function(d) file.path(RES, paste0("subtypes_", d, ".csv"))


# ------------------------------------------------------------
# Bookkeeping
# ------------------------------------------------------------
log_rows <- list()
record <- function(step, status, note = "", mins = NA_real_)
  log_rows[[length(log_rows) + 1]] <<- data.frame(step = step, status = status,
                                                  minutes = round(mins, 1), note = note)

run <- function(step, label, cmd, cmd_args) {
  message("\n", strrep("=", 64), "\n[STEP] ", step, "  ", label, "\n[RUN]  ",
          cmd, " ", paste(cmd_args, collapse = " "), "\n", strrep("=", 64))
  t0 <- Sys.time()
  # system2 hands its arguments to a shell, so each is quoted: labels
  # with spaces and cohort names with parentheses otherwise split or break
  st <- tryCatch(system2(cmd, shQuote(cmd_args), stdout = "", stderr = ""),
                 error = function(e) 1L)
  mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  ok <- identical(as.integer(st), 0L)
  record(step, if (ok) "ok" else "FAILED", if (ok) "" else paste("exit", st), mins)
  ok
}
skip <- function(step, why) {
  message("\n[SKIP] ", step, ": ", why)
  record(step, "skipped", why)
}
missing_of <- function(files) files[!file.exists(files)]
stale <- function(out, inputs) {
  if (!file.exists(out)) return(TRUE)
  inputs <- inputs[file.exists(inputs)]
  length(inputs) && any(file.mtime(inputs) > file.mtime(out))
}

# ------------------------------------------------------------
# Preflight: inputs this driver does not build
# ------------------------------------------------------------
external <- list(
  "simulation pipeline (simulation/snakemake)" =
    c(file.path(SIM, "SingleCell.h5ad"),
      subtypes(c("native", "epithelial", "titration_all", "specificity_q50",
                 "specificity_noeq", "site", "baseline", "empirical")),
      file.path(SIM, "titration_all", c("pseudobulks_df.csv", "prop_df.csv"))),
  "deconvolution pipeline (deconvolution/)" = MERGED,
  "provided, copy into data_local/deconvolution" = IVICH,
  "scripts/fig4" = file.path(F4, c("pca_scores.tsv", "pca_variance_explained.tsv",
                                   "pca_loadings_with_genes.tsv")),
  "scripts/fig5" = c(file.path(F5, "LODO_all_probabilities.tsv"),
                     file.path(F5, "objects", "inputs_exprz_dt.rds"),
                     file.path(F5, "survival"))
)
cat("\n=== INPUTS BUILT ELSEWHERE ===\n")
any_missing <- FALSE
for (src in names(external)) {
  miss <- missing_of(external[[src]])
  if (length(miss)) {
    any_missing <- TRUE
    cat("  missing, from ", src, ":\n", paste0("    ", miss, collapse = "\n"), "\n", sep = "")
  }
}
if (!any_missing) cat("  all present\n")
anchors <- c("titration_q25_all", "titration_q50_all", "titration_q75_all",
             "titration_gse217517")
a_miss <- anchors[!file.exists(subtypes(anchors))]
if (length(a_miss))
  cat("  optional, S5 strip rows that will be left out: ",
      paste(a_miss, collapse = ", "), "\n", sep = "")
cat("\n  figures: ", paste(FIGS, collapse = ", "), "\n", sep = "")

# ------------------------------------------------------------
# 01  GSE217517: h5ad, titration, subtype table (opt-in; S5 only)
# ------------------------------------------------------------
gse_h5ad  <- file.path(SIM, "SingleCell_GSE217517.h5ad")
gse_table <- subtypes("titration_gse217517")
if (want(5) && build_gse) {
  if (!file.exists(gse_h5ad) || force) {
    if (!dir.exists(gse_dir)) {
      skip("01", paste0(gse_dir, " not found; mount the GSE217517 data there ",
                        "or pass --gse217517_dir"))
    } else {
      run("01", "GSE217517 annotated h5ad", "python3",
          c(file.path(SD, "01_build_h5ad_GSE217517.py"), "--data_dir", gse_dir))
    }
  } else skip("01", paste(gse_h5ad, "exists"))

  if (file.exists(gse_h5ad) && (!file.exists(gse_table) || stale(gse_table, gse_h5ad))) {
    # same arguments as titration_all in the simulation Snakefile, run from
    # that directory so its relative paths hold
    up  <- function(f) paste0("../../", f)
    gdir <- file.path(SIM, "titration_gse217517")
    cmd <- paste(
      "cd simulation/snakemake &&",
      "python3 simulate_designs.py --design titration",
      "--h5ad", up(gse_h5ad), "--outdir", up(gdir),
      "--n_steps 20 --n_reps 30 --num_cells 5000",
      "--base_composition", up(MERGED), "&&",
      "Rscript run_consensusov.R",
      "--meta",   up(file.path(gdir, "metadata_df.csv")),
      "--pseudo", up(file.path(gdir, "pseudobulks_df.csv")),
      "--prop",   up(file.path(gdir, "prop_df.csv")),
      "--out",    up(gse_table))
    run("01b", "GSE217517 titration and consensusOV", "bash", c("-c", cmd))
  } else if (file.exists(gse_table)) {
    skip("01b", paste(gse_table, "is current"))
  }
} else if (want(5) && !file.exists(gse_table)) {
  skip("01", "GSE217517 row not built; pass --build_gse217517 to build it")
}

# ------------------------------------------------------------
# 02  Cell metadata for S1
# ------------------------------------------------------------
sc_cells <- file.path(SIM, "sc_cells.tsv")
if (want(1)) {
  h5ad <- file.path(SIM, "SingleCell.h5ad")
  if (!file.exists(h5ad)) {
    skip("02", paste(h5ad, "not found"))
  } else if (force || stale(sc_cells, h5ad)) {
    run("02", "cell metadata from the reference", "python3",
        file.path(SD, "02_extract_sc_metadata.py"))
  } else skip("02", paste(sc_cells, "is current"))
}

# ------------------------------------------------------------
# 03  Deconvolution recovery for S4
# ------------------------------------------------------------
rec <- file.path(RES, "recovery_titration_all_proportions.tsv")
if (want(4)) {
  rec_in <- file.path(SIM, "titration_all", c("pseudobulks_df.csv", "prop_df.csv"))
  if (length(missing_of(rec_in))) {
    skip("03", paste("titration_all pseudobulks not found:",
                     paste(missing_of(rec_in), collapse = ", ")))
  } else if (force || stale(rec, rec_in)) {
    run("03", "InstaPrism recovery on titration_all", "Rscript",
        c(file.path(SD, "03_deconvolution_recovery.R"), "titration_all"))
  } else skip("03", paste(rec, "is current"))
}

# ------------------------------------------------------------
# 04 to 17  Plotting
#
# Each entry names the inputs the figure cannot be drawn without; if one
# is absent the figure is skipped with the reason rather than failing
# partway through. Optional inputs are handled inside the scripts.
# ------------------------------------------------------------
present <- function(d) file.exists(subtypes(d))

plots <- list(
  list(fig = 1,  script = "04_suppfig1_reference.R",        need = sc_cells),
  list(fig = 2,  script = "05_suppfig2_compartment_grid.R", need = subtypes(c("native", "epithelial"))),
  list(fig = 3,  script = "06_suppfig3_margins.R",          need = subtypes(c("native", "epithelial"))),
  list(fig = 4,  script = "07_suppfig4_range.R",            need = c(subtypes(c("native", "epithelial")), MERGED)),
  list(fig = 5,  script = "08_suppfig5_titration.R",        need = subtypes("titration_all")),
  list(fig = 6,  script = "09_suppfig6_malignant_identity.R",
       need = character(0),
       args = c("--site", if (present("site")) "site" else "none",
                "--spec", {
                  s <- c("specificity_q50", "specificity_noeq")
                  if (any(present(s))) paste(s[present(s)], collapse = ",") else "none"
                },
                "--spec_labels", {
                  s <- c("specificity_q50", "specificity_noeq")
                  l <- c("Pools equalized", "Pools at natural depth")
                  if (any(present(s))) paste(l[present(s)], collapse = ",") else "none"
                })),
  list(fig = 7,  script = "10_suppfig7_unconstrained_grid.R",
       need = character(0),
       args = c("--uniform",   if (present("baseline"))  "baseline"  else "none",
                "--empirical", if (present("empirical")) "empirical" else "none")),
  list(fig = 8,  script = "11_suppfig8_cohorts.R",          need = MERGED),
  list(fig = 9,  script = "12_suppfig9_primary_grid.R",     need = MERGED),
  list(fig = 10, script = "13_suppfig10_ivich.R",           need = c(MERGED, IVICH)),
  list(fig = 11, script = "14_suppfig11_pca_structure.R",
       need = file.path(F4, "pca_scores.tsv")),
  list(fig = 12, script = "15_suppfig12_axis_content.R",
       need = file.path(F4, "pca_loadings_with_genes.tsv")),
  list(fig = 13, script = "16_suppfig13_prediction_robustness.R",
       need = file.path(F5, "LODO_all_probabilities.tsv"), args = c("--n_perm", n_perm)),
  list(fig = 14, script = "17_suppfig14_survival_robustness.R",
       need = file.path(F5, "survival"))
)

for (p in plots) {
  if (!want(p$fig)) next
  step <- sprintf("S%d", p$fig)
  miss <- missing_of(p$need)
  if (p$fig == 6 && !any(present(c("site", "specificity_q50", "specificity_noeq"))))
    miss <- "subtypes_site / subtypes_specificity_*"
  if (p$fig == 7 && !any(present(c("baseline", "empirical"))))
    miss <- "subtypes_baseline / subtypes_empirical"
  if (length(miss)) {
    skip(step, paste("missing", paste(miss, collapse = ", ")))
    next
  }
  run(step, p$script, "Rscript", c(file.path(SD, p$script), p$args))
}

# ------------------------------------------------------------
# Summary
# ------------------------------------------------------------
summ <- do.call(rbind, log_rows)
cat("\n", strrep("=", 64), "\n=== SUPPLEMENTARY FIGURES: SUMMARY ===\n\n", sep = "")
for (i in seq_len(nrow(summ)))
  cat(sprintf("  %-5s %-8s %6s  %s\n", summ$step[i], summ$status[i],
              ifelse(is.na(summ$minutes[i]), "", sprintf("%.1f min", summ$minutes[i])),
              summ$note[i]))
cat("\n  panels and tables in results/supp_fig\n")
if (any(summ$status == "FAILED")) {
  cat("\n  failed: ", paste(summ$step[summ$status == "FAILED"], collapse = ", "),
      "; the output above each one says why\n\n", sep = "")
  quit(save = "no", status = 1)
}
cat("\n")
