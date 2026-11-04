#!/usr/bin/env Rscript
# ============================================================
# Collect the supplementary tables
#
# The figure scripts already write the numbers a reader would want to
# look up. This gathers them under their table numbers, as csv. Nothing
# is recomputed, so a table cannot disagree with the figure it came from.
#
# Eight tables. Where the same quantity was written once per dataset or
# per analysis, the pieces are stacked with a column naming which is
# which, rather than becoming separate tables:
#
#   S1  cohort characteristics
#         built here rather than collected: sample counts, survival
#         annotation, platform, the clinical covariates recorded, and
#         the adjustment set each cohort's Cox model used. Aggregate
#         counts only, no individual-level data.
#   S2  patients entering each simulation design
#         built here: which of the 41 single-cell patients cleared the
#         thresholds for each design, and why the counts differ.
#   S3  cell type and subtype associations
#         one row per compartment, subtype and dataset. Stacks the
#         reconstituted tumors, the primary cohorts pooled, Schildkraut,
#         and Schildkraut on the expanded reference.
#   S4  crossover positions
#         where each compartment changes the subtype call, the range
#         primary tumors occupy, and how far the position moves across
#         the five titration runs.
#   S5  inferred composition by cohort
#   S6  prediction performance
#         mean and standard deviation across folds, per subtype, feature
#         set and model class. The fold-level values stay as data.
#   S7  survival estimates
#         per-cohort hazard ratios, the pooled estimate, and the pooled
#         estimate with each cohort omitted, in one table.
#   S8  proportional hazards tests
#
# Files that are supporting data rather than tables are copied to a
# separate directory: fold-level AUCs and the marker gene list.
#
# Usage:
#   Rscript build_supp_tables.R \
#     [--results results/supp_fig] [--surv results/Fig5_prediction/survival] \
#     [--pca results/Fig4_PCA_expression] [--fig5 results/Fig5_prediction] \
#     [--merged data_local/deconvolution/merged/merged_ALL.csv] \
#     [--designs data_local/simulation] \
#     [--out results/supp_tables]
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
# the supplementary-figure tables live in results/supp_fig, not results/
res_dir  <- opt("results", "results/supp_fig")
pca_dir  <- opt("pca", "results/Fig4_PCA_expression")
fig5_dir <- opt("fig5", "results/Fig5_prediction")
surv_dir <- opt("surv", "results/Fig5_prediction/survival")
merged_f <- opt("merged", "data_local/deconvolution/merged/merged_ALL.csv")
design_d <- opt("designs", "data_local/simulation")
out_dir  <- opt("out", "results/supp_tables")
data_dir <- file.path(out_dir, "supporting_data")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

made <- character(0); missed <- character(0)

rd <- function(path, label) {
  if (!file.exists(path)) {
    missed <<- c(missed, sprintf("  %-46s %s", label, path))
    return(NULL)
  }
  d <- tryCatch(as.data.table(fread(path)), error = function(e) NULL)
  if (is.null(d) || !nrow(d)) {
    missed <<- c(missed, sprintf("  %-46s %s (empty)", label, path))
    return(NULL)
  }
  d
}
rnd <- function(d, cols, k = 3) {
  for (cc in intersect(cols, names(d))) d[[cc]] <- round(as.numeric(d[[cc]]), k)
  d
}
sig <- function(d, cols, k = 3) {
  for (cc in intersect(cols, names(d))) d[[cc]] <- signif(as.numeric(d[[cc]]), k)
  d
}
write_table <- function(d, number, title) {
  if (is.null(d) || !nrow(d)) return(invisible(NULL))
  fn <- file.path(out_dir, sprintf("TableS%s_%s.csv", number,
                                   gsub("[^A-Za-z0-9]+", "_", tolower(title))))
  fwrite(d, fn)
  made <<- c(made, sprintf("S%-2s %-46s %5d rows  %s",
                           number, title, nrow(d), basename(fn)))
  invisible(d)
}

# ------------------------------------------------------------
# S1 - cohort characteristics
#
# Aggregate counts only. Sample and event counts, platform, and which
# clinical covariates were recorded, which is what determines the
# adjustment set each cohort's Cox model uses.
# ------------------------------------------------------------
COHORT_DISPLAY <- c("TCGA_microarray" = "TCGA (array)",
                    "E_MTAB_386" = "E.MTAB.386",
                    "TCGA.RNASeqV2_eset" = "TCGA (RNA-seq)",
                    "TCGA_RNASeqV2" = "TCGA (RNA-seq)")
display_cohort <- function(x) {
  v <- as.character(x)
  out <- unname(COHORT_DISPLAY[v]); out <- ifelse(is.na(out), v, out)
  out <- ifelse(grepl("^TCGA", v) & grepl("rnaseq|mrnaseq", v, ignore.case = TRUE),
                "TCGA (RNA-seq)", out)
  ifelse(grepl("^TCGA", v) & grepl("array", v, ignore.case = TRUE),
         "TCGA (array)", out)
}
# platform is not in merged_ALL; the assignment is stated here so the
# table and the figures cannot disagree about it
PLATFORM <- c("SCHILDKRAUT" = "RNA-seq", "TCGA (RNA-seq)" = "RNA-seq",
              "GSE240929" = "RNA-seq", "TCGA (array)" = "Microarray",
              "GSE140082" = "Microarray", "GSE26712" = "Microarray",
              "GSE9891" = "Microarray", "E.MTAB.386" = "Microarray",
              "E_MTAB_386" = "Microarray", "PMID17290060" = "Microarray",
              "GSE18520" = "Microarray")

mm <- rd(merged_f, "cohort characteristics (merged_ALL)")
if (!is.null(mm) && "dataset" %in% names(mm)) {
  mm[, cohort := display_cohort(dataset)]
  s0 <- mm[, .(n_tumors = .N), by = cohort]

  # survival annotation, from the table 07 saves
  sj <- file.path(surv_dir, "objects", "survival_joined.rds")
  if (file.exists(sj)) {
    J <- as.data.table(readRDS(sj)$J)
    J[, cohort := display_cohort(dataset)]
    # n_stage_levels matters as much as the percentage recorded: stage is
    # present in almost every tumor of every cohort but is invariant in
    # two of them, which is why they carry no stage term
    sv <- J[, .(n_with_survival = .N, deaths = sum(event, na.rm = TRUE),
                median_followup_years = round(median(time, na.rm = TRUE), 2),
                pct_with_stage = round(100 * mean(!is.na(stage_b)), 1),
                n_stage_levels = length(unique(stage_b[!is.na(stage_b)])),
                pct_with_age = round(100 * mean(!is.na(age)), 1)),
            by = cohort]
    s0 <- merge(s0, sv, by = "cohort", all.x = TRUE)

    # the adjustment set each Cox model used, read from the per-cohort
    # estimates rather than re-derived, so the table cannot disagree
    # with the models
    pf <- file.path(surv_dir, "Fig5_survival_meta_percohort.tsv")
    if (file.exists(pf)) {
      adj <- as.data.table(fread(pf))
      if (all(c("dataset", "adjustment") %in% names(adj))) {
        adj <- unique(adj[, .(cohort = display_cohort(dataset),
                              adjustment = adjustment)])
        adj[, adjustment := trimws(gsub("\\+ *-\\s*$", "", adjustment))]
        adj[, adjustment := trimws(gsub(" *\\+ *$", "", adjustment))]
        adj[adjustment %in% c("-", ""), adjustment := "none"]
        adj[, adjustment := gsub("stage_b", "stage", adjustment)]
        adj <- unique(adj)
        s0 <- merge(s0, adj, by = "cohort", all.x = TRUE)
        # tumors and deaths the Cox models actually used, after dropping
        # tumors missing a covariate; these sum to the 1,585 and 963 in
        # the text, where n_with_survival counts every annotated tumor
        pf2 <- as.data.table(fread(pf))
        if (all(c("dataset", "model", "n", "events") %in% names(pf2))) {
          used <- unique(pf2[model == "Subtype",
                             .(cohort = display_cohort(dataset),
                               n_in_cox = n, deaths_in_cox = events)])
          s0 <- merge(s0, used, by = "cohort", all.x = TRUE)
        }
      }
    }
    if ("adjustment" %in% names(s0))
      s0[is.na(adjustment), adjustment := "not in survival analysis"]
  } else {
    missed <- c(missed, sprintf("  %-46s %s",
                                "survival annotation for Table S1", sj))
  }

  # tumors entering the analyses that need one profile per patient: the
  # 226 TCGA patients on both platforms are kept once, by RNA-seq, so only
  # the array count changes (2,161 profiles -> 1,935 unique tumors)
  dd <- rd(file.path(pca_dir, "pca_dropped_duplicate_samples.tsv"),
           "dropped duplicate profiles (Table S1)")
  s0[, n_unique_tumors := n_tumors]
  if (!is.null(dd) && "dataset" %in% names(dd)) {
    drop_n <- dd[, .(n_dropped = .N), by = .(cohort = display_cohort(dataset))]
    s0 <- merge(s0, drop_n, by = "cohort", all.x = TRUE)
    s0[!is.na(n_dropped), n_unique_tumors := n_tumors - n_dropped]
    s0[, n_dropped := NULL]
  }

  s0[, platform := unname(PLATFORM[cohort])]
  setcolorder(s0, c("cohort", "platform", "n_tumors", "n_unique_tumors",
                    setdiff(names(s0), c("cohort", "platform", "n_tumors",
                                         "n_unique_tumors"))))
  setorderv(s0, "n_tumors", -1)
  write_table(s0, "1", "Cohort characteristics")
}

# ------------------------------------------------------------
# S2 - patients entering each simulation design
#
# The designs impose different cell-count requirements, so they draw on
# different subsets of the 41 single-cell patients. This is where the
# 39, 24 and 23 in the Results come from.
# ------------------------------------------------------------
design_rows <- list()
DESIGNS <- c("native" = "Whole tumor (Fig. 1)",
             "epithelial" = "Epithelial cells only (Fig. 1)",
             "titration_all" = "Titration (Fig. 2B, 2C)",
             "titration_q25_all" = "Titration, 25th percentile epithelial background (Fig. S5)",
             "titration_q50_all" = "Titration, median epithelial background (Fig. S5)",
             "titration_q75_all" = "Titration, 75th percentile epithelial background (Fig. S5)",
             "titration_gse217517" = "Titration, GSE217517 reference (Fig. S5)",
             "specificity_q50" = "Donor identity, pools equalized (Fig. 2D, S6A)",
             "specificity_noeq" = "Donor identity, natural depth (Fig. S6A)",
             "site" = "Anatomical site (Fig. 2E)",
             "empirical" = "Empirical composition (Fig. 2G)",
             "baseline" = "Uniform composition (Fig. 2F)")
for (dn in names(DESIGNS)) {
  f <- file.path(design_d, dn, "metadata_df.csv")
  if (!file.exists(f)) next
  md <- tryCatch(as.data.table(fread(f)), error = function(e) NULL)
  if (is.null(md)) next
  # the uniform design draws cells from the whole reference without a
  # donor label, so it gets a row with the patient columns left empty
  don <- if ("donor" %in% names(md)) sort(unique(as.character(md$donor))) else character(0)
  row <- data.table(design = unname(DESIGNS[dn]), directory = dn,
                    n_pseudobulks = nrow(md),
                    n_patients = if (length(don)) length(don) else NA_integer_)
  for (cc in c("num_cells", "n_donor_cells", "malignant_frac")) {
    row[[cc]] <- if (cc %in% names(md))
      paste(unique(md[[cc]]), collapse = "; ") else NA_character_
  }
  row$patients <- if (length(don))
    paste(sub("^SPECTRUM-OV-", "OV-", don), collapse = "; ") else "all reference cells"
  design_rows[[length(design_rows) + 1]] <- row
}
if (length(design_rows)) {
  s2d <- rbindlist(design_rows, fill = TRUE)
  write_table(s2d, "2", "Patients entering each simulation design")
} else {
  missed <- c(missed, sprintf("  %-46s %s",
                              "simulation design metadata for Table S2",
                              design_d))
}

# ------------------------------------------------------------
# S3 - associations, four datasets stacked
# ------------------------------------------------------------
assoc <- function(d, label) {
  if (is.null(d)) return(NULL)
  setnames(d, intersect(c("ct", "cell_type"), names(d)), "compartment",
           skip_absent = TRUE)
  keep <- intersect(c("compartment", "subtype", "n", "r2", "slope", "rho",
                      "p", "p_adj"), names(d))
  d <- d[, ..keep]
  d[, dataset := label]
  setcolorder(d, c("dataset", setdiff(names(d), "dataset")))
  d
}

# Fig. 3D and Fig. S7 cite this table for the simulated grids too
s1 <- rbindlist(list(
  assoc(rd(file.path(res_dir, "SuppFig2_stats.tsv"),
           "associations, reconstituted"), "Reconstituted single-cell tumors"),
  assoc(rd(file.path(res_dir, "SuppFig7A_stats.tsv"),
           "associations, simulated uniform"), "Simulated tumors, uniform composition"),
  assoc(rd(file.path(res_dir, "SuppFig7B_stats.tsv"),
           "associations, simulated empirical"), "Simulated tumors, empirical composition"),
  assoc(rd(file.path(res_dir, "SuppFig9A_stats.tsv"),
           "associations, primary pooled"), "Primary tumors, all cohorts"),
  assoc(rd(file.path(res_dir, "SuppFig9B_stats.tsv"),
           "associations, Schildkraut"), "Schildkraut"),
  assoc(rd(file.path(res_dir, "SuppFig10_stats.tsv"),
           "associations, expanded reference"),
        "Schildkraut, expanded reference")
), fill = TRUE)
if (nrow(s1)) {
  s1 <- rnd(s1, c("r2", "slope", "rho"))
  s1 <- sig(s1, c("p", "p_adj"))
  setorderv(s1, c("dataset", "compartment", "subtype"))
  write_table(s1, "3", "Cell type and subtype associations")
}

# ------------------------------------------------------------
# S4 - crossovers, position and stability in one table
# ------------------------------------------------------------
cx <- rd(file.path(res_dir, "SuppFig5A_crossovers.tsv"), "crossover positions")
# how far each crossover moves across the five titration runs (Fig. S5);
# fill = TRUE because a switch seen in only some runs can leave a short row
sp <- rd(file.path(res_dir, "SuppFig5A_anchor_spread.tsv"), "crossover spread across runs")
if (!is.null(cx)) {
  setnames(cx, "x", "crossover", skip_absent = TRUE)
  setnames(cx, "cell_type", "compartment", skip_absent = TRUE)
  if (!("switch" %in% names(cx)) && all(c("from", "to") %in% names(cx)))
    cx[, switch := paste(from, "->", to)]
  keep <- intersect(c("compartment", "switch", "crossover", "observed_max",
                      "within_range"), names(cx))
  s2 <- cx[, ..keep]
  if (!is.null(sp)) {
    setnames(sp, "sw", "switch", skip_absent = TRUE)
    sk <- intersect(c("compartment", "switch", "n_runs", "min", "max",
                      "range"), names(sp))
    sp2 <- sp[, ..sk]
    setnames(sp2, intersect(c("min", "max", "range"), names(sp2)),
             paste0("across_runs_", intersect(c("min", "max", "range"),
                                              names(sp2))),
             skip_absent = TRUE)
    # all = TRUE keeps switches seen only in an anchor run (e.g. fibroblast
    # DIF -> MES at the 75th percentile), which the base table lacks
    s2 <- merge(s2, sp2, by = intersect(c("compartment", "switch"),
                                        names(sp2)), all = TRUE)
  }
  if ("observed_max" %in% names(s2)) {
    win <- unique(s2[!is.na(observed_max), .(compartment, om = observed_max)])
    s2 <- merge(s2, win, by = "compartment", all.x = TRUE)
    s2[is.na(observed_max), observed_max := om]
    s2[, om := NULL]
    s2[is.na(within_range) & !is.na(across_runs_min),
       within_range := ifelse(across_runs_min <= observed_max,
                              "yes (anchor run only)", "no (anchor run only)")]
  }
  s2 <- rnd(s2, grep("crossover|observed_max|across_runs", names(s2),
                     value = TRUE))
  write_table(s2, "4", "Crossover positions")
}

# ------------------------------------------------------------
# S5 - composition by cohort
# ------------------------------------------------------------
s3 <- rd(file.path(res_dir, "SuppFig8A_by_cohort.tsv"), "composition by cohort")
if (!is.null(s3)) {
  setnames(s3, "ct", "compartment", skip_absent = TRUE)
  setnames(s3, "med", "median", skip_absent = TRUE)
  keep <- intersect(c("compartment", "cohort", "n", "p05", "median", "p95"),
                    names(s3))
  s3 <- rnd(s3[, ..keep], c("p05", "median", "p95"))
  setorderv(s3, c("compartment", "cohort"))
  write_table(s3, "5", "Inferred composition by cohort")
}

# ------------------------------------------------------------
# S6 - prediction performance, summarised across folds
#
# The fold-level values are the figure's raw material; what a reader
# looks up is the mean and its spread, so the summary is the table and
# the folds are kept as supporting data.
# ------------------------------------------------------------
auc <- rd(file.path(res_dir, "SuppFig13AB_AUC_by_fold.tsv"), "LODO AUC by fold")
gs <- rd(file.path(res_dir, "SuppFig13D_AUC_gene_sets_seed302.tsv"), "LODO AUC, gene sets")
if (!is.null(auc)) {
  a <- auc[, .(n_folds = .N, mean_auc = mean(AUC), sd_auc = sd(AUC)),
           by = .(algorithm = algorithm_lab, features = feature_set, subtype)]
  if (!is.null(gs)) {
    g <- gs[, .(n_folds = .N, mean_auc = mean(AUC), sd_auc = sd(AUC)),
            by = .(subtype, features = gene_set)]
    g[, algorithm := "Multinomial"]
    a <- rbindlist(list(a, g), fill = TRUE)
  }
  a[, metric := "LODO ROC-AUC, mean across folds"]
  setnames(a, c("mean_auc", "sd_auc"), c("value", "sd_across_folds"))

  # variance in each subtype probability explained by composition, by
  # cohort membership alone, and by both (Fig. 5A); the cohort-only value
  # is cited in the Results from here
  r2 <- rd(file.path(fig5_dir, "Fig5A_subtypeprob_R2_by_props.tsv"),
           "variance explained by composition and cohort")
  if (!is.null(r2)) {
    rr <- melt(r2[, .(subtype = subtype_prob, n,
                      Composition = adj_r2_comp,
                      `Cohort membership` = adj_r2_cohort,
                      `Composition + cohort` = adj_r2_both)],
               id.vars = c("subtype", "n"), variable.name = "features",
               value.name = "value")
    rr[, `:=`(metric = "Adjusted R2, all 1,935 tumors",
              algorithm = "Linear regression",
              features = as.character(features))]
    a <- rbindlist(list(rr, a), fill = TRUE)
  }
  a <- rnd(a, c("value", "sd_across_folds"))
  setcolorder(a, intersect(c("metric", "algorithm", "features", "subtype",
                             "n", "n_folds", "value", "sd_across_folds"),
                           names(a)))
  setorderv(a, c("metric", "algorithm", "features", "subtype"))
  write_table(a, "6", "Prediction of subtype from composition")
  fwrite(auc, file.path(data_dir, "DataS1_LODO_AUC_by_fold.csv"))
}

# ------------------------------------------------------------
# S7 - survival estimates, per cohort and pooled, in one table
# ------------------------------------------------------------
per <- rd(file.path(surv_dir, "Fig5_survival_meta_percohort.tsv"),
          "per-cohort hazard ratios")
loco <- rd(file.path(res_dir, "SuppFig14AB_loco.tsv"),
           "pooled and leave-one-out")
parts <- list()
if (!is.null(per)) {
  k <- intersect(c("dataset", "model", "term", "n", "events", "HR", "lo",
                   "hi"), names(per))
  p1 <- per[, ..k]
  setnames(p1, "dataset", "estimate", skip_absent = TRUE)
  p1[, cohort_omitted := NA_character_]
  parts[[length(parts) + 1]] <- p1
}
if (!is.null(loco)) {
  k <- intersect(c("term", "model", "left_out", "k", "HR", "lo", "hi",
                   "I2", "tau2", "p_het"), names(loco))
  p2 <- loco[, ..k]
  p2[, estimate := ifelse(left_out == "None", "Pooled",
                          "Pooled, one cohort omitted")]
  setnames(p2, "left_out", "cohort_omitted", skip_absent = TRUE)
  p2[cohort_omitted == "None", cohort_omitted := NA_character_]
  setnames(p2, "k", "n_cohorts", skip_absent = TRUE)
  parts[[length(parts) + 1]] <- p2
}
strat <- rd(file.path(res_dir, "SuppFig14E_stratified.tsv"),
            "cohort-stratified single model")
if (!is.null(strat)) {
  k <- intersect(c("model", "term", "n", "events", "HR", "lo", "hi"), names(strat))
  p3 <- strat[, ..k]
  p3[, estimate := "Single model, stratified by cohort, stage and age"]
  p3[, cohort_omitted := NA_character_]
  parts[[length(parts) + 1]] <- p3
}
if (length(parts)) {
  s5 <- rbindlist(parts, fill = TRUE)
  s5 <- rnd(s5, c("HR", "lo", "hi", "I2", "tau2"))
  s5 <- sig(s5, "p_het")
  front <- intersect(c("estimate", "cohort_omitted", "model", "term"),
                     names(s5))
  setcolorder(s5, c(front, setdiff(names(s5), front)))
  setorderv(s5, intersect(c("model", "term", "estimate"), names(s5)))
  write_table(s5, "7", "Survival estimates by cohort and pooled")
}

# ------------------------------------------------------------
# S8 - proportional hazards
# ------------------------------------------------------------
s6 <- rd(file.path(res_dir, "SuppFig14C_ph_tests.tsv"),
         "proportional hazards tests")
if (!is.null(s6)) {
  setnames(s6, "term_lab", "term_label", skip_absent = TRUE)
  setnames(s6, "p_value", "p", skip_absent = TRUE)
  keep <- intersect(c("cohort", "term_label", "n", "events", "chisq", "df",
                      "p"), names(s6))
  s6 <- s6[, ..keep]
  setnames(s6, "term_label", "term", skip_absent = TRUE)
  sph <- rd(file.path(res_dir, "SuppFig14E_ph_tests.tsv"),
            "proportional hazards, stratified model")
  if (!is.null(sph)) {
    sph <- sph[!is.na(term) & nzchar(as.character(term))]
    setnames(sph, "p_value", "p", skip_absent = TRUE)
    sph[, cohort := paste0("Stratified model (", model, ")")]
    k <- intersect(c("cohort", "term", "chisq", "df", "p"), names(sph))
    s6 <- rbindlist(list(s6, sph[, ..k]), fill = TRUE)
  }
  s6 <- rnd(s6, "chisq", 2)
  s6 <- sig(s6, "p")
  setorderv(s6, c("cohort", "term"))
  write_table(s6, "8", "Proportional hazards tests")
}

# ------------------------------------------------------------
# Supporting data, not tables
# ------------------------------------------------------------
mk <- rd(file.path(res_dir, "SuppFig13D_marker_genes_used.tsv"),
         "marker genes used")
if (!is.null(mk)) fwrite(mk, file.path(data_dir, "DataS2_marker_genes.csv"))

# concordance behind Fig. 5G, per cohort and pooled
cpc <- rd(file.path(surv_dir, "Fig5_concordance_percohort.tsv"), "concordance per cohort")
cpo <- rd(file.path(surv_dir, "Fig5_concordance_pooled.tsv"), "concordance pooled")
if (!is.null(cpc) || !is.null(cpo)) {
  if (!is.null(cpo)) cpo[, dataset := "Pooled (random effects)"]
  cc <- rbindlist(list(cpc, cpo), fill = TRUE)
  fwrite(rnd(cc, c("C", "se", "lo", "hi")),
         file.path(data_dir, "DataS3_concordance.csv"))
}

# ------------------------------------------------------------
# Report
# ------------------------------------------------------------
cat("\n=== TABLES ===\n")
if (length(made)) {
  cat(paste(made, collapse = "\n"), "\n", sep = "")
} else {
  cat("  none\n")
}

sup <- list.files(data_dir, pattern = "\\.csv$")
if (length(sup)) {
  cat("\n=== SUPPORTING DATA ===\n")
  cat(paste0("  ", sup, collapse = "\n"), "\n", sep = "")
}

if (length(missed)) {
  cat("\n=== SOURCES NOT FOUND ===\n")
  cat(paste(missed, collapse = "\n"), "\n", sep = "")
}
cat("\nTables:          ", normalizePath(out_dir), "\n", sep = "")
cat("Supporting data: ", normalizePath(data_dir), "\n\n", sep = "")