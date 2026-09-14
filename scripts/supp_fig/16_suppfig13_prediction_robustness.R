#!/usr/bin/env Rscript
# ============================================================
# 16  Supplementary Figure 13: the prediction result is not an artifact of
#     the feature set, the model class, or chance
#
# Figure 5 reports a composition-only multinomial model. This shows what
# happens when the features change, when the model class changes, and
# when the labels are destroyed, so the reported performance has
# something to be compared against.
#
# Panels:
#   A  leave-one-dataset-out AUC per subtype for three feature sets:
#      composition alone, expression principal components alone, and
#      both. If composition alone matches both, the components add
#      nothing the proportions do not already carry.
#   B  the same, multinomial against random forest, composition only.
#      The random forest arm was dropped from Fig. 5 and is reported
#      here rather than left unmentioned.
#   C  a within-cohort permutation null. Subtype labels are shuffled
#      inside each cohort, so class prevalence and cohort structure are
#      preserved and only the link between composition and label is
#      destroyed, then the composition model is refitted under
#      leave-one-dataset-out. The observed AUC is drawn against that
#      distribution.
#   D  all genes, published marker genes, and non-marker genes. Within
#      each fold a PCA is fitted on the training samples restricted to
#      that gene set and projected onto the held-out cohort, then the
#      multinomial model is fitted on those components, so the three
#      arms differ only in which genes were available. The marker list
#      is Supplementary Table 4 of the single-cell reference and is
#      defined below.
#
# Every AUC in every panel is computed by one function, one versus rest
# per subtype within each held-out cohort, so the panels are directly
# comparable. The function is roc_from_scores from scripts/fig5/00_helpers.R,
# loaded into its own environment so it cannot collide with the helpers
# of this directory.
#
# Inputs (results/Fig5_prediction, from scripts/fig5):
#   LODO_all_probabilities.tsv          panels A and B
#   objects/inputs_exprz_dt.rds         panels C and D, which refit
#
# Outputs (results/supp_fig):
#   SuppFig13A.png  SuppFig13B.png  SuppFig13C.png  SuppFig13D.png
#   SuppFig13AB_AUC_by_fold.tsv
#   SuppFig13C_permutation_null_seed<seed>_n<n_perm>.tsv   cache
#   SuppFig13D_AUC_gene_sets_seed<seed>.tsv                cache
#   SuppFig13D_marker_genes_used.tsv
#
# Usage (from the repo root):
#   Rscript scripts/supp_fig/16_suppfig13_prediction_robustness.R \
#     [--fig5_dir results/Fig5_prediction] [--n_perm 200] \
#     [--n_geneset_pcs 10] [--force_perm] [--force_genesets] \
#     [--out_dir results/supp_fig]
#
# C and D refit the model many times, so each is cached and reused on the
# next run. The seed and permutation count are in the cache names, and a
# cache older than objects/inputs_exprz_dt.rds is ignored, so changing
# either setting or rerunning Fig. 5 computes afresh rather than reusing
# a stale null. --force_perm and --force_genesets recompute regardless.
# ============================================================

suppressPackageStartupMessages({
  library(tidyr)
  library(grid)
  library(nnet)
  library(irlba)
})
.here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
source(file.path(.here, "00_helpers.R"))

# roc_from_scores, from the Figure 5 helpers, taken into its own
# environment: that file shares a name with this directory's helpers and
# may define functions of the same names
.fig5_helpers <- file.path(dirname(.here), "fig5", "00_helpers.R")
need_file(.fig5_helpers, "the Figure 5 scripts (scripts/fig5)")
.fig5_env <- new.env()
sys.source(.fig5_helpers, envir = .fig5_env)
if (!exists("roc_from_scores", envir = .fig5_env, inherits = FALSE))
  stop(.fig5_helpers, " does not define roc_from_scores")
roc_from_scores <- get("roc_from_scores", envir = .fig5_env)

INK  <- "black"
RULE <- "grey15"

has_flag <- function(n) any(commandArgs(trailingOnly = TRUE) == paste0("--", n))

fig5_dir   <- opt("fig5_dir", "results/Fig5_prediction")
out_dir    <- opt("out_dir", PATHS$out_dir)
n_perm     <- as.integer(opt("n_perm", 200))
seed       <- SEED
force_perm <- has_flag("force_perm")
force_gs   <- has_flag("force_genesets")
n_gs_pcs   <- as.integer(opt("n_geneset_pcs", 10))

if (!dir.exists(fig5_dir)) stop("Not found: ", fig5_dir,
                                 "\n  It is built by scripts/fig5.", call. = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# th_dot, copied from 05_fig5B_roc_meanSD_and_SuppTableS8.R so these
# panels and Fig. 5B are the same object at the same scale
th_dot <- theme_classic(base_size = 28) +
  theme(panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.1),
        axis.line = element_line(linewidth = 1.1, colour = RULE),
        axis.ticks = element_line(linewidth = 1.1, colour = RULE),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text = element_text(size = 26, colour = INK),
        axis.text.x = element_text(size = 22, colour = INK),
        axis.title.x = element_text(size = 22, colour = INK),
        legend.position = "none",
        plot.margin = margin(6, 10, 6, 4))

# Fig. 5E puts the arm legend above the panel and distinguishes arms by
# shape, keeping fill for subtype. Same here, with a third shape where a
# panel has three arms.
th_legend <- theme(legend.position = "top",
                   legend.justification = "center",
                   legend.direction = "horizontal",
                   legend.margin = margin(0, 0, 2, 0),
                   legend.box.spacing = unit(2, "pt"),
                   legend.key.height = unit(0.9, "lines"),
                   legend.key.width = unit(1.1, "lines"),
                   legend.text = element_text(size = 14, colour = INK))

SHAPES2 <- c(21, 24)
SHAPES3 <- c(21, 24, 22)


# ------------------------------------------------------------
# One AUC definition for every panel
#
# One versus rest per subtype, computed within each held-out cohort, so
# a fold is a cohort and the spread across folds is the spread across
# cohorts. Folds where a subtype is absent from the held-out set give no
# AUC and are dropped rather than scored as 0.5.
# ------------------------------------------------------------
auc_by_fold <- function(prob_dt, classes, group_cols) {
  keys <- unique(prob_dt[, c(group_cols, "dataset_holdout"), with = FALSE])
  out <- list()
  for (i in seq_len(nrow(keys))) {
    kk <- keys[i]
    d <- merge(prob_dt, kk, by = names(kk))
    for (cl in classes) {
      pc <- paste0("p_", cl)
      if (!(pc %in% names(d))) next
      y <- as.integer(d$y_true == cl)
      if (length(unique(y)) < 2) next
      r <- roc_from_scores(y, d[[pc]])
      if (is.null(r)) next
      out[[length(out) + 1]] <- cbind(kk, data.table(
        subtype = cl, AUC = r$AUC[1], n_test = nrow(d), n_pos = sum(y == 1)))
    }
  }
  if (!length(out)) return(data.table())
  rbindlist(out, fill = TRUE)
}

# ------------------------------------------------------------
# Load the leave-one-dataset-out probabilities
# ------------------------------------------------------------
prob_file <- file.path(fig5_dir, "LODO_all_probabilities.tsv")
if (!file.exists(prob_file)) {
  alt <- list.files(fig5_dir, pattern = "LODO.*probabilit.*\\.tsv$", full.names = TRUE)
  if (!length(alt)) stop("Not found: ", prob_file, "\n  It is written by scripts/fig5.",
                         call. = FALSE)
  prob_file <- alt[1]
  message("[LOAD] using ", prob_file)
}
prob <- fread(prob_file)

ycol <- intersect(c("y_true", "subtype_simple", "subtype", "truth"),
                  names(prob))[1]
if (is.na(ycol)) stop(prob_file, ": no true-label column. Has: ",
                      paste(names(prob), collapse = ", "))
if (ycol != "y_true") setnames(prob, ycol, "y_true")
prob[, y_true := as.character(y_true)]

classes <- if (exists("subtype_levels")) subtype_levels else
  sort(unique(prob$y_true))
classes <- classes[classes %in% unique(prob$y_true)]

message("[LOAD] ", nrow(prob), " predictions; ",
        uniqueN(prob$dataset_holdout), " folds; classes: ",
        paste(classes, collapse = ", "))
message("[LOAD] algorithms: ", paste(unique(prob$algorithm), collapse = ", "),
        " | models: ", paste(unique(prob$model), collapse = ", "))

# the model column names the feature set; the composition-only arm is the
# one Fig. 5 reports
comp_model <- grep("comp", unique(prob$model), value = TRUE, ignore.case = TRUE)[1]
if (is.na(comp_model))
  stop("No composition model among: ", paste(unique(prob$model), collapse = ", "))

MODEL_LABEL <- c("comp" = "Composition", "expr" = "Expression PCs",
                 "both" = "Composition + PCs")
# 04 already writes display names: "Composition", "Expression PCs" and
# "Props + Expression PCs". The combined arm has to be tested first, since
# it contains both the composition and the expression keywords and would
# otherwise be absorbed into whichever is checked earlier.
pretty_model <- function(x) {
  v <- tolower(as.character(x))
  out <- rep(NA_character_, length(v))
  out[grepl("both", v) |
      (grepl("comp|prop", v) & grepl("expr|pc", v)) |
      grepl("\\+", v)] <- "Composition + PCs"
  out[is.na(out) & grepl("expr|pc", v)] <- "Expression PCs"
  out[is.na(out) & grepl("comp|prop", v)] <- "Composition"
  ifelse(is.na(out), as.character(x), out)
}
pretty_alg <- function(x) {
  v <- tolower(as.character(x))
  ifelse(grepl("rf|forest", v), "Random forest", "Multinomial")
}

auc_all <- auc_by_fold(prob, classes, c("algorithm", "model"))
if (!nrow(auc_all)) stop("No AUCs could be computed from ", prob_file)
auc_all[, `:=`(feature_set = pretty_model(model),
               algorithm_lab = pretty_alg(algorithm),
               subtype = factor(subtype, levels = classes))]
save_tsv(auc_all, "SuppFig13AB_AUC_by_fold", out_dir)

# ------------------------------------------------------------
# One builder for the three arm-comparison panels
#
# Fold values in light grey behind, the mean per subtype and arm in the
# subtype colour, arms separated by shape as in Fig. 5E. Error bars span
# the mean plus and minus one standard deviation across folds, matching
# how Fig. 5B summarises the same quantity.
# ------------------------------------------------------------
arm_panel <- function(dat, arm_col, arm_levels, xlab) {
  dat <- copy(dat)
  setnames(dat, arm_col, "arm")
  dat[, arm := factor(as.character(arm), levels = arm_levels)]
  dat[, subtype := factor(as.character(subtype), levels = rev(classes))]

  sm <- dat[, .(n_folds = .N, mean_auc = mean(AUC), sd = sd(AUC)),
            by = .(subtype, arm)]
  sm[, `:=`(lo = pmax(0, mean_auc - sd), hi = pmin(1, mean_auc + sd))]

  shp <- if (length(arm_levels) <= 2) SHAPES2 else SHAPES3

  p <- ggplot(sm, aes(mean_auc, subtype, shape = arm)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey55",
               linewidth = 1.1) +
    geom_point(data = dat, aes(AUC, subtype), colour = "grey70",
               size = 3.4, alpha = 0.85, inherit.aes = FALSE) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.24,
                  colour = INK, linewidth = 1.2,
                  position = position_dodge(width = 0.55)) +
    geom_point(aes(fill = subtype), size = 6.6, colour = INK, stroke = 1.1,
               position = position_dodge(width = 0.55)) +
    scale_fill_manual(values = subtype_colors, guide = "none") +
    scale_shape_manual(values = shp, name = NULL) +
    scale_x_continuous(limits = c(0.4, 1), breaks = c(0.5, 0.75, 1),
                       labels = c("0.50", "0.75", "1.00")) +
    scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
    labs(x = xlab) +
    th_dot + th_legend

  list(plot = p, summary = sm)
}

# ------------------------------------------------------------
# A: feature sets, multinomial
# ------------------------------------------------------------
FEATURE_LEVELS <- c("Composition", "Expression PCs", "Composition + PCs")
a_dt <- auc_all[algorithm_lab == "Multinomial"]
a_dt <- a_dt[feature_set %in% FEATURE_LEVELS]
a_lv <- FEATURE_LEVELS[FEATURE_LEVELS %in% unique(a_dt$feature_set)]

a_out <- arm_panel(a_dt, "feature_set", a_lv, "LODO AUC")
pA <- a_out$plot

cat("\n=== LODO AUC BY FEATURE SET (multinomial) ===\n")
print(as.data.frame(a_out$summary[order(-subtype, arm)][
  , .(subtype, feature_set = arm, n_folds, mean = round(mean_auc, 3),
      sd = round(sd, 3))]), row.names = FALSE)

# ------------------------------------------------------------
# B: model class, composition only
# ------------------------------------------------------------
ALG_LEVELS <- c("Multinomial", "Random forest")
b_dt <- auc_all[feature_set == "Composition"]
b_lv <- ALG_LEVELS[ALG_LEVELS %in% unique(b_dt$algorithm_lab)]

b_out <- arm_panel(b_dt, "algorithm_lab", b_lv, "LODO AUC, composition only")
pB <- b_out$plot

cat("\n=== LODO AUC BY MODEL CLASS (composition only) ===\n")
print(as.data.frame(b_out$summary[order(-subtype, arm)][
  , .(subtype, algorithm = arm, n_folds, mean = round(mean_auc, 3),
      sd = round(sd, 3))]), row.names = FALSE)

# ------------------------------------------------------------
# C: within-cohort permutation null
#
# Labels are shuffled inside each cohort, so class prevalence and any
# cohort-specific composition are preserved and only the association
# between the two is destroyed. The model is then refitted under the
# same leave-one-dataset-out scheme, which is what makes the null
# comparable to the observed value rather than to chance in the abstract.
# ------------------------------------------------------------
perm_file <- file.path(out_dir, sprintf("SuppFig13C_permutation_null_seed%d_n%d.tsv",
                                        seed, n_perm))
# a cache is reused only if it is newer than the table the refits read,
# so rerunning Fig. 5 invalidates it
refit_obj <- file.path(fig5_dir, "objects", "inputs_exprz_dt.rds")
cache_ok <- function(f) file.exists(f) &&
  (!file.exists(refit_obj) || file.mtime(f) > file.mtime(refit_obj))
perm_dt <- NULL

if (cache_ok(perm_file) && !force_perm) {
  perm_dt <- fread(perm_file)
  message("[PERM] reusing ", perm_file, " (", uniqueN(perm_dt$perm),
          " permutations); pass --force_perm to recompute")
} else {
  obj_file <- file.path(fig5_dir, "objects", "inputs_exprz_dt.rds")
  if (!file.exists(obj_file)) {
    message("[PERM] ", obj_file, " not found; panel C skipped")
  } else {
    obj <- readRDS(obj_file)
    dt <- as.data.table(obj$dt)
    prop_cols <- obj$prop_cols
    cls <- obj$classes

    # the same reference compartment 03 and 04 drop, since the nine
    # proportions sum to one and the full set is rank deficient
    omit <- prop_cols[grepl("endoth", prop_cols, ignore.case = TRUE)]
    prop_use <- setdiff(prop_cols, omit)
    message("[PERM] ", length(prop_use), " composition covariates; ",
            n_perm, " permutations")

    fit_one <- function(train, test) {
      f <- as.formula(paste("subtype_simple ~",
                            paste(sprintf("`%s`", prop_use), collapse = " + ")))
      fit <- try(nnet::multinom(f, data = train, trace = FALSE,
                                maxit = 500), silent = TRUE)
      if (inherits(fit, "try-error")) return(NULL)
      pr <- predict(fit, newdata = test, type = "probs")
      if (is.null(dim(pr))) pr <- matrix(pr, nrow = nrow(test))
      as.data.table(pr)
    }

    keep <- complete.cases(dt[, c("subtype_simple", "dataset", prop_use),
                              with = FALSE])
    dtc <- dt[keep]
    dtc[, subtype_simple := factor(as.character(subtype_simple), levels = cls)]
    folds <- sort(unique(dtc$dataset))

    set.seed(seed)
    res <- list()
    for (b in seq_len(n_perm)) {
      sh <- copy(dtc)
      # shuffle within cohort, so prevalence per cohort is unchanged
      sh[, subtype_simple := sample(subtype_simple), by = dataset]
      for (ds in folds) {
        tr <- sh[dataset != ds]; te <- sh[dataset == ds]
        if (nrow(tr) < 50 || nrow(te) < 20) next
        if (any(table(tr$subtype_simple) == 0)) next
        pr <- fit_one(tr, te)
        if (is.null(pr)) next
        for (cl in cls) {
          if (!(cl %in% names(pr))) next
          y <- as.integer(as.character(te$subtype_simple) == cl)
          if (length(unique(y)) < 2) next
          r <- roc_from_scores(y, pr[[cl]])
          if (is.null(r)) next
          res[[length(res) + 1]] <- data.table(
            perm = b, dataset_holdout = ds, subtype = cl, AUC = r$AUC[1])
        }
      }
      if (b %% 25 == 0) message("[PERM] ", b, " / ", n_perm)
    }
    perm_dt <- rbindlist(res, fill = TRUE)
    fwrite(perm_dt, perm_file, sep = "\t")
    message("[SAVE] ", perm_file)
  }
}

pC <- NULL
if (!is.null(perm_dt) && nrow(perm_dt)) {
  # one value per permutation: the mean across folds, matching how the
  # observed value is summarised
  perm_mean <- perm_dt[, .(AUC = mean(AUC)), by = .(perm, subtype)]
  obs_mean <- b_dt[algorithm_lab == "Multinomial",
                   .(AUC = mean(AUC)), by = subtype]

  pvals <- merge(obs_mean, perm_mean, by = "subtype",
                 suffixes = c("_obs", "_perm"))[
    , .(n_perm = .N,
        null_mean = mean(AUC_perm),
        null_p95 = quantile(AUC_perm, 0.95),
        observed = AUC_obs[1],
        p = (sum(AUC_perm >= AUC_obs[1]) + 1) / (.N + 1)), by = subtype]

  cat("\n=== WITHIN-COHORT PERMUTATION NULL (composition only) ===\n")
  print(as.data.frame(pvals[, .(subtype, n_perm,
                                null_mean = round(null_mean, 3),
                                null_p95 = round(null_p95, 3),
                                observed = round(observed, 3),
                                p = signif(p, 3))]), row.names = FALSE)

  perm_mean[, subtype := factor(subtype, levels = classes)]
  obs_mean[, subtype := factor(subtype, levels = classes)]

  perm_mean[, subtype := factor(subtype, levels = rev(classes))]
  obs_mean[, subtype := factor(subtype, levels = rev(classes))]

  pC <- ggplot(obs_mean, aes(AUC, subtype)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey55",
               linewidth = 1.1) +
    geom_point(data = perm_mean, aes(AUC, subtype), colour = "grey70",
               size = 3.0, alpha = 0.5,
               position = position_jitter(height = 0.16, width = 0, seed = SEED)) +
    geom_point(aes(fill = subtype), shape = 21, size = 8.0, colour = INK,
               stroke = 1.1) +
    scale_fill_manual(values = subtype_colors, guide = "none") +
    scale_x_continuous(limits = c(0.4, 1), breaks = c(0.5, 0.75, 1),
                       labels = c("0.50", "0.75", "1.00")) +
    scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
    labs(x = "LODO AUC, composition only") +
    th_dot
}

# ------------------------------------------------------------
# D: gene sets
#
# Published cell type markers from Supplementary Table 4 of
# Vazquez-Garcia et al., Nature 2022, the same reference the
# reconstituted tumors are drawn from. If subtype is recoverable from
# the genes those markers exclude, the label is not carried by canonical
# marker expression.
# ------------------------------------------------------------
MARKER_GENES_PUBLISHED <- unique(c(
  # B cell
  "PTPRC","MS4A1","CD79A","CD19","BANK1","IGKC","IGHM",
  # Dendritic cell
  "PTPRC","IL3RA","IRF7","IRF8","GZMB","CD4","CLEC4C","PTGDS","JCHAIN","PLAC8",
  "PLD4","TCF4","BCL11A","GPR183","CCDC50","LILRA4","TSPAN13","CLIC3","MPEG1",
  # Endothelial cell
  "CLEC14A","PECAM1","VWF","CAV1","EMCN","CDH5","MCAM","IL3RA","IGFBP7","COL4A1",
  "COL4A2","COL15A1","SPARCL1","A2M","HSPG2","PLVAP","AQP1","ENG","RAMP2","GNG11",
  "EGFL7","CLDN5","INSR",
  # Fibroblast
  "COL1A1","COL3A1","WT1","ACTA2","CAV1","COL1A2","DCN","SPARC","COL6A1","CCDC80",
  "LUM","COL6A2","COL6A3","CALD1","RARRES2","MGP","CTHRC1","AEBP1","POSTN","COL5A2",
  "FBLN1","TAGLN","C1S","C1R","NNMT","MMP2","IGFBP5","TIMP1","FN1","IGFBP7","C3",
  "COL5A1","LGALS1",
  # Myeloid cell
  "PTPRC","CD14","FCER1G","FCGR3A","LYZ","CTSS","CD33","CD68","CD163","ITGAX",
  "ITGAM","CD4","MRC1","VSIG4","SPP1","APOE","C1QA","C1QB","C1QC","APOC1","FTL",
  "S100A9","TYROBP","AIF1","CD74","PSAP","CTSB",
  # Ovarian cancer cell
  "WFDC2","CD24","CLDN3","KRT7","KRT8","KRT17","KRT18","KRT19","EPCAM","WT1",
  "CLDN4","MSLN","FOLR1","MUC1",
  # Plasma cell
  "PTPRC","IGKC","IGHG1","CD79A","IGHG2","IGLC2","IGLC3","IGHG3","IGHG4","JCHAIN",
  "MZB1","XBP1",
  # T cell
  "PTPRC","CD2","CD3D","TRAC","GZMA","NKG7","CD3E","CD3G","CD4","TCF7","CD8A",
  "PRF1","GZMB","CCL5","CCL4","IL32","CD52",
  # Mast cell
  "PTPRC","KIT","CPA3","CTSG","MS4A2","TPSAB1","TPSB2","HPGD","HPGDS","GATA2"
))
MARKER_GENES_PUBLISHED <- trimws(MARKER_GENES_PUBLISHED)
MARKER_GENES_PUBLISHED <- MARKER_GENES_PUBLISHED[nzchar(MARKER_GENES_PUBLISHED)]

# PCA fitted on the training samples only and projected onto the held-out
# cohort, so no held-out expression contributes to the basis
fit_project_pca_subset <- function(expr_z, genes_use, train_keys, test_keys,
                                   n_pcs = 10, seed = SEED) {
  genes_use <- intersect(genes_use, rownames(expr_z))
  if (length(genes_use) < 2) return(NULL)
  Xtr <- t(expr_z[genes_use, train_keys, drop = FALSE])
  Xte <- t(expr_z[genes_use, test_keys,  drop = FALSE])
  Xtr[!is.finite(Xtr)] <- 0
  Xte[!is.finite(Xte)] <- 0
  max_pcs <- min(n_pcs, ncol(Xtr) - 1, nrow(Xtr) - 1)
  if (!is.finite(max_pcs) || max_pcs < 1) return(NULL)
  set.seed(seed)
  pca <- irlba::prcomp_irlba(Xtr, n = max_pcs, center = FALSE, scale. = FALSE)
  pcn <- paste0("PC", seq_len(max_pcs))
  tr <- as.data.table(pca$x);            setnames(tr, pcn); tr[, sample_key := train_keys]
  te <- as.data.table(Xte %*% pca$rotation); setnames(te, pcn); te[, sample_key := test_keys]
  list(train_pcs = tr, test_pcs = te, pc_names = pcn)
}

gs_file <- file.path(out_dir, sprintf("SuppFig13D_AUC_gene_sets_seed%d.tsv", seed))
gs_auc <- NULL

if (cache_ok(gs_file) && !force_gs) {
  gs_auc <- fread(gs_file)
  message("[GENESET] reusing ", gs_file,
          "; pass --force_genesets to recompute")
} else {
  obj_file <- file.path(fig5_dir, "objects", "inputs_exprz_dt.rds")
  if (!file.exists(obj_file)) {
    message("[GENESET] ", obj_file, " not found; panel D skipped")
  } else {
    obj <- readRDS(obj_file)
    dtg <- as.data.table(obj$dt)
    expr_z <- obj$expr_z
    cls <- obj$classes
    if (is.null(rownames(expr_z))) stop("expr_z has no gene rownames")

    all_genes <- unique(rownames(expr_z))
    markers <- intersect(all_genes, MARKER_GENES_PUBLISHED)
    nonmarkers <- setdiff(all_genes, markers)
    message("[GENESET] ", length(all_genes), " genes; ", length(markers),
            " published markers present (",
            length(setdiff(MARKER_GENES_PUBLISHED, all_genes)),
            " not found); ", length(nonmarkers), " non-markers")
    save_tsv(data.table(gene = markers), "SuppFig13D_marker_genes_used", out_dir)

    gene_sets <- list("All genes" = all_genes,
                      "Marker genes" = markers,
                      "Non-marker genes" = nonmarkers)

    folds_g <- sort(unique(dtg$dataset))
    rows <- list()
    for (gname in names(gene_sets)) {
      for (ds in folds_g) {
        tr_keys <- intersect(dtg[dataset != ds]$sample_key, colnames(expr_z))
        te_keys <- intersect(dtg[dataset == ds]$sample_key, colnames(expr_z))
        if (length(tr_keys) < 60 || length(te_keys) < 20) next
        pca_out <- fit_project_pca_subset(expr_z, gene_sets[[gname]],
                                          tr_keys, te_keys, n_pcs = n_gs_pcs)
        if (is.null(pca_out)) next
        tr <- merge(dtg[dataset != ds], pca_out$train_pcs, by = "sample_key")
        te <- merge(dtg[dataset == ds], pca_out$test_pcs,  by = "sample_key")
        tr[, subtype_simple := factor(as.character(subtype_simple), levels = cls)]
        te[, subtype_simple := factor(as.character(subtype_simple), levels = cls)]
        tr <- tr[!is.na(subtype_simple)]; te <- te[!is.na(subtype_simple)]
        if (nrow(tr) < 50 || nrow(te) < 20) next
        if (any(table(tr$subtype_simple) == 0)) next
        f <- as.formula(paste("subtype_simple ~",
                              paste(pca_out$pc_names, collapse = " + ")))
        fit <- try(suppressWarnings(nnet::multinom(f, data = as.data.frame(tr),
                     trace = FALSE, MaxNWts = 20000, maxit = 500)),
                   silent = TRUE)
        if (inherits(fit, "try-error")) next
        pr <- predict(fit, newdata = as.data.frame(te), type = "probs")
        pr <- as.data.table(as.matrix(pr))
        for (cl in cls) {
          if (!(cl %in% names(pr))) next
          y <- as.integer(as.character(te$subtype_simple) == cl)
          if (length(unique(y)) < 2) next
          r <- roc_from_scores(y, pr[[cl]])
          if (is.null(r)) next
          rows[[length(rows) + 1]] <- data.table(
            gene_set = gname, dataset_holdout = ds, subtype = cl,
            AUC = r$AUC[1], n_test = nrow(te))
        }
        message("[GENESET] ", gname, " | holdout ", ds)
      }
    }
    gs_auc <- rbindlist(rows, fill = TRUE)
    if (nrow(gs_auc)) fwrite(gs_auc, gs_file, sep = "\t")
  }
}

pD <- NULL
if (!is.null(gs_auc) && nrow(gs_auc)) {
  GS_LEVELS <- c("All genes", "Marker genes", "Non-marker genes")
  gs_auc[, gene_set := as.character(gene_set)]
  gs_lv <- GS_LEVELS[GS_LEVELS %in% unique(gs_auc$gene_set)]

  d_out <- arm_panel(gs_auc, "gene_set", gs_lv, "LODO AUC")
  pD <- d_out$plot

  cat("\n=== LODO AUC BY GENE SET (multinomial on within-fold PCs) ===\n")
  print(as.data.frame(d_out$summary[order(-subtype, arm)][
    , .(subtype, gene_set = arm, n_folds, mean = round(mean_auc, 3),
        sd = round(sd, 3))]), row.names = FALSE)
}

save_png(pA, "SuppFig13A", 5.4, 4.8, out_dir)
save_png(pB, "SuppFig13B", 5.4, 4.8, out_dir)
if (!is.null(pC)) save_png(pC, "SuppFig13C", 5.4, 4.2, out_dir)
if (!is.null(pD)) save_png(pD, "SuppFig13D", 5.4, 4.8, out_dir)
