#!/usr/bin/env Rscript
# ============================================================
# Fig5B-5E - does the composition->subtype relationship transfer to a
# cohort the model has never seen?
#
# Fig5A asks how much of the subtype signal is compositional, pooled
# over all tumours with no model fitting. This asks whether that
# relationship GENERALISES: leave one cohort out, fit on the other nine
# using only cell-type proportions, predict the held-out cohort.
#
# ---------------------------------------------------------------
# Why the summary is a mean over folds and not a pooled AUC
# ---------------------------------------------------------------
# Both use the same 1,935 predictions. The difference is which pairs of
# tumours get compared.
#
# AUC is the probability that a random positive scores above a random
# negative. Within one fold, both tumours were scored by the SAME model,
# so the comparison is fair. Pooling all folds also compares a tumour
# scored by the Schildkraut-holdout model against one scored by the
# Mok-holdout model - different training sets, different calibration. If
# one fold's probabilities run systematically higher, its negatives
# outrank another fold's positives, and every such pair is counted as an
# error.
#
# That penalty is a property of pooling miscalibrated scores, not of
# whether composition predicts subtype. It is why the pooled estimate
# sat BELOW all ten of its own per-fold values (MES: pooled 0.93,
# per-fold 0.85-0.98; IMR: pooled 0.78, per-fold 0.85-0.95).
#
# So the fold-level AUC is the honest measure of transfer. Panel B
# reports the mean across the ten folds with a CI over folds; the pooled
# value is kept in the exported table for completeness.
#
# ---------------------------------------------------------------
# Two metrics, because they answer different questions
# ---------------------------------------------------------------
#   one-vs-rest AUC     can the model rank MES above non-MES?
#   balanced accuracy   does the largest of four probabilities land on
#                       the right label?
# AUC ~0.75-0.95 while balanced accuracy is ~0.56. Both are correct: a
# model can rank each class well pairwise and still lose the four-way
# argmax, because the classes overlap. AUC matches the per-subtype
# claim, so it leads; balanced accuracy is reported alongside it rather
# than omitted.
#
# The COMPOSITION arm is the paper's claim - no expression is used. The
# expression-PC arms go to the supplementary table as an UPPER BOUND,
# not a competitor: consensusOV derives subtype from expression and the
# PCs compress that same expression.
#
# Usage:
#   Rscript scripts/fig5/05_fig5B_roc_meanSD_and_SuppTableS8.R <out_dir>
# ============================================================

source("scripts/fig5/00_helpers.R")
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(nnet)
})

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]
# Optional: a merged simulated-tumour table (set proportions + consensusOV
# probabilities) for the ceiling analysis in panel E.
sim_merged <- if (length(args) >= 2) args[2] else NULL

prob_path <- file.path(out_dir, "LODO_all_probabilities.tsv")
perf_path <- file.path(out_dir, "LODO_performance_multinom_and_RF.tsv")
if (!file.exists(prob_path)) stop("Missing ", prob_path, " - run 04 first.")

prob_dt <- fread(prob_path)
perf_dt <- if (file.exists(perf_path)) fread(perf_path) else NULL

classes <- c("IMR", "DIF", "PRO", "MES")
subtype_colors <- c(IMR = "#000000", DIF = "#CC2C7A",
                    PRO = "#00A9A5", MES = "#6E6E6E")
INK <- "black"; RULE <- "grey15"

NICE <- c(SCHILDKRAUT = "Schildkraut", TCGA_microarray = "TCGA (array)",
          TCGA_RNASeqV2 = "TCGA (RNA-seq)", GSE140082 = "ICON7",
          GSE26712 = "Bonome", GSE9891 = "Tothill", E_MTAB_386 = "Bentink",
          PMID17290060 = "Dressman", GSE18520 = "Mok", GSE240929 = "GSE240929")

ggrepel_or_text <- function(d) {
  if (requireNamespace("ggrepel", quietly = TRUE))
    ggrepel::geom_text_repel(data = d, aes(label = subtype), size = 8,
                             colour = "grey15", seed = 1, box.padding = 0.6)
  else
    geom_text(data = d, aes(label = subtype), size = 8, colour = "grey15",
              vjust = -1.4)
}

# ------------------------------------------------------------
# One-vs-rest AUC, by rank sum, so no pROC dependency
# ------------------------------------------------------------
auc_ovr <- function(score, is_pos) {
  ok <- is.finite(score) & !is.na(is_pos)
  score <- score[ok]; is_pos <- is_pos[ok]
  np <- sum(is_pos); nn <- sum(!is_pos)
  if (np < 3 || nn < 3) return(NA_real_)
  r <- rank(score, ties.method = "average")
  (sum(r[is_pos]) - np * (np + 1) / 2) / (np * nn)
}

# ------------------------------------------------------------
# Per fold x model x subtype
# ------------------------------------------------------------
auc_dt <- rbindlist(lapply(
  split(prob_dt, by = c("algorithm", "model", "dataset_holdout")),
  function(d) {
    rbindlist(lapply(classes, function(cl) {
      pcol <- paste0("p_", cl)
      if (!pcol %in% names(d)) return(NULL)
      data.table(algorithm = d$algorithm[1], model = d$model[1],
                 dataset_holdout = d$dataset_holdout[1], subtype = cl,
                 n_test = nrow(d), n_pos = sum(d$y_true == cl),
                 auc = auc_ovr(d[[pcol]], d$y_true == cl))
    }))
  }), fill = TRUE)


COMP <- prob_dt[model == "Composition" & algorithm == "Multinomial logit"]
if (!nrow(COMP)) stop("No composition-only multinomial predictions found.")
comp_fold <- auc_dt[model == "Composition" & algorithm == "Multinomial logit"]
message("[INFO] composition-only: ", nrow(COMP), " predictions across ",
        uniqueN(comp_fold$dataset_holdout), " folds")

# ------------------------------------------------------------
# Panel B - mean AUC across folds
#
# CI is a normal interval on the ten fold-level values, so it describes
# variation BETWEEN cohorts: how much the transfer performance moves
# depending on which cohort is held out. That is the relevant
# uncertainty for a generalisation claim.
# ------------------------------------------------------------
summ <- comp_fold[, {
  a <- auc[is.finite(auc)]
  k <- length(a)
  se <- if (k > 1) sd(a) / sqrt(k) else NA_real_
  .(mean_auc = mean(a), sd_auc = if (k > 1) sd(a) else NA_real_,
    n_folds = k,
    lo = if (k > 1) mean(a) - 1.96 * se else NA_real_,
    hi = if (k > 1) mean(a) + 1.96 * se else NA_real_,
    min_auc = min(a), max_auc = max(a))
}, by = subtype]

# pooled value retained for the table only, with its caveat
pooled <- rbindlist(lapply(classes, function(cl) {
  pcol <- paste0("p_", cl)
  data.table(subtype = cl,
             pooled_auc = auc_ovr(COMP[[pcol]], COMP$y_true == cl))
}))
summ <- merge(summ, pooled, by = "subtype")

fwrite(summ, file.path(out_dir, "Fig5B_composition_AUC_byFold_summary.tsv"),
       sep = "\t")

cat("\n===== COMPOSITION-ONLY LODO AUC (one-vs-rest) =====\n")
print(summ[order(-mean_auc),
           .(subtype, n_folds,
             mean_auc = round(mean_auc, 3),
             sd = round(sd_auc, 3),
             ci = sprintf("%.3f-%.3f", lo, hi),
             range = sprintf("%.2f-%.2f", min_auc, max_auc),
             pooled = round(pooled_auc, 3))])
cat("\n  mean_auc  = mean over the ten held-out cohorts (panel B)\n")
cat("  pooled    = all folds concatenated; lower because it compares\n")
cat("              probabilities produced by different fold models\n")
if (!is.null(perf_dt) && "balacc_mn_comp" %in% names(perf_dt))
  cat(sprintf("\nbalanced accuracy across folds = %.3f (chance = 0.25)\n",
              mean(perf_dt$balacc_mn_comp, na.rm = TRUE)))
cat("\n")

lv <- c("MES", "IMR", "DIF", "PRO")
summ[, subtype := factor(subtype, levels = rev(lv))]
comp_fold[, subtype := factor(subtype, levels = rev(lv))]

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

pB <- ggplot(summ, aes(mean_auc, subtype)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey55",
             linewidth = 1.1) +
  geom_point(data = comp_fold, aes(auc, subtype), colour = "grey70",
             size = 3.4, alpha = 0.85) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.24,
                colour = INK, linewidth = 1.2) +
  geom_point(aes(fill = subtype), shape = 21, size = 8.0, colour = INK,
             stroke = 1.1) +
  scale_fill_manual(values = subtype_colors) +
  scale_x_continuous(limits = c(0.4, 1), breaks = c(0.5, 0.75, 1)) +
  labs(x = "LODO AUC, composition only") +
  th_dot

ggsave(file.path(out_dir, "Fig5B.png"), pB,
       width = 5.4, height = 4.2, dpi = 400)
message("[SAVE] Fig5B_composition_AUC.pdf / .png")

# ------------------------------------------------------------
# Panel C - the same fold-level values, one strip per subtype
# ------------------------------------------------------------
cf <- copy(comp_fold)
cf[, label := ifelse(dataset_holdout %in% names(NICE),
                     NICE[dataset_holdout], dataset_holdout)]
setorder(cf, n_test)
cf[, label := factor(label, levels = unique(label))]

# 2x2 rather than a single row, so the panel is roughly square and fits
# beside A and B. Cohort labels appear on the left column only; the
# x axis on the bottom row only.
one_strip <- function(st, show_y, show_x) {
  d <- cf[subtype == st]
  ggplot(d, aes(auc, label)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey55",
               linewidth = 1.0) +
    geom_point(aes(size = n_test), shape = 21, fill = "grey25", colour = INK,
               stroke = 0.9) +
    scale_size_continuous(range = c(2.8, 7.0), guide = "none") +
    scale_x_continuous(limits = c(0.3, 1), breaks = c(0.5, 0.75, 1),
                       labels = c("0.50", "0.75", "1.00")) +
    theme_classic(base_size = 22) +
    theme(panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.0),
          axis.line = element_line(linewidth = 1.0, colour = RULE),
          axis.ticks = element_line(linewidth = 1.0, colour = RULE),
          axis.ticks.y = element_blank(),
          axis.title = element_blank(),
          axis.text.x = if (show_x) element_text(size = 16, colour = INK)
                        else element_blank(),
          axis.text.y = if (show_y) element_text(size = 15, colour = INK)
                        else element_blank(),
          plot.title = element_text(size = 19, hjust = 0.5, colour = INK),
          legend.position = "none",
          plot.margin = margin(4, 8, 4, if (show_y) 2 else 6)) +
    labs(title = st)
}

# lv is MES, IMR, DIF, PRO -> row 1: MES IMR ; row 2: DIF PRO
strips <- list(
  one_strip(lv[1], show_y = TRUE,  show_x = FALSE),
  one_strip(lv[2], show_y = FALSE, show_x = FALSE),
  one_strip(lv[3], show_y = TRUE,  show_x = TRUE),
  one_strip(lv[4], show_y = FALSE, show_x = TRUE)
)

pC <- wrap_plots(strips, nrow = 2, ncol = 2) +
  plot_annotation(caption = "LODO AUC, composition only",
                  theme = theme(plot.caption = element_text(
                    size = 18, hjust = 0.5, colour = INK,
                    margin = margin(t = 2))))

ggsave(file.path(out_dir, "Fig5C.png"), pC,
       width = 6.2, height = 9.0, dpi = 400)
message("[SAVE] Fig5C_composition_AUC_byCohort.pdf / .png")

# ------------------------------------------------------------
# Panel D - where does composition fail?
#
# Balanced accuracy is 0.56 while the AUCs run 0.81-0.96. That gap means
# the errors are structured, not diffuse: the model ranks each subtype
# well pairwise but loses the four-way argmax. A confusion matrix says
# WHICH subtypes it cannot separate, which is the mechanism behind the
# ordering in A and B rather than another summary of it.
#
# Rows are normalised within the true class, so each row sums to 1 and
# the diagonal is per-subtype recall. Without that, the largest classes
# would dominate the colour scale.
# ------------------------------------------------------------
COMP[, pred := {
  pm <- as.matrix(.SD)
  factor(classes[max.col(pm, ties.method = "first")], levels = classes)
}, .SDcols = paste0("p_", classes)]
COMP[, truth := factor(y_true, levels = classes)]

cm <- COMP[, .N, by = .(truth, pred)]
cm <- merge(CJ(truth = factor(classes, levels = classes),
               pred  = factor(classes, levels = classes)),
            cm, by = c("truth", "pred"), all.x = TRUE)
cm[is.na(N), N := 0L]
cm[, frac := N / sum(N), by = truth]

fwrite(cm, file.path(out_dir, "Fig5D_confusion_matrix.tsv"), sep = "\t")
cat("\n===== CONFUSION MATRIX (row-normalised; diagonal = recall) =====\n")
print(dcast(cm, truth ~ pred, value.var = "frac")[
  , lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\n")

cm[, truth := factor(as.character(truth), levels = rev(classes))]
cm[, pred  := factor(as.character(pred),  levels = classes)]

pD <- ggplot(cm, aes(pred, truth)) +
  geom_tile(aes(fill = frac), colour = "grey10", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", frac),
                colour = frac > 0.5), size = 7, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15")) +
  scale_fill_gradient(low = "white", high = "#1F5FA0", limits = c(0, 1),
                      breaks = c(0, 0.5, 1), name = "Fraction") +
  coord_fixed() +
  labs(x = "Predicted", y = expression(italic("consensusOV")~"call")) +
  theme_classic(base_size = 28) +
  theme(panel.border = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_text(size = 24, colour = INK),
        axis.title = element_text(size = 22, colour = INK),
        legend.title = element_text(size = 19, colour = INK),
        legend.text = element_text(size = 17, colour = INK),
        legend.key.width = unit(0.8, "lines"),
        plot.margin = margin(6, 10, 6, 4))

ggsave(file.path(out_dir, "Fig5D.png"), pD,
       width = 6.9, height = 5.3, dpi = 400)
message("[SAVE] Fig5D_confusion_matrix.pdf / .png")

# ------------------------------------------------------------
# Panel E - is the DIF/PRO collapse biology, or deconvolution error?
#
# D shows a composition-only model cannot separate DIF from PRO. In real
# tumours there is no way to tell whether that is because the two are
# genuinely not compositionally distinct, or because the nine INFERRED
# proportions are too coarse to capture a difference that exists.
#
# The simulations settle it, because their composition is set rather
# than estimated. Fitting the same model on TRUE proportions gives the
# ceiling: the best any composition-based classifier could do if
# deconvolution were perfect.
#
#   ceiling ~ observed   the limit is real - DIF and PRO are not
#                        compositionally distinct
#   ceiling >> observed  the limit is deconvolution accuracy, and the
#                        real-tumour numbers are an underestimate
#
# This is not circular. consensusOV is run on the simulated expression;
# the predictors are the mixing proportions used to build it. Nothing
# about the subtype call enters the composition, and no expression
# enters the model.
#
# Cross-validation here is k-fold, not LODO: the simulations are one
# generated set, so there are no cohorts to hold out. That makes it a
# ceiling rather than a like-for-like comparison, and it is described as
# such.
# ------------------------------------------------------------
if (!is.null(sim_merged) && file.exists(sim_merged)) {
  SIM <- fread(sim_merged)
  message("[SIM] ", basename(sim_merged), ": ", nrow(SIM), " rows, ",
          ncol(SIM), " columns")

  # The Fig2 merged tables are LONG - one row per pseudobulk x cell type x
  # subtype - so they are pivoted to one row per pseudobulk here rather
  # than requiring a separate reshaping step outside the script. A file
  # that is already wide passes through untouched.
  long_cols <- c("id", "cell_type", "cell_type_proportion", "subtype")
  if (all(long_cols %in% names(SIM))) {
    val <- intersect(c("values_ov", "value", "probability", "prob"), names(SIM))
    if (!length(val)) stop("[SIM] long format but no probability column found")
    message("[SIM] long format detected; pivoting (probability = ", val[1], ")")

    props <- dcast(unique(SIM[, .(id, cell_type, cell_type_proportion)]),
                   id ~ cell_type, value.var = "cell_type_proportion")
    probs <- dcast(unique(SIM[, .(id, subtype, get(val[1]))]),
                   id ~ subtype, value.var = "V3")
    SIM <- merge(props, probs, by = "id")

    # consensusOV long names -> the short codes used everywhere else
    ren <- c(Immunoreactive = "IMR", Differentiated = "DIF",
             Proliferative = "PRO", Mesenchymal = "MES")
    for (o in names(ren))
      if (o %in% names(SIM)) setnames(SIM, o, ren[[o]])

    message("[SIM] pivoted to ", nrow(SIM), " pseudobulks x ", ncol(SIM),
            " columns")
    message("[SIM] columns: ", paste(names(SIM), collapse = ", "))
  }

  sim_prob <- intersect(classes, names(SIM))
  if (length(sim_prob) < 4) {
    message("[SIM] no IMR/DIF/PRO/MES probability columns; skipping panel E")
  } else {
    drop_c <- unique(c("dataset", "sample", "sample_global", "subtype",
                       "margin", "consensusOV", "source", "platform", classes))
    cand <- setdiff(names(SIM), drop_c)
    cand <- cand[vapply(SIM[, ..cand], is.numeric, logical(1))]
    looks_prop <- vapply(cand, function(cn) {
      v <- SIM[[cn]][is.finite(SIM[[cn]])]
      length(v) > 20 && min(v) >= -0.05 && max(v) <= 1.05
    }, logical(1))
    sim_props <- cand[looks_prop]
    message("[SIM] true proportion columns (", length(sim_props), "): ",
            paste(sim_props, collapse = ", "))

    if (length(sim_props) < 3) {
      message("[SIM] too few proportion columns; skipping panel E")
    } else {
      om <- sim_props[grepl("endoth", sim_props, ignore.case = TRUE)]
      sim_use <- if (length(om) == 1) setdiff(sim_props, om) else
                 sim_props[-length(sim_props)]
      message("[SIM] reference dropped: ",
              setdiff(sim_props, sim_use))

      SIM[, truth := factor(classes[max.col(as.matrix(.SD),
                                            ties.method = "first")],
                            levels = classes), .SDcols = classes]
      cat("\n[SIM] subtype calls on simulated tumours:\n")
      print(table(SIM$truth))

      set.seed(1L)
      K <- 5L
      SIM[, fold := sample(rep(seq_len(K), length.out = .N))]
      fml_sim <- as.formula(paste("truth ~", paste(bt(sim_use), collapse = " + ")))

      sim_pred <- rbindlist(lapply(seq_len(K), function(k) {
        tr <- SIM[fold != k]; te <- SIM[fold == k]
        if (nlevels(droplevels(tr$truth)) < 2) return(NULL)
        fit <- tryCatch(suppressWarnings(
          nnet::multinom(fml_sim, data = as.data.frame(tr), trace = FALSE,
                         MaxNWts = 20000)), error = function(e) NULL)
        if (is.null(fit)) return(NULL)
        pr <- as.matrix(predict(fit, newdata = as.data.frame(te), type = "probs"))
        miss <- setdiff(classes, colnames(pr))
        if (length(miss)) {
          add <- matrix(0, nrow(pr), length(miss), dimnames = list(NULL, miss))
          pr <- cbind(pr, add)
        }
        pr <- pr[, classes, drop = FALSE]
        d <- data.table(fold = k, truth = te$truth)
        for (cl in classes) d[[paste0("p_", cl)]] <- pr[, cl]
        d
      }), fill = TRUE)

      if (!nrow(sim_pred)) {
        message("[SIM] no folds produced predictions; skipping panel E")
      } else {
        sim_auc <- rbindlist(lapply(classes, function(cl) {
          per <- sim_pred[, .(auc = auc_ovr(get(paste0("p_", cl)), truth == cl)),
                          by = fold]
          a <- per$auc[is.finite(per$auc)]
          data.table(subtype = cl, source = "Simulated (true)",
                     mean_auc = mean(a),
                     lo = mean(a) - 1.96 * sd(a) / sqrt(length(a)),
                     hi = mean(a) + 1.96 * sd(a) / sqrt(length(a)))
        }))

        real_auc <- summ[, .(subtype = as.character(subtype),
                             source = "Real (inferred)",
                             mean_auc, lo, hi)]
        cmpF <- rbind(real_auc, sim_auc, fill = TRUE)
        fwrite(cmpF, file.path(out_dir, "Fig5E_ceiling_true_vs_inferred.tsv"),
               sep = "\t")

        cat("\n===== CEILING: TRUE vs INFERRED COMPOSITION =====\n")
        print(dcast(cmpF, subtype ~ source, value.var = "mean_auc")[
          , lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
        cat("\n")

        cmpF[, subtype := factor(subtype, levels = rev(lv))]
        cmpF[, source := factor(source,
                                levels = c("Real (inferred)",
                                           "Simulated (true)"))]

        pE <- ggplot(cmpF, aes(mean_auc, subtype, shape = source)) +
          geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey55",
                     linewidth = 1.0) +
          geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y",
                        width = 0.22, colour = INK, linewidth = 1.0,
                        position = position_dodge(width = 0.55)) +
          geom_point(aes(fill = subtype), size = 6.6, colour = INK,
                     stroke = 1.1, position = position_dodge(width = 0.55)) +
          scale_fill_manual(values = subtype_colors, guide = "none") +
          scale_shape_manual(values = c(21, 24), name = NULL) +
          scale_x_continuous(limits = c(0.4, 1), breaks = c(0.5, 0.75, 1),
                             labels = c("0.50", "0.75", "1.00")) +
          scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
          labs(x = "AUC, composition only") +
          th_dot +
          # Legend inside the panel so the plotting area matches Fig5B
          # exactly at the same canvas size - the two sit side by side.
          # Legend above the panel rather than inside it: the plotting
          # area then starts below the labels instead of overlapping the
          # top row.
          theme(legend.position = "top",
                legend.justification = "center",
                legend.direction = "horizontal",
                legend.margin = margin(0, 0, 2, 0),
                legend.box.spacing = unit(2, "pt"),
                legend.key.height = unit(0.9, "lines"),
                legend.key.width = unit(1.1, "lines"),
                legend.text = element_text(size = 14, colour = INK))

        ggsave(file.path(out_dir, "Fig5E.png"), pE,
               width = 5.4, height = 4.2, dpi = 400)
        message("[SAVE] Fig5E_ceiling_true_vs_inferred.pdf / .png")
      }
    }
  }
} else {
  message("[NOTE] no simulated merged file given; skipping panel E. ",
          "Pass it as the second argument.")
}

message("[NOTE] the permutation null is computed by ",
        "plot_SuppFig13_prediction_robustness.R")
