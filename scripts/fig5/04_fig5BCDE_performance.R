#!/usr/bin/env Rscript
# ============================================================
# Figures 5B to 5E: how well composition alone predicts the subtype call
# in a cohort the model has not seen
#
# Reads the leave-one-dataset-out predictions from 03_lodo_models.R and
# summarizes the composition-only multinomial model. The expression-PC
# models are in the tables 03 writes, not in these panels.
#
# AUC is one-vs-rest, computed by rank sum within each held-out cohort, so
# every comparison is between two tumors scored by the same model. The
# summary is the mean over held-out cohorts with a normal 95% CI over
# those cohorts. The AUC of all predictions pooled is written to the table
# as well; it compares tumors scored by different fold models and is not
# plotted.
#
# Panels:
#
#   Fig5B  mean held-out AUC per subtype with 95% CI, each held-out
#          cohort's AUC as a gray point
#   Fig5C  held-out AUC per cohort, one strip per subtype (2 x 2), point
#          size by cohort size
#   Fig5D  confusion matrix of the highest-probability call against the
#          consensusOV call, rows normalized so the diagonal is recall
#   Fig5E  the same AUC with composition set rather than inferred: the
#          composition-only model fitted to simulated tumors by 5-fold
#          cross-validation, beside the primary-tumor values from B.
#          Drawn only when the simulated table is given.
#
# Outputs, written to <out_dir>:
#
#   Fig5B.png, Fig5C.png, Fig5D.png, Fig5E.png   PNG at 300 dpi
#   Fig5B_composition_AUC_byFold_summary.tsv     per subtype: mean, SD,
#                                                CI, range and pooled AUC
#   Fig5C_composition_AUC_byFold.tsv             per held-out cohort and
#                                                subtype: n, positives, AUC
#   Fig5D_confusion_matrix.tsv                   counts and row fractions
#   Fig5E_ceiling_true_vs_inferred.tsv           per subtype and source:
#                                                mean AUC and CI
#
# The permutation null for these AUCs is computed by the Fig. S13 script.
#
# Usage, from the repository root (normally run through 99_run_Fig5.R):
#
#   Rscript scripts/fig5/04_fig5BCDE_performance.R <out_dir> [simulated.csv]
#
# Input formats:
#   <out_dir>/LODO_all_probabilities.tsv and
#   LODO_performance_multinom_and_RF.tsv from 03_lodo_models.R.
#   simulated.csv (optional, for E): the simulated tumors with their set
#   proportions and consensusOV probabilities, either long (id,
#   cell_type, cell_type_proportion, subtype, values_ov; the simulation
#   output) or wide (one row per tumor, IMR/DIF/PRO/MES columns and one
#   column per compartment).
# ============================================================

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
source(file.path(get_script_dir(), "00_helpers.R"))
suppressPackageStartupMessages(library(patchwork))

# ------------------------------------------------------------
# 1. Arguments and inputs
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1)
  stop("Usage: Rscript 04_fig5BCDE_performance.R <out_dir> [simulated.csv]")
out_dir    <- args[1]
sim_merged <- if (length(args) >= 2) args[2] else NULL

prob_path <- file.path(out_dir, "LODO_all_probabilities.tsv")
perf_path <- file.path(out_dir, "LODO_performance_multinom_and_RF.tsv")
if (!file.exists(prob_path)) stop("Not found: ", prob_path, "  (run 03_lodo_models.R first)")
prob_dt <- fread(prob_path)
perf_dt <- if (file.exists(perf_path)) fread(perf_path) else NULL

classes <- c("IMR", "DIF", "PRO", "MES")
# rows top to bottom in B, C and E
lv <- c("MES", "IMR", "DIF", "PRO")

# Same palette as scripts/plot_helpers.R
subtype_colors <- c(IMR = "#000000", DIF = "#CC2C7A",
                    PRO = "#00A9A5", MES = "#6E6E6E")
INK <- "black"; RULE <- "gray15"

# ------------------------------------------------------------
# 2. One-vs-rest AUC by rank sum (Mann-Whitney)
# ------------------------------------------------------------
auc_ovr <- function(score, is_pos) {
  ok <- is.finite(score) & !is.na(is_pos)
  score <- score[ok]; is_pos <- is_pos[ok]
  np <- sum(is_pos); nn <- sum(!is_pos)
  if (np < 3 || nn < 3) return(NA_real_)
  r <- rank(score, ties.method = "average")
  (sum(r[is_pos]) - np * (np + 1) / 2) / (np * nn)
}

# composition-only multinomial predictions
COMP <- prob_dt[model == "Composition" & algorithm == "Multinomial logit"]
if (!nrow(COMP)) stop("No composition-only multinomial predictions found.")

# AUC per held-out cohort and subtype
comp_fold <- rbindlist(lapply(split(COMP, by = "dataset_holdout"), function(d) {
  rbindlist(lapply(classes, function(cl) {
    data.table(dataset_holdout = d$dataset_holdout[1], subtype = cl,
               n_test = nrow(d), n_pos = sum(d$y_true == cl),
               auc = auc_ovr(d[[paste0("p_", cl)]], d$y_true == cl))
  }))
}))
message("[INFO] composition only: ", nrow(COMP), " predictions across ",
        uniqueN(comp_fold$dataset_holdout), " held-out cohorts")
fwrite(comp_fold, file.path(out_dir, "Fig5C_composition_AUC_byFold.tsv"), sep = "\t")

# ------------------------------------------------------------
# 3. Summary over held-out cohorts (panel B)
# ------------------------------------------------------------
summ <- comp_fold[, {
  a <- auc[is.finite(auc)]
  k <- length(a)
  se <- if (k > 1) sd(a) / sqrt(k) else NA_real_
  .(mean_auc = mean(a),
    sd_auc   = if (k > 1) sd(a) else NA_real_,
    n_folds  = k,
    lo = mean(a) - 1.96 * se,
    hi = mean(a) + 1.96 * se,
    min_auc = min(a), max_auc = max(a))
}, by = subtype]

pooled <- rbindlist(lapply(classes, function(cl)
  data.table(subtype = cl, pooled_auc = auc_ovr(COMP[[paste0("p_", cl)]], COMP$y_true == cl))))
summ <- merge(summ, pooled, by = "subtype")
fwrite(summ, file.path(out_dir, "Fig5B_composition_AUC_byFold_summary.tsv"), sep = "\t")

cat("\n=== Held-out AUC, composition only (one-vs-rest) ===\n")
print(summ[order(-mean_auc),
           .(subtype, n_folds,
             mean_auc = round(mean_auc, 3),
             sd       = round(sd_auc, 3),
             ci       = sprintf("%.3f-%.3f", lo, hi),
             range    = sprintf("%.2f-%.2f", min_auc, max_auc),
             pooled   = round(pooled_auc, 3))])
if (!is.null(perf_dt) && "balacc_mn_comp" %in% names(perf_dt))
  cat(sprintf("\nbalanced accuracy, mean over held-out cohorts = %.3f (chance = 0.25)\n",
              mean(perf_dt$balacc_mn_comp, na.rm = TRUE)))
cat("\n")

# Shared styling for the dot panels B and E
th_dot <- theme_classic(base_size = 28) +
  theme(panel.border = element_rect(fill = NA, color = RULE, linewidth = 1.1),
        axis.line    = element_line(linewidth = 1.1, color = RULE),
        axis.ticks   = element_line(linewidth = 1.1, color = RULE),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text    = element_text(size = 26, color = INK),
        axis.text.x  = element_text(size = 22, color = INK),
        axis.title.x = element_text(size = 22, color = INK),
        legend.position = "none",
        plot.margin = margin(6, 10, 6, 4))

# ============================================================
# Panel B
# ============================================================
summ_p <- copy(summ)[, subtype := factor(subtype, levels = rev(lv))]
fold_p <- copy(comp_fold)[, subtype := factor(subtype, levels = rev(lv))]

pB <- ggplot(summ_p, aes(mean_auc, subtype)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray55", linewidth = 1.1) +
  geom_point(data = fold_p, aes(auc, subtype), color = "gray70", size = 3.4, alpha = 0.85) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.24,
                color = INK, linewidth = 1.2) +
  geom_point(aes(fill = subtype), shape = 21, size = 8.0, color = INK, stroke = 1.1) +
  scale_fill_manual(values = subtype_colors) +
  scale_x_continuous(limits = c(0.4, 1), breaks = c(0.5, 0.75, 1)) +
  labs(x = "LODO AUC, composition only") +
  th_dot

ggsave(file.path(out_dir, "Fig5B.png"), pB, width = 5.4, height = 4.2, dpi = 300)
message("[SAVE] Fig5B.png")

# ============================================================
# Panel C
#
# 2 x 2 strips (MES, IMR / DIF, PRO). Cohorts ordered by size, smallest at
# the bottom; cohort names on the left column only, x axis on the bottom
# row only.
# ============================================================
cf <- copy(comp_fold)
cf[, label := cohort_label(dataset_holdout)]
setorder(cf, n_test)
cf[, label := factor(label, levels = unique(label))]

one_strip <- function(st, show_y, show_x) {
  ggplot(cf[subtype == st], aes(auc, label)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray55", linewidth = 1.0) +
    geom_point(aes(size = n_test), shape = 21, fill = "gray25", color = INK, stroke = 0.9) +
    scale_size_continuous(range = c(2.8, 7.0), guide = "none") +
    scale_x_continuous(limits = c(0.3, 1), breaks = c(0.5, 0.75, 1),
                       labels = c("0.50", "0.75", "1.00")) +
    theme_classic(base_size = 22) +
    theme(panel.border = element_rect(fill = NA, color = RULE, linewidth = 1.0),
          axis.line    = element_line(linewidth = 1.0, color = RULE),
          axis.ticks   = element_line(linewidth = 1.0, color = RULE),
          axis.ticks.y = element_blank(),
          axis.title   = element_blank(),
          axis.text.x  = if (show_x) element_text(size = 16, color = INK) else element_blank(),
          axis.text.y  = if (show_y) element_text(size = 15, color = INK) else element_blank(),
          plot.title   = element_text(size = 19, hjust = 0.5, color = INK),
          legend.position = "none",
          plot.margin = margin(4, 8, 4, if (show_y) 2 else 6)) +
    labs(title = st)
}

pC <- wrap_plots(list(one_strip(lv[1], show_y = TRUE,  show_x = FALSE),
                      one_strip(lv[2], show_y = FALSE, show_x = FALSE),
                      one_strip(lv[3], show_y = TRUE,  show_x = TRUE),
                      one_strip(lv[4], show_y = FALSE, show_x = TRUE)),
                 nrow = 2, ncol = 2) +
  plot_annotation(caption = "LODO AUC, composition only",
                  theme = theme(plot.caption = element_text(
                    size = 18, hjust = 0.5, color = INK, margin = margin(t = 2))))

ggsave(file.path(out_dir, "Fig5C.png"), pC, width = 6.2, height = 9.0, dpi = 300)
message("[SAVE] Fig5C.png")

# ============================================================
# Panel D
#
# Predicted call = the highest of the four predicted probabilities. Rows
# are normalized within the consensusOV call, so each row sums to 1.
# ============================================================
COMP[, pred := factor(classes[max.col(as.matrix(.SD), ties.method = "first")],
                      levels = classes), .SDcols = paste0("p_", classes)]
COMP[, truth := factor(y_true, levels = classes)]

cm <- COMP[, .N, by = .(truth, pred)]
cm <- merge(CJ(truth = factor(classes, levels = classes),
               pred  = factor(classes, levels = classes)),
            cm, by = c("truth", "pred"), all.x = TRUE)
cm[is.na(N), N := 0L]
cm[, frac := N / sum(N), by = truth]
fwrite(cm, file.path(out_dir, "Fig5D_confusion_matrix.tsv"), sep = "\t")

cat("\n=== Confusion matrix, row-normalized (diagonal = recall) ===\n")
print(dcast(cm, truth ~ pred, value.var = "frac")[
  , lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\n")

cm[, truth := factor(as.character(truth), levels = rev(classes))]
cm[, pred  := factor(as.character(pred),  levels = classes)]

pD <- ggplot(cm, aes(pred, truth)) +
  geom_tile(aes(fill = frac), color = "gray10", linewidth = 0.4) +
  # white text on dark cells
  geom_text(aes(label = sprintf("%.2f", frac), color = frac > 0.5),
            size = 7, show.legend = FALSE) +
  scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "gray15")) +
  scale_fill_gradient(low = "white", high = "#1F5FA0", limits = c(0, 1),
                      breaks = c(0, 0.5, 1), name = "Fraction") +
  coord_fixed() +
  labs(x = "Predicted", y = expression(italic("consensusOV")~"call")) +
  theme_classic(base_size = 28) +
  theme(panel.border = element_blank(),
        axis.line    = element_blank(),
        axis.ticks   = element_blank(),
        axis.text    = element_text(size = 24, color = INK),
        axis.title   = element_text(size = 22, color = INK),
        legend.title = element_text(size = 19, color = INK),
        legend.text  = element_text(size = 17, color = INK),
        legend.key.width = unit(0.8, "lines"),
        plot.margin = margin(6, 10, 6, 4))

ggsave(file.path(out_dir, "Fig5D.png"), pD, width = 6.9, height = 5.3, dpi = 300)
message("[SAVE] Fig5D.png")

# ============================================================
# Panel E
#
# The composition-only model fitted to simulated tumors, whose composition
# is set when the mixture is built. consensusOV is run on the simulated
# expression; the model sees only the mixing proportions. The simulations
# have no cohorts, so cross-validation is 5-fold rather than LODO.
# ============================================================
if (is.null(sim_merged) || !file.exists(sim_merged)) {
  message("[NOTE] no simulated table given; Fig5E not drawn.")
  quit(save = "no")
}

SIM <- fread(sim_merged)
message("[SIM] ", basename(sim_merged), ": ", nrow(SIM), " rows")

# Long simulation output -> one row per simulated tumor
if (all(c("id", "cell_type", "cell_type_proportion", "subtype") %in% names(SIM))) {
  val <- intersect(c("values_ov", "value", "probability", "prob"), names(SIM))
  if (!length(val)) stop("[SIM] long format but no probability column found")
  props <- dcast(unique(SIM[, .(id, cell_type, cell_type_proportion)]),
                 id ~ cell_type, value.var = "cell_type_proportion")
  probs <- dcast(unique(SIM[, .(id, subtype, p = get(val[1]))]),
                 id ~ subtype, value.var = "p")
  SIM <- merge(props, probs, by = "id")
  long_names <- c(Immunoreactive = "IMR", Differentiated = "DIF",
                  Proliferative = "PRO", Mesenchymal = "MES")
  for (o in intersect(names(long_names), names(SIM))) setnames(SIM, o, long_names[[o]])
  message("[SIM] long format pivoted to ", nrow(SIM), " tumors")
}
if (length(intersect(classes, names(SIM))) < 4)
  stop("[SIM] need IMR, DIF, PRO and MES probability columns.")

# set proportions: numeric columns with values between 0 and 1
cand <- setdiff(names(SIM), c("id", "dataset", "sample", "sample_global", "subtype",
                              "margin", "consensusOV", "source", "platform", classes))
cand <- cand[vapply(SIM[, ..cand], is.numeric, logical(1))]
sim_props <- cand[vapply(cand, function(cn) {
  v <- SIM[[cn]][is.finite(SIM[[cn]])]
  length(v) > 20 && min(v) >= -0.05 && max(v) <= 1.05
}, logical(1))]
if (length(sim_props) < 3) stop("[SIM] fewer than 3 proportion columns found.")

# endothelial cell as the reference, as for the primary tumors
om <- sim_props[grepl("endoth", sim_props, ignore.case = TRUE)]
sim_use <- if (length(om) == 1) setdiff(sim_props, om) else sim_props[-length(sim_props)]
message("[SIM] proportions: ", paste(sim_use, collapse = ", "),
        "; reference: ", setdiff(sim_props, sim_use))

# subtype call = highest probability
SIM[, truth := factor(classes[max.col(as.matrix(.SD), ties.method = "first")],
                      levels = classes), .SDcols = classes]
cat("\n[SIM] subtype calls:\n"); print(table(SIM$truth))

set.seed(1L)
K <- 5L
SIM[, fold := sample(rep(seq_len(K), length.out = .N))]
fml_sim <- as.formula(paste("truth ~", paste(bt(sim_use), collapse = " + ")))

sim_pred <- rbindlist(lapply(seq_len(K), function(k) {
  tr <- SIM[fold != k]; te <- SIM[fold == k]
  if (nlevels(droplevels(tr$truth)) < 2) return(NULL)
  fit <- tryCatch(suppressWarnings(
    nnet::multinom(fml_sim, data = as.data.frame(tr), trace = FALSE, MaxNWts = 20000)),
    error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  pr <- as.matrix(predict(fit, newdata = as.data.frame(te), type = "probs"))
  miss <- setdiff(classes, colnames(pr))
  if (length(miss)) pr <- cbind(pr, matrix(0, nrow(pr), length(miss), dimnames = list(NULL, miss)))
  d <- data.table(fold = k, truth = te$truth)
  for (cl in classes) d[[paste0("p_", cl)]] <- pr[, cl]
  d
}), fill = TRUE)
if (!nrow(sim_pred)) stop("[SIM] no fold produced predictions.")

# mean AUC over the five folds, CI over folds, as for the primary tumors
sim_auc <- rbindlist(lapply(classes, function(cl) {
  a <- sim_pred[, .(auc = auc_ovr(get(paste0("p_", cl)), truth == cl)), by = fold]$auc
  a <- a[is.finite(a)]
  data.table(subtype = cl, source = "Simulated (true)", mean_auc = mean(a),
             lo = mean(a) - 1.96 * sd(a) / sqrt(length(a)),
             hi = mean(a) + 1.96 * sd(a) / sqrt(length(a)))
}))
real_auc <- summ[, .(subtype, source = "Real (inferred)", mean_auc, lo, hi)]
cmpE <- rbind(real_auc, sim_auc, fill = TRUE)
fwrite(cmpE, file.path(out_dir, "Fig5E_ceiling_true_vs_inferred.tsv"), sep = "\t")

cat("\n=== AUC with set (simulated) against inferred (primary) composition ===\n")
print(dcast(cmpE, subtype ~ source, value.var = "mean_auc")[
  , lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\n")

cmpE[, subtype := factor(subtype, levels = rev(lv))]
cmpE[, source  := factor(source, levels = c("Real (inferred)", "Simulated (true)"))]

pE <- ggplot(cmpE, aes(mean_auc, subtype, shape = source)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray55", linewidth = 1.0) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.22,
                color = INK, linewidth = 1.0, position = position_dodge(width = 0.55)) +
  geom_point(aes(fill = subtype), size = 6.6, color = INK, stroke = 1.1,
             position = position_dodge(width = 0.55)) +
  scale_fill_manual(values = subtype_colors, guide = "none") +
  scale_shape_manual(values = c(21, 24), name = NULL) +
  scale_x_continuous(limits = c(0.4, 1), breaks = c(0.5, 0.75, 1),
                     labels = c("0.50", "0.75", "1.00")) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
  labs(x = "AUC, composition only") +
  th_dot +
  # legend above the panel, so the plotting area lines up with B
  theme(legend.position = "top",
        legend.justification = "center",
        legend.direction = "horizontal",
        legend.margin = margin(0, 0, 2, 0),
        legend.box.spacing = unit(2, "pt"),
        legend.key.height = unit(0.9, "lines"),
        legend.key.width = unit(1.1, "lines"),
        legend.text = element_text(size = 14, color = INK))

ggsave(file.path(out_dir, "Fig5E.png"), pE, width = 5.4, height = 4.2, dpi = 300)
message("[SAVE] Fig5E.png")
