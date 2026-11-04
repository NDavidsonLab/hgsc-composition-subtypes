#!/usr/bin/env Rscript
# ============================================================
# 18  Supplementary Figure 14E: the subtype hazard ratios re-estimated
#     with cohort as a stratum rather than pooled by meta-analysis
#
# Figure 5F pools eight within-cohort Cox models by random effects, and
# Fig S14C reports that the proportional hazards assumption is violated
# in some of them. A reviewer's reading of that is reasonable: if the
# baseline hazard is not shared, a pooled hazard ratio is an average of
# estimates fitted under a misspecified model.
#
# The sensitivity analysis is the same comparison fitted differently.
# One Cox model on the pooled tumors, with cohort entered as a stratum,
# so each cohort keeps its own baseline hazard and contributes only its
# within-cohort comparisons. Stage and age are stratified rather than
# fitted, for two reasons: they are the covariates whose effect is least
# likely to be proportional over this follow-up, and stratifying keeps
# the cohorts where stage is invariant or age is unrecorded, which a
# fitted term would drop.
#
# Two models, matching Fig 5F:
#   Subtype                  subtype alone
#   Subtype + composition    subtype with the three compartments
#
# If the attenuation of the IMR estimate holds here, it is not an
# artifact of pooling.
#
# Inputs (results/Fig5_prediction/survival, from scripts/fig5 06):
#   objects/survival_joined.rds        per-tumor table
#   Fig5_survival_meta_pooled.tsv      the pooled estimates, for the
#                                      comparison; falls back to
#                                      results/supp_fig/SuppFig14AB_loco.tsv
#
# Outputs (results/supp_fig):
#   SuppFig14E.png
#   SuppFig14E_stratified.tsv          the stratified estimates
#   SuppFig14E_comparison.tsv          stratified beside pooled
#   SuppFig14E_ph_tests.tsv            Schoenfeld tests on both fits
#
# Usage (from the repo root):
#   Rscript scripts/supp_fig/18_suppfig14E_stratified.R \
#     [--surv_dir results/Fig5_prediction/survival] \
#     [--out_dir results/supp_fig]
#
# Nothing here is random. Legends are drawn by hand on the assembled
# figure; what the panel needs is printed at the end of the run.
# ============================================================

suppressPackageStartupMessages({
  library(survival)
  library(grid)
})
.here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
source(file.path(.here, "00_helpers.R"))

INK <- "black"; RULE <- "grey15"

surv_dir <- opt("surv_dir", "results/Fig5_prediction/survival")
out_dir  <- opt("out_dir", PATHS$out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

obj_file <- file.path(surv_dir, "objects", "survival_joined.rds")
if (!file.exists(obj_file))
  stop("Not found: ", obj_file,
       "\n  It is written by scripts/fig5/06_survival_meta.R.", call. = FALSE)

# th_dot, from 17_suppfig14_survival_robustness.R so the panel matches
th_dot <- theme_classic(base_size = 28) +
  theme(panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.1),
        axis.line = element_line(linewidth = 1.1, colour = RULE),
        axis.ticks = element_line(linewidth = 1.1, colour = RULE),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text = element_text(size = 26, colour = INK),
        axis.text.x = element_text(size = 22, colour = INK),
        axis.title.x = element_text(size = 22, colour = INK),
        strip.background = element_blank(),
        strip.text = element_text(size = 22, colour = INK),
        legend.position = "none",
        plot.margin = margin(6, 10, 6, 4))


# ------------------------------------------------------------
# The analysis table
# ------------------------------------------------------------
ob <- readRDS(obj_file)
J  <- as.data.table(ob$J)
comp_terms <- ob$comp_terms
REF_SUB    <- ob$REF_SUB

n_in <- nrow(J)
J <- J[is.finite(time) & time > 0 & !is.na(event) & !is.na(subtype)]

# Restrict to the rows the per-cohort models actually used, so the only
# difference between this fit and Fig. 5F is the pooling scheme. The
# adjustment set is cohort-specific (stage only where it varies, age only
# where it is recorded), so the rule from 06_survival_meta.R is applied
# per cohort and the results unioned.
keep <- rep(FALSE, nrow(J))
for (ds in unique(J$dataset)) {
  i <- which(J$dataset == ds)
  d <- J[i]
  clin <- character(0)
  if (sum(!is.na(d$stage_b)) > 0.8 * nrow(d) &&
      nlevels(droplevels(factor(d$stage_b[!is.na(d$stage_b)]))) > 1)
    clin <- c(clin, "stage_b")
  if (sum(!is.na(d$age)) > 0.8 * nrow(d)) clin <- c(clin, "age")
  ok <- complete.cases(d[, c("time", "event", "subtype", comp_terms, clin),
                         with = FALSE])
  keep[i] <- ok
  message("[SET] ", format(ds, width = 16), sum(ok), " of ", nrow(d),
          " rows; adjustment ",
          if (length(clin)) paste(clin, collapse = " + ") else "none")
}
J <- J[keep]
J[, subtype := relevel(droplevels(factor(subtype)), ref = REF_SUB)]

# Stage and age stay as strata rather than terms, since they are the
# covariates least likely to act proportionally over this follow-up.
# "unknown" is a stratum of its own, which is what keeps the cohorts
# where age was never recorded.
J[, stage_s := ifelse(is.na(stage_b), "unknown", as.character(stage_b))]
J[, age_s := cut(age, breaks = c(-Inf, 50, 60, 70, Inf),
                 labels = c("<50", "50-59", "60-69", ">=70"), right = FALSE)]
J[, age_s := ifelse(is.na(age_s), "unknown", as.character(age_s))]

message("[LOAD] ", n_in, " rows in; ", nrow(J),
        " in the per-cohort analysis set")
message("[LOAD] ", uniqueN(J$dataset), " cohorts, ", sum(J$event),
        " deaths; reference subtype ", REF_SUB)
message("[STRATA] ", uniqueN(J[, paste(dataset, stage_s, age_s)]),
        " occupied strata")

base_strata <- "strata(dataset) + strata(stage_s) + strata(age_s)"
MODELS <- list(
  "Subtype"               = "subtype",
  "Subtype + composition" = paste(c("subtype", comp_terms), collapse = " + ")
)

# ------------------------------------------------------------
# Fit, and test proportional hazards on each fit
# ------------------------------------------------------------
est_rows <- list(); ph_rows <- list()
for (mn in names(MODELS)) {
  f <- as.formula(paste("Surv(time, event) ~", MODELS[[mn]], "+", base_strata))
  fit <- tryCatch(coxph(f, data = J), error = function(e) NULL)
  if (is.null(fit)) {
    message("[WARN] ", mn, " did not converge; skipped")
    next
  }
  sm <- summary(fit)
  cf <- as.data.table(sm$coefficients, keep.rownames = "raw")
  ci <- as.data.table(sm$conf.int, keep.rownames = "raw")
  cf <- merge(cf, ci[, .(raw, lo = `lower .95`, hi = `upper .95`)], by = "raw")
  setnames(cf, c("exp(coef)", "Pr(>|z|)"), c("HR", "p"), skip_absent = TRUE)
  cf[, term := ifelse(grepl("^subtype", raw), sub("^subtype", "", raw),
                      sub("^c_", "", raw))]
  cf[, `:=`(model = mn, n = fit$n, events = fit$nevent,
            n_strata = length(unique(fit$strata)))]
  est_rows[[length(est_rows) + 1]] <-
    cf[, .(model, term, n, events, HR, lo, hi, p,
           loghr = coef, se = `se(coef)`)]

  z <- tryCatch(cox.zph(fit), error = function(e) NULL)
  if (!is.null(z)) {
    tb <- as.data.table(z$table, keep.rownames = "term")
    setnames(tb, "p", "p_value", skip_absent = TRUE)
    tb[, `:=`(model = mn, term = ifelse(term == "GLOBAL", "Global",
                                        sub("^(subtype|c_)", "", term)))]
    ph_rows[[length(ph_rows) + 1]] <- tb
  }
}
if (!length(est_rows)) stop("Neither stratified model could be fitted.")

est <- rbindlist(est_rows, fill = TRUE)
est[, estimator := "Cohort-stratified"]
save_tsv(est, "SuppFig14E_stratified", out_dir)

cat("\n=== COHORT-STRATIFIED COX, HAZARD RATIO AGAINST ", REF_SUB, " ===\n",
    sep = "")
cat("  one model on the pooled tumors; cohort, stage and age as strata\n\n")
print(as.data.frame(est[, .(model, term, n, events, HR = round(HR, 3),
                            CI = sprintf("%.3f-%.3f", lo, hi),
                            p = signif(p, 3))][order(model, term)]),
      row.names = FALSE)

if (length(ph_rows)) {
  ph <- rbindlist(ph_rows, fill = TRUE)
  save_tsv(ph, "SuppFig14E_ph_tests", out_dir)
  cat("\n=== PROPORTIONAL HAZARDS, STRATIFIED FITS ===\n")
  cat("  stratifying removes the between-cohort baseline from the model,\n")
  cat("  so these tests are the ones the limitation should cite\n\n")
  print(as.data.frame(ph[, .(model, term, chisq = round(chisq, 2), df,
                             p = signif(p_value, 3))][order(model, term)]),
        row.names = FALSE)
}

# ------------------------------------------------------------
# Beside the pooled estimate
# ------------------------------------------------------------
pooled <- NULL
pf <- file.path(surv_dir, "Fig5_survival_meta_pooled.tsv")
lf <- file.path(out_dir, "SuppFig14AB_loco.tsv")
if (file.exists(pf)) {
  pooled <- fread(pf)
  if ("left_out" %in% names(pooled)) pooled <- pooled[left_out == "None"]
} else if (file.exists(lf)) {
  pooled <- fread(lf)[left_out == "None"]
  message("[LOAD] pooled estimates taken from ", lf)
}
if (is.null(pooled) || !nrow(pooled)) {
  message("[WARN] no pooled estimates found; the panel will show the ",
          "stratified fits alone")
  pooled <- data.table()
} else {
  pooled <- pooled[, .(model, term, HR, lo, hi,
                       I2 = if ("I2" %in% names(pooled)) I2 else NA_real_,
                       k  = if ("k"  %in% names(pooled)) k  else NA_integer_)]
  pooled[, estimator := "Random-effects meta-analysis"]

  cmp <- merge(pooled[, .(model, term, HR_pooled = HR, lo_pooled = lo,
                          hi_pooled = hi)],
               est[, .(model, term, HR_strat = HR, lo_strat = lo,
                       hi_strat = hi)],
               by = c("model", "term"))
  cmp[, ratio := HR_strat / HR_pooled]
  save_tsv(cmp, "SuppFig14E_comparison", out_dir)

  cat("\n=== STRATIFIED AGAINST POOLED ===\n\n")
  print(as.data.frame(cmp[, .(model, term,
                              pooled = sprintf("%.3f (%.3f-%.3f)", HR_pooled,
                                               lo_pooled, hi_pooled),
                              stratified = sprintf("%.3f (%.3f-%.3f)", HR_strat,
                                                   lo_strat, hi_strat),
                              ratio = round(ratio, 3))][order(model, term)]),
        row.names = FALSE)
}

# ------------------------------------------------------------
# The panel
#
# Subtype terms only: the composition coefficients are Fig 5H, and
# putting them here would invite the reader to compare a per-10%
# proportion against a subtype contrast on one axis.
# ------------------------------------------------------------
sub_terms <- if (exists("subtype_levels"))
  intersect(subtype_levels, unique(est$term)) else
    setdiff(unique(est$term), sub("^c_", "", comp_terms))
sub_terms <- setdiff(sub_terms, REF_SUB)

pl <- rbindlist(list(est[term %in% sub_terms,
                         .(model, term, HR, lo, hi, estimator)],
                     if (nrow(pooled)) pooled[term %in% sub_terms,
                                              .(model, term, HR, lo, hi,
                                                estimator)] else NULL),
                fill = TRUE)
pl[, term := factor(term, levels = rev(sub_terms))]
pl[, estimator := factor(estimator,
                         levels = c("Random-effects meta-analysis",
                                    "Cohort-stratified"))]

pE <- ggplot(pl, aes(HR, term, shape = estimator)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55",
             linewidth = 1.1) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y",
                width = 0.24, colour = INK, linewidth = 1.2,
                position = position_dodge(width = 0.6)) +
  geom_point(aes(fill = term), size = 6.6, colour = INK, stroke = 1.1,
             position = position_dodge(width = 0.6)) +
  scale_fill_subtype() +
  scale_shape_manual(values = c("Random-effects meta-analysis" = 21,
                                "Cohort-stratified" = 24), name = NULL) +
  scale_x_log10() +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
  facet_wrap(~ model, nrow = 1) +
  labs(x = paste("Hazard ratio against", REF_SUB)) +
  th_dot

cat("\n=== LEGENDS TO ADD BY HAND ===\n")
cat("  E  shape: circle = random-effects meta-analysis (Fig. 5F),\n")
cat("     triangle = one Cox model with cohort, stage and age as strata\n")
cat("     fill: subtype colours; dashed line at a hazard ratio of 1\n\n")

save_png(pE, "SuppFig14E", 8.4, 4.2, out_dir)