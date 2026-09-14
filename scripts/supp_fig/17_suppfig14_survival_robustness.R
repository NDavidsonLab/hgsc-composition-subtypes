#!/usr/bin/env Rscript
# ============================================================
# 17  Supplementary Figure 14: the survival result under leave-one-cohort-
#     out re-estimation, model diagnostics, and covariate collinearity
#
# Figure 5 pools the survival cohorts by random effects and reports that
# subtype hazard ratios attenuate once composition enters the model. That
# claim rests on a pooled estimate, on the proportional hazards
# assumption, and on the compositional covariates being separable from
# one another. This tests all three.
#
# Panels:
#   A  each pooled hazard ratio re-estimated with one cohort left out,
#      so a single cohort driving the pooled value would be visible
#   B  heterogeneity of the pooled estimates, I2, with and without
#      composition in the model
#   C  Schoenfeld residual tests of the proportional hazards assumption,
#      per term and globally, in every cohort
#   D  correlation among the compositional covariates within each cohort.
#      The nine proportions sum to one, so the three fitted together are
#      not independent and the strength of that dependence belongs in the
#      record.
#
# Inputs (results/Fig5_prediction/survival, from scripts/fig5 07):
#   Fig5_survival_meta_percohort.tsv    per-cohort estimates, A and B
#   objects/survival_joined.rds         per-tumor table, C and D
#
# Outputs (results/supp_fig):
#   SuppFig14A.png  SuppFig14B.png  SuppFig14C.png  SuppFig14D.png
#   SuppFig14A_with_legend.png    a reference copy of A with its legend,
#                                 for checking the hand-drawn one; not a panel
#   SuppFig14AB_loco.tsv  SuppFig14C_ph_tests.tsv  SuppFig14D_collinearity.tsv
#
# Usage (from the repo root):
#   Rscript scripts/supp_fig/17_suppfig14_survival_robustness.R \
#     [--surv_dir results/Fig5_prediction/survival] [--out_dir results/supp_fig]
#
# Nothing here is random. Legends are drawn by hand on the assembled
# figure; what each panel needs is printed at the end of the run.
# ============================================================

suppressPackageStartupMessages({
  library(tidyr)
  library(grid)
  library(survival)
})
.here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
source(file.path(.here, "00_helpers.R"))

INK <- "black"; RULE <- "grey15"

COHORT_DISPLAY <- c("TCGA_microarray" = "TCGA (array)",
                    "TCGA.RNASeqV2_eset" = "TCGA (RNA-seq)",
                    "TCGA_RNASeqV2" = "TCGA (RNA-seq)")
display_cohort <- function(x) {
  v <- as.character(x)
  out <- unname(COHORT_DISPLAY[v]); out <- ifelse(is.na(out), v, out)
  out <- ifelse(grepl("^TCGA", v, TRUE) &
                  grepl("rnaseq|mrnaseq", v, ignore.case = TRUE),
                "TCGA (RNA-seq)", out)
  ifelse(grepl("^TCGA", v, TRUE) & grepl("array", v, ignore.case = TRUE),
         "TCGA (array)", out)
}

surv_dir <- opt("surv_dir", "results/Fig5_prediction/survival")
out_dir  <- opt("out_dir", PATHS$out_dir)
if (!dir.exists(surv_dir))
  stop("Not found: ", surv_dir, "\n  It is built by scripts/fig5 (07).", call. = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# th_dot, from 05_fig5B so the panels match Fig. 5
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
# Legends are drawn by hand on the assembled figure; th_dot already sets
# legend.position = "none", and what each panel needs is printed at the
# end of the run.


# ------------------------------------------------------------
# DerSimonian-Laird, the same estimator 07 uses, so a leave-one-out
# estimate is comparable to the pooled value it is compared against
# ------------------------------------------------------------
dl_pool <- function(loghr, se) {
  ok <- is.finite(loghr) & is.finite(se) & se > 0
  y <- loghr[ok]; s <- se[ok]; k <- length(y)
  if (k < 2) return(NULL)
  w <- 1 / s^2
  mu_fe <- sum(w * y) / sum(w)
  Q <- sum(w * (y - mu_fe)^2)
  C <- sum(w) - sum(w^2) / sum(w)
  tau2 <- max(0, (Q - (k - 1)) / C)
  wr <- 1 / (s^2 + tau2)
  mu <- sum(wr * y) / sum(wr)
  se_mu <- sqrt(1 / sum(wr))
  I2 <- if (Q > 0) max(0, (Q - (k - 1)) / Q) else 0
  list(loghr = mu, se = se_mu, tau2 = tau2, I2 = I2, k = k,
       p_het = pchisq(Q, df = k - 1, lower.tail = FALSE))
}

# ------------------------------------------------------------
# A and B: leave one cohort out of the pool
# ------------------------------------------------------------
per_file <- file.path(surv_dir, "Fig5_survival_meta_percohort.tsv")
if (!file.exists(per_file)) {
  alt <- list.files(surv_dir, pattern = "percohort.*\\.tsv$", full.names = TRUE)
  if (!length(alt)) stop("Not found: ", per_file, "\n  It is written by scripts/fig5 (07).",
                         call. = FALSE)
  per_file <- alt[1]
  message("[LOAD] using ", per_file)
}
per <- fread(per_file)
per[, cohort := display_cohort(dataset)]
REF_SUB_LAB <- "MES"
message("[LOAD] ", nrow(per), " per-cohort estimates; ",
        uniqueN(per$dataset), " cohorts; models: ",
        paste(unique(per$model), collapse = ", "))

combos <- unique(per[, .(term, model)])
loco <- list(); pooled_rows <- list()
for (i in seq_len(nrow(combos))) {
  d <- per[term == combos$term[i] & model == combos$model[i]]
  full <- dl_pool(d$loghr, d$se)
  if (is.null(full)) next
  pooled_rows[[length(pooled_rows) + 1]] <- data.table(
    term = combos$term[i], model = combos$model[i], left_out = "None",
    HR = exp(full$loghr), lo = exp(full$loghr - 1.96 * full$se),
    hi = exp(full$loghr + 1.96 * full$se),
    I2 = full$I2, tau2 = full$tau2, k = full$k, p_het = full$p_het)
  for (ds in unique(d$cohort)) {
    r <- dl_pool(d[cohort != ds]$loghr, d[cohort != ds]$se)
    if (is.null(r)) next
    loco[[length(loco) + 1]] <- data.table(
      term = combos$term[i], model = combos$model[i], left_out = ds,
      HR = exp(r$loghr), lo = exp(r$loghr - 1.96 * r$se),
      hi = exp(r$loghr + 1.96 * r$se),
      I2 = r$I2, tau2 = r$tau2, k = r$k, p_het = r$p_het)
  }
}
loco_dt <- rbindlist(loco, fill = TRUE)
full_dt <- rbindlist(pooled_rows, fill = TRUE)

if (!nrow(loco_dt)) stop("Leave-one-cohort-out produced nothing.")
save_tsv(rbind(full_dt, loco_dt, fill = TRUE), "SuppFig14AB_loco", out_dir)

sub_terms <- intersect(unique(loco_dt$term),
                       if (exists("subtype_levels")) subtype_levels else
                         unique(loco_dt$term))
a_dt <- loco_dt[term %in% sub_terms & model != "Composition only"]
a_full <- full_dt[term %in% sub_terms & model != "Composition only"]

cat("\n=== LEAVE-ONE-COHORT-OUT RANGE OF THE POOLED HAZARD RATIO ===\n")
print(as.data.frame(a_dt[, .(k = .N, min_HR = round(min(HR), 3),
                             max_HR = round(max(HR), 3),
                             range = round(max(HR) - min(HR), 3)),
                         by = .(term, model)][order(term, model)]),
      row.names = FALSE)
cat("\n=== FULL POOLED ESTIMATE, FOR COMPARISON ===\n")
print(as.data.frame(a_full[, .(term, model, k, HR = round(HR, 3),
                               CI = sprintf("%.2f-%.2f", lo, hi),
                               I2 = sprintf("%.0f%%", 100 * I2),
                               tau2 = round(tau2, 3))][order(term, model)]),
      row.names = FALSE)

a_dt[, term := factor(term, levels = rev(sub_terms))]
a_full[, term := factor(term, levels = rev(sub_terms))]

pA <- ggplot(a_dt, aes(HR, term, shape = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55",
             linewidth = 1.1) +
  geom_point(colour = "grey70", size = 3.4, alpha = 0.85,
             position = position_dodge(width = 0.55)) +
  geom_errorbar(data = a_full, aes(xmin = lo, xmax = hi), orientation = "y",
                width = 0.24, colour = INK, linewidth = 1.2,
                position = position_dodge(width = 0.55)) +
  geom_point(data = a_full, aes(fill = term), size = 6.6, colour = INK,
             stroke = 1.1, position = position_dodge(width = 0.55)) +
  scale_fill_subtype() +
  scale_shape_manual(values = c(21, 24), name = NULL) +
  scale_x_log10() +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
  labs(x = "Pooled hazard ratio against MES") +
  th_dot

# ------------------------------------------------------------
# B: heterogeneity
# ------------------------------------------------------------
b_dt <- full_dt[term %in% sub_terms & model != "Composition only"]
b_dt[, term := factor(term, levels = rev(sub_terms))]

cat("\n=== HETEROGENEITY OF THE POOLED ESTIMATES ===\n")
print(as.data.frame(b_dt[, .(term, model, k,
                             I2 = round(100 * I2, 1), tau2 = round(tau2, 3),
                             p_het = signif(p_het, 3))][order(term, model)]),
      row.names = FALSE)

pB <- ggplot(b_dt, aes(100 * I2, term, shape = model)) +
  geom_point(aes(fill = term), size = 6.6, colour = INK, stroke = 1.1,
             position = position_dodge(width = 0.55)) +
  scale_fill_subtype() +
  scale_shape_manual(values = c(21, 24), name = NULL) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
  scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
  labs(x = expression(I^2 * ", %")) +
  th_dot

# ------------------------------------------------------------
# C and D: refits from the joined per-sample table
# ------------------------------------------------------------
pC <- NULL; pD <- NULL
obj_file <- file.path(surv_dir, "objects", "survival_joined.rds")
if (!file.exists(obj_file)) {
  message("[DIAG] ", obj_file, " not found; panels C and D skipped. ",
          "Rerun 07_survival_meta.R with the saveRDS patch.")
} else {
  ob <- readRDS(obj_file)
  J <- as.data.table(ob$J)
  comp_terms <- ob$comp_terms
  REF_SUB <- ob$REF_SUB
  REF_SUB_LAB <- REF_SUB
  J[, cohort := display_cohort(dataset)]
  message("[DIAG] ", nrow(J), " tumors with survival; ",
          uniqueN(J$cohort), " cohorts; composition terms: ",
          paste(comp_terms, collapse = ", "))

  # C: proportional hazards, refitting the model Fig. 5F reports
  zph_rows <- list()
  for (ds in sort(unique(J$cohort))) {
    d <- J[cohort == ds]
    d <- d[complete.cases(d[, c("time", "event", "subtype", comp_terms),
                            with = FALSE])]
    if (nrow(d) < 30 || sum(d$event) < 10) next
    d[, subtype := relevel(droplevels(subtype), ref = REF_SUB)]
    if (nlevels(d$subtype) < 2) next
    clin <- character(0)
    if (sum(!is.na(d$stage_b)) > 0.8 * nrow(d) &&
        nlevels(droplevels(d$stage_b[!is.na(d$stage_b)])) > 1)
      clin <- c(clin, "stage_b")
    if (sum(!is.na(d$age)) > 0.8 * nrow(d)) clin <- c(clin, "age")
    f <- as.formula(paste("Surv(time, event) ~",
                          paste(c("subtype", comp_terms, clin),
                                collapse = " + ")))
    fit <- tryCatch(coxph(f, data = d), error = function(e) NULL)
    if (is.null(fit)) next
    z <- tryCatch(cox.zph(fit), error = function(e) NULL)
    if (is.null(z)) next
    tb <- as.data.table(z$table, keep.rownames = "term")
    tb[, `:=`(cohort = ds, n = fit$n, events = fit$nevent)]
    zph_rows[[length(zph_rows) + 1]] <- tb
  }
  if (length(zph_rows)) {
    zph <- rbindlist(zph_rows, fill = TRUE)
    setnames(zph, "p", "p_value", skip_absent = TRUE)
    zph[, term_lab := ifelse(term == "GLOBAL", "Global",
                             sub("^c_", "", term))]
    cat("\n=== PROPORTIONAL HAZARDS (Schoenfeld residuals) ===\n")
    cat("  small p indicates the hazard ratio is not constant over time\n\n")
    print(as.data.frame(zph[, .(cohort, term = term_lab, n, events,
                                p = signif(p_value, 3))][order(cohort, term)]),
          row.names = FALSE)
    cat(sprintf("\n  %d of %d term-cohort tests below 0.05\n\n",
                sum(zph$p_value < 0.05, na.rm = TRUE), nrow(zph)))
    save_tsv(zph, "SuppFig14C_ph_tests", out_dir)

    zph[, cohort := factor(cohort, levels = rev(sort(unique(cohort))))]
    pC <- ggplot(zph, aes(p_value, cohort)) +
      geom_vline(xintercept = 0.05, linetype = "dashed", colour = "grey55",
                 linewidth = 1.1) +
      # point area tracks cohort size: a non-significant test in a small
      # cohort is weak evidence of proportional hazards rather than
      # evidence against a violation
      geom_point(aes(fill = term_lab == "Global", size = n), shape = 21,
                 colour = INK, stroke = 0.9, alpha = 0.9) +
      scale_fill_manual(values = c("TRUE" = "grey25", "FALSE" = "white"),
                        guide = "none") +
      scale_size_area(max_size = 9, limits = c(0, max(zph$n, na.rm = TRUE)),
                      guide = "none") +
      scale_x_log10(limits = c(1e-4, 1),
                    breaks = c(1e-4, 1e-2, 0.05, 1),
                    labels = c("0.0001", "0.01", "0.05", "1")) +
      labs(x = "Schoenfeld residual test, p") +
      th_dot
  }

  # D: collinearity among the compositional covariates
  cr_rows <- list()
  for (ds in sort(unique(J$cohort))) {
    d <- J[cohort == ds]
    m <- as.matrix(d[, comp_terms, with = FALSE])
    m <- m[complete.cases(m), , drop = FALSE]
    if (nrow(m) < 20) next
    cm <- suppressWarnings(cor(m, method = "spearman"))
    for (i in seq_along(comp_terms)) for (j in seq_along(comp_terms)) {
      if (j <= i) next
      # the pair name is broken over two lines so it fits beside a narrow
      # panel without shrinking the text further
      cr_rows[[length(cr_rows) + 1]] <- data.table(
        cohort = ds, pair = paste0(sub("^c_", "", comp_terms[i]), " vs\n",
                                   sub("^c_", "", comp_terms[j])),
        rho = cm[i, j])
    }
  }
  if (length(cr_rows)) {
    cr <- rbindlist(cr_rows, fill = TRUE)
    cat("\n=== CORRELATION AMONG THE COMPOSITIONAL COVARIATES ===\n")
    print(as.data.frame(cr[, .(n_cohorts = .N, min = round(min(rho), 3),
                               median = round(median(rho), 3),
                               max = round(max(rho), 3)), by = pair]),
          row.names = FALSE)
    save_tsv(cr, "SuppFig14D_collinearity", out_dir)

    cr[, pair := factor(pair, levels = rev(sort(unique(pair))))]
    pD <- ggplot(cr, aes(rho, pair)) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey55",
                 linewidth = 1.1) +
      geom_point(colour = "grey70", size = 3.4, alpha = 0.85) +
      stat_summary(fun = median, geom = "point", shape = 21, size = 6.6,
                   fill = "grey25", colour = INK, stroke = 1.1) +
      scale_x_continuous(limits = c(-1, 1), breaks = c(-1, 0, 1)) +
      scale_y_discrete(expand = expansion(add = c(0.6, 0.6))) +
      labs(x = expression("Spearman " * rho * ", within cohort")) +
      th_dot +
      # the pair names are long, so this panel is set smaller than the
      # others rather than being given more width
      theme(axis.text.y = element_text(size = 22, colour = INK),
            axis.text.x = element_text(size = 22, colour = INK),
            axis.title.x = element_text(size = 22, colour = INK))
  }
}

# A reference copy of panel A with the legend drawn, so the description
# below can be checked against something visible. Not part of the figure.
pA_ref <- pA +
  theme(legend.position = "top", legend.justification = "center",
        legend.direction = "horizontal",
        legend.margin = margin(0, 0, 2, 0),
        legend.box.spacing = unit(2, "pt"),
        legend.key.height = unit(0.9, "lines"),
        legend.text = element_text(size = 14, colour = INK)) +
  guides(shape = guide_legend(order = 1),
         fill = guide_legend(order = 2, override.aes = list(shape = 21)))

cat("\n=== LEGENDS TO ADD BY HAND ===\n")
cat("  A  shape: circle = Subtype, triangle = Subtype + composition\n")
cat("     grey points are the ", uniqueN(per$cohort),
    " leave-one-cohort-out estimates;\n", sep = "")
cat("     the coloured point and bar are the full pooled estimate\n")
cat("     fill: subtype colours, hazard ratio against ", REF_SUB_LAB, "\n", sep = "")
cat("  B  shape: circle = Subtype, triangle = Subtype + composition\n")
cat("     fill: subtype colours\n")
if (!is.null(pC))
  cat("  C  fill: filled = global test, open = individual model term\n",
      "     point area is proportional to the number of tumors in that\n",
      "     cohort; dashed line at p = 0.05\n", sep = "")
if (!is.null(pD))
  cat("  D  grey points are cohorts; the filled point is the median\n",
      "     across cohorts\n", sep = "")
cat("\n")

save_png(pA,     "SuppFig14A", 6.2, 4.2, out_dir)
save_png(pA_ref, "SuppFig14A_with_legend", 6.2, 4.8, out_dir)
save_png(pB,     "SuppFig14B", 5.4, 4.2, out_dir)
if (!is.null(pC)) save_png(pC, "SuppFig14C", 8.1, 4.6, out_dir)
if (!is.null(pD)) save_png(pD, "SuppFig14D", 3.9, 4.2, out_dir)
