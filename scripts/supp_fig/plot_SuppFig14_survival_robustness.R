#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 14: the survival result under leave-one-cohort-out
# re-estimation, model diagnostics, and covariate collinearity
#
# One idea: Figure 5F pools eight cohorts by random effects and reports
# that subtype hazard ratios attenuate once composition enters the model.
# That claim rests on a pooled estimate, on the proportional hazards
# assumption, and on the compositional covariates being separable from
# one another. This tests all three.
#
# Panels:
#   A  each pooled hazard ratio re-estimated with one cohort left out,
#      so a single cohort driving the pooled value would be visible
#   B  heterogeneity of the pooled estimates, I2 and tau2, with and
#      without composition in the model
#   C  Schoenfeld residual tests of the proportional hazards assumption,
#      per term and globally, in every cohort
#   D  correlation among the compositional covariates within each cohort.
#      The nine proportions sum to one, so the three fitted together are
#      not independent and the strength of that dependence belongs in the
#      record.
#
# Reads what 06 and 07 write. Panels C and D need the joined per-sample
# table 07 saves to objects/survival_joined.rds.
#
# Usage:
#   Rscript plot_SuppFig14_survival_robustness.R \
#     --surv_dir   results/Fig5_prediction/survival \
#     --out_prefix results/SuppFig14
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
  library(survival)
})

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
sdir <- get_script_dir()
for (h in c(file.path(sdir, "plot_helpers.R"),
            file.path(dirname(sdir), "plot_helpers.R"))) {
  if (file.exists(h)) { source(h); break }
}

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

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
surv_dir   <- opt("surv_dir", "results/Fig5_prediction/survival")
out_prefix <- opt("out_prefix", "results/SuppFig14")
if (!dir.exists(surv_dir)) stop("Not found: ", surv_dir)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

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

save_all <- function(p, base, w, h) {
  ggsave(paste0(base, ".pdf"),  p, width = w, height = h,
         units = "in", useDingbats = FALSE)
  ggsave(paste0(base, ".png"),  p, width = w, height = h,
         units = "in", dpi = 300)
  ggsave(paste0(base, ".tiff"), p, width = w, height = h,
         units = "in", dpi = 600, compression = "lzw")
  message("[SAVE] ", base, ".pdf / .png / .tiff")
}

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
if (!file.exists(per_file)) stop("Not found: ", per_file)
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
fwrite(rbind(full_dt, loco_dt), paste0(out_prefix, "_loco.tsv"), sep = "\t")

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
    fwrite(zph, paste0(out_prefix, "_ph_tests.tsv"), sep = "\t")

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
    fwrite(cr, paste0(out_prefix, "_collinearity.tsv"), sep = "\t")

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
cat("     grey points are the ten leave-one-cohort-out estimates;\n")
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

save_all(pA, paste0(out_prefix, "A_leave_one_out"), 6.2, 4.2)
save_all(pA_ref, paste0(out_prefix, "A_leave_one_out_WITH_LEGEND"), 6.2, 4.8)
save_all(pB, paste0(out_prefix, "B_heterogeneity"), 5.4, 4.2)
if (!is.null(pC)) save_all(pC, paste0(out_prefix, "C_proportional_hazards"),
                           8.1, 4.6)
if (!is.null(pD)) save_all(pD, paste0(out_prefix, "D_collinearity"), 3.9, 4.2)