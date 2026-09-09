#!/usr/bin/env Rscript
# ============================================================
# Fig5 - multi-cohort survival: does subtype associate with outcome
# anywhere, or nowhere?
#
# 06 is the primary analysis: Schildkraut, fully adjusted with the
# group's published covariate set. This is the generalisation check -
# the same question asked independently in every cohort that has
# survival data, then combined.
#
# ---------------------------------------------------------------
# Why the adjustment here is deliberately minimal
# ---------------------------------------------------------------
# Covariates differ by cohort: Schildkraut has debulking and race, TCGA
# has grade, GSE140082 has trial arm, and three cohorts have no age at
# all. Fitting a different adjusted model in each and pooling the
# results would combine estimates that do not mean the same thing.
#
# Stage is used because curatedOvarianData standardises it across all of
# them, and because it is the strongest single prognostic covariate in
# HGSC. Age is added only where present, and the adjustment set actually
# used is recorded per cohort in the exported table.
#
# This is also the more generous test of subtype: if subtype shows
# nothing with light adjustment, heavier adjustment will not rescue it.
#
# ---------------------------------------------------------------
# What is pooled, and how
# ---------------------------------------------------------------
# Per cohort, a Cox model of subtype (reference = MES) plus available
# covariates. The per-subtype log hazard ratios are combined across
# cohorts with a DerSimonian-Laird random-effects meta-analysis, which
# allows the true effect to differ between cohorts rather than assuming
# one common value - appropriate here, since the cohorts differ in era,
# treatment and follow-up. I^2 is reported so the reader can see how
# much of the spread is heterogeneity rather than sampling error.
#
# Sample sets come from the Fig5 objects, so cohort N matches Figs 4 and
# 5 exactly - including the TCGA cross-platform deduplication.
#
# Usage:
#   Rscript scripts/fig5/06_survival_meta.R <fig5_dir> <sce_dir> \
#     <epidata.csv> [out_dir] [--ref_subtype MES]
#
# Example:
#   Rscript scripts/fig5/06_survival_meta.R results/Fig5_prediction \
#     0_data/sce_objects data/tissuegrant_epidata_07212023.csv
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
flag <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
pos <- args[!grepl("^--", args)]
i <- which(args == "--ref_subtype"); if (length(i)) pos <- setdiff(pos, args[i[1] + 1])
if (length(pos) < 3)
  stop("Usage: Rscript 07_survival_meta.R <fig5_dir> <sce_dir> <epidata.csv> [out_dir]")

fig5_dir <- pos[1]
sce_dir  <- pos[2]
epi_path <- pos[3]
out_dir  <- if (length(pos) >= 4) pos[4] else file.path(fig5_dir, "survival")
REF_SUB  <- flag("ref_subtype", "MES")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

INK <- "black"; RULE <- "grey15"
subtype_colors <- c(IMR = "#000000", DIF = "#CC2C7A",
                    PRO = "#00A9A5", MES = "#6E6E6E")
NICE <- c(SCHILDKRAUT = "Schildkraut", TCGA_microarray = "TCGA (array)",
          TCGA_RNASeqV2 = "TCGA (RNA-seq)", GSE140082 = "ICON7",
          GSE26712 = "Bonome", GSE9891 = "Tothill", E_MTAB_386 = "Bentink",
          PMID17290060 = "Dressman", GSE18520 = "Mok", GSE240929 = "GSE240929")

obj <- readRDS(file.path(fig5_dir, "objects", "inputs_exprz_dt.rds"))
dt <- as.data.table(obj$dt)
dt[, subtype := factor(as.character(subtype_simple),
                       levels = c("IMR", "DIF", "PRO", "MES"))]
dt[, sample_bare := sub("^.*::", "", sample_key)]
message("[LOAD] Fig5 analysis set: ", nrow(dt), " tumours across ",
        uniqueN(dt$dataset), " cohorts")

norm_id <- function(x) toupper(trimws(sub("^Sample_", "", as.character(x))))

# ------------------------------------------------------------
# Survival, per cohort, from whichever source has it
# ------------------------------------------------------------
surv_list <- list()

# curatedOvarianData eset objects: standardised field names
if (dir.exists(sce_dir)) {
  for (f in list.files(sce_dir, pattern = "\\.rds$", full.names = TRUE)) {
    ds <- gsub("\\.", "_", sub("\\.rds$", "", basename(f)))
    e <- tryCatch(readRDS(f), error = function(x) NULL); if (is.null(e)) next
    p <- tryCatch(as.data.frame(Biobase::pData(e)), error = function(x) NULL)
    if (is.null(p) || !all(c("vital_status", "days_to_death") %in% names(p))) next
    d <- data.table(
      dataset = ds,
      sid     = norm_id(rownames(p)),
      time    = as.numeric(p$days_to_death) / 365.25,
      event   = as.integer(tolower(p$vital_status) == "deceased"),
      stage   = if ("summarystage" %in% names(p)) as.character(p$summarystage) else NA_character_,
      age     = if ("age_at_initial_pathologic_diagnosis" %in% names(p))
                  as.numeric(p$age_at_initial_pathologic_diagnosis) else NA_real_)
    surv_list[[ds]] <- d
  }
}

# GSE140082: survival already extracted into the prep metadata
g140 <- "data_local/deconvolution/deconvolution_input/expression_meta_GSE140082.tsv"
if (file.exists(g140)) {
  M <- fread(g140)
  if (all(c("surv_time", "surv_event") %in% names(M))) {
    surv_list[["GSE140082"]] <- data.table(
      dataset = "GSE140082", sid = norm_id(M$sample),
      time = as.numeric(M$surv_time) / 365.25,
      event = as.integer(M$surv_event),
      stage = if ("figo_stage:ch1" %in% names(M)) as.character(M[["figo_stage:ch1"]]) else NA_character_,
      age   = if ("age:ch1" %in% names(M)) suppressWarnings(as.numeric(M[["age:ch1"]])) else NA_real_)
  } else {
    message("[WARN] ", g140, " has no surv_time/surv_event; GSE140082 skipped")
  }
} else {
  # a missing file used to drop this cohort from the paper in silence
  message("[WARN] not found: ", g140, "; GSE140082 skipped")
}

# Schildkraut: the tissuegrant epidata file
if (file.exists(epi_path)) {
  E <- fread(epi_path)
  surv_list[["SCHILDKRAUT"]] <- data.table(
    dataset = "SCHILDKRAUT", sid = norm_id(E$sample_id),
    time = as.numeric(E$survival_days) / 365.25,
    event = as.integer(trimws(tolower(E$vitalstatus)) == "dead"),
    stage = as.character(E$figo_stage),
    age   = as.numeric(E$refage))
}

SV <- rbindlist(surv_list, fill = TRUE)
message("[LOAD] survival records: ", nrow(SV), " across ",
        uniqueN(SV$dataset), " cohorts")

# Stage collapsed to early vs late: every cohort has III/IV dominant, and
# a four-level factor leaves cells too small to estimate.
SV[, stage_b := fifelse(grepl("^(1|2|I{1,2}$|early)", stage, ignore.case = TRUE), "I-II",
                fifelse(grepl("^(3|4|III|IV|late)", stage, ignore.case = TRUE), "III-IV",
                        NA_character_))]
SV[, stage_b := factor(stage_b, levels = c("I-II", "III-IV"))]

dt[, sid := norm_id(sample_bare)]
# Composition travels with the subtype label: unlike the clinical
# covariates, it is available in EVERY cohort, so the composition
# adjustment below is uniform across all of them.
prop_cols <- obj$prop_cols
focal <- prop_cols[grepl("malig|fibro|mono", prop_cols, ignore.case = TRUE)]
message("[LOAD] composition features: ", paste(focal, collapse = ", "))
comp_terms <- paste0("c_", gsub("[^A-Za-z0-9]+", "_", focal))
for (k in seq_along(focal)) dt[[comp_terms[k]]] <- 10 * as.numeric(dt[[focal[k]]])

J <- merge(dt[, c("dataset", "sid", "subtype", comp_terms), with = FALSE],
           SV, by = c("dataset", "sid"), all.x = TRUE)
J <- J[is.finite(time) & time > 0 & !is.na(event) & !is.na(subtype)]

cat("\n===== SURVIVAL DATA AVAILABLE, WITHIN THE FIG5 SAMPLE SET =====\n")
print(J[, .(n = .N, events = sum(event),
            with_stage = sum(!is.na(stage_b)), with_age = sum(!is.na(age))),
        by = dataset][order(-events)])

# ------------------------------------------------------------
# Per-cohort Cox models
# ------------------------------------------------------------
J[, subtype := relevel(droplevels(subtype), ref = REF_SUB)]

# The joined per-sample survival table is saved so the supplementary
# robustness figure can refit the same models without rebuilding the join.
dir.create(file.path(out_dir, "objects"), recursive = TRUE,
           showWarnings = FALSE)
saveRDS(list(J = J, comp_terms = comp_terms, REF_SUB = REF_SUB),
        file.path(out_dir, "objects", "survival_joined.rds"))
message("[SAVE] ", file.path(out_dir, "objects", "survival_joined.rds"))

# Three models per cohort, all on the same rows:
#
#   subtype                    what the field reports - does the label
#                              predict survival, adjusted for clinical
#                              covariates only
#   subtype + composition      does the label still predict survival once
#                              the composition it encodes is in the model
#   composition                does composition predict survival on its
#                              own, without any label
#
# The comparison between the first two is the paper's point: if the
# subtype hazard ratios move toward 1 when composition enters, the
# label's prognostic signal was compositional. The third is the positive
# form of the same claim - you would do as well measuring composition
# directly.
fit_cohort <- function(d, ds, extra, model_name) {
  terms <- c("subtype", extra)
  if (identical(model_name, "Composition only")) terms <- extra
  f <- as.formula(paste("Surv(time, event) ~", paste(terms, collapse = " + ")))
  fit <- tryCatch(coxph(f, data = d), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  co <- summary(fit)$coefficients
  keep <- if (identical(model_name, "Composition only"))
    grep("^c_", rownames(co)) else grep("^subtype", rownames(co))
  if (!length(keep)) return(NULL)
  data.table(dataset = ds, model = model_name, n = fit$n, events = fit$nevent,
             term = sub("^subtype", "", rownames(co)[keep]),
             loghr = co[keep, "coef"], se = co[keep, "se(coef)"])
}

per <- rbindlist(lapply(sort(unique(J$dataset)), function(ds) {
  d <- J[dataset == ds]
  d <- d[complete.cases(d[, c("time", "event", "subtype", comp_terms), with = FALSE])]
  if (nrow(d) < 30 || sum(d$event) < 10 || nlevels(droplevels(d$subtype)) < 2) {
    message("[SKIP] ", ds, ": n = ", nrow(d), ", events = ", sum(d$event))
    return(NULL)
  }
  clin <- character(0)
  if (sum(!is.na(d$stage_b)) > 0.8 * nrow(d) &&
      nlevels(droplevels(d$stage_b[!is.na(d$stage_b)])) > 1) clin <- c(clin, "stage_b")
  if (sum(!is.na(d$age)) > 0.8 * nrow(d)) clin <- c(clin, "age")
  message("[FIT] ", ds, ": n = ", nrow(d), ", events = ", sum(d$event),
          ", clinical = ", if (length(clin)) paste(clin, collapse = "+") else "none")

  out <- rbind(
    fit_cohort(d, ds, clin,                 "Subtype"),
    fit_cohort(d, ds, c(clin, comp_terms),  "Subtype + composition"),
    fit_cohort(d, ds, c(clin, comp_terms),  "Composition only"),
    fill = TRUE)
  if (!is.null(out)) out[, adjustment := paste(c(clin, "-"), collapse = " + ")]
  out
}), fill = TRUE)

if (!nrow(per)) stop("No cohort produced a usable model.")

per[, `:=`(HR = exp(loghr), lo = exp(loghr - 1.96 * se), hi = exp(loghr + 1.96 * se))]
fwrite(per, file.path(out_dir, "Fig5_survival_meta_percohort.tsv"), sep = "\t")

cat("\n===== PER-COHORT HAZARD RATIOS (subtype ref = ", REF_SUB, ") =====\n", sep = "")
print(per[model != "Composition only",
          .(dataset, model, term, n, events, HR = round(HR, 2),
            CI = sprintf("%.2f-%.2f", lo, hi))][order(term, model, dataset)])

# ------------------------------------------------------------
# Random-effects pooling (DerSimonian-Laird)
# ------------------------------------------------------------
dl_pool <- function(y, s) {
  k <- length(y); if (k < 2) return(NULL)
  wf <- 1 / s^2
  mu_f <- sum(wf * y) / sum(wf)
  Q <- sum(wf * (y - mu_f)^2)
  C <- sum(wf) - sum(wf^2) / sum(wf)
  tau2 <- max(0, (Q - (k - 1)) / C)
  wr <- 1 / (s^2 + tau2)
  mu <- sum(wr * y) / sum(wr); se <- sqrt(1 / sum(wr))
  I2 <- max(0, (Q - (k - 1)) / Q)
  list(loghr = mu, se = se, tau2 = tau2, I2 = I2, k = k,
       Q = Q, p_het = pchisq(Q, df = k - 1, lower.tail = FALSE))
}

key <- unique(per[, .(model, term)])
pooled <- rbindlist(lapply(seq_len(nrow(key)), function(j) {
  tm <- key$term[j]; md <- key$model[j]
  d <- per[term == tm & model == md & is.finite(loghr) & is.finite(se) & se > 0]
  r <- dl_pool(d$loghr, d$se); if (is.null(r)) return(NULL)
  data.table(term = tm, model = md, dataset = "Pooled (random effects)",
             n = sum(d$n), events = sum(d$events), k = r$k,
             HR = exp(r$loghr), lo = exp(r$loghr - 1.96 * r$se),
             hi = exp(r$loghr + 1.96 * r$se),
             I2 = r$I2, p_het = r$p_het,
             p = 2 * pnorm(-abs(r$loghr / r$se)))
}), fill = TRUE)

fwrite(pooled, file.path(out_dir, "Fig5_survival_meta_pooled.tsv"), sep = "\t")
cat("\n===== POOLED (random effects) =====\n")
print(pooled[order(term, model),
             .(term, model, k, events, HR = round(HR, 2),
               CI = sprintf("%.2f-%.2f", lo, hi),
               I2 = sprintf("%.0f%%", 100 * I2), p = signif(p, 2))])
cat("\nI2 is the share of variation across cohorts beyond sampling error.\n")
cat("Read the two subtype rows together: movement of the hazard ratio\n")
cat("toward 1 when composition enters is the attenuation the paper claims.\n\n")

# ------------------------------------------------------------
# Forest, one strip per subtype, same idiom as 3C / 4C / 5C
# ------------------------------------------------------------
per[, label := ifelse(dataset %in% names(NICE), NICE[dataset], dataset)]
setorder(per, events)
lab_lv <- c("Pooled (random effects)", unique(per$label))

SUB <- per[model %in% c("Subtype", "Subtype + composition")]
plot_dt <- rbind(
  SUB[, .(term, model, label, HR, lo, hi, events, kind = "cohort")],
  pooled[model %in% c("Subtype", "Subtype + composition"),
         .(term, model, label = dataset, HR, lo, hi, events, kind = "pooled")],
  fill = TRUE)
plot_dt[, label := factor(label, levels = lab_lv)]
plot_dt[, model := factor(model, levels = c("Subtype", "Subtype + composition"))]

tm_lv <- setdiff(c("IMR", "DIF", "PRO", "MES"), REF_SUB)
strip <- function(tm, show_y) {
  d <- plot_dt[term == tm]
  n_lab <- nlevels(plot_dt$label)

  # Alternating bands: annotate() is used rather than geom_rect() because
  # a rect layer with inherit.aes = FALSE does not resolve against a
  # discrete y scale - the earlier version drew nothing. Discrete
  # positions are 1..n, so numeric ymin/ymax land on the right rows.
  band_y <- seq(1, n_lab, by = 2)

  ggplot(d, aes(HR, label, shape = model)) +
    annotate("rect", ymin = band_y - 0.5, ymax = band_y + 0.5,
             xmin = -Inf, xmax = Inf, fill = "grey90", colour = NA) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40",
               linewidth = 1.0) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.24,
                  colour = INK, linewidth = 1.2,
                  position = position_dodge(width = 0.7)) +
    geom_point(aes(size = events), fill = unname(subtype_colors[tm]),
               colour = INK, stroke = 1.1,
               position = position_dodge(width = 0.7)) +
    scale_shape_manual(values = c("Subtype" = 21,
                                  "Subtype + composition" = 24),
                       name = NULL, drop = FALSE) +
    scale_size_continuous(range = c(4.0, 9.5), guide = "none") +
    scale_x_log10() +
    scale_y_discrete(expand = expansion(add = 0)) +
    guides(shape = guide_legend(override.aes =
             list(size = 6.0, fill = "grey35"))) +
    theme_classic(base_size = 28) +
    theme(panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.2),
          axis.line = element_line(linewidth = 1.2, colour = RULE),
          axis.ticks = element_line(linewidth = 1.2, colour = RULE),
          axis.ticks.y = element_blank(),
          axis.title = element_blank(),
          axis.text.x = element_text(size = 21, colour = INK),
          axis.text.y = if (show_y) element_text(size = 22, colour = INK)
                        else element_blank(),
          plot.title = element_text(size = 25, hjust = 0.5, colour = INK),
          plot.margin = margin(4, 8, 4, if (show_y) 2 else 6)) +
    labs(title = paste0(tm, " vs ", REF_SUB))
}

if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  ps <- lapply(seq_along(tm_lv), function(k) strip(tm_lv[k], k == 1))

  # guide_area() gives the collected legend its own row ABOVE the panels.
  # Setting legend.position = "top" alone put it below the panel titles,
  # because each title belongs to its own subplot.
  pF <- (guide_area() / wrap_plots(ps, nrow = 1)) +
    plot_layout(guides = "collect", heights = c(0.07, 1)) +
    plot_annotation(caption = "Hazard ratio (95% CI)",
                    theme = theme(plot.caption = element_text(
                      size = 23, hjust = 0.5, colour = INK))) &
    theme(legend.direction = "horizontal",
          legend.justification = "center",
          legend.key.size = unit(1.4, "lines"),
          legend.text = element_text(size = 20, colour = INK))

  ggsave(file.path(out_dir, "Fig5F.png"), pF,
         width = 3.8 * length(tm_lv) + 2.4, height = 11.5, dpi = 400)
  message("[SAVE] Fig5_survival_meta_forest.pdf / .png")
}

# ------------------------------------------------------------
# Concordance - does adding subtype improve prediction?
#
# A hazard ratio says whether a variable is associated with outcome. It
# does not say whether knowing it helps you predict who dies. The
# c-index does: it is the probability that, for a random pair of
# patients, the model ranks the one who died sooner as higher risk.
#
# Four nested models per cohort, all fitted on the SAME rows so the
# c-indices are comparable, then averaged across cohorts weighted by
# events. If clinical alone and clinical + subtype give the same
# c-index, the label adds nothing usable - which is the sharper version
# of the claim than a hazard ratio near 1.
# ------------------------------------------------------------
conc <- rbindlist(lapply(sort(unique(J$dataset)), function(ds) {
  d <- J[dataset == ds]
  d <- d[complete.cases(d[, c("time", "event", "subtype", comp_terms), with = FALSE])]
  if (nrow(d) < 30 || sum(d$event) < 10) return(NULL)
  clin <- character(0)
  if (sum(!is.na(d$stage_b)) > 0.8 * nrow(d) &&
      nlevels(droplevels(d$stage_b[!is.na(d$stage_b)])) > 1) clin <- c(clin, "stage_b")
  if (sum(!is.na(d$age)) > 0.8 * nrow(d)) clin <- c(clin, "age")
  if (!length(clin)) return(NULL)
  d <- d[complete.cases(d[, clin, with = FALSE])]
  if (nrow(d) < 30 || sum(d$event) < 10) return(NULL)

  specs <- list(
    "Clinical only"           = clin,
    "+ Subtype"               = c(clin, "subtype"),
    "+ Composition"           = c(clin, comp_terms),
    "+ Subtype + composition" = c(clin, "subtype", comp_terms))

  rbindlist(lapply(names(specs), function(nm) {
    f <- as.formula(paste("Surv(time, event) ~",
                          paste(specs[[nm]], collapse = " + ")))
    fit <- tryCatch(coxph(f, data = d), error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    sm <- summary(fit)
    data.table(dataset = ds, model = nm, n = fit$n, events = fit$nevent,
               C = sm$concordance[1], se = sm$concordance[2])
  }), fill = TRUE)
}), fill = TRUE)

if (nrow(conc)) {
  fwrite(conc, file.path(out_dir, "Fig5_concordance_percohort.tsv"), sep = "\t")
  cpool <- conc[, {
    w <- events / sum(events)
    .(C = sum(w * C), se = sqrt(sum(w^2 * se^2)),
      k = .N, events = sum(events))
  }, by = model]
  cpool[, `:=`(lo = C - 1.96 * se, hi = C + 1.96 * se)]
  lv_m <- c("Clinical only", "+ Subtype", "+ Composition",
            "+ Subtype + composition")
  cpool[, model := factor(model, levels = lv_m)]
  setorder(cpool, model)
  fwrite(cpool, file.path(out_dir, "Fig5_concordance_pooled.tsv"), sep = "\t")

  cat("\n===== CONCORDANCE, EVENT-WEIGHTED ACROSS COHORTS =====\n")
  print(cpool[, .(model, k, events, C = round(C, 3),
                  CI = sprintf("%.3f-%.3f", lo, hi))])
  cat("\nCompare 'Clinical only' with '+ Subtype': no gain means the label\n")
  cat("adds no usable prognostic information over clinical covariates.\n\n")

  pCo <- ggplot(cpool, aes(C, factor(model, levels = rev(lv_m)))) +
    geom_vline(xintercept = cpool[model == "Clinical only", C],
               linetype = "dashed", colour = "grey45", linewidth = 1.1) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.22,
                  colour = INK, linewidth = 1.2) +
    geom_point(size = 7.5, shape = 21, fill = "grey25", colour = INK,
               stroke = 1.1) +
    labs(x = "Concordance (95% CI)") +
    theme_classic(base_size = 30) +
    theme(panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.2),
          axis.line = element_line(linewidth = 1.2, colour = RULE),
          axis.ticks = element_line(linewidth = 1.2, colour = RULE),
          axis.ticks.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text = element_text(size = 24, colour = INK),
          axis.title.x = element_text(size = 24, colour = INK),
          plot.margin = margin(6, 12, 6, 4))

  # Stacked with the composition forest below it, so the plotting areas
  # should match. The y labels differ in length by roughly 2 inches at
  # this font size ("+ Subtype + composition" vs "Epithelial cell"), so
  # this canvas is that much wider to leave the same panel width.
  ggsave(file.path(out_dir, "Fig5G.png"), pCo,
         width = 9.2, height = 4.2, dpi = 400)
  message("[SAVE] Fig5_concordance_pooled.pdf / .png")
}

# Composition-only pooled estimates, as their own small panel: the
# positive form of the argument.
CO <- pooled[model == "Composition only"]
if (nrow(CO)) {
  # c_malignant -> Epithelial cell, etc: the internal names carry the
  # per-10% scaling prefix and should not reach a figure.
  pretty_ct <- function(x) {
    x <- sub("^c_", "", x)
    x <- gsub("_", " ", x)
    x <- sub("^malignant$", "Epithelial cell", x)
    paste0(toupper(substring(x, 1, 1)), substring(x, 2))
  }
  CO[, term := pretty_ct(term)]
  # Fibroblast, Monocyte, Epithelial cell - the compartment order used
  # throughout Figs 3, 4 and 5.
  CT_ORDER <- c("Fibroblast", "Monocyte", "Epithelial cell")
  CO[, term := factor(term, levels = rev(c(intersect(CT_ORDER, term),
                                           setdiff(term, CT_ORDER))))]
  setorder(CO, -term)
  pC <- ggplot(CO, aes(HR, term)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55",
               linewidth = 1.0) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.22,
                  colour = INK, linewidth = 1.2) +
    geom_point(size = 7.5, shape = 23, fill = "grey25", colour = INK,
               stroke = 1.1) +
    scale_x_log10() +
    labs(x = "Hazard ratio per 10% of cells (95% CI)") +
    theme_classic(base_size = 30) +
    theme(panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.2),
          axis.line = element_line(linewidth = 1.2, colour = RULE),
          axis.ticks = element_line(linewidth = 1.2, colour = RULE),
          axis.ticks.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text = element_text(size = 24, colour = INK),
          axis.title.x = element_text(size = 24, colour = INK),
          plot.margin = margin(6, 12, 6, 4))
  ggsave(file.path(out_dir, "Fig5H.png"), pC,
         width = 7.2, height = 4.2, dpi = 400)
  message("[SAVE] Fig5_survival_meta_composition.pdf / .png")
}

# ------------------------------------------------------------
# Supplementary - Kaplan-Meier curves and the proportional hazards check
#
# These are supplementary rather than main-figure panels for two
# reasons. The hazard ratios in F-H carry magnitude, direction and
# adjustment, none of which a log-rank p-value provides. And the
# quartile version of this plot discards information: fibroblast
# proportion is continuous, the cutpoints are arbitrary, and different
# boundaries give different p-values. The Cox models use it continuously
# instead.
#
# What the curves still do is show the SHAPE of survival over time,
# which a single hazard ratio cannot. That matters because the Cox model
# assumes proportional hazards - if curves cross, the HR is an average
# over a changing effect and is misleading. cox.zph() tests that
# assumption formally, so the assumption is checked rather than assumed
# from the look of the curves.
# ------------------------------------------------------------
# ------------------------------------------------------------
# Supplementary - leave-one-cohort-out sensitivity
#
# Schildkraut contributes 448 of the ~1,200 events, so a reasonable
# reader will ask whether the pooled estimate is really a consensus or
# just the largest cohort with the others adding noise. Inference from
# the forest is suggestive; this answers it directly.
#
# The pooled estimate is refitted with each cohort removed in turn. If
# dropping one cohort moves the pooled hazard ratio substantially while
# dropping any of the others does not, that cohort is driving the
# result. If every leave-one-out estimate sits close to the full one,
# the pooling reflects agreement across cohorts.
# ------------------------------------------------------------
loo <- rbindlist(lapply(unique(per$term), function(tm) {
  base <- per[term == tm & model == "Subtype" &
              is.finite(loghr) & is.finite(se) & se > 0]
  if (nrow(base) < 3) return(NULL)
  full <- dl_pool(base$loghr, base$se)
  rbindlist(lapply(c("(none)", base$dataset), function(drop_ds) {
    d <- if (drop_ds == "(none)") base else base[dataset != drop_ds]
    r <- dl_pool(d$loghr, d$se); if (is.null(r)) return(NULL)
    data.table(term = tm,
               dropped = if (drop_ds %in% names(NICE)) NICE[[drop_ds]] else drop_ds,
               k = r$k, events = sum(d$events),
               HR = exp(r$loghr),
               lo = exp(r$loghr - 1.96 * r$se),
               hi = exp(r$loghr + 1.96 * r$se),
               I2 = r$I2,
               shift_pct = 100 * (exp(r$loghr) - exp(full$loghr)) / exp(full$loghr))
  }), fill = TRUE)
}), fill = TRUE)

if (nrow(loo)) {
  cat("\n===== LEAVE-ONE-COHORT-OUT (subtype, unadjusted for composition) =====\n")
  print(loo[order(term, -abs(shift_pct)),
            .(term, dropped, k, events, HR = round(HR, 2),
              CI = sprintf("%.2f-%.2f", lo, hi),
              shift = sprintf("%+.1f%%", shift_pct))])
  cat("\n'shift' is the change in the pooled HR relative to using all\n")
  cat("cohorts. A single cohort driving the result would show a large\n")
  cat("shift when dropped and small shifts for every other cohort.\n\n")

  loo[, dropped := factor(dropped, levels = rev(unique(dropped)))]
  full_hr <- loo[dropped == "(none)", .(term, ref = HR)]
  loo2 <- merge(loo, full_hr, by = "term")

  pL <- ggplot(loo2, aes(HR, dropped)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55",
               linewidth = 1.0) +
    geom_vline(aes(xintercept = ref), linetype = "dotted",
               colour = "grey25", linewidth = 1.0) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.22,
                  colour = INK, linewidth = 1.0) +
    geom_point(aes(shape = dropped == "(none)"), size = 5.6, fill = "grey30",
               colour = INK, stroke = 1.0) +
    scale_shape_manual(values = c(`TRUE` = 23, `FALSE` = 21), guide = "none") +
    scale_x_log10() +
    facet_wrap(~ term, nrow = 1) +
    labs(x = "Pooled hazard ratio (95% CI)") +
    theme_classic(base_size = 22) +
    theme(strip.background = element_blank(),
          strip.text = element_text(size = 20, colour = INK),
          panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.1),
          axis.line = element_line(linewidth = 1.1, colour = RULE),
          axis.ticks = element_line(linewidth = 1.1, colour = RULE),
          axis.ticks.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text = element_text(size = 17, colour = INK),
          axis.title.x = element_text(size = 18, colour = INK),
          plot.margin = margin(6, 12, 6, 4))

  message("[SAVE] SuppFig_leave_one_out.pdf / .png")
}

# Cohorts large enough for a curve to mean something. Below ~100 events
# the KM steps are dominated by single deaths and the log-rank test is
# underpowered, so smaller cohorts are omitted rather than shown as
# noise.
MIN_EVENTS <- as.integer(Sys.getenv("FIG5_KM_MIN_EVENTS", "100"))

elig <- J[, .(n = .N, events = sum(event)), by = dataset][
  events >= MIN_EVENTS][order(-events)]
message("\n[SUPP] cohorts with >= ", MIN_EVENTS, " events: ",
        paste(elig$dataset, collapse = ", "))

ph_all <- list(); km_panels <- list()

for (ds in elig$dataset) {
  D <- J[dataset == ds]
  D <- D[complete.cases(D[, c("time", "event", "subtype", comp_terms),
                          with = FALSE])]
  if (nrow(D) < 50) next
  nice <- if (ds %in% names(NICE)) NICE[[ds]] else ds
  message("[SUPP] ", nice, ": ", nrow(D), " tumours, ", sum(D$event), " events")

  # --- proportional hazards, per cohort
  clin <- character(0)
  if (sum(!is.na(D$stage_b)) > 0.8 * nrow(D) &&
      nlevels(droplevels(D$stage_b[!is.na(D$stage_b)])) > 1) clin <- c(clin, "stage_b")
  if (sum(!is.na(D$age)) > 0.8 * nrow(D)) clin <- c(clin, "age")

  fit_ph <- tryCatch(coxph(as.formula(paste(
      "Surv(time, event) ~", paste(c("subtype", comp_terms, clin),
                                   collapse = " + "))), data = D),
      error = function(e) NULL)
  if (!is.null(fit_ph)) {
    z <- tryCatch(cox.zph(fit_ph), error = function(e) NULL)
    if (!is.null(z))
      ph_all[[ds]] <- data.table(dataset = nice,
                                 as.data.table(z$table, keep.rownames = "term"))
  }

  # --- KM with a number-at-risk table underneath
  km_one <- function(grp, title, pal) {
    d <- copy(D); d[, g := factor(grp)]
    d <- d[!is.na(g)]
    sf <- survfit(Surv(time, event) ~ g, data = d)
    lr <- tryCatch(survdiff(Surv(time, event) ~ g, data = d),
                   error = function(e) NULL)
    pv <- if (!is.null(lr)) 1 - pchisq(lr$chisq, length(lr$n) - 1) else NA_real_

    st <- data.table(time = sf$time, surv = sf$surv,
                     strata = rep(sub("^g=", "", names(sf$strata)), sf$strata))
    st <- rbind(data.table(time = 0, surv = 1, strata = unique(st$strata)), st)

    tmax <- min(20, max(d$time, na.rm = TRUE))
    brks <- pretty(c(0, tmax), n = 4)
    brks <- brks[brks <= tmax]

    curve <- ggplot(st, aes(time, surv, colour = strata)) +
      geom_step(linewidth = 1.3) +
      annotate("text", x = 0, y = 0.06, hjust = 0, size = 6,
               colour = "grey20",
               label = if (is.na(pv)) "" else
                 sprintf("log-rank p = %s", signif(pv, 2))) +
      scale_colour_manual(values = pal) +
      scale_x_continuous(limits = c(0, tmax), breaks = brks) +
      scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1)) +
      labs(y = "Overall survival", title = title) +
      theme_classic(base_size = 22) +
      theme(panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.1),
            axis.line = element_line(linewidth = 1.1, colour = RULE),
            axis.ticks = element_line(linewidth = 1.1, colour = RULE),
            axis.title.x = element_blank(),
            axis.text.x = element_blank(),
            axis.text.y = element_text(size = 18, colour = INK),
            axis.title.y = element_text(size = 18, colour = INK),
            plot.title = element_text(size = 20, hjust = 0.5, colour = INK),
            legend.title = element_blank(),
            legend.text = element_text(size = 16, colour = INK),
            legend.position = "right",
            plot.margin = margin(6, 6, 2, 6))

    # Number at risk, drawn as a small panel below and sharing the x
    # scale - readers need to know how many patients remain before
    # trusting the tail of a curve.
    # NOTE: d[g == get("g")] silently matched every row - inside a
    # data.table, `g` resolves to the column, not the loop variable, so
    # every stratum got the cohort-wide count. Subset on the vector
    # explicitly instead.
    risk <- rbindlist(lapply(levels(d$g), function(lev) {
      tv <- d$time[as.character(d$g) == lev]
      data.table(strata = lev, time = brks,
                 n = vapply(brks, function(tt) sum(tv >= tt), numeric(1)))
    }))
    tab <- ggplot(risk, aes(time, strata, label = n)) +
      geom_text(size = 5.6, colour = INK) +
      scale_x_continuous(limits = c(0, tmax), breaks = brks) +
      labs(x = "Time (years)", title = NULL) +
      theme_classic(base_size = 22) +
      theme(panel.border = element_blank(), axis.line = element_blank(),
            axis.ticks = element_blank(),
            axis.title.y = element_blank(),
            axis.text.y = element_text(size = 15, colour = INK),
            axis.text.x = element_text(size = 17, colour = INK),
            axis.title.x = element_text(size = 18, colour = INK),
            plot.margin = margin(0, 6, 6, 6))

    list(curve = curve, tab = tab)
  }

  km_panels[[paste0(ds, "_subtype")]] <-
    km_one(as.character(D$subtype), paste0(nice, " - subtype"), subtype_colors)

  fib <- comp_terms[grepl("fibro", comp_terms)][1]
  if (!is.na(fib)) {
    q <- quantile(D[[fib]], seq(0, 1, 0.25), na.rm = TRUE)
    if (length(unique(q)) == 5) {
      quart <- cut(D[[fib]], breaks = q, labels = c("Q1", "Q2", "Q3", "Q4"),
                   include.lowest = TRUE)
      km_panels[[paste0(ds, "_fibro")]] <-
        km_one(as.character(quart),
               paste0(nice, " - fibroblast (quartiles, display only)"),
               c(Q1 = "#F0C05A", Q2 = "#BDBDBD", Q3 = "#7BA7CC",
                 Q4 = "#1F5FA0"))
    }
  }
}

if (length(ph_all)) {
  PH <- rbindlist(ph_all, fill = TRUE)
  cat("\n===== PROPORTIONAL HAZARDS (cox.zph), BY COHORT =====\n")
  print(PH[, .(dataset, term, chisq = round(chisq, 2), df, p = signif(p, 3))])
  cat("\np > 0.05 means no evidence against proportional hazards.\n")
  cat("What matters is subtype and the composition terms; a violation in\n")
  cat("stage or age affects the interpretation of those covariates only.\n\n")
}

if (length(km_panels) && requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  # Each column is curve over risk table, 4:1 heights.
  cols <- lapply(km_panels, function(x)
    x$curve / x$tab + plot_layout(heights = c(4, 1)))
  ncol_km <- 2
  pk <- wrap_plots(cols, ncol = ncol_km)
  nrow_km <- ceiling(length(cols) / ncol_km)
}

message("[SAVE] ", out_dir)