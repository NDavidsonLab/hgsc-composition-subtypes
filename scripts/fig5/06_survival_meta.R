#!/usr/bin/env Rscript
# ============================================================
# Figures 5F to 5H: subtype, composition and overall survival across
# cohorts
#
# The same Cox models are fitted in every cohort with survival data and
# the estimates combined by a DerSimonian-Laird random-effects
# meta-analysis.
#
# Tumors are the Figure 5 analysis set (01_build_inputs.R), so cohort
# sizes match Figs. 4 and 5. Survival comes from three sources:
#
#   curatedOvarianData objects   days_to_death, vital_status,
#                                summarystage, age (one .rds per cohort
#                                in sce_dir)
#   GSE140082 metadata           surv_time, surv_event, figo_stage:ch1,
#                                age:ch1
#   Schildkraut epidata          survival_days, vitalstatus, figo_stage,
#                                refage
#
# Adjustment is the same in every cohort: stage (I-II against III-IV)
# when at least 80% of the cohort has it, and age when at least 80% has
# it. The covariates used are recorded per cohort. Composition enters as
# the epithelial, fibroblast and monocyte proportions, scaled per 10% of
# cells. The reference subtype is MES.
#
# Three Cox models per cohort, on the same tumors:
#
#   Subtype                  subtype + clinical
#   Subtype + composition    subtype + composition + clinical
#   Composition only         composition + clinical
#
# Panels:
#
#   Fig5F  hazard ratio of each subtype against MES, per cohort and
#          pooled, with and without composition in the model (one strip
#          per subtype)
#   Fig5G  concordance of four nested models (clinical; + subtype;
#          + composition; + both), averaged across cohorts weighted by
#          events
#   Fig5H  pooled hazard ratio per 10% of each compartment, from the
#          composition-only model
#
# Outputs, written to [out_dir] (default <fig5_dir>/survival):
#
#   Fig5F.png, Fig5G.png, Fig5H.png       PNG at 300 dpi
#   Fig5_survival_meta_percohort.tsv      per cohort, model and term: n,
#                                         events, log HR, SE, HR and CI,
#                                         covariates used
#   Fig5_survival_meta_pooled.tsv         per model and term: pooled HR
#                                         and CI, k, I2, heterogeneity p, p
#   Fig5_concordance_percohort.tsv        per cohort and model: C and SE
#   Fig5_concordance_pooled.tsv           per model: event-weighted C
#   Fig5_survival_leave_one_out.tsv       pooled subtype HR with each
#                                         cohort left out in turn
#   Fig5_survival_ph_test.tsv             cox.zph test per term, cohorts
#                                         with at least 100 events
#   objects/survival_joined.rds           the joined per-tumor table, for
#                                         the Fig. S14 script
#
# Usage, from the repository root (normally run through 99_run_Fig5.R):
#
#   Rscript scripts/fig5/06_survival_meta.R <fig5_dir> <sce_dir> \
#     <epidata.csv> [out_dir] [--gse140082_meta <tsv>] [--ref_subtype MES]
#
#   --gse140082_meta  default
#                     data_local/deconvolution/deconvolution_input/expression_meta_GSE140082.tsv
#
# Input: <fig5_dir>/objects/inputs_exprz_dt.rds from 01_build_inputs.R.
# ============================================================

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
source(file.path(get_script_dir(), "00_helpers.R"))
suppressPackageStartupMessages({
  library(survival)
  library(patchwork)
})

# ------------------------------------------------------------
# 1. Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

# Value following --<name>, or the default if the flag is absent.
flag <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
# positional arguments: everything that is not a flag or a flag's value
flag_idx <- which(grepl("^--", args))
pos <- args[-c(flag_idx, flag_idx + 1)]
if (!length(flag_idx)) pos <- args
if (length(pos) < 3)
  stop("Usage: Rscript 06_survival_meta.R <fig5_dir> <sce_dir> <epidata.csv> [out_dir] ",
       "[--gse140082_meta <tsv>] [--ref_subtype MES]")

fig5_dir <- pos[1]
sce_dir  <- pos[2]
epi_path <- pos[3]
out_dir  <- if (length(pos) >= 4) pos[4] else file.path(fig5_dir, "survival")
g140     <- flag("gse140082_meta",
                 "data_local/deconvolution/deconvolution_input/expression_meta_GSE140082.tsv")
REF_SUB  <- flag("ref_subtype", "MES")
dir.create(file.path(out_dir, "objects"), recursive = TRUE, showWarnings = FALSE)

in_rds <- file.path(fig5_dir, "objects", "inputs_exprz_dt.rds")
for (p in c(in_rds, epi_path, g140)) if (!file.exists(p)) stop("Not found: ", p)
if (!dir.exists(sce_dir)) stop("Not found: ", sce_dir)

INK <- "black"; RULE <- "gray15"
# Same palette as scripts/plot_helpers.R
subtype_colors <- c(IMR = "#000000", DIF = "#CC2C7A",
                    PRO = "#00A9A5", MES = "#6E6E6E")

# ------------------------------------------------------------
# 2. The Figure 5 tumors
# ------------------------------------------------------------
obj <- readRDS(in_rds)
dt <- as.data.table(obj$dt)
dt[, subtype := factor(as.character(subtype_simple), levels = c("IMR", "DIF", "PRO", "MES"))]

# sample ids compared without a "Sample_" prefix and in upper case
norm_id <- function(x) toupper(trimws(sub("^Sample_", "", as.character(x))))
dt[, sid := norm_id(sub("^.*::", "", sample_key))]
message("[LOAD] ", nrow(dt), " tumors across ", uniqueN(dt$dataset), " cohorts")

# Composition terms: epithelial (malignant), fibroblast and monocyte, as
# c_<name> scaled so one unit is 10% of cells
prop_cols  <- obj$prop_cols
focal      <- prop_cols[grepl("malig|fibro|mono", prop_cols, ignore.case = TRUE)]
comp_terms <- paste0("c_", gsub("[^A-Za-z0-9]+", "_", focal))
for (k in seq_along(focal)) dt[[comp_terms[k]]] <- 10 * as.numeric(dt[[focal[k]]])
message("[LOAD] composition terms: ", paste(focal, collapse = ", "))

# ------------------------------------------------------------
# 3. Survival per cohort
#
# One row per tumor: dataset, sid, time (years), event (1 = died),
# stage, age.
# ------------------------------------------------------------
surv_list <- list()

# curatedOvarianData objects
for (f in list.files(sce_dir, pattern = "\\.rds$", full.names = TRUE)) {
  ds <- gsub("\\.", "_", sub("\\.rds$", "", basename(f)))
  e <- tryCatch(readRDS(f), error = function(x) NULL)
  if (is.null(e)) next
  p <- tryCatch(as.data.frame(Biobase::pData(e)), error = function(x) NULL)
  if (is.null(p) || !all(c("vital_status", "days_to_death") %in% names(p))) next
  surv_list[[ds]] <- data.table(
    dataset = ds,
    sid     = norm_id(rownames(p)),
    time    = as.numeric(p$days_to_death) / 365.25,
    event   = as.integer(tolower(p$vital_status) == "deceased"),
    stage   = if ("summarystage" %in% names(p)) as.character(p$summarystage) else NA_character_,
    age     = if ("age_at_initial_pathologic_diagnosis" %in% names(p))
                as.numeric(p$age_at_initial_pathologic_diagnosis) else NA_real_)
}

# GSE140082
M <- fread(g140)
if (!all(c("surv_time", "surv_event") %in% names(M)))
  stop(g140, " has no surv_time / surv_event columns.")
surv_list[["GSE140082"]] <- data.table(
  dataset = "GSE140082", sid = norm_id(M$sample),
  time  = as.numeric(M$surv_time) / 365.25,
  event = as.integer(M$surv_event),
  stage = if ("figo_stage:ch1" %in% names(M)) as.character(M[["figo_stage:ch1"]]) else NA_character_,
  age   = if ("age:ch1" %in% names(M)) suppressWarnings(as.numeric(M[["age:ch1"]])) else NA_real_)

# Schildkraut
E <- fread(epi_path)
surv_list[["SCHILDKRAUT"]] <- data.table(
  dataset = "SCHILDKRAUT", sid = norm_id(E$sample_id),
  time  = as.numeric(E$survival_days) / 365.25,
  event = as.integer(trimws(tolower(E$vitalstatus)) == "dead"),
  stage = as.character(E$figo_stage),
  age   = as.numeric(E$refage))

SV <- rbindlist(surv_list, fill = TRUE)
message("[LOAD] survival records: ", nrow(SV), " across ", uniqueN(SV$dataset), " cohorts")

# Stage as early (I-II) against late (III-IV)
SV[, stage_b := fifelse(grepl("^(1|2|I{1,2}$|early)", stage, ignore.case = TRUE), "I-II",
                fifelse(grepl("^(3|4|III|IV|late)",   stage, ignore.case = TRUE), "III-IV",
                        NA_character_))]
SV[, stage_b := factor(stage_b, levels = c("I-II", "III-IV"))]

# ------------------------------------------------------------
# 4. Join
# ------------------------------------------------------------
J <- merge(dt[, c("dataset", "sid", "subtype", comp_terms), with = FALSE],
           SV, by = c("dataset", "sid"), all.x = TRUE)
J <- J[is.finite(time) & time > 0 & !is.na(event) & !is.na(subtype)]
J[, subtype := relevel(droplevels(subtype), ref = REF_SUB)]

cat("\n=== Tumors with survival, by cohort ===\n")
print(J[, .(n = .N, events = sum(event),
            with_stage = sum(!is.na(stage_b)), with_age = sum(!is.na(age))),
        by = dataset][order(-events)])

saveRDS(list(J = J, comp_terms = comp_terms, REF_SUB = REF_SUB),
        file.path(out_dir, "objects", "survival_joined.rds"))

# Rows for one cohort, complete on time, event, subtype and composition,
# and the clinical covariates present in at least 80% of them.
cohort_rows <- function(ds) {
  d <- J[dataset == ds]
  d[complete.cases(d[, c("time", "event", "subtype", comp_terms), with = FALSE])]
}
cohort_clin <- function(d) {
  clin <- character(0)
  if (sum(!is.na(d$stage_b)) > 0.8 * nrow(d) &&
      nlevels(droplevels(d$stage_b[!is.na(d$stage_b)])) > 1) clin <- c(clin, "stage_b")
  if (sum(!is.na(d$age)) > 0.8 * nrow(d)) clin <- c(clin, "age")
  clin
}

# ------------------------------------------------------------
# 5. Per-cohort Cox models
# ------------------------------------------------------------
fit_cohort <- function(d, ds, extra, model_name) {
  comp_only <- identical(model_name, "Composition only")
  terms <- if (comp_only) extra else c("subtype", extra)
  f <- as.formula(paste("Surv(time, event) ~", paste(terms, collapse = " + ")))
  fit <- tryCatch(coxph(f, data = d), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  co <- summary(fit)$coefficients
  # keep the subtype terms, or the composition terms for composition only
  keep <- if (comp_only) grep("^c_", rownames(co)) else grep("^subtype", rownames(co))
  if (!length(keep)) return(NULL)
  data.table(dataset = ds, model = model_name, n = fit$n, events = fit$nevent,
             term = sub("^subtype", "", rownames(co)[keep]),
             loghr = co[keep, "coef"], se = co[keep, "se(coef)"])
}

per <- rbindlist(lapply(sort(unique(J$dataset)), function(ds) {
  d <- cohort_rows(ds)
  if (nrow(d) < 30 || sum(d$event) < 10 || nlevels(droplevels(d$subtype)) < 2) {
    message("[SKIP] ", ds, ": n = ", nrow(d), ", events = ", sum(d$event))
    return(NULL)
  }
  clin <- cohort_clin(d)
  message("[FIT] ", ds, ": n = ", nrow(d), ", events = ", sum(d$event),
          ", clinical = ", if (length(clin)) paste(clin, collapse = "+") else "none")
  out <- rbind(fit_cohort(d, ds, clin,                "Subtype"),
               fit_cohort(d, ds, c(clin, comp_terms), "Subtype + composition"),
               fit_cohort(d, ds, c(clin, comp_terms), "Composition only"),
               fill = TRUE)
  if (!is.null(out)) out[, adjustment := paste(c(clin, "-"), collapse = " + ")]
  out
}), fill = TRUE)
if (!nrow(per)) stop("No cohort produced a usable model.")

per[, `:=`(HR = exp(loghr), lo = exp(loghr - 1.96 * se), hi = exp(loghr + 1.96 * se))]
fwrite(per, file.path(out_dir, "Fig5_survival_meta_percohort.tsv"), sep = "\t")

cat("\n=== Per-cohort hazard ratios (reference ", REF_SUB, ") ===\n", sep = "")
print(per[model != "Composition only",
          .(dataset, model, term, n, events, HR = round(HR, 2),
            CI = sprintf("%.2f-%.2f", lo, hi))][order(term, model, dataset)])

# ------------------------------------------------------------
# 6. Random-effects pooling (DerSimonian-Laird)
#
# y: per-cohort log HRs, s: their SEs. Returns the pooled log HR and SE,
# between-cohort variance tau2, I2 and Cochran's Q test.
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
  d <- per[term == key$term[j] & model == key$model[j] &
           is.finite(loghr) & is.finite(se) & se > 0]
  r <- dl_pool(d$loghr, d$se); if (is.null(r)) return(NULL)
  data.table(term = key$term[j], model = key$model[j], dataset = "Pooled (random effects)",
             n = sum(d$n), events = sum(d$events), k = r$k,
             HR = exp(r$loghr), lo = exp(r$loghr - 1.96 * r$se),
             hi = exp(r$loghr + 1.96 * r$se),
             I2 = r$I2, p_het = r$p_het,
             p = 2 * pnorm(-abs(r$loghr / r$se)))
}), fill = TRUE)
fwrite(pooled, file.path(out_dir, "Fig5_survival_meta_pooled.tsv"), sep = "\t")

cat("\n=== Pooled hazard ratios (random effects) ===\n")
print(pooled[order(term, model),
             .(term, model, k, events, HR = round(HR, 2),
               CI = sprintf("%.2f-%.2f", lo, hi),
               I2 = sprintf("%.0f%%", 100 * I2), p = signif(p, 2))])
cat("\n")

# ============================================================
# Panel F
#
# One strip per subtype against the reference; cohorts ordered by events,
# pooled estimate on top. Circles: subtype + clinical. Triangles: with
# composition added. Point size by events.
# ============================================================
per[, label := cohort_label(dataset)]
setorder(per, events)
lab_lv <- c("Pooled (random effects)", unique(per$label))

plot_dt <- rbind(
  per[model %in% c("Subtype", "Subtype + composition"),
      .(term, model, label, HR, lo, hi, events, kind = "cohort")],
  pooled[model %in% c("Subtype", "Subtype + composition"),
         .(term, model, label = dataset, HR, lo, hi, events, kind = "pooled")],
  fill = TRUE)
plot_dt[, label := factor(label, levels = lab_lv)]
plot_dt[, model := factor(model, levels = c("Subtype", "Subtype + composition"))]

tm_lv <- setdiff(c("IMR", "DIF", "PRO", "MES"), REF_SUB)

strip <- function(tm, show_y) {
  d <- plot_dt[term == tm]

  ggplot(d, aes(HR, label, shape = model)) +
    scale_y_discrete(expand = expansion(add = 0)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray40", linewidth = 1.0) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.24,
                  color = INK, linewidth = 1.2, position = position_dodge(width = 0.7)) +
    geom_point(aes(size = events), fill = unname(subtype_colors[tm]),
               color = INK, stroke = 1.1, position = position_dodge(width = 0.7)) +
    scale_shape_manual(values = c("Subtype" = 21, "Subtype + composition" = 24),
                       name = NULL, drop = FALSE) +
    scale_size_continuous(range = c(4.0, 9.5), guide = "none") +
    scale_x_log10() +
    guides(shape = guide_legend(override.aes = list(size = 6.0, fill = "gray35"))) +
    theme_classic(base_size = 28) +
    theme(panel.border = element_rect(fill = NA, color = RULE, linewidth = 1.2),
          axis.line    = element_line(linewidth = 1.2, color = RULE),
          axis.ticks   = element_line(linewidth = 1.2, color = RULE),
          axis.ticks.y = element_blank(),
          axis.title   = element_blank(),
          axis.text.x  = element_text(size = 21, color = INK),
          axis.text.y  = if (show_y) element_text(size = 22, color = INK) else element_blank(),
          plot.title   = element_text(size = 25, hjust = 0.5, color = INK),
          plot.margin  = margin(4, 8, 4, if (show_y) 2 else 6)) +
    labs(title = paste0(tm, " vs ", REF_SUB))
}

ps <- lapply(seq_along(tm_lv), function(k) strip(tm_lv[k], k == 1))
# guide_area() puts the shared legend in its own row above the strips
pF <- (guide_area() / wrap_plots(ps, nrow = 1)) +
  plot_layout(guides = "collect", heights = c(0.07, 1)) +
  plot_annotation(caption = "Hazard ratio (95% CI)",
                  theme = theme(plot.caption = element_text(size = 23, hjust = 0.5, color = INK))) &
  theme(legend.direction = "horizontal",
        legend.justification = "center",
        legend.key.size = unit(1.4, "lines"),
        legend.text = element_text(size = 20, color = INK))

ggsave(file.path(out_dir, "Fig5F.png"), pF,
       width = 3.8 * length(tm_lv) + 2.4, height = 11.5, dpi = 300)
message("[SAVE] Fig5F.png")

# ------------------------------------------------------------
# 7. Concordance of four nested models (panel G)
#
# Per cohort with stage or age available, all four models fitted on the
# same tumors (complete on the clinical covariates too), then C averaged
# across cohorts weighted by events.
# ------------------------------------------------------------
lv_m <- c("Clinical only", "+ Subtype", "+ Composition", "+ Subtype + composition")

conc <- rbindlist(lapply(sort(unique(J$dataset)), function(ds) {
  d <- cohort_rows(ds)
  if (nrow(d) < 30 || sum(d$event) < 10) return(NULL)
  clin <- cohort_clin(d)
  if (!length(clin)) return(NULL)
  d <- d[complete.cases(d[, clin, with = FALSE])]
  if (nrow(d) < 30 || sum(d$event) < 10) return(NULL)

  specs <- setNames(list(clin, c(clin, "subtype"), c(clin, comp_terms),
                         c(clin, "subtype", comp_terms)), lv_m)
  rbindlist(lapply(names(specs), function(nm) {
    f <- as.formula(paste("Surv(time, event) ~", paste(specs[[nm]], collapse = " + ")))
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
    .(C = sum(w * C), se = sqrt(sum(w^2 * se^2)), k = .N, events = sum(events))
  }, by = model]
  cpool[, `:=`(lo = C - 1.96 * se, hi = C + 1.96 * se)]
  cpool[, model := factor(model, levels = lv_m)]
  setorder(cpool, model)
  fwrite(cpool, file.path(out_dir, "Fig5_concordance_pooled.tsv"), sep = "\t")

  cat("\n=== Concordance, event-weighted across cohorts ===\n")
  print(cpool[, .(model, k, events, C = round(C, 3), CI = sprintf("%.3f-%.3f", lo, hi))])
  cat("\n")

  # ==========================================================
  # Panel G
  # ==========================================================
  pG <- ggplot(cpool, aes(C, factor(model, levels = rev(lv_m)))) +
    # dashed line at the clinical-only value
    geom_vline(xintercept = cpool[model == "Clinical only", C],
               linetype = "dashed", color = "gray45", linewidth = 1.1) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.22,
                  color = INK, linewidth = 1.2) +
    geom_point(size = 7.5, shape = 21, fill = "gray25", color = INK, stroke = 1.1) +
    labs(x = "Concordance (95% CI)") +
    theme_classic(base_size = 30) +
    theme(panel.border = element_rect(fill = NA, color = RULE, linewidth = 1.2),
          axis.line    = element_line(linewidth = 1.2, color = RULE),
          axis.ticks   = element_line(linewidth = 1.2, color = RULE),
          axis.ticks.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text    = element_text(size = 24, color = INK),
          axis.title.x = element_text(size = 24, color = INK),
          plot.margin  = margin(6, 12, 6, 4))

  # wider than H to leave the same plotting width beside longer labels
  ggsave(file.path(out_dir, "Fig5G.png"), pG, width = 9.2, height = 4.2, dpi = 300)
  message("[SAVE] Fig5G.png")
}

# ============================================================
# Panel H
#
# Pooled hazard ratio per 10% of cells, composition-only model, in the
# compartment order used in Figs. 3 to 5.
# ============================================================
CO <- pooled[model == "Composition only"]
if (nrow(CO)) {
  # c_malignant -> Epithelial cell, c_fibroblast -> Fibroblast, ...
  pretty_ct <- function(x) {
    x <- gsub("_", " ", sub("^c_", "", x))
    x <- sub("^malignant$", "Epithelial cell", x, ignore.case = TRUE)
    paste0(toupper(substring(x, 1, 1)), substring(x, 2))
  }
  CO[, term := pretty_ct(term)]
  CT_ORDER <- c("Fibroblast", "Monocyte", "Epithelial cell")
  CO[, term := factor(term, levels = rev(c(intersect(CT_ORDER, term), setdiff(term, CT_ORDER))))]

  pH <- ggplot(CO, aes(HR, term)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray55", linewidth = 1.0) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.22,
                  color = INK, linewidth = 1.2) +
    geom_point(size = 7.5, shape = 23, fill = "gray25", color = INK, stroke = 1.1) +
    scale_x_log10() +
    labs(x = "Hazard ratio per 10% of cells (95% CI)") +
    theme_classic(base_size = 30) +
    theme(panel.border = element_rect(fill = NA, color = RULE, linewidth = 1.2),
          axis.line    = element_line(linewidth = 1.2, color = RULE),
          axis.ticks   = element_line(linewidth = 1.2, color = RULE),
          axis.ticks.y = element_blank(),
          axis.title.y = element_blank(),
          axis.text    = element_text(size = 24, color = INK),
          axis.title.x = element_text(size = 24, color = INK),
          plot.margin  = margin(6, 12, 6, 4))

  ggsave(file.path(out_dir, "Fig5H.png"), pH, width = 7.2, height = 4.2, dpi = 300)
  message("[SAVE] Fig5H.png")
}

# ------------------------------------------------------------
# 8. Leave one cohort out (table only)
#
# The pooled subtype hazard ratio (Subtype model) refitted with each
# cohort removed in turn; shift_pct is the change from the all-cohort
# estimate.
# ------------------------------------------------------------
loo <- rbindlist(lapply(unique(per$term), function(tm) {
  base <- per[term == tm & model == "Subtype" & is.finite(loghr) & is.finite(se) & se > 0]
  if (nrow(base) < 3) return(NULL)
  full <- dl_pool(base$loghr, base$se)
  rbindlist(lapply(c("(none)", base$dataset), function(drop_ds) {
    d <- if (drop_ds == "(none)") base else base[dataset != drop_ds]
    r <- dl_pool(d$loghr, d$se); if (is.null(r)) return(NULL)
    data.table(term = tm,
               dropped = if (drop_ds == "(none)") drop_ds else cohort_label(drop_ds),
               k = r$k, events = sum(d$events),
               HR = exp(r$loghr),
               lo = exp(r$loghr - 1.96 * r$se),
               hi = exp(r$loghr + 1.96 * r$se),
               I2 = r$I2,
               shift_pct = 100 * (exp(r$loghr) - exp(full$loghr)) / exp(full$loghr))
  }), fill = TRUE)
}), fill = TRUE)

if (nrow(loo)) {
  fwrite(loo, file.path(out_dir, "Fig5_survival_leave_one_out.tsv"), sep = "\t")
  cat("\n=== Leave one cohort out, Subtype model ===\n")
  print(loo[order(term, -abs(shift_pct)),
            .(term, dropped, k, events, HR = round(HR, 2),
              CI = sprintf("%.2f-%.2f", lo, hi), shift = sprintf("%+.1f%%", shift_pct))])
  cat("\n")
}

# ------------------------------------------------------------
# 9. Proportional hazards check (table only)
#
# cox.zph on the full model (subtype + composition + clinical) in each
# cohort with at least FIG5_KM_MIN_EVENTS events (default 100).
# ------------------------------------------------------------
MIN_EVENTS <- as.integer(Sys.getenv("FIG5_KM_MIN_EVENTS", "100"))
elig <- J[, .(events = sum(event)), by = dataset][events >= MIN_EVENTS, dataset]

ph <- rbindlist(lapply(elig, function(ds) {
  d <- cohort_rows(ds)
  if (nrow(d) < 50) return(NULL)
  f <- as.formula(paste("Surv(time, event) ~",
                        paste(c("subtype", comp_terms, cohort_clin(d)), collapse = " + ")))
  fit <- tryCatch(coxph(f, data = d), error = function(e) NULL)
  z <- if (is.null(fit)) NULL else tryCatch(cox.zph(fit), error = function(e) NULL)
  if (is.null(z)) return(NULL)
  data.table(dataset = cohort_label(ds), as.data.table(z$table, keep.rownames = "term"))
}), fill = TRUE)

if (nrow(ph)) {
  fwrite(ph, file.path(out_dir, "Fig5_survival_ph_test.tsv"), sep = "\t")
  cat("=== Proportional hazards (cox.zph) ===\n")
  print(ph[, .(dataset, term, chisq = round(chisq, 2), df, p = signif(p, 3))])
}

message("\n[SAVE] survival panels and tables in: ", out_dir)
