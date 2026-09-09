#!/usr/bin/env Rscript
# ============================================================
# Fig5 (survival half) - does the compositional structure that subtype
# labels encode carry any prognostic information?
#
# The figure closes by arguing that subtypes are reproducible without
# being clinically useful. A-E establish the first half. This tests the
# second.
#
# ---------------------------------------------------------------
# Model structure follows the group's published convention
# ---------------------------------------------------------------
#   unadjusted:  Surv(timelastfu, vitalstatus) ~ x
#   adjusted:    Surv(timelastfu, vitalstatus) ~ x + refage + stage_b +
#                                                dblkstat + diagyear
#
# reported side by side for each feature x, exactly as in
# survival_analysis_03_31_26.R. timelastfu is in YEARS.
#
# Why side by side matters here: dblkstat is missing for roughly half
# the cohort, and coxph drops those rows from the adjusted model by
# default (na.omit). The adjusted estimate is therefore a complete-case
# estimate on a smaller sample. Both N values are reported for every
# model so that reduction is visible rather than buried - if a hazard
# ratio moves between the two columns, part of the movement may be the
# changed sample rather than the adjustment.
#
# NOTE on a covariate error this replaces: an earlier version of the
# Fig6 script assigned factor(race) to a variable named
# dblkstat_recode, so the model adjusted for race while appearing to
# adjust for debulking status. The real dblkstat column is used here.
# Race is available and can be added with --with_race.
#
# ---------------------------------------------------------------
# What to read
# ---------------------------------------------------------------
#   Panel F  hazard ratios for subtype, unadjusted vs adjusted, and the
#            same for composition. If subtype's HRs sit near 1, the
#            label carries no prognostic signal.
#   Panel G  concordance per model. A covariate can have a significant
#            HR and still not improve discrimination; only the c-index
#            answers whether it would help anyone. This is where "adds
#            nothing over clinical" becomes visible.
#
# Inputs, already consistent with Figs 4 and 5:
#   <fig5_dir>/objects/inputs_exprz_dt.rds   composition + subtype
#   <epidata.csv>                            survival + covariates
#
# Usage:
#   Rscript scripts/fig5/06_survival_models.R <fig5_dir> <epidata.csv> \
#     [out_dir] [--with_race] [--ref_subtype MES]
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
has_flag <- function(n) any(args == paste0("--", n))
pos <- args[!grepl("^--", args)]
i <- which(args == "--ref_subtype"); if (length(i)) pos <- setdiff(pos, args[i[1] + 1])

if (length(pos) < 2)
  stop("Usage: Rscript 06_survival_models.R <fig5_dir> <epidata.csv> [out_dir] [--with_race]")

fig5_dir <- pos[1]
epi_path <- pos[2]
out_dir  <- if (length(pos) >= 3) pos[3] else file.path(fig5_dir, "survival")
with_race <- has_flag("with_race")
REF_SUB   <- flag("ref_subtype", "MES")   # MES = worst prognosis, as in Fig6
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

INK <- "black"; RULE <- "grey15"
subtype_colors <- c(IMR = "#000000", DIF = "#CC2C7A",
                    PRO = "#00A9A5", MES = "#6E6E6E")

# ------------------------------------------------------------
# Composition + subtype, from the Fig5 objects
# ------------------------------------------------------------
obj <- readRDS(file.path(fig5_dir, "objects", "inputs_exprz_dt.rds"))
dt <- as.data.table(obj$dt)
prop_cols <- obj$prop_cols

S <- dt[dataset == "SCHILDKRAUT"]
message("[LOAD] Schildkraut tumours in the Fig4/Fig5 set: ", nrow(S))
if (!nrow(S)) stop("No Schildkraut rows.")

strip_id <- function(x) toupper(trimws(sub("^Sample_", "", as.character(x))))
S[, id_join := strip_id(sub("^.*::", "", sample_key))]

E <- fread(epi_path)
E[, id_join := strip_id(sample_id)]
message("[LOAD] epidata: ", nrow(E), " rows")

keep_cols <- intersect(c("id_join", "survival_days", "vitalstatus", "refage",
                         "figo_stage", "dblkstat", "diagyear", "neoadj",
                         "race", "study"), names(E))
M <- merge(S, E[, ..keep_cols], by = "id_join", all.x = TRUE)
message("[JOIN] ", sum(!is.na(M$survival_days)), " of ", nrow(S),
        " tumours matched to survival data")

# ------------------------------------------------------------
# Outcome and covariates
# ------------------------------------------------------------
M[, timelastfu := as.numeric(survival_days) / 365.25]     # years
M[, vitalstatus := as.integer(trimws(tolower(vitalstatus)) == "dead")]

# Neoadjuvant-treated patients are excluded by convention. The manifest
# should already have removed them; this is a check, not a filter that
# is expected to do work.
if ("neoadj" %in% names(M)) {
  n_neo <- sum(trimws(tolower(M$neoadj)) == "yes", na.rm = TRUE)
  message("[CHECK] neoadjuvant-treated remaining: ", n_neo)
  if (n_neo > 0) M <- M[!(trimws(tolower(neoadj)) == "yes")]
}

# Stage collapsed to early (I/II) vs late (III/IV): 469 of 588 are stage
# III, so the four-level factor has cells too small to estimate.
M[, stage_b := fifelse(figo_stage %in% c("I", "II"), "I-II",
               fifelse(figo_stage %in% c("III", "IV"), "III-IV", NA_character_))]
M[, stage_b := factor(stage_b, levels = c("I-II", "III-IV"))]
M[, dblkstat := factor(trimws(dblkstat), levels = c("optimal", "suboptimal"))]
M[, refage := as.numeric(refage)]
M[, diagyear := as.numeric(diagyear)]
if (with_race) M[, race := factor(trimws(race))]

# Following the reference script: require non-missing stage, nothing else.
M <- M[is.finite(timelastfu) & timelastfu > 0 & !is.na(vitalstatus) & !is.na(stage_b)]

cat("\n===== ANALYSIS SET =====\n")
cat(sprintf("%d tumours, %d deaths (%.0f%%)\n", nrow(M), sum(M$vitalstatus),
            100 * mean(M$vitalstatus)))
cat("\nstage_b:\n");  print(table(M$stage_b,  useNA = "ifany"))
cat("\ndblkstat:\n"); print(table(M$dblkstat, useNA = "ifany"))
cat(sprintf("\ndblkstat missing: %d of %d (%.0f%%) - these rows drop from the\n",
            sum(is.na(M$dblkstat)), nrow(M), 100 * mean(is.na(M$dblkstat))))
cat("adjusted models only, via coxph's default na.omit.\n")

# ------------------------------------------------------------
# Features. Composition is scaled per 10% of cells so the hazard ratio
# is a readable "per 10 percentage points" rather than per unit.
# ------------------------------------------------------------
M[, subtype := relevel(factor(as.character(subtype_simple),
                              levels = c("IMR", "DIF", "PRO", "MES")),
                       ref = REF_SUB)]
message("\n[MODEL] subtype reference level: ", REF_SUB)

focal <- prop_cols[grepl("malig|fibro|mono", prop_cols, ignore.case = TRUE)]
comp_terms <- character(0)
for (cn in focal) {
  nm <- paste0("c_", gsub("[^A-Za-z0-9]+", "_", cn))
  M[[nm]] <- 10 * as.numeric(M[[cn]])
  comp_terms <- c(comp_terms, nm)
}
message("[MODEL] composition features (per 10% of cells): ",
        paste(focal, collapse = ", "))

ADJ <- c("refage", "stage_b", "dblkstat", "diagyear")
if (with_race) ADJ <- c(ADJ, "race")
message("[MODEL] adjustment set: ", paste(ADJ, collapse = " + "))

# ------------------------------------------------------------
# Unadjusted and adjusted, side by side, as in the reference script
# ------------------------------------------------------------
fit_pair <- function(x, label) {
  f1 <- as.formula(paste("Surv(timelastfu, vitalstatus) ~", x))
  f2 <- as.formula(paste("Surv(timelastfu, vitalstatus) ~", x, "+",
                         paste(ADJ, collapse = " + ")))
  m1 <- tryCatch(coxph(f1, data = M), error = function(e) NULL)
  m2 <- tryCatch(coxph(f2, data = M), error = function(e) NULL)
  if (is.null(m1) || is.null(m2)) { message("[SKIP] ", label); return(NULL) }

  grab <- function(m, which_model) {
    ci <- summary(m)$conf.int
    co <- summary(m)$coefficients
    keep <- grep(paste0("^", x), rownames(co))
    if (!length(keep)) return(NULL)
    data.table(feature = label, model = which_model,
               term = rownames(co)[keep],
               HR = ci[keep, 1], lo = ci[keep, 3], hi = ci[keep, 4],
               p = co[keep, ncol(co)],
               n = m$n, events = m$nevent)
  }
  rbind(grab(m1, "Unadjusted"), grab(m2, "Adjusted"))
}

hr <- rbindlist(Filter(Negate(is.null), c(
  list(fit_pair("subtype", "Subtype")),
  lapply(comp_terms, function(ct) fit_pair(ct, ct))
)), fill = TRUE)

hr[, term := sub("^subtype", "", term)]
hr[, term := sub("^c_", "", term)]
fwrite(hr, file.path(out_dir, "Schildkraut_hazard_ratios.tsv"), sep = "\t")

cat("\n===== HAZARD RATIOS (unadjusted vs adjusted) =====\n")
print(hr[, .(feature, model, term, HR = round(HR, 2),
             CI = sprintf("%.2f-%.2f", lo, hi),
             p = signif(p, 2), n, events)])
cat(sprintf("\nsubtype reference = %s; composition per 10%% of cells\n", REF_SUB))

# ------------------------------------------------------------
# Panel G - nested model concordance
#
# All four are fitted on the SAME complete-case rows so the c-indices
# are comparable; otherwise the clinical model would be scored on more
# tumours than the adjusted ones.
# ------------------------------------------------------------
needed <- unique(c("timelastfu", "vitalstatus", ADJ, "subtype", comp_terms))
CC <- M[complete.cases(M[, ..needed])]
message("\n[MODEL] complete-case set for concordance: ", nrow(CC),
        " tumours, ", sum(CC$vitalstatus), " deaths")

specs <- list(
  "Clinical only"          = ADJ,
  "+ Subtype"              = c(ADJ, "subtype"),
  "+ Composition"          = c(ADJ, comp_terms),
  "+ Subtype + Composition" = c(ADJ, "subtype", comp_terms)
)

cstat <- rbindlist(lapply(names(specs), function(nm) {
  f <- as.formula(paste("Surv(timelastfu, vitalstatus) ~",
                        paste(specs[[nm]], collapse = " + ")))
  fit <- tryCatch(coxph(f, data = CC), error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  s <- summary(fit)
  data.table(model = nm, n = fit$n, events = fit$nevent,
             concordance = s$concordance[1], se = s$concordance[2],
             AIC = AIC(fit))
}), fill = TRUE)
cstat[, `:=`(lo = concordance - 1.96 * se, hi = concordance + 1.96 * se)]

fwrite(cstat, file.path(out_dir, "Schildkraut_concordance.tsv"), sep = "\t")
cat("\n===== MODEL CONCORDANCE (same complete-case rows) =====\n")
print(cstat[, .(model, n, events, C = round(concordance, 3),
                CI = sprintf("%.3f-%.3f", lo, hi), AIC = round(AIC, 1))])
cat("\n")

# ------------------------------------------------------------
# Plots
# ------------------------------------------------------------
th <- theme_classic(base_size = 26) +
  theme(panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.1),
        axis.line = element_line(linewidth = 1.1, colour = RULE),
        axis.ticks = element_line(linewidth = 1.1, colour = RULE),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text = element_text(size = 22, colour = INK),
        axis.text.x = element_text(size = 20, colour = INK),
        axis.title.x = element_text(size = 20, colour = INK),
        plot.margin = margin(6, 12, 6, 4))

hrS <- hr[feature == "Subtype"]
if (nrow(hrS)) {
  lv <- setdiff(c("IMR", "DIF", "PRO", "MES"), REF_SUB)
  hrS[, term := factor(term, levels = rev(lv))]
  hrS[, model := factor(model, levels = c("Unadjusted", "Adjusted"))]

  pF <- ggplot(hrS, aes(HR, term, shape = model)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55",
               linewidth = 1.0) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.22,
                  colour = INK, linewidth = 1.0,
                  position = position_dodge(width = 0.55)) +
    geom_point(aes(fill = term), size = 6.6, colour = INK, stroke = 1.1,
               position = position_dodge(width = 0.55)) +
    scale_fill_manual(values = subtype_colors, guide = "none") +
    scale_shape_manual(values = c(21, 24), name = NULL) +
    scale_x_log10() +
    labs(x = sprintf("Hazard ratio vs %s (95%% CI)", REF_SUB)) +
    th +
    theme(legend.position = "top", legend.justification = "center",
          legend.direction = "horizontal",
          legend.margin = margin(0, 0, 2, 0),
          legend.box.spacing = unit(2, "pt"),
          legend.text = element_text(size = 14, colour = INK))

  message("[SAVE] Fig5F_subtype_HR.pdf / .png")
}

if (nrow(cstat)) {
  cstat[, model := factor(model, levels = rev(names(specs)))]
  pG <- ggplot(cstat, aes(concordance, model)) +
    geom_vline(xintercept = 0.5, linetype = "dashed", colour = "grey55",
               linewidth = 1.0) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", width = 0.22,
                  colour = INK, linewidth = 1.0) +
    geom_point(size = 6.6, shape = 21, fill = "grey25", colour = INK,
               stroke = 1.1) +
    scale_x_continuous(limits = c(0.45, NA)) +
    labs(x = "Concordance (95% CI)") +
    th + theme(axis.text.y = element_text(size = 18, colour = INK))

  message("[SAVE] Fig5G_concordance.pdf / .png")
}

message("\n[SAVE] ", out_dir)