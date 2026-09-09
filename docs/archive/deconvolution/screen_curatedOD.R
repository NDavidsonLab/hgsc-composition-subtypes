## screen_curatedOD.R
##
## Screen every dataset in curatedOvarianData for:
##   (1) whether the expression values can be back-transformed to a count-like
##       scale for InstaPrism/BayesPrism (i.e. one-colour absolute intensities,
##       not two-colour log ratios and not gene-centred)
##   (2) how many high-grade serous samples it contains
##   (3) whether it carries the clinical fields needed for the Hippen-style
##       survival models (survival time, vital status, age, stage, debulking)
##
## NOTE: untested — I don't have Bioconductor available. Expect to fix a field
## name or two. The diagnostics in scale_flags() are the part that matters;
## everything else is bookkeeping.

library(curatedOvarianData)
library(Biobase)

## ---------------------------------------------------------------------------
## Scale diagnostics: the actual one-colour vs two-colour / centred test
## ---------------------------------------------------------------------------
## Intuition:
##   One-colour (Affymetrix, Illumina): log2 absolute intensity. Values are
##     essentially all positive, right-skewed, roughly 2-16. Gene medians are
##     spread out across that range because genes genuinely differ in abundance.
##   Two-colour (Agilent 2ch, spotted cDNA): log2(sample/reference) ratio.
##     Symmetric around 0, ~half the values negative.
##   Gene-centred (any platform, centred during curation): gene medians all
##     sit at ~0 by construction, even if the original data were one-colour.
##     For our purposes this is just as unusable as two-colour.
##
## The diagnostic that separates "centred" from "two-colour" is the SPREAD of
## per-gene medians. If gene medians are tightly stacked on zero, the data have
## been centred. If gene medians span a wide positive range, it's one-colour.

scale_flags <- function(ex) {
  ex <- ex[is.finite(rowSums(ex, na.rm = TRUE)), , drop = FALSE]
  vals <- as.numeric(ex)
  vals <- vals[is.finite(vals)]

  gene_med   <- apply(ex, 1, median, na.rm = TRUE)
  sample_med <- apply(ex, 2, median, na.rm = TRUE)

  list(
    n_genes          = nrow(ex),
    min_val          = round(min(vals), 2),
    max_val          = round(max(vals), 2),
    pct_negative     = round(100 * mean(vals < 0), 1),
    gene_med_mean    = round(mean(gene_med), 2),
    gene_med_sd      = round(sd(gene_med), 2),
    gene_med_iqr     = round(IQR(gene_med), 2),
    sample_med_mean  = round(mean(sample_med), 2),
    sample_med_sd    = round(sd(sample_med), 2)
  )
}

classify_scale <- function(f) {
  ## Deliberately conservative. Anything not clearly one-colour gets flagged
  ## for manual inspection rather than silently accepted.
  if (f$pct_negative > 30 && abs(f$gene_med_mean) < 1 && f$gene_med_iqr < 1.5) {
    "TWO-COLOUR or GENE-CENTRED - unusable"
  } else if (f$pct_negative > 30) {
    "CENTRED-LIKE - unusable"
  } else if (f$pct_negative < 5 && f$gene_med_iqr > 1.5) {
    "ONE-COLOUR log2 intensity - usable"
  } else {
    "AMBIGUOUS - inspect manually"
  }
}

## ---------------------------------------------------------------------------
## Clinical availability
## ---------------------------------------------------------------------------
## curatedOvarianData harmonises these field names across datasets, so the
## same names should work everywhere. Missing = column absent entirely.

clin_flags <- function(pd, keep) {
  pd <- pd[keep, , drop = FALSE]
  has <- function(col) col %in% colnames(pd)
  frac <- function(col) if (has(col)) round(mean(!is.na(pd[[col]])), 2) else NA_real_

  ## survival needs BOTH a time and a status; curatedOvarianData splits time
  ## across days_to_death (for deaths) and days_to_last_followup (for censored)
  surv_ok <- has("vital_status") &&
    (has("days_to_death") || has("days_to_last_followup"))

  n_events <- if (has("vital_status")) sum(pd$vital_status == "deceased", na.rm = TRUE) else NA_integer_

  list(
    n_hgsc         = nrow(pd),
    surv_available = surv_ok,
    n_events       = n_events,
    frac_age       = frac("age_at_initial_pathologic_diagnosis"),
    frac_stage     = frac("tumorstage"),
    frac_debulking = frac("debulking"),
    frac_grade     = frac("grade")
  )
}

## ---------------------------------------------------------------------------
## HGSC selection
## ---------------------------------------------------------------------------
## Matches the paper's stated criterion: serous histology, high grade, primary
## tumour. Loosened where a dataset lacks the annotation — recorded so you can
## see which datasets you'd be trusting rather than filtering.

select_hgsc <- function(pd) {
  keep <- rep(TRUE, nrow(pd))
  if ("histological_type" %in% colnames(pd)) {
    keep <- keep & (!is.na(pd$histological_type) & pd$histological_type == "ser")
  }
  if ("summarygrade" %in% colnames(pd)) {
    keep <- keep & (is.na(pd$summarygrade) | pd$summarygrade == "high")
  }
  if ("sample_type" %in% colnames(pd)) {
    keep <- keep & (is.na(pd$sample_type) | pd$sample_type == "tumor")
  }
  keep
}

## ---------------------------------------------------------------------------
## Main loop
## ---------------------------------------------------------------------------

eset_names <- data(package = "curatedOvarianData")$results[, "Item"]
message("Found ", length(eset_names), " datasets in curatedOvarianData")

rows <- list()

for (nm in eset_names) {
  res <- tryCatch({
    data(list = nm, package = "curatedOvarianData", envir = environment())
    eset <- get(nm, envir = environment())

    ex <- exprs(eset)
    pd <- pData(eset)

    ## platform metadata — curatedOvarianData stashes this in the MIAME
    ## @other slot; field names vary, so grab whatever is there
    other <- tryCatch(experimentData(eset)@other, error = function(e) list())
    plat <- paste(
      unlist(other[intersect(names(other),
                             c("platform_title", "platform_shorttitle",
                               "platform_technology", "channel_count"))]),
      collapse = " | "
    )
    if (!nzchar(plat)) plat <- annotation(eset)

    f    <- scale_flags(ex)
    keep <- select_hgsc(pd)
    cf   <- clin_flags(pd, keep)

    data.frame(
      dataset        = nm,
      platform       = substr(plat, 1, 60),
      n_total        = ncol(ex),
      n_hgsc         = cf$n_hgsc,
      scale_verdict  = classify_scale(f),
      min_val        = f$min_val,
      max_val        = f$max_val,
      pct_negative   = f$pct_negative,
      gene_med_mean  = f$gene_med_mean,
      gene_med_iqr   = f$gene_med_iqr,
      surv_available = cf$surv_available,
      n_events       = cf$n_events,
      frac_age       = cf$frac_age,
      frac_stage     = cf$frac_stage,
      frac_debulking = cf$frac_debulking,
      stringsAsFactors = FALSE
    )
  }, error = function(e) {
    data.frame(dataset = nm, platform = paste("ERROR:", conditionMessage(e)),
               n_total = NA, n_hgsc = NA, scale_verdict = NA, min_val = NA,
               max_val = NA, pct_negative = NA, gene_med_mean = NA,
               gene_med_iqr = NA, surv_available = NA, n_events = NA,
               frac_age = NA, frac_stage = NA, frac_debulking = NA,
               stringsAsFactors = FALSE)
  })
  rows[[nm]] <- res
  message("  ", nm, " -> ", res$scale_verdict[1])
}

screen <- do.call(rbind, rows)
rownames(screen) <- NULL

## ---------------------------------------------------------------------------
## Report
## ---------------------------------------------------------------------------

screen$candidate <- with(screen,
  grepl("usable", scale_verdict) &
  !grepl("unusable", scale_verdict) &
  surv_available %in% TRUE &
  n_hgsc >= 40
)

write.csv(screen, "curatedOD_screen.csv", row.names = FALSE)

cat("\n=== DECONVOLUTION-USABLE WITH SURVIVAL (n_hgsc >= 40) ===\n")
print(subset(screen, candidate,
             select = c(dataset, platform, n_hgsc, n_events,
                        frac_stage, frac_debulking)))

cat("\n=== AMBIGUOUS - inspect these by hand ===\n")
print(subset(screen, grepl("AMBIGUOUS", scale_verdict),
             select = c(dataset, platform, min_val, max_val,
                        pct_negative, gene_med_mean, gene_med_iqr)))

cat("\n=== EXCLUDED ON SCALE ===\n")
print(subset(screen, grepl("unusable", scale_verdict),
             select = c(dataset, platform, pct_negative, gene_med_iqr)))

## ---------------------------------------------------------------------------
## Visual confirmation for anything ambiguous
## ---------------------------------------------------------------------------
## Density of gene medians is the single most informative plot. One-colour data
## give a broad hump over positive values; centred or two-colour data give a
## narrow spike at zero. Run this on any dataset you're unsure about before
## committing to it.

plot_gene_medians <- function(nm) {
  data(list = nm, package = "curatedOvarianData", envir = environment())
  eset <- get(nm, envir = environment())
  gm <- apply(exprs(eset), 1, median, na.rm = TRUE)
  plot(density(gm, na.rm = TRUE), main = nm,
       xlab = "per-gene median expression")
  abline(v = 0, lty = 2, col = "red")
}

## e.g. plot_gene_medians("GSE32062.GPL6480_eset")