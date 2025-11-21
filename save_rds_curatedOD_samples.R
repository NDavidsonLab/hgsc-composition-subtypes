#!/usr/bin/env Rscript
# ============================================================
# Download and save curatedOvarianData ExpressionSets locally
# Ensures each dataset is saved as a single ExpressionSet/SummarizedExperiment
# (no list wrappers)
# ============================================================

suppressPackageStartupMessages({
  library(curatedOvarianData)
  library(Biobase)
  library(SummarizedExperiment)
})

# ---- Define datasets ----
datasets <- c(
  "GSE26712_eset",
  "GSE49997_eset",
  "TCGA_eset",
  "TCGA.RNASeqV2_eset"
)

out_dir <- "/CU/HGSC_subtype_deconvolution/Fig3_Snakemake/0_data/sce_objects"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Helper to unwrap list layers ----
unwrap_once <- function(x) {
  if (is.list(x) && length(x) == 1) x[[1]] else x
}

# ---- Download, unwrap, and save ----
for (ds in datasets) {
  message("Loading ", ds, " ...")
  data(list = ds, package = "curatedOvarianData", envir = environment())
  obj <- get(ds)

  # unwrap one or two levels if needed
  depth <- 0
  while (is.list(obj) && length(obj) == 1 && depth < 3) {
    nm <- names(obj)
    message("[Fix] Unwrapping level ", depth + 1, " (names: ", paste(nm, collapse = ", "), ")")
    obj <- obj[[1]]
    depth <- depth + 1
  }

  # if it's a list of ExpressionSets, merge or pick first
  if (is.list(obj) && any(vapply(obj, function(x) inherits(x, "ExpressionSet") || inherits(x, "SummarizedExperiment"), logical(1)))) {
    message("[WARN] ", ds, " contains multiple platform objects; keeping first.")
    obj <- obj[[1]]
  }

  out_file <- file.path(out_dir, paste0(gsub("_eset$", "", ds), ".rds"))
  saveRDS(obj, file = out_file)
  message("✅ Saved clean object → ", out_file)
}

message("🎉 All curatedOvarianData ExpressionSets saved locally (cleaned)!")
