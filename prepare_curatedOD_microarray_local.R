#!/usr/bin/env Rscript
# ============================================================
# Prepare curatedOvarianData Microarray datasets for deconvolution
# ============================================================

suppressPackageStartupMessages({
  library(consensusOV)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(data.table)
  library(tidyverse)
})

# ---- Define datasets ----
datasets <- c(
  "GSE49997",
  "GSE26712",
  "TCGA_microarray"
)

in_dir  <- "/local/storage/Stephanie/CU/HGSC_subtype_deconvolution/Fig3_Snakemake/data_local/deconvolution_input"
out_dir <- "/local/storage/Stephanie/CU/HGSC_subtype_deconvolution/Fig3_Snakemake/data_local/consensusov_output"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Helper to load expression ----
load_expr <- function(dataset) {
  file <- file.path(in_dir, paste0("bulk_data_", dataset, ".tsv"))
  if (!file.exists(file))
    stop("Missing file: ", file)
  message("[LOAD] ", dataset, ": ", file)
  expr <- fread(file) |> as.data.frame()
  rownames(expr) <- expr$Gene
  expr <- expr[, -1, drop = FALSE]
  expr
}

# ---- Extract built-in ConsensusOV reference genes ----
data("trainingData", package = "consensusOV")
ref_genes <- rownames(trainingData)
message("[INFO] Loaded ConsensusOV training gene set (", length(ref_genes), " genes).")

# ---- Loop over datasets ----
for (ds in datasets) {
  message("\n[CONSENSUSOV] Running subtyping for ", ds)

  expr <- load_expr(ds)

  # Convert to log2 scale if needed
  if (max(expr, na.rm = TRUE) > 1000) {
    message("[INFO] Converting intensities to log2 scale.")
    expr <- log2(expr + 1)
  }

  # Filter to genes in ConsensusOV reference
  common_genes <- intersect(rownames(expr), ref_genes)
  message("[Filter] Retaining ", length(common_genes), " ConsensusOV genes.")
  expr <- expr[common_genes, , drop = FALSE]

  if (nrow(expr) < 500) {
    message("⚠️ Skipping ", ds, " — too few overlapping genes.")
    next
  }

  # Map SYMBOL → ENTREZID
  entrez_ids <- mapIds(
    org.Hs.eg.db,
    keys = rownames(expr),
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
  )
  keep <- !is.na(entrez_ids)
  expr <- expr[keep, , drop = FALSE]
  entrez_ids <- entrez_ids[keep]
  message("[INFO] Retained ", length(entrez_ids), " genes with Entrez IDs.")

  # ---- Run ConsensusOV classifier ----
  cst <- tryCatch({
    consensusOV::get.consensus.subtypes(as.matrix(expr), entrez_ids)
  }, error = function(e) {
    message("❌ ConsensusOV failed for ", ds, ": ", e$message)
    return(NULL)
  })
  if (is.null(cst)) next

  subtypes <- sub("_consensus$", "", as.vector(cst$consensusOV.subtypes))
  margins  <- consensusOV::margin(cst$rf.probs)
  out_df <- data.frame(
    sample  = colnames(expr),
    subtype = subtypes,
    margin  = margins,
    stringsAsFactors = FALSE
  )

  out_file <- file.path(out_dir, paste0("subtypes_", ds, ".csv"))
  fwrite(out_df, out_file, sep = ",", quote = FALSE, row.names = FALSE)
  message("[OK] Saved → ", out_file)
}

message("\n🎉 All ConsensusOV subtype calls completed successfully!")
