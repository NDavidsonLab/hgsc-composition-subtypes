#!/usr/bin/env Rscript
# ============================================================
# ConsensusOV subtype classifier (simplified, robust version)
# Always returns 4 subtype probabilities
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(consensusOV)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

# ---- Args ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2)
  stop("Usage: Rscript consensusOV_bulk.R <bulk_data.tsv> <output_file>")

bulk_file <- args[1]
out_file  <- args[2]

message("[INFO] Running ConsensusOV for: ", bulk_file)

# ---- Load bulk expression ----
bulk <- fread(bulk_file, colClasses = c(Gene = "character")) |> as.data.frame()
rownames(bulk) <- bulk$Gene
bulk$Gene <- NULL

# Convert to numeric and log2 if necessary
bulk[] <- lapply(bulk, function(x) as.numeric(as.character(x)))
if (max(bulk, na.rm = TRUE) > 1000) {
  message("[INFO] Applying log2(x + 1) normalization.")
  bulk <- log2(bulk + 1)
}

# ---- Map HGNC → Entrez IDs ----
entrez_ids <- mapIds(
  org.Hs.eg.db,
  keys = rownames(bulk),
  column = "ENTREZID",
  keytype = "SYMBOL",
  multiVals = "first"
)

keep <- !is.na(entrez_ids)
bulk <- bulk[keep, , drop = FALSE]
entrez_ids <- entrez_ids[keep]
message("[INFO] Retained ", length(entrez_ids), " genes with Entrez IDs.")

# ---- Run ConsensusOV ----
cst <- tryCatch({
  consensusOV::get.consensus.subtypes(as.matrix(bulk), entrez_ids)
}, error = function(e) NULL)

# ---- If missing rf.probs, rebuild manually ----
if (is.null(cst) || is.null(cst$rf.probs)) {
  message("[WARN] No rf.probs returned; rebuilding pairwise matrix manually.")
  pw <- consensusOV:::make.pairwise(as.matrix(bulk), entrez_ids)
  pw <- pw[, colSums(is.na(pw)) == 0, drop = FALSE]
  rf.model <- consensusOV:::load.rf.model()
  preds <- predict(rf.model, newdata = pw, type = "prob")
  subtypes <- colnames(preds)[max.col(preds, ties.method = "first")]
  cst <- list(rf.probs = preds, consensusOV.subtypes = subtypes)
}

# ---- Prepare output ----
probs <- cst$rf.probs
cols_expected <- c("IMR_consensus","DIF_consensus","PRO_consensus","MES_consensus")

# Ensure expected columns exist
for (col in cols_expected) {
  if (!col %in% colnames(probs)) probs[, col] <- NA
}

subtype_df <- data.frame(
  sample         = rownames(probs),
  subtype        = sub("_consensus$", "", as.vector(cst$consensusOV.subtypes)),
  Immunoreactive = probs[, "IMR_consensus"],
  Differentiated = probs[, "DIF_consensus"],
  Proliferative  = probs[, "PRO_consensus"],
  Mesenchymal    = probs[, "MES_consensus"]
)

# ---- Save ----
outdir <- dirname(out_file)
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)
fwrite(subtype_df, out_file)
message("[OK] Saved subtype probabilities → ", out_file)
