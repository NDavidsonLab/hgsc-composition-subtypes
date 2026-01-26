#!/usr/bin/env Rscript
# ============================================================
# Prepare single-cell reference for HGSC deconvolution pipeline
#
# Purpose:
#   Standardize a single-cell dataset (e.g., GSE180661) into a
#   SingleCellExperiment (SCE) reference suitable for downstream
#   bulk deconvolution and cross-dataset harmonization.
#
# Inputs (from config.yml under datasets[[<dataset_name>]]):
#   - chunks_dir : directory containing 10x MTX chunks (part_*/); large matrices
#                 are split into fixed-size chunks for manageable I/O
#   - meta_file  : per-cell metadata table (must include cell_id)
#   - sample_n   : optional downsampling target (cells) applied after chunking
#                 to reduce memory/runtime (set to chunk_size to use a full chunk)
#   - seed       : RNG seed for downsampling
#
# Processing:
#   - Read a 10x chunk (chunking is the primary strategy for large inputs)
#   - (Optional) downsample cells within the loaded chunk for computational efficiency
#   - Read a 10x chunk and construct an SCE (counts)
#   - Basic QC: drop empty barcodes (sum == 0)
#   - Linear normalization to CPM (not log)
#   - Merge harmonized metadata into colData
#   - Export two references:
#       (1) ENSEMBL-indexed SCE (raw identifiers)
#       (2) HGNC SYMBOL-indexed SCE (gene symbols; deduplicated;
#           drops obvious noise genes: MT-/RPS/RPL/MALAT1/NEAT1)
#
# Outputs (written to local_data_path/deconvolution_input):
#   - single_cell_<dataset_name>_ENSEMBL.rds
#   - single_cell_<dataset_name>.rds
# ============================================================

suppressPackageStartupMessages({
  library(DropletUtils)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(Matrix)
  library(data.table)
  library(scater)
  library(dplyr)
  library(yaml)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ------------------------------------------------------------
# Parse arguments + config
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)

config <- read_yaml(args[1])
dataset_name <- args[2]
dataset <- config$datasets[[dataset_name]]
stopifnot(!is.null(dataset))

message("[INFO] Preparing single-cell dataset: ", dataset_name)

local_data_path <- config$local_data_path
out_dir <- file.path(local_data_path, "deconvolution_input")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------
# Load metadata and (optionally) downsample cells
# ------------------------------------------------------------
meta <- fread(dataset$meta_file)

set.seed(dataset$seed %||% 1)
if (!is.null(dataset$sample_n)) {
  kept_cells <- meta[sample(.N, min(.N, dataset$sample_n))]
  message("[INFO] Downsampling metadata to ", nrow(kept_cells), " cells (seed=", dataset$seed %||% 1, ")")
} else {
  kept_cells <- meta
  message("[INFO] Using all metadata cells: ", nrow(kept_cells))
}

# ------------------------------------------------------------
# Harmonize cell type labels for downstream analyses
# ------------------------------------------------------------
harmonize_labels <- function(df) {
  # Expected input column from your metadata export:
  #   cell_type_super (e.g., "T.super", "Fibroblast.super", etc.)
  df$cellType <- dplyr::recode(df$cell_type_super,
    "B.super"               = "B cells",
    "Endothelial.super"     = "Endothelial cells",
    "Fibroblast.super"      = "Fibroblasts",
    "Myeloid.super"         = "Myeloid cells",
    "Ovarian.cancer.super"  = "Epithelial cells",
    "T.super"               = "T cells",
    .default = df$cell_type_super
  )

  # For non-epithelial types, keep broad label.
  # For epithelial, optionally carry sample information for finer resolution.
  df$cellTypeGranular <- ifelse(df$cellType != "Epithelial cells", df$cellType, df$sample)
  df
}

harmonized_meta <- harmonize_labels(kept_cells)

# ------------------------------------------------------------
# Load counts from chunked 10x MTX
#   Note: current workflow uses the first chunk for a lightweight reference.
# ------------------------------------------------------------
message("[INFO] Loading first chunk for reference (~first part_* directory)...")

parts <- list.files(dataset$chunks_dir, pattern = "^part_")
if (length(parts) == 0) stop("❌ No part_* directories found in: ", dataset$chunks_dir)

first_chunk <- sort(parts)[1]
chunk_dir <- file.path(dataset$chunks_dir, first_chunk)
message("[LOAD] Using chunk: ", chunk_dir)

raw <- DropletUtils::read10xCounts(chunk_dir)

# read10xCounts can return either an SCE or a sparse matrix depending on inputs
if (inherits(raw, "SingleCellExperiment")) {
  sce <- raw
} else if (inherits(raw, "dgCMatrix")) {
  message("[WARN] read10xCounts() returned a dgCMatrix; wrapping as SCE.")
  sce <- SingleCellExperiment(assays = list(counts = raw))
  colData(sce) <- DataFrame(Barcode = colnames(raw))
} else {
  stop("❌ Unexpected object type from read10xCounts(): ", paste(class(raw), collapse = "/"))
}

# ------------------------------------------------------------
# Basic per-cell QC: drop empty barcodes
# ------------------------------------------------------------
sce <- addPerCellQC(sce)
sce <- sce[, sce$sum > 0]
message("[QC] Retained ", ncol(sce), " cells with non-zero counts.")

# Ensure colnames(sce) are barcodes (needed to merge metadata)
if (is.null(colnames(sce)) || any(colnames(sce) == "")) {
  message("[INFO] Assigning barcodes to colnames(sce)")
  if ("Barcode" %in% colnames(colData(sce))) {
    colnames(sce) <- colData(sce)$Barcode
  } else if ("cell_id" %in% colnames(colData(sce))) {
    colnames(sce) <- colData(sce)$cell_id
  } else {
    colnames(sce) <- paste0("Cell_", seq_len(ncol(sce)))
  }
}

# ------------------------------------------------------------
# Linear normalization (CPM; NOT log-transformed)
# ------------------------------------------------------------
message("[INFO] Performing CPM normalization (linear, not log).")
lib_sizes <- colSums(counts(sce))
lib_sizes[lib_sizes == 0] <- 1
cpm_mat <- t(t(counts(sce)) / lib_sizes * 1e6)
assay(sce, "cpm") <- cpm_mat

# ------------------------------------------------------------
# Merge harmonized per-cell metadata into colData
#   Expected metadata key: cell_id matching barcode
# ------------------------------------------------------------
col_data <- as.data.frame(colData(sce))
col_data$Barcode <- colnames(sce)

if (!"cell_id" %in% colnames(harmonized_meta)) {
  stop("❌ Metadata table must include a 'cell_id' column to match barcodes.")
}

meta_matched <- harmonized_meta[harmonized_meta$cell_id %in% col_data$Barcode, ]

col_data <- merge(
  col_data, meta_matched,
  by.x = "Barcode", by.y = "cell_id",
  all.x = TRUE, sort = FALSE
)

colData(sce) <- DataFrame(col_data)

# Keep a small, stable set of columns for downstream steps
wanted_cols <- intersect(
  c("sample", "Sample", "Barcode", "cellType", "cellTypeGranular"),
  colnames(colData(sce))
)
colData(sce) <- colData(sce)[, wanted_cols, drop = FALSE]

message("[META] colData columns retained: ", paste(colnames(colData(sce)), collapse = ", "))

# ------------------------------------------------------------
# (1) Save raw ENSEMBL-indexed reference
# ------------------------------------------------------------
ensembl_outfile <- file.path(out_dir, paste0("single_cell_", dataset_name, "_ENSEMBL.rds"))
saveRDS(sce, ensembl_outfile)
message("[OK] Saved raw ENSEMBL version → ", ensembl_outfile)

# ------------------------------------------------------------
# (2) Convert Ensembl IDs -> HGNC symbols and save SYMBOL version
# ------------------------------------------------------------
message("[INFO] Converting gene IDs from Ensembl → HGNC symbols...")

ensembl_ids <- rownames(sce)
ensembl_ids_stripped <- gsub("\\..*", "", ensembl_ids)  # drop version suffix if present

gene_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(ensembl_ids_stripped),
  keytype = "ENSEMBL",
  columns = "SYMBOL"
)
gene_map <- gene_map[!is.na(gene_map$SYMBOL), ]
gene_lookup <- setNames(gene_map$SYMBOL, gene_map$ENSEMBL)

# Keep only genes with a valid mapping
shared <- intersect(ensembl_ids_stripped, names(gene_lookup))
sce_hgnc <- sce[shared, ]

# Update rownames to SYMBOL (uppercase for cross-platform matching)
rownames(sce_hgnc) <- toupper(gene_lookup[gsub("\\..*", "", rownames(sce_hgnc))])

# Remove duplicated symbols (keep first occurrence)
sce_hgnc <- sce_hgnc[!duplicated(rownames(sce_hgnc)), ]

# Drop obvious noise genes (optional but useful for bulk matching and plotting)
drop_genes <- grepl("^MT-", rownames(sce_hgnc)) |
              grepl("^RPS", rownames(sce_hgnc)) |
              grepl("^RPL", rownames(sce_hgnc)) |
              rownames(sce_hgnc) %in% c("MALAT1", "NEAT1")

sce_hgnc <- sce_hgnc[!drop_genes, ]
message("[Filter] Dropped ", sum(drop_genes), " noisy genes (MT/RP/MALAT1/NEAT1).")

message("[INFO] Example converted gene names:")
print(head(rownames(sce_hgnc), 10))

# Save HGNC SYMBOL reference (this is the default used downstream)
hgnc_outfile <- file.path(out_dir, paste0("single_cell_", dataset_name, ".rds"))
saveRDS(sce_hgnc, hgnc_outfile)
message("[OK] Saved HGNC SYMBOL version → ", hgnc_outfile)
