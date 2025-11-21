#!/usr/bin/env Rscript
# ============================================================
# Prepare single cell reference for BuDDi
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

# ---- Parse arguments ----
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

meta <- fread(dataset$meta_file)

# -------------------------------
# Downsample and harmonize labels
# -------------------------------
set.seed(dataset$seed)
if (!is.null(dataset$sample_n)) {
  kept_cells <- meta[sample(.N, min(.N, dataset$sample_n))]
} else {
  kept_cells <- meta
}

harmonize_labels <- function(df) {
  df$cellType <- dplyr::recode(df$cell_type_super,
    "B.super" = "B cells",
    "Endothelial.super" = "Endothelial cells",
    "Fibroblast.super" = "Fibroblasts",
    "Myeloid.super" = "Myeloid cells",
    "Ovarian.cancer.super" = "Epithelial cells",
    "T.super" = "T cells",
    .default = df$cell_type_super
  )
  df$cellTypeGranular <- ifelse(df$cellType != "Epithelial cells",
                                df$cellType, df$sample)
  df
}

harmonized_meta <- harmonize_labels(kept_cells)

# -------------------------------
# Load and normalize (linear CPM)
# -------------------------------
message("[INFO] Loading first chunk for reference (~100k cells)...")
parts <- list.files(dataset$chunks_dir, pattern = "^part_")
first_chunk <- sort(parts)[1]
chunk_dir <- file.path(dataset$chunks_dir, first_chunk)

raw <- DropletUtils::read10xCounts(chunk_dir)

# Handle either SCE or matrix
if (inherits(raw, "SingleCellExperiment")) {
  sce <- raw
} else if (inherits(raw, "dgCMatrix")) {
  message("[WARN] read10xCounts() returned a dgCMatrix; wrapping manually.")
  sce <- SingleCellExperiment(assays = list(counts = raw))
  colData(sce) <- DataFrame(Barcode = colnames(raw))
} else {
  stop("❌ Unexpected object type from read10xCounts(): ", class(raw))
}

sce <- addPerCellQC(sce)
sce <- sce[, sce$sum > 0]

# Ensure colnames (barcodes)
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

# Linear normalization (CPM, not log)
if (!"normalizeCounts" %in% methods(class = class(sce))) {
  message("[INFO] Manual CPM normalization (scater::normalizeCounts not found).")
  lib_sizes <- colSums(counts(sce))
  cpm_mat <- t(t(counts(sce)) / lib_sizes * 1e6)
  assay(sce, "cpm") <- cpm_mat
} else {
  message("[INFO] Performing scater::normalizeCounts with log = FALSE (linear CPM).")
  sce <- scater::normalizeCounts(sce, log = FALSE)
}

# Merge metadata
col_data <- as.data.frame(colData(sce))
col_data$Barcode <- colnames(sce)
meta_matched <- harmonized_meta[harmonized_meta$cell_id %in% col_data$Barcode, ]
col_data <- merge(col_data, meta_matched,
                  by.x = "Barcode", by.y = "cell_id",
                  all.x = TRUE, sort = FALSE)
colData(sce) <- DataFrame(col_data)
wanted_cols <- intersect(c("Sample", "Barcode", "cellType", "cellTypeGranular"),
                         colnames(colData(sce)))
colData(sce) <- colData(sce)[, wanted_cols, drop = FALSE]

# -------------------------------
# (1) Save raw Ensembl version
# -------------------------------
ensembl_outfile <- file.path(out_dir, paste0("single_cell_", dataset_name, "_ENSEMBL.rds"))
saveRDS(sce, ensembl_outfile)
message("[OK] Saved raw Ensembl version → ", ensembl_outfile)

# -------------------------------
# (2) Create HGNC-converted version
# -------------------------------
message("[INFO] Converting gene IDs from Ensembl → HGNC symbols...")
ensembl_ids <- rownames(sce)
ensembl_ids <- gsub("\\..*", "", ensembl_ids)

gene_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(ensembl_ids),
  keytype = "ENSEMBL",
  columns = "SYMBOL"
)
gene_map <- gene_map[!is.na(gene_map$SYMBOL), ]
gene_lookup <- setNames(gene_map$SYMBOL, gene_map$ENSEMBL)

# Keep only mapped genes
shared <- intersect(ensembl_ids, names(gene_lookup))
sce_hgnc <- sce[shared, ]
rownames(sce_hgnc) <- toupper(gene_lookup[rownames(sce_hgnc)])
sce_hgnc <- sce_hgnc[!duplicated(rownames(sce_hgnc)), ]

# Filter obvious noise genes
drop_genes <- grepl("^MT-", rownames(sce_hgnc)) |
              grepl("^RPS", rownames(sce_hgnc)) |
              grepl("^RPL", rownames(sce_hgnc)) |
              rownames(sce_hgnc) %in% c("MALAT1", "NEAT1")
sce_hgnc <- sce_hgnc[!drop_genes, ]
message("[Filter] Dropped ", sum(drop_genes), " noisy genes (MT/RP/MALAT1/NEAT1).")

message("[INFO] Example converted gene names:")
print(head(rownames(sce_hgnc), 10))

# Save HGNC version
hgnc_outfile <- file.path(out_dir, paste0("single_cell_", dataset_name, ".rds"))
saveRDS(sce_hgnc, hgnc_outfile)
message("[OK] Saved HGNC-converted version → ", hgnc_outfile)
