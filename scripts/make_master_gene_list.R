#!/usr/bin/env Rscript
# ============================================================
# Generate master gene list from single-cell reference
#
# Purpose:
#   Create a unified gene identifier mapping used to align
#   bulk RNA-seq / microarray datasets to the single-cell
#   reference for deconvolution and downstream analyses.
#
# Strategy:
#   - Load the prepared SingleCellExperiment reference (GSE180661 part 1)
#   - Extract the best available gene identifier
#     (Symbol > ENSEMBL > rownames)
#   - Standardize gene names (uppercase, unique)
#   - Write a two-column mapping table used by downstream tools
#
# Output:
#   local_data_path/master_gene_list.tsv
#     columns: sc_name | bulk_name
# ============================================================

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(data.table)
  library(yaml)
})

# ------------------------------------------------------------
# Parse arguments 
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1)
  stop("Usage: Rscript make_master_gene_list.R <config.yml>")

config_file <- args[1]
params <- read_yaml(config_file)

local_data_path <- params$local_data_path

# ------------------------------------------------------------
# Define input/output paths 
# ------------------------------------------------------------
master_gene_file <- file.path(local_data_path, "master_gene_list.tsv")
sc_ref_path <- file.path(local_data_path, "deconvolution_input", "single_cell_GSE180661.rds")

if (!file.exists(sc_ref_path))
  stop("❌ single_cell_GSE180661.rds not found at: ", sc_ref_path)

# ------------------------------------------------------------
# Load single-cell reference 
# ------------------------------------------------------------
message("Loading single-cell reference from: ", sc_ref_path)
sce <- readRDS(sc_ref_path)
rd <- as.data.frame(rowData(sce))

# ------------------------------------------------------------
# Choose best available gene identifier
#   Priority: (1) HGNC symbols, 
# 	      (2) Ensemble IDs, 
# 	      (3) rownames (SCE)
# ------------------------------------------------------------
if ("Symbol" %in% colnames(rd) && any(!is.na(rd$Symbol))) {
  genes_sc <- rd$Symbol
  message("   Using HGNC symbols from rowData(sce)$Symbol")
} else if ("ENSEMBL" %in% colnames(rd)) {
  genes_sc <- rd$ENSEMBL
  message("   Using Ensembl IDs from rowData(sce)$ENSEMBL")
} else if (!is.null(rownames(sce))) {
  genes_sc <- rownames(sce)
  message("   Using rownames(sce) as gene IDs")
} else {
  stop("❌ No usable gene identifiers found in single-cell reference.")
}

# ------------------------------------------------------------
# Clean gene list 
# ------------------------------------------------------------
# Uppercase for consistency across platforms, drop NA/empty entries, ensure uniqueness
genes_sc <- unique(toupper(genes_sc))
genes_sc <- genes_sc[!is.na(genes_sc) & genes_sc != ""]

# ------------------------------------------------------------
# Construct master mapping table
#   sc_name = gene ID used in single-cell reference
#   bulk_name = expected gene ID in bulk datasets
# ------------------------------------------------------------

# identify mapping by default (can be extended later if needed)
df <- data.frame(sc_name = genes_sc, bulk_name = genes_sc, stringsAsFactors = FALSE)

# ------------------------------------------------------------
# Write output 
# ------------------------------------------------------------
fwrite(df, master_gene_file)

message("Saved master_gene_list.tsv with ", nrow(df), " genes → ", master_gene_file)
