#!/usr/bin/env Rscript
# ============================================================
# Generate master gene list from single-cell reference
# ============================================================

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(data.table)
  library(yaml)
})

# ---- Arguments ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1)
  stop("Usage: Rscript make_master_gene_list.R <config.yml>")

config_file <- args[1]
params <- read_yaml(config_file)

local_data_path <- params$local_data_path

master_gene_file <- file.path(local_data_path, "master_gene_list.tsv")
sc_ref_path <- file.path(local_data_path, "deconvolution_input", "single_cell_GSE180661.rds")

if (!file.exists(sc_ref_path))
  stop("❌ single_cell_GSE180661.rds not found at: ", sc_ref_path)

message("🧬 Loading single-cell reference from: ", sc_ref_path)
sce <- readRDS(sc_ref_path)
rd <- as.data.frame(rowData(sce))

# ---- Choose best available gene identifier ----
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

# ---- Clean & save ----
genes_sc <- unique(toupper(genes_sc))
genes_sc <- genes_sc[!is.na(genes_sc) & genes_sc != ""]
df <- data.frame(sc_name = genes_sc, bulk_name = genes_sc, stringsAsFactors = FALSE)
fwrite(df, master_gene_file)

message("✅ Saved master_gene_list.tsv with ", nrow(df), " genes → ", master_gene_file)
