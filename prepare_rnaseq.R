#!/usr/bin/env Rscript
# ============================================================
# Prepare curatedOvarianData RNA-seq dataset for deconvolution
# ============================================================

suppressPackageStartupMessages({
  library(Biobase)
  library(data.table)
  library(dplyr)
  library(tibble)
  library(yaml)
  library(curatedOvarianData)
})

# ---- Parse arguments ----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2)
  stop("Usage: Rscript prepare_curatedOD_rnaseq.R <config.yml> <dataset_name>")

config_file  <- args[1]
dataset_name <- args[2]

params <- read_yaml(config_file)
data_path       <- params$data_path
local_data_path <- params$local_data_path
out_dir         <- file.path(local_data_path, "deconvolution_input")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

master_gene_file <- file.path(local_data_path, "master_gene_list.tsv")
if (!file.exists(master_gene_file))
  stop("❌ Missing master_gene_list.tsv — run make_master_gene_list.R first.")

# ============================================================
# STEP 1: Load curatedOD RNA-seq data
# ============================================================
rna_rds_path <- file.path(data_path, "0_data/sce_objects", paste0(dataset_name, "_eset.rds"))
if (file.exists(rna_rds_path)) {
  message("Loading local RDS: ", rna_rds_path)
  eset <- readRDS(rna_rds_path)
} else {
  message("Loading from curatedOvarianData package: ", dataset_name)
  data(list = dataset_name, package = "curatedOvarianData", envir = environment())
  eset <- get(dataset_name)
}

expr <- Biobase::exprs(eset)
meta <- Biobase::pData(eset)
message("✅ Loaded ", nrow(expr), " genes × ", ncol(expr), " samples.")

# ============================================================
# STEP 2: Clean gene names
# ============================================================
gene_names <- rownames(expr)
valid <- !is.na(gene_names) & gene_names != "?"
expr <- expr[valid, , drop = FALSE]
rownames(expr) <- toupper(rownames(expr))
expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
message("✅ Retained ", nrow(expr), " valid genes after cleanup.")

# ============================================================
# STEP 3: Harmonize with master gene list
# ============================================================
master_gene_list <- fread(master_gene_file)
ref_genes <- unique(toupper(master_gene_list$bulk_name))
common_genes <- intersect(rownames(expr), ref_genes)
expr <- expr[common_genes, , drop = FALSE]
message("✅ Retained ", nrow(expr), " overlapping genes.")

if (nrow(expr) == 0)
  stop("❌ No overlapping genes found — check gene symbols!")

# ============================================================
# STEP 4: Detect & convert from log2 scale if needed
# ============================================================
if (max(expr, na.rm = TRUE) < 25) {
  message("[Transform] Detected log2-scaled data — converting to linear scale (2^x - 1).")
  expr <- 2^expr - 1
}
expr[!is.finite(expr)] <- 0
expr[expr < 0] <- 0

# ============================================================
# STEP 5: Save harmonized outputs
# ============================================================
expr_out <- cbind(Gene = rownames(expr), as.data.frame(expr))
out_expr <- file.path(out_dir, paste0("expression_", dataset_name, ".tsv"))

meta_out <- meta[, intersect(
  c("sample_type", "Subtype_mRNA", "vital_status", "days_to_death"),
  colnames(meta)
), drop = FALSE]
out_meta <- file.path(out_dir, paste0("expression_meta_", dataset_name, ".tsv"))

fwrite(expr_out, out_expr, sep = "\t", quote = FALSE, row.names = FALSE)
fwrite(meta_out, out_meta, sep = "\t", quote = FALSE, row.names = FALSE)

saveRDS(eset, file.path(out_dir, paste0(dataset_name, "_eset_cleaned.rds")))
message("[✅] Saved expression → ", out_expr)
message("[✅] Saved metadata  → ", out_meta)
message("[✅] Saved cleaned RDS → ", dataset_name, "_eset_cleaned.rds")
