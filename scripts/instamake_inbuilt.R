#!/usr/bin/env Rscript
# ============================================================
# Run InstaPrism deconvolution using built-in Ovarian Reference Φ
#
# Purpose:
#   Execute InstaPrism deconvolution on a single bulk expression
#   matrix using the inbuilt ovarian reference Φ ("OV"), then
#   export cell-type proportion estimates and inferred expression
#   outputs in a Snakemake-friendly format.
#
# Inputs (command-line options):
#   --bulkmatrix   : bulk expression TSV (first column 'Gene',
#                    remaining columns = samples)
#   --meta_insta   : output metadata CSV (sample × cell_type mapping)
#   --counts_insta : output counts CSV (flattened inferred expression)
#   --prop_df      : output proportion CSV (theta; cell-type fractions)
#   --h5ad_out     : optional output H5AD file (BuDDI compatibility)
#
# Outputs:
#   - meta_insta   : CSV with columns (sample, cell_type)
#   - counts_insta : CSV containing flattened Z-array outputs
#   - prop_df      : CSV of estimated cell-type fractions per tumor
#   - h5ad_out     : optional H5AD export of the bulk matrix
#
# Notes:
#   - Uses InstaPrism_reference("OV") to load the built-in Φ
#   - Output structure matches the original instamake.R workflow
# ============================================================

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(InstaPrism)
  library(Matrix)
  library(zellkonverter)
  library(SingleCellExperiment)
  library(dplyr)
  library(purrr)
  library(tidyr)  
  library(tibble)
})

# ------------------------------------------------------------
# Parse command-line arguments
# ------------------------------------------------------------
option_list <- list(
  make_option("--bulkmatrix",   type="character", help="Bulk expression .tsv (Gene column + samples)"),
  make_option("--meta_insta",   type="character", help="Output: metadata CSV"),
  make_option("--counts_insta", type="character", help="Output: counts CSV"),
  make_option("--prop_df",      type="character", help="Output: proportion CSV"),
  make_option("--h5ad_out",     type="character", help="Output: H5AD file")
)

opt <- parse_args(OptionParser(option_list=option_list))
if (is.null(opt$bulkmatrix))
  stop("❌ Missing --bulkmatrix")

bulk_file    <- opt$bulkmatrix
meta_file    <- opt$meta_insta
counts_file  <- opt$counts_insta
prop_file    <- opt$prop_df
h5ad_file    <- opt$h5ad_out

message("[Args] Parsed successfully:")
print(opt)

# ------------------------------------------------------------
# Load built-in reference Φ
# ------------------------------------------------------------
message("[InstaPrism] Loading inbuilt ovarian reference Φ...")
OV_ref <- InstaPrism_reference("OV")  # loads inbuilt reference Φ
reference_filtered <- OV_ref
message("[OK] Reference loaded with ", nrow(reference_filtered@phi.cs), " genes.")

# ------------------------------------------------------------
# Load bulk expression matrix
# ------------------------------------------------------------
message("[Load] Reading bulk matrix: ", bulk_file)
bulk <- fread(bulk_file)
genes <- bulk$Gene
bulk$Gene <- NULL
bulk <- as.matrix(bulk)
rownames(bulk) <- genes

# ------------------------------------------------------------
# Intersect gene sets (bulk ∩ reference)
# ------------------------------------------------------------
genes_ref  <- rownames(reference_filtered@phi.cs)
genes_bulk <- rownames(bulk)
genes_use  <- intersect(genes_ref, genes_bulk)

message(sprintf("[Filter] Found %d shared genes (%.1f%% of Φ)",
                length(genes_use), 100 * length(genes_use)/length(genes_ref)))

bulk <- bulk[genes_use, , drop = FALSE]
reference_filtered@phi.cs <- reference_filtered@phi.cs[genes_use, , drop = FALSE]

# ------------------------------------------------------------
# Run InstaPrism deconvolution
# ------------------------------------------------------------
message("[InstaPrism] Running deconvolution...")
model <- InstaPrism(
  bulk_Expr = bulk,
  refPhi_cs = reference_filtered
)

# ------------------------------------------------------------
# Extract results
# ------------------------------------------------------------
message("[Extract] Cell-type proportions...")
estimated_frac <- t(model@`Post.ini.ct`@theta)

message("[Extract] Inferred expression array (Z)...")
Z <- get_Z_array(model)

# ------------------------------------------------------------
# Flatten Z array to 2D for downstream usage
# ------------------------------------------------------------
counts_matrix <- map(1:dim(Z)[3], \(x) cbind(Z[,,x])) |>
  set_names(nm = dimnames(Z)[[3]])
counts <- counts_matrix |> map(as.data.frame)

df_meta <- counts |>
  map2(names(counts),
       \(x,y) x |> mutate(cell_type = y) |> rownames_to_column("sample")) |>
  bind_rows() |>
  select(sample, cell_type)

counts_matrix2D <- counts |>
  map2(names(counts),
       \(x,y) x |> mutate(cell_type = y) |> rownames_to_column("sample")) |>
  bind_rows() |>
  mutate(combined = paste(sample, cell_type, sep="_")) |>
  select(sample, cell_type, combined, everything())

# ------------------------------------------------------------
# Save outputs (same paths & naming as original pipeline)
# ------------------------------------------------------------
message("[Save] Writing outputs to CSV...")

dir.create(dirname(prop_file), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(meta_file), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(counts_file), recursive = TRUE, showWarnings = FALSE)

write.csv(df_meta, meta_file, row.names = FALSE)
write.csv(counts_matrix2D, counts_file, row.names = FALSE)
write.csv(estimated_frac, prop_file, row.names = TRUE)

message("[OK] Exported results:")
message("  - Proportions → ", prop_file)
message("  - Metadata     → ", meta_file)
message("  - Counts       → ", counts_file)

# ------------------------------------------------------------
# Optional H5AD export (BuDDI compatibility)
# ------------------------------------------------------------
if (!is.null(h5ad_file) && h5ad_file != "") {
  message("[Save] Preparing H5AD output...")
  sce <- SingleCellExperiment(assays = list(counts = as.matrix(bulk)))
  colData(sce)$sample <- colnames(bulk)
  zellkonverter::writeH5AD(sce, h5ad_file)
  message("[OK] Wrote H5AD output → ", h5ad_file)
} else {
  message("[Skip] No H5AD output path specified.")
}

message("[Done] InstaPrism (built-in OV Φ) completed ✔️")
