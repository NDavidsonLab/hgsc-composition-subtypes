#!/usr/bin/env Rscript
# ============================================================
# Merge ConsensusOV subtypes with InstaPrism proportions
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1)
  stop("Usage: Rscript merge_consensus_instaprism.R <dataset_name>")

dataset <- args[1]
base_dir <- "/CU/HGSC_subtype_deconvolution/Fig3_Snakemake/data_local"

# Updated path to new InstaPrism (inbuilt reference) outputs
prop_file <- file.path(base_dir, "deconvolution_output", "instaprism_inbuilt", paste0(dataset, "_prop.csv"))

# ConsensusOV subtype file stays the same
subtype_file <- file.path(base_dir, "consensusov_output", paste0("subtypes_", dataset, ".csv"))

# Output directory for merged file
out_file <- file.path(base_dir, "deconvolution_output", "merged", paste0("merged_", dataset, ".csv"))


# ---- Load InstaPrism proportions ----
prop <- fread(prop_file, header = TRUE)
if (!"sample" %in% colnames(prop)) {
  # If the first column was unnamed (""), move it to "sample"
  first_col <- colnames(prop)[1]
  if (first_col == "" || is.na(first_col)) {
    colnames(prop)[1] <- "sample"
  } else if (first_col == "V1") {
    colnames(prop)[1] <- "sample"
  } else if (!"sample" %in% colnames(prop)) {
    prop <- tibble::rownames_to_column(prop, "sample")
  }
}

prop$sample <- as.character(prop$sample)

# ---- Load ConsensusOV subtypes ----
subs <- fread(subtype_file) |> as.data.frame()
subs$sample <- as.character(subs$sample)

# ---- Merge ----
merged <- inner_join(prop, subs, by = "sample")


# ---- Merge ----
merged <- inner_join(prop, subs, by = "sample")

# ---- Save ----
if (!dir.exists(dirname(out_file))) dir.create(dirname(out_file), recursive = TRUE)
fwrite(merged, out_file)
message("✅ Saved merged file → ", out_file)
