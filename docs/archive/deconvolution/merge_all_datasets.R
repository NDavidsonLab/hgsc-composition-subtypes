#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tools)
})

# ---- File paths ----
base_dir <- "/CU/HGSC_subtype_deconvolution/Fig3_Snakemake"
merged_dir <- file.path(base_dir, "data_local/merged")
output_file <- file.path(merged_dir, "merged_all.csv")

# ---- Find per-dataset merged files ----
merged_files <- list.files(
  merged_dir,
  pattern = "^merged_.*\\.csv$",
  full.names = TRUE
)

if (length(merged_files) == 0) {
  stop("❌ No merged_*.csv files found in: ", merged_dir)
}

message("🧩 Found ", length(merged_files), " merged files to combine.")

# ---- Load and combine ----
merged_list <- lapply(merged_files, function(f) {
  df <- fread(f)
  dataset_name <- gsub("^merged_|\\.csv$", "", basename(f))
  df$dataset <- dataset_name
  return(df)
})

merged_all <- bind_rows(merged_list)

# ---- Save combined file ----
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
fwrite(merged_all, output_file)

message("✅ Saved combined merged_all.csv to: ", output_file)
