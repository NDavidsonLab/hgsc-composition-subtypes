#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(yaml)
  library(data.table)
  library(dplyr)
  library(stringr)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript scripts/make_merged_ALL.R <config.yml>")

cfg <- yaml::read_yaml(args[1])
local_data_path <- cfg$local_data_path
if (is.null(local_data_path)) stop("config.yml missing: local_data_path")

merged_dir <- file.path(local_data_path, "merged")
out_file   <- file.path(merged_dir, "merged_ALL.csv")

files <- list.files(merged_dir, pattern = "^merged_.*\\.csv$", full.names = TRUE)
files <- files[!grepl("merged_ALL\\.csv$", files)]
if (length(files) == 0) stop("No merged_*.csv found in: ", merged_dir)

read_one <- function(f) {
  dataset <- basename(f) |>
    str_replace("^merged_", "") |>
    str_replace("\\.csv$", "")

  df <- data.table::fread(f)

  # require sample column
  if (!"sample" %in% names(df)) stop("No 'sample' column in: ", f)

  df <- as.data.frame(df)

  # prefix sample with dataset to avoid collisions across cohorts
  df <- df |>
    mutate(
      dataset = dataset,
      sample  = as.character(sample),
      sample_global = paste0(dataset, "::", sample)
    )

  df
}

all <- dplyr::bind_rows(lapply(sort(files), read_one))

# move key columns to front
key_first <- c("dataset", "sample", "sample_global")
key_first <- intersect(key_first, names(all))
all <- all[, c(key_first, setdiff(names(all), key_first))]

data.table::fwrite(all, out_file)
message("✅ Wrote: ", out_file)
message("   Rows: ", nrow(all), "  Cols: ", ncol(all))
message("   Datasets: ", paste(sort(unique(all$dataset)), collapse = ", "))
