#!/usr/bin/env Rscript
# ============================================================
# Preprocess merged deconvolution + subtype outputs for plotting
#
# Purpose:
#   Combine per-dataset merged tables (InstaPrism proportions +
#   ConsensusOV subtypes) into a single "plot-ready" tidy table.
#   This standardizes:
#     - dataset identifiers
#     - sample identifiers
#     - subtype labels and probabilities (IMR/DIF/PRO/MES)
#     - cell-type proportion columns -> long format (cell_type, prop)
#
# Inputs (command-line arguments):
#   1) config.yml : pipeline configuration file
#
# Expected inputs on disk:
#   - local_data_path/merged/merged_<dataset>.csv
#
# Outputs (written to local_data_path/plot_ready):
#   - plot_df_all.rds      : plot-ready long table (recommended)
#   - plot_df_all.tsv.gz   : optional human-readable export
#
# Notes:
#   - This script is intentionally conservative: it standardizes
#     common column name variants but does not invent data.
#   - Downstream plotting scripts should only read plot_df_all.rds
#     and avoid re-doing merges/renames.
# ============================================================

suppressPackageStartupMessages({
  library(yaml)
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
})

# ------------------------------------------------------------
# Parse arguments + config
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript prep_plot_data.R <config.yml>")
}
config_file <- args[1]
if (!file.exists(config_file)) stop("[ERROR] config.yml not found: ", config_file)

cfg <- yaml::read_yaml(config_file)
local_data_path <- cfg$local_data_path
stopifnot(!is.null(local_data_path))

merged_dir <- file.path(local_data_path, "merged")
out_dir <- file.path(local_data_path, "plot_ready")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] local_data_path = ", local_data_path)
message("[INFO] merged_dir      = ", merged_dir)
message("[INFO] out_dir         = ", out_dir)

# ------------------------------------------------------------
# Locate merged inputs
# ------------------------------------------------------------
merged_files <- list.files(merged_dir, pattern = "^merged_.*\\.csv$", full.names = TRUE)
if (length(merged_files) == 0) {
  stop("[ERROR] No merged_*.csv files found in: ", merged_dir)
}
message("[INFO] Found ", length(merged_files), " merged dataset files.")

# ------------------------------------------------------------
# Helpers: standardization functions
# ------------------------------------------------------------

# Map messy cell-type column names -> canonical cell_type labels
# (Canonical labels match what your plotting scripts already detect.)
celltype_map <- c(
  "malignant"         = "malignant",
  "Malignant"         = "malignant",
  "Epithelial"        = "malignant",

  "fibroblast"        = "fibroblast",
  "Fibroblast"        = "fibroblast",
  "Fibroblasts"       = "fibroblast",

  "T cell"            = "T cell",
  "T cells"           = "T cell",
  "T_cell"            = "T cell",

  "B cell"            = "B cell",
  "B cells"           = "B cell",
  "B_cell"            = "B cell",

  "monocyte"          = "monocyte",
  "Monocyte"          = "monocyte",

  "dendritic cell"    = "dendritic cell",
  "Dendritic cell"    = "dendritic cell",
  "dendritic"         = "dendritic cell",

  "endothelial cell"  = "endothelial cell",
  "Endothelial cell"  = "endothelial cell",
  "endothelial"       = "endothelial cell",

  "mast cell"         = "mast cell",
  "Mast cell"         = "mast cell",

  "plasma cell"       = "plasma cell",
  "Plasma cell"       = "plasma cell"
)

standardize_celltype <- function(x) {
  # trim + collapse whitespace
  x2 <- str_squish(x)

  # exact mapping if present
  ifelse(x2 %in% names(celltype_map), unname(celltype_map[x2]), x2)
}

# Standardize subtype label text -> IMR/DIF/PRO/MES if possible
standardize_subtype_label <- function(x) {
  if (is.null(x)) return(NA_character_)
  x <- as.character(x)

  x <- str_replace_all(x, "_consensus$", "")
  x <- toupper(x)

  # allow a few common variants
  x <- case_when(
    x %in% c("IMR", "IMMUNOREACTIVE", "IMMUNOREACT") ~ "IMR",
    x %in% c("DIF", "DIFFERENTIATED")                ~ "DIF",
    x %in% c("PRO", "PROLIFERATIVE")                 ~ "PRO",
    x %in% c("MES", "MESENCHYMAL")                   ~ "MES",
    TRUE                                             ~ x
  )
  x
}

# Extract subtype probability columns robustly
# Accepts either IMR/DIF/PRO/MES or Immunoreactive/Differentiated/Proliferative/Mesenchymal.
extract_probs <- function(df) {
  cn <- colnames(df)

  # case 1: already IMR/DIF/PRO/MES
  if (all(c("IMR","DIF","PRO","MES") %in% cn)) {
    return(df %>% select(IMR, DIF, PRO, MES))
  }

  # case 2: long names (from older consensusOV_bulk.R)
  long_ok <- all(c("Immunoreactive","Differentiated","Proliferative","Mesenchymal") %in% cn)
  if (long_ok) {
    out <- df %>%
      transmute(
        IMR = as.numeric(Immunoreactive),
        DIF = as.numeric(Differentiated),
        PRO = as.numeric(Proliferative),
        MES = as.numeric(Mesenchymal)
      )
    return(out)
  }

  # case 3: consensus-suffixed names
  suff_ok <- all(c("IMR_consensus","DIF_consensus","PRO_consensus","MES_consensus") %in% cn)
  if (suff_ok) {
    out <- df %>%
      transmute(
        IMR = as.numeric(IMR_consensus),
        DIF = as.numeric(DIF_consensus),
        PRO = as.numeric(PRO_consensus),
        MES = as.numeric(MES_consensus)
      )
    return(out)
  }

  # fallback: return NA columns
  out <- df %>% transmute(IMR = NA_real_, DIF = NA_real_, PRO = NA_real_, MES = NA_real_)
  return(out)
}

# ------------------------------------------------------------
# Read + standardize one merged file
# ------------------------------------------------------------
read_one_merged <- function(f) {
  dataset <- str_replace(basename(f), "^merged_", "") |> str_replace("\\.csv$", "")
  message("[LOAD] ", dataset, " <- ", f)

  df <- fread(f) |> as.data.frame()

  # Ensure sample column exists
  if (!"sample" %in% colnames(df)) {
    # common fallback: first column might be sample id
    first <- colnames(df)[1]
    if (first %in% c("", "V1") || is.na(first)) {
      colnames(df)[1] <- "sample"
    } else {
      # If truly missing, create a placeholder; better to fail loudly
      stop("[ERROR] No 'sample' column found in: ", f)
    }
  }
  df$sample <- as.character(df$sample)

  # Subtype label (if present)
  subtype_col <- NULL
  if ("subtype" %in% colnames(df)) subtype_col <- "subtype"
  if ("Subtype" %in% colnames(df)) subtype_col <- "Subtype"
  if (!is.null(subtype_col)) {
    df$subtype <- standardize_subtype_label(df[[subtype_col]])
  } else {
    df$subtype <- NA_character_
  }

  # Probabilities
  probs <- extract_probs(df)

  # Margin if present
  margin <- if ("margin" %in% colnames(df)) as.numeric(df$margin) else NA_real_

  # Identify cell-type proportion columns:
  # Prefer known names; otherwise detect from your usual nine labels
  canonical_ct <- c("malignant","fibroblast","T cell","endothelial cell",
                    "plasma cell","B cell","dendritic cell","mast cell","monocyte")

  ct_cols <- intersect(colnames(df), names(celltype_map))
  # If that intersection is too small, try to detect canonical ones directly
  if (length(ct_cols) == 0) {
    ct_cols <- intersect(colnames(df), canonical_ct)
  }

  if (length(ct_cols) == 0) {
    message("[WARN] No cell-type proportion columns detected for ", dataset, ".")
  }

  # Build long table
  out <- df %>%
    mutate(dataset = dataset) %>%
    # keep only required + any useful extras you might already have
    transmute(
      dataset = dataset,
      sample  = sample,
      subtype = subtype,
      IMR = as.numeric(probs$IMR),
      DIF = as.numeric(probs$DIF),
      PRO = as.numeric(probs$PRO),
      MES = as.numeric(probs$MES),
      margin = margin,
      # carry through all possible cell-type columns for pivot
      across(all_of(ct_cols), ~ as.numeric(.x))
    )

  # Pivot long for cell-type proportions
  if (length(ct_cols) > 0) {
    out <- out %>%
      pivot_longer(cols = all_of(ct_cols), names_to = "cell_type_raw", values_to = "prop") %>%
      mutate(cell_type = standardize_celltype(cell_type_raw)) %>%
      select(-cell_type_raw)
  } else {
    # still return a row per sample even if no ct columns
    out <- out %>%
      mutate(cell_type = NA_character_, prop = NA_real_)
  }

  out
}

# ------------------------------------------------------------
# Build combined plot-ready table
# ------------------------------------------------------------
plot_df <- bind_rows(lapply(merged_files, read_one_merged))

# Factor ordering (useful for consistent plotting)
subtype_levels <- c("IMR","DIF","PRO","MES")
celltype_levels <- c("malignant","fibroblast","T cell","B cell","monocyte",
                     "dendritic cell","endothelial cell","mast cell","plasma cell")

plot_df <- plot_df %>%
  mutate(
    subtype = factor(subtype, levels = subtype_levels),
    cell_type = factor(cell_type, levels = celltype_levels)
  )

message("[INFO] Combined plot_df rows: ", nrow(plot_df))
message("[INFO] Unique datasets: ", paste(unique(plot_df$dataset), collapse = ", "))

# ------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------
out_rds <- file.path(out_dir, "plot_df_all.rds")
saveRDS(plot_df, out_rds)
message("[SAVE] Saved plot-ready RDS → ", out_rds)

out_tsv <- file.path(out_dir, "plot_df_all.tsv.gz")
fwrite(plot_df, out_tsv, sep = "\t")
message("[SAVE] Saved plot-ready TSV → ", out_tsv)

message("[OK] Done.")
