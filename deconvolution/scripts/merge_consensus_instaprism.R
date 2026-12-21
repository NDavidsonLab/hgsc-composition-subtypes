#!/usr/bin/env Rscript
# ============================================================
# Merge ConsensusOV subtypes with InstaPrism proportions
#
# Purpose:
#   Combine per-tumor cell-type proportion estimates from
#   InstaPrism with consensusOV subtype outputs into a single
#   merged table for downstream plotting and analysis.
#
# Inputs (command-line arguments):
#   1) dataset_name : dataset identifier used for logging only
#   2) prop_csv     : InstaPrism proportions (CSV; must include
#                     a tumor/sample identifier column)
#   3) subtypes_tsv : consensusOV subtypes/probabilities (TSV;
#                     must include 'sample' column)
#   4) out_csv      : output merged table (CSV)
#
# Outputs:
#   - out_csv : merged table keyed on 'sample'
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tibble)
})

# ------------------------------------------------------------
# Parse arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("Usage: Rscript merge_consensus_instaprism.R <dataset_name> <prop_csv> <subtypes_tsv> <out_csv>")
}

dataset      <- args[1]
prop_file    <- args[2]
subtype_file <- args[3]
out_file     <- args[4]

message("[INFO] Merging ConsensusOV with InstaPrism for: ", dataset)
message("[INFO] prop_file    = ", prop_file)
message("[INFO] subtype_file = ", subtype_file)
message("[INFO] out_file     = ", out_file)

# ------------------------------------------------------------
# Validate inputs
# ------------------------------------------------------------
if (!file.exists(prop_file))    stop("[ERROR] Missing prop_file: ", prop_file)
if (!file.exists(subtype_file)) stop("[ERROR] Missing subtype_file: ", subtype_file)

# ------------------------------------------------------------
# Load InstaPrism proportions (CSV)
# ------------------------------------------------------------
message("[LOAD] Reading InstaPrism proportions...")
prop <- fread(prop_file, header = TRUE)

# Normalize / ensure 'sample' column exists
if (!"sample" %in% colnames(prop)) {
  first_col <- colnames(prop)[1]

  # Common case: rownames exported as "V1" or blank
  if (first_col %in% c("", "V1") || is.na(first_col)) {
    colnames(prop)[1] <- "sample"
    message("[INFO] Renamed first column to 'sample' (", first_col, " → sample).")
  } else {
    # Fallback: treat rownames as sample IDs
    prop <- as.data.frame(prop) |>
      rownames_to_column("sample") |>
      as.data.table()
    message("[WARN] No 'sample' column detected; used rownames_to_column('sample').")
  }
}

prop[, sample := as.character(sample)]

# ------------------------------------------------------------
# Load ConsensusOV outputs (TSV)
# ------------------------------------------------------------
message("[LOAD] Reading ConsensusOV subtypes...")
subs <- fread(subtype_file, sep = "\t", header = TRUE) |> as.data.frame()

if (!"sample" %in% colnames(subs)) {
  stop("[ERROR] ConsensusOV subtypes file must contain a 'sample' column: ", subtype_file)
}
subs$sample <- as.character(subs$sample)

# ------------------------------------------------------------
# Each sample must appear once per table. A repeated ID would make the
# join return extra rows and count that tumor more than once.
# ------------------------------------------------------------
stop_if_duplicated <- function(ids, table_name) {
  repeated <- unique(ids[duplicated(ids)])
  if (length(repeated))
    stop("[ERROR] ", length(repeated), " sample ID(s) repeated in ", table_name,
         " (e.g. ", paste(head(repeated, 5), collapse = ", "), ")", call. = FALSE)
}
stop_if_duplicated(prop$sample, "InstaPrism proportions")
stop_if_duplicated(subs$sample, "ConsensusOV subtypes")

# ------------------------------------------------------------
# Merge (inner join on sample)
# ------------------------------------------------------------
message("[INFO] Merging tables on 'sample'...")
merged <- inner_join(prop, subs, by = "sample")

message("[INFO] InstaPrism rows:  ", nrow(prop))
message("[INFO] ConsensusOV rows: ", nrow(subs))
message("[INFO] Merged rows:      ", nrow(merged))

# Optional: warn if join drops a lot
if (nrow(merged) < 0.8 * min(nrow(prop), nrow(subs))) {
  message("[WARN] Merge retained <80% of rows; sample IDs may not match across inputs.")
}

# ------------------------------------------------------------
# Save merged table (CSV)
# ------------------------------------------------------------
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
fwrite(merged, out_file)
message("[SAVE] Saved merged file → ", out_file)

