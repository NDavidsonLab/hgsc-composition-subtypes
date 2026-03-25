#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop(
    paste(
      "Usage:",
      "Rscript summarize_chunk_metadata.R <cells_tsv.gz> <part_dir> [out_prefix] [barcode_col] [celltype_col] [patient_col] [site_col]",
      "",
      "Example:",
      "Rscript summarize_chunk_metadata.R \\",
      "  0_data/scRNAseq/GSE180661/GSE180661_GEO_cells.tsv.gz \\",
      "  0_data/scRNAseq/GSE180661/part_1 \\",
      "  0_data/scRNAseq/GSE180661/part_1/part_1_summary",
      sep = "\n"
    )
  )
}

cells_file    <- args[1]
part_dir      <- args[2]
out_prefix    <- ifelse(length(args) >= 3, args[3], file.path(part_dir, "metadata_summary"))
barcode_col   <- ifelse(length(args) >= 4, args[4], NA)
celltype_col  <- ifelse(length(args) >= 5, args[5], NA)
patient_col   <- ifelse(length(args) >= 6, args[6], NA)
site_col      <- ifelse(length(args) >= 7, args[7], NA)

decode_if_needed <- function(x) {
  if (is.list(x)) {
    x <- unlist(x, use.names = FALSE)
  }
  x <- as.vector(x)
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "NaN", "NULL")] <- NA_character_
  x
}

find_column <- function(dt, requested, candidates, label) {
  nms_lower <- tolower(names(dt))

  if (!is.na(requested)) {
    hit <- names(dt)[tolower(names(dt)) == tolower(requested)]
    if (length(hit) == 1) return(hit)
    stop(sprintf("Requested %s column '%s' not found.", label, requested))
  }

  for (cand in candidates) {
    hit <- names(dt)[nms_lower == tolower(cand)]
    if (length(hit) == 1) return(hit)
  }

  NA_character_
}

# ----------------------------
# Read chunk barcodes
# ----------------------------
barcode_file <- file.path(part_dir, "barcodes.tsv")
if (!file.exists(barcode_file)) {
  stop(sprintf("barcodes.tsv not found in %s", part_dir))
}

chunk_barcodes <- fread(barcode_file, header = FALSE)$V1
chunk_barcodes <- decode_if_needed(chunk_barcodes)

cat("====================================================\n")
cat("Chunk metadata summary\n")
cat("====================================================\n")
cat(sprintf("Cells metadata file: %s\n", cells_file))
cat(sprintf("Part dir:            %s\n", part_dir))
cat(sprintf("Barcodes:            %d\n", length(chunk_barcodes)))
cat("====================================================\n")

# ----------------------------
# Read GEO cell metadata
# ----------------------------
if (!file.exists(cells_file)) {
  stop(sprintf("Cells metadata file not found: %s", cells_file))
}

meta_dt <- fread(cells_file)
for (j in names(meta_dt)) {
  meta_dt[[j]] <- decode_if_needed(meta_dt[[j]])
}

cat(sprintf("Metadata rows in GEO table: %d\n", nrow(meta_dt)))
cat("Available metadata columns:\n")
cat(paste(names(meta_dt), collapse = ", "), "\n\n")

# ----------------------------
# Detect barcode column
# ----------------------------
barcode_col_found <- find_column(
  meta_dt,
  requested = barcode_col,
  candidates = c(
    "index", "barcode", "barcodes", "cell", "cell_id", "cellid",
    "Cell", "CellID", "cell_name"
  ),
  label = "barcode"
)

if (is.na(barcode_col_found)) {
  stop("Could not identify barcode column in GEO metadata table.")
}

meta_dt[[barcode_col_found]] <- decode_if_needed(meta_dt[[barcode_col_found]])

# ----------------------------
# Match chunk barcodes to metadata
# Try exact match first, then strip trailing -1 if needed
# ----------------------------
chunk_meta <- meta_dt[get(barcode_col_found) %in% chunk_barcodes]

match_mode <- "exact"

if (nrow(chunk_meta) == 0) {
  chunk_barcodes_clean <- sub("-1$", "", chunk_barcodes)
  meta_barcodes_clean  <- sub("-1$", "", meta_dt[[barcode_col_found]])

  meta_dt[, barcode_clean_tmp__ := meta_barcodes_clean]
  chunk_meta <- meta_dt[barcode_clean_tmp__ %in% chunk_barcodes_clean]
  match_mode <- "suffix-stripped"
}

cat(sprintf("Matched metadata rows: %d / %d chunk barcodes\n",
            nrow(chunk_meta), length(chunk_barcodes)))
cat(sprintf("Barcode matching mode: %s\n\n", match_mode))

if (nrow(chunk_meta) == 0) {
  stop("No chunk barcodes matched GEO metadata. Check barcode formatting and metadata columns.")
}

# ----------------------------
# Detect columns of interest
# ----------------------------
celltype_col_found <- find_column(
  chunk_meta,
  requested = celltype_col,
  candidates = c(
    "cell_type", "celltype", "celltypes", "cell.type",
    "annotation", "annot", "broad_type", "broad_cell_type",
    "major_type", "major.celltype", "CellType",
    "celltype_major", "cell_type_major", "cluster_annotation"
  ),
  label = "cell type"
)

patient_col_found <- find_column(
  chunk_meta,
  requested = patient_col,
  candidates = c(
    "patient", "patient_id", "patientid", "donor",
    "donor_id", "sample_patient", "case", "case_id",
    "patient_barcode", "patient.name", "Patient", "sample"
  ),
  label = "patient"
)

site_col_found <- find_column(
  chunk_meta,
  requested = site_col,
  candidates = c(
    "site", "anatomical_site", "tissue_site", "location",
    "sample_site", "origin", "tumor_site", "organ_site",
    "tissue", "region", "Site", "site_label"
  ),
  label = "site"
)

cat("Detected columns:\n")
cat(sprintf("  barcode:    %s\n", barcode_col_found))
cat(sprintf("  cell type:  %s\n", ifelse(is.na(celltype_col_found), "NOT FOUND", celltype_col_found)))
cat(sprintf("  patient:    %s\n", ifelse(is.na(patient_col_found), "NOT FOUND", patient_col_found)))
cat(sprintf("  site:       %s\n\n", ifelse(is.na(site_col_found), "NOT FOUND", site_col_found)))

# ----------------------------
# Overall summary
# ----------------------------
summary_lines <- data.table(
  metric = c(
    "n_chunk_barcodes",
    "n_matched_cells",
    "n_unique_patients",
    "n_unique_sites"
  ),
  value = c(
    length(chunk_barcodes),
    nrow(chunk_meta),
    if (!is.na(patient_col_found)) uniqueN(na.omit(chunk_meta[[patient_col_found]])) else NA_integer_,
    if (!is.na(site_col_found)) uniqueN(na.omit(chunk_meta[[site_col_found]])) else NA_integer_
  )
)

print(summary_lines)

# ----------------------------
# Count tables
# ----------------------------
if (!is.na(celltype_col_found)) {
  celltype_counts <- chunk_meta[, .N, by = celltype_col_found][order(-N)]
  setnames(celltype_counts, c("category", "n_cells"))
  fwrite(celltype_counts, paste0(out_prefix, "_celltype_counts.csv"))
  cat("\nCell types represented:\n")
  print(celltype_counts)
}

if (!is.na(patient_col_found)) {
  patient_counts <- chunk_meta[, .N, by = patient_col_found][order(-N)]
  setnames(patient_counts, c("category", "n_cells"))
  fwrite(patient_counts, paste0(out_prefix, "_patient_counts.csv"))
  cat("\nPatients represented:\n")
  print(patient_counts)
}

if (!is.na(site_col_found)) {
  site_counts <- chunk_meta[, .N, by = site_col_found][order(-N)]
  setnames(site_counts, c("category", "n_cells"))
  fwrite(site_counts, paste0(out_prefix, "_site_counts.csv"))
  cat("\nSites represented:\n")
  print(site_counts)
}

if (!is.na(patient_col_found) && !is.na(site_col_found)) {
  patient_site_counts <- chunk_meta[, .N, by = c(patient_col_found, site_col_found)][order(-N)]
  fwrite(patient_site_counts, paste0(out_prefix, "_patient_site_counts.csv"))
}

# remove temporary column if created
if ("barcode_clean_tmp__" %in% names(chunk_meta)) {
  chunk_meta[, barcode_clean_tmp__ := NULL]
}
if ("barcode_clean_tmp__" %in% names(meta_dt)) {
  meta_dt[, barcode_clean_tmp__ := NULL]
}

# Save matched metadata and summary
fwrite(chunk_meta, paste0(out_prefix, "_matched_metadata.csv"))
fwrite(summary_lines, paste0(out_prefix, "_summary.csv"))

cat("\n[DONE] Wrote summary files with prefix:\n")
cat(out_prefix, "\n")