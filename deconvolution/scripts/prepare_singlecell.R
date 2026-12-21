#!/usr/bin/env Rscript
# ============================================================
# Prepare single-cell reference for HGSC deconvolution pipeline
#
# Inputs (from config.yml under datasets[[<dataset_name>]]):
#   - chunks_dir : directory containing 10x MTX chunks (part_*/)
#   - meta_file  : per-cell metadata table (must include cell_id)
#   - sample_n   : optional cap on cells in the FINAL reference
#   - seed       : RNG seed for downsampling
#
# Outputs (written to local_data_path/deconvolution_input):
#   - single_cell_<dataset_name>_ENSEMBL.rds
#   - single_cell_<dataset_name>.rds
#
# ------------------------------------------------------------
# CHANGELOG (this revision)
#
#   FIXED (1): sample_n was applied to the FULL metadata table before
#     matching it against the chunk's barcodes. Two independent random
#     draws of 100,000 from ~929,000 annotated cells overlap by only
#     ~100k x (100k/929k) ~= 10,800 cells, so the reference ended up with
#     ~7,000 annotated cells instead of the ~65,000 obtainable from a
#     100k-droplet chunk. sample_n is now applied AFTER matching, and
#     therefore means what it reads as: a cap on the final reference.
#
#   FIXED (2): colData was rebuilt with merge(..., sort = FALSE) and then
#     assigned wholesale to the SCE. sort=FALSE only means "do not sort by
#     the key" — merge does NOT guarantee that input row order is
#     preserved. Any reordering silently attached each cell's metadata to
#     the WRONG expression column. Replaced with a match()-based join that
#     preserves column order by construction, plus an assertion.
#
#   ADDED: annotation-rate and composition diagnostics, including a loud
#     warning when the reference draws from only one or two patients —
#     which is what happens when the chunk is taken in file order from a
#     GEO deposit that is ordered by sample. See shuffle_seed in
#     scripts/split_hdf5_to_mtx.py.
# ============================================================

suppressPackageStartupMessages({
  library(DropletUtils)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(Matrix)
  library(data.table)
  library(scater)
  library(dplyr)
  library(yaml)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ------------------------------------------------------------
# Parse arguments + config
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)

config <- read_yaml(args[1])
dataset_name <- args[2]
dataset <- config$datasets[[dataset_name]]
stopifnot(!is.null(dataset))

message("[INFO] Preparing single-cell dataset: ", dataset_name)

local_data_path <- config$local_data_path
out_dir <- file.path(local_data_path, "deconvolution_input")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

seed <- dataset$seed %||% 1
set.seed(seed)

# ------------------------------------------------------------
# Load metadata (NOT downsampled here — see CHANGELOG fix 1)
# ------------------------------------------------------------
meta <- fread(dataset$meta_file)
message("[META] Loaded ", format(nrow(meta), big.mark = ","), " annotated cells from metadata.")

if (!"cell_id" %in% colnames(meta)) {
  stop("Metadata table must include a 'cell_id' column to match barcodes.")
}

# ------------------------------------------------------------
# Harmonize cell type labels for downstream analyses
# ------------------------------------------------------------
harmonize_labels <- function(df) {
  df$cellType <- dplyr::recode(df$cell_type_super,
    "B.super"               = "B cells",
    "Endothelial.super"     = "Endothelial cells",
    "Fibroblast.super"      = "Fibroblasts",
    "Myeloid.super"         = "Myeloid cells",
    "Ovarian.cancer.super"  = "Epithelial cells",
    "T.super"               = "T cells",
    .default = df$cell_type_super
  )

  # For non-epithelial types, keep the broad label.
  # For epithelial, carry sample of origin for finer resolution.
  if (!"sample" %in% colnames(df)) {
    warning("[META] No 'sample' column in metadata; cellTypeGranular ",
            "falls back to cellType for epithelial cells.")
    df$cellTypeGranular <- df$cellType
  } else {
    df$cellTypeGranular <- ifelse(df$cellType != "Epithelial cells",
                                  df$cellType, df$sample)
  }
  df
}

harmonized_meta <- harmonize_labels(meta)

# ------------------------------------------------------------
# Load counts from chunked 10x MTX
# ------------------------------------------------------------
message("[INFO] Loading first chunk for reference (~first part_* directory)...")

parts <- list.files(dataset$chunks_dir, pattern = "^part_")
if (length(parts) == 0) stop("No part_* directories found in: ", dataset$chunks_dir)

first_chunk <- sort(parts)[1]
chunk_dir <- file.path(dataset$chunks_dir, first_chunk)
message("[LOAD] Using chunk: ", chunk_dir)

raw <- DropletUtils::read10xCounts(chunk_dir)

if (inherits(raw, "SingleCellExperiment")) {
  sce <- raw
} else if (inherits(raw, "dgCMatrix")) {
  message("[WARN] read10xCounts() returned a dgCMatrix; wrapping as SCE.")
  sce <- SingleCellExperiment(assays = list(counts = raw))
  colData(sce) <- DataFrame(Barcode = colnames(raw))
} else {
  stop("Unexpected object type from read10xCounts(): ", paste(class(raw), collapse = "/"))
}

# ------------------------------------------------------------
# Basic per-cell QC: drop empty barcodes
# ------------------------------------------------------------
sce <- addPerCellQC(sce)
sce <- sce[, sce$sum > 0]
message("[QC] Retained ", format(ncol(sce), big.mark = ","), " droplets with non-zero counts.")

# Ensure colnames(sce) are barcodes (needed to match metadata)
if (is.null(colnames(sce)) || any(colnames(sce) == "")) {
  message("[INFO] Assigning barcodes to colnames(sce)")
  if ("Barcode" %in% colnames(colData(sce))) {
    colnames(sce) <- colData(sce)$Barcode
  } else if ("cell_id" %in% colnames(colData(sce))) {
    colnames(sce) <- colData(sce)$cell_id
  } else {
    colnames(sce) <- paste0("Cell_", seq_len(ncol(sce)))
  }
}

# ------------------------------------------------------------
# Restrict to ANNOTATED cells, then downsample
#
# Order matters and was the original bug: downsampling the metadata
# before this intersection discards ~89% of the achievable annotation.
# ------------------------------------------------------------
barcodes <- colnames(sce)
annotated <- barcodes %in% harmonized_meta$cell_id

message("[MATCH] ", format(sum(annotated), big.mark = ","), " of ",
        format(length(barcodes), big.mark = ","), " droplets carry annotation (",
        round(100 * mean(annotated), 1), "%).")

if (sum(annotated) == 0) {
  stop("No chunk barcodes matched any metadata cell_id. Check that the ",
       "barcode format in barcodes.tsv matches cell_id in the metadata.")
}

sce <- sce[, annotated]

# sample_n now caps the FINAL reference size, applied after matching
if (!is.null(dataset$sample_n) && ncol(sce) > dataset$sample_n) {
  keep_idx <- sort(sample.int(ncol(sce), dataset$sample_n))
  sce <- sce[, keep_idx]
  message("[INFO] Downsampled annotated cells to ",
          format(ncol(sce), big.mark = ","), " (seed=", seed, ").")
} else {
  message("[INFO] Keeping all ", format(ncol(sce), big.mark = ","),
          " annotated cells (sample_n not binding).")
}

# ------------------------------------------------------------
# Linear normalization (CPM; NOT log-transformed)
# ------------------------------------------------------------
message("[INFO] Performing CPM normalization (linear, not log).")
lib_sizes <- colSums(counts(sce))
lib_sizes[lib_sizes == 0] <- 1
cpm_mat <- t(t(counts(sce)) / lib_sizes * 1e6)
assay(sce, "cpm") <- cpm_mat

# ------------------------------------------------------------
# Attach metadata by POSITIONAL match (see CHANGELOG fix 2)
#
# merge() does not guarantee row-order preservation, and the result was
# previously assigned straight onto colData — which would misalign every
# cell's label with its expression column. match() indexes the metadata
# into the SCE's existing column order, so alignment holds by
# construction.
# ------------------------------------------------------------
col_data <- as.data.frame(colData(sce))
col_data$Barcode <- colnames(sce)

idx <- match(col_data$Barcode, harmonized_meta$cell_id)
stopifnot(!anyNA(idx))  # guaranteed by the `annotated` filter above

meta_cols <- setdiff(colnames(harmonized_meta), "cell_id")
for (cn in meta_cols) {
  col_data[[cn]] <- harmonized_meta[[cn]][idx]
}

# Alignment assertion: colData rows must still correspond 1:1, in order,
# to the expression columns.
stopifnot(identical(col_data$Barcode, colnames(sce)))

colData(sce) <- DataFrame(col_data, row.names = colnames(sce))

# Keep a small, stable set of columns for downstream steps
wanted_cols <- intersect(
  c("sample", "Sample", "Barcode", "cellType", "cellTypeGranular"),
  colnames(colData(sce))
)
colData(sce) <- colData(sce)[, wanted_cols, drop = FALSE]

message("[META] colData columns retained: ", paste(colnames(colData(sce)), collapse = ", "))

# ------------------------------------------------------------
# Composition diagnostics
# ------------------------------------------------------------
message("\n=== REFERENCE COMPOSITION ===")

ct <- sort(table(colData(sce)$cellType), decreasing = TRUE)
message("Cell types (", length(ct), "):")
for (i in seq_along(ct)) {
  message(sprintf("   %-22s %7s  (%4.1f%%)", names(ct)[i],
                  format(ct[i], big.mark = ","), 100 * ct[i] / sum(ct)))
}

samp_col <- intersect(c("sample", "Sample"), colnames(colData(sce)))
if (length(samp_col)) {
  n_samples <- length(unique(colData(sce)[[samp_col[1]]]))
  message("\nDistinct samples/patients represented: ", n_samples)
  if (n_samples <= 2) {
    message("")
    message("*** WARNING ****************************************************")
    message("* The reference draws on only ", n_samples, " sample(s).")
    message("* GSE180661 is deposited sample-by-sample, so taking part_1 in")
    message("* file order yields one patient rather than a cross-section of")
    message("* all patients and anatomical sites. Set shuffle_seed for this")
    message("* dataset in config.yml and re-run the split so that part_1 is")
    message("* a random draw across the whole deposit.")
    message("****************************************************************")
    message("")
  }
}

# ------------------------------------------------------------
# (1) Save raw ENSEMBL-indexed reference
# ------------------------------------------------------------
ensembl_outfile <- file.path(out_dir, paste0("single_cell_", dataset_name, "_ENSEMBL.rds"))
saveRDS(sce, ensembl_outfile)
message("[OK] Saved raw ENSEMBL version -> ", ensembl_outfile)

# ------------------------------------------------------------
# (2) Convert Ensembl IDs -> HGNC symbols and save SYMBOL version
# ------------------------------------------------------------
message("[INFO] Converting gene IDs from Ensembl -> HGNC symbols...")

ensembl_ids <- rownames(sce)
ensembl_ids_stripped <- gsub("\\..*", "", ensembl_ids)  # drop version suffix if present

gene_map <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys = unique(ensembl_ids_stripped),
  keytype = "ENSEMBL",
  columns = "SYMBOL"
)
gene_map <- gene_map[!is.na(gene_map$SYMBOL), ]
gene_lookup <- setNames(gene_map$SYMBOL, gene_map$ENSEMBL)

# Keep only genes with a valid mapping
shared <- intersect(ensembl_ids_stripped, names(gene_lookup))
sce_hgnc <- sce[shared, ]

# Update rownames to SYMBOL (uppercase for cross-platform matching)
rownames(sce_hgnc) <- toupper(gene_lookup[gsub("\\..*", "", rownames(sce_hgnc))])

# Remove duplicated symbols (keep first occurrence)
sce_hgnc <- sce_hgnc[!duplicated(rownames(sce_hgnc)), ]

# Drop obvious noise genes (matches the Methods: MT-, RPS/RPL, MALAT1, NEAT1)
drop_genes <- grepl("^MT-", rownames(sce_hgnc)) |
              grepl("^RPS", rownames(sce_hgnc)) |
              grepl("^RPL", rownames(sce_hgnc)) |
              rownames(sce_hgnc) %in% c("MALAT1", "NEAT1")

sce_hgnc <- sce_hgnc[!drop_genes, ]
message("[Filter] Dropped ", sum(drop_genes), " noisy genes (MT/RP/MALAT1/NEAT1).")
message("[INFO] Final reference: ", format(nrow(sce_hgnc), big.mark = ","),
        " genes x ", format(ncol(sce_hgnc), big.mark = ","), " cells.")

message("[INFO] Example converted gene names:")
print(head(rownames(sce_hgnc), 10))

# Save HGNC SYMBOL reference (this is the default used downstream)
# ------------------------------------------------------------
# (2b) The Ensembl-to-symbol map, for the Figure 4 projection
#
# The simulated pseudobulks carry Ensembl identifiers and the Figure 4
# loadings carry symbols, so projecting one into the other needs this
# correspondence. It is written here rather than rebuilt elsewhere
# because it has to describe the genes that survived the filters above:
# a map built independently would include genes this reference dropped,
# and the projection would match on genes the loadings do not contain.
# ------------------------------------------------------------
map_out <- file.path(out_dir, paste0("gene_map_", dataset_name, ".tsv"))
kept_ens <- gsub("\\..*", "", rownames(sce)[rownames(sce) %in%
                 rownames(sce)[match(shared, ensembl_ids_stripped)]])
map_df <- data.frame(
  ensembl = shared,
  symbol  = toupper(unname(gene_lookup[shared])),
  stringsAsFactors = FALSE
)
# only the genes that are in the symbol reference after deduplication
# and the noise filter
map_df <- map_df[map_df$symbol %in% rownames(sce_hgnc), ]
map_df <- map_df[!duplicated(map_df$ensembl), ]
data.table::fwrite(map_df, map_out, sep = "\t")
message("[OK] Saved Ensembl -> symbol map -> ", map_out,
        "  (", nrow(map_df), " genes)")

hgnc_outfile <- file.path(out_dir, paste0("single_cell_", dataset_name, ".rds"))
saveRDS(sce_hgnc, hgnc_outfile)
message("[OK] Saved HGNC SYMBOL version -> ", hgnc_outfile)