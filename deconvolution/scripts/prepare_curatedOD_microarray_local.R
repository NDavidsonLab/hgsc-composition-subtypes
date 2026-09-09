#!/usr/bin/env Rscript
# ============================================================
# Prepare *local* curatedOvarianData microarray datasets for deconvolution
#
# Purpose:
#   Normalize heterogeneous curatedOvarianData exports into a single,
#   deconvolution-ready bulk expression matrix with aligned sample metadata.
#
# Supported curatedOD export styles:
#   (1) Native Bioconductor objects
#       - ExpressionSet
#       - SummarizedExperiment (converted to ExpressionSet)
#       - MultiAssayExperiment (first assay used by default)
#
#   (2) Platform-keyed lists
#       - Lists containing one or more ExpressionSet / SE objects
#         (e.g., names like "GSE32062.GPL6480")
#       - Optional per-dataset `source_id` selects a specific platform;
#         otherwise the first valid assay is used deterministically
#
#   (3) Pre-exported matrix + metadata lists
#       - Lists with elements {expr, meta}, where:
#           * expr = gene x sample numeric matrix
#           * meta = sample metadata data.frame
#       - Common for locally cached or preprocessed curatedOD exports
#
# Processing steps:
#   - Robust object loading and coercion to a numeric gene × sample matrix
#   - Gene name cleaning and standardization
#   - High-grade serous tumor filtering (when histological annotations exist)
#   - Optional gene alignment to a reference SingleCellExperiment
#   - Conversion from log2 intensities to linear scale (2^x)
#
# Outputs:
#   - bulk_data_<dataset_name>.tsv  (gene × sample expression matrix)
#   - bulk_meta_<dataset_name>.tsv  (sample-level metadata)
#
# Notes:
#   - Output filenames intentionally use the canonical dataset name
#     (e.g., "GSE32062"), independent of internal platform identifiers.
#   - Designed for reproducible integration into Snakemake pipelines.
# ============================================================

suppressPackageStartupMessages({
  library(Biobase)
  library(data.table)
  library(tidyverse)
  library(yaml)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(MultiAssayExperiment)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

# ----------------------------
# Parse arguments
# ----------------------------
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(2, 3, 4))

config_path  <- args[1]
dataset_name <- args[2]

config  <- yaml::read_yaml(config_path)
dataset <- config$datasets[[dataset_name]]
stopifnot(!is.null(dataset))

# Optional overrides:
#   arg3 can be either an RDS path OR a source_id
#   arg4 (if present) is source_id
rds_override <- NA_character_
source_id_override <- NULL

if (length(args) >= 3) {
  a3 <- args[3]
  if (grepl("\\.rds$", a3, ignore.case = TRUE) || file.exists(a3)) {
    rds_override <- a3
  } else {
    source_id_override <- a3
  }
}
if (length(args) == 4) {
  source_id_override <- args[4]
}

# preferred order for source_id: override > config > dataset_name
source_id <- source_id_override %||% dataset$source_id %||% dataset_name

local_data_path <- config$local_data_path
out_dir <- file.path(local_data_path, "deconvolution_input")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] Preparing curatedOD microarray dataset: ", dataset_name)
message("[INFO] source_id: ", source_id)

# ============================================================
# STEP 1: Load dataset robustly
# ============================================================

to_eset <- function(x) {
  if (is(x, "ExpressionSet")) return(x)

  if (is(x, "SummarizedExperiment")) {
    message("[WARN] Converting SummarizedExperiment -> ExpressionSet")
    return(as(x, "ExpressionSet"))
  }

  if (is(x, "MultiAssayExperiment")) {
    message("[WARN] MultiAssayExperiment detected; using first experiment -> ExpressionSet")
    se <- MultiAssayExperiment::experiments(x)[[1]]
    return(as(se, "ExpressionSet"))
  }

  return(NULL)
}

extract_eset <- function(eset) {
  # Explicit namespace to avoid any accidental masking
  e <- Biobase::exprs(eset)
  m <- Biobase::pData(eset)

  # Coerce in a controlled way
  e <- as.matrix(e)
  storage.mode(e) <- "numeric"
  m <- as.data.frame(m)

  # Ensure sample alignment
  if (ncol(e) > 0) {
    if (is.null(colnames(e)) || anyDuplicated(colnames(e))) {
      colnames(e) <- make.unique(colnames(e) %||% paste0("S", seq_len(ncol(e))))
    }
  }
  if (nrow(m) == 0 && ncol(e) > 0) {
    # allow empty pData
    m <- data.frame(row.names = colnames(e))
  } else if (ncol(e) > 0) {
    # try to align pData rows to expression columns if possible
    if (!is.null(rownames(m)) && all(colnames(e) %in% rownames(m))) {
      m <- m[colnames(e), , drop = FALSE]
    } else {
      rownames(m) <- rownames(m) %||% colnames(e)
      if (nrow(m) == ncol(e)) rownames(m) <- colnames(e)
    }
  }

  return(list(expr = e, meta = m))
}

load_from_rds <- function(rds_path, source_id = NULL) {
  obj <- readRDS(rds_path)

  # unwrap nested one-element lists up to depth 5
  depth <- 0
  while (is.list(obj) && length(obj) == 1 && depth < 5) {
    nm <- names(obj)
    message("[Fix] Unwrapping level ", depth + 1,
            " (names: ", paste(nm, collapse = ", "), ")")
    obj <- obj[[1]]
    depth <- depth + 1
  }

  # ------------------------------------------------------------
  # Special case: pre-exported list with expr/meta elements
  # (This is what the GSE32062.rds looks like: names(obj) = c("expr","meta"))
  # ------------------------------------------------------------
  if (is.list(obj) && !is.null(names(obj)) && all(c("expr", "meta") %in% names(obj))) {
    message("[LOAD] Detected pre-exported list with expr/meta elements.")

    e <- obj[["expr"]]
    m <- obj[["meta"]]

    # Coerce
    e <- as.matrix(e)
    storage.mode(e) <- "numeric"
    m <- as.data.frame(m)

    # Ensure row/col names make sense
    if (is.null(rownames(e)) || length(rownames(e)) == 0) {
      stop("❌ expr matrix in expr/meta list has no rownames (genes) in: ", rds_path)
    }

    if (is.null(colnames(e)) || length(colnames(e)) == 0) {
      # attempt recovery from meta rownames if they match ncol(e)
      if (!is.null(rownames(m)) && nrow(m) == ncol(e)) {
        colnames(e) <- rownames(m)
      } else {
        colnames(e) <- paste0("S", seq_len(ncol(e)))
      }
    }

    # Align meta to expr columns if possible
    if (nrow(m) > 0 && !is.null(rownames(m)) && all(colnames(e) %in% rownames(m))) {
      m <- m[colnames(e), , drop = FALSE]
    } else if (nrow(m) == ncol(e)) {
      rownames(m) <- colnames(e)
    }

    return(list(expr = e, meta = m))
  }

  # Direct supported types
  eset <- to_eset(obj)
  if (!is.null(eset)) {
    message("[LOAD] Loaded object type: ", paste(class(obj), collapse = "/"))
    return(extract_eset(eset))
  }

  # List case: pick one deterministically
  if (is.list(obj)) {
    message("[WARN] Top-level list detected.")
    if (!is.null(names(obj))) message("[DEBUG] Top-level names: ", paste(names(obj), collapse = ", "))

    # 1) exact name match (handles curatedOD platform suffix like GSE32062.GPL6480)
    if (!is.null(source_id) && !is.null(names(obj)) && source_id %in% names(obj)) {
      message("[Pick] Using list element by source_id: ", source_id)
      eset <- to_eset(obj[[source_id]])
      if (!is.null(eset)) return(extract_eset(eset))
      stop("❌ source_id matched but element is not a supported type: ", source_id)
    }

    # 2) first top-level element that converts
    if (!is.null(names(obj))) {
      for (nm in names(obj)) {
        eset <- to_eset(obj[[nm]])
        if (!is.null(eset)) {
          message("[Pick] Using first usable top-level element: ", nm)
          return(extract_eset(eset))
        }
      }
    } else {
      for (i in seq_along(obj)) {
        eset <- to_eset(obj[[i]])
        if (!is.null(eset)) {
          message("[Pick] Using first usable top-level element (index): ", i)
          return(extract_eset(eset))
        }
      }
    }

    # 3) one level deeper search
    if (!is.null(names(obj))) {
      for (nm in names(obj)) {
        if (is.list(obj[[nm]])) {
          inner <- obj[[nm]]
          if (!is.null(names(inner))) {
            for (nm2 in names(inner)) {
              eset <- to_eset(inner[[nm2]])
              if (!is.null(eset)) {
                message("[Pick] Using nested element: ", nm, " -> ", nm2)
                return(extract_eset(eset))
              }
            }
          } else {
            for (j in seq_along(inner)) {
              eset <- to_eset(inner[[j]])
              if (!is.null(eset)) {
                message("[Pick] Using nested element: ", nm, " -> index ", j)
                return(extract_eset(eset))
              }
            }
          }
        }
      }
    }

    stop("❌ No usable ExpressionSet/SummarizedExperiment/MultiAssayExperiment found in: ", rds_path)
  }

  stop("❌ Unsupported object type: ", paste(class(obj), collapse = "/"))
}


# --- choose input source (.rds preferred; csv fallback) ---
expr_file <- dataset$expr_file %||% NA
meta_file <- dataset$meta_file %||% NA
rds_file  <- if (!is.na(rds_override) && nzchar(rds_override)) rds_override else (dataset$rds_file %||% NA)

if (!is.na(rds_file) && file.exists(rds_file)) {
  message("[LOAD] Using RDS: ", rds_file)
  lst <- load_from_rds(rds_file, source_id = source_id)
  expr <- lst$expr
  meta <- lst$meta
} else if (!is.na(expr_file) && !is.na(meta_file) &&
           file.exists(expr_file) && file.exists(meta_file)) {
  message("[LOAD] Using CSVs: ", expr_file, " + ", meta_file)

  expr_df <- data.table::fread(expr_file) |> as.data.frame()

  # Robust gene-column handling
  gene_col <- NULL
  if ("Gene" %in% colnames(expr_df)) gene_col <- "Gene"
  if (is.null(gene_col)) gene_col <- colnames(expr_df)[1]

  rownames(expr_df) <- as.character(expr_df[[gene_col]])
  expr_df[[gene_col]] <- NULL

  expr <- as.matrix(expr_df)
  storage.mode(expr) <- "numeric"

  meta <- data.table::fread(meta_file) |> as.data.frame()
} else {
  stop("[ERROR] No .rds or .csv files found for ", dataset_name,
       " (rds_file=", rds_file, ", expr_file=", expr_file, ", meta_file=", meta_file, ")")
}

# --- sanity checks ---
if (is.function(expr)) stop("[BUG] expr is a function/closure after loading (exprs vs exprs(obj) bug).")
if (is.null(dim(expr)) || length(dim(expr)) != 2) {
  stop("[ERROR] expr is not a 2D matrix after loading for ", dataset_name,
       " | class=", paste(class(expr), collapse="/"),
       " | dim=", paste(dim(expr), collapse=" x "))
}
if (nrow(expr) == 0 || ncol(expr) == 0) {
  stop("[ERROR] expr has zero rows/cols for ", dataset_name,
       " | dim=", paste(dim(expr), collapse=" x "))
}
if (is.null(rownames(expr)) || length(rownames(expr)) == 0) {
  stop("[ERROR] expr has no rownames (genes) for ", dataset_name)
}

message("[LOAD] Expression matrix: ", nrow(expr), " genes × ", ncol(expr), " samples")

# ============================================================
# STEP 2: Clean + Filter
# ============================================================
rownames(expr) <- toupper(trimws(as.character(rownames(expr))))
expr <- expr[!is.na(rownames(expr)) & rownames(expr) != "?", , drop = FALSE]

# curatedOvarianData fields (when present)
if (!is.null(meta) && all(c("histological_type", "sample_type", "summarygrade") %in% colnames(meta))) {
  keep <- meta$histological_type == "ser" & meta$sample_type == "tumor" & meta$summarygrade == "high"
  keep[is.na(keep)] <- FALSE

  expr <- expr[, keep, drop = FALSE]
  meta <- meta[keep, , drop = FALSE]

  message("[Filter] Retained ", ncol(expr), " high-grade serous tumor samples.")
} else {
  message("[WARN] Missing histological_type/sample_type/summarygrade; skipping HGSOC filter.")
}

# Keep meta rownames aligned if possible
if (!is.null(meta) && nrow(meta) > 0 && !is.null(rownames(meta)) && all(colnames(expr) %in% rownames(meta))) {
  meta <- meta[colnames(expr), , drop = FALSE]
}

# ============================================================
# STEP 3: Align to single-cell reference (optional)
# ============================================================
ref_sce_path <- dataset$reference_sce %||% NULL
if (!is.null(ref_sce_path) && file.exists(ref_sce_path)) {
  message("[Align] Aligning genes to reference SCE: ", ref_sce_path)
  ref <- readRDS(ref_sce_path)

  ref_genes <- if ("Symbol" %in% colnames(SingleCellExperiment::rowData(ref))) {
    unique(na.omit(SingleCellExperiment::rowData(ref)$Symbol))
  } else if ("ENSEMBL" %in% colnames(SingleCellExperiment::rowData(ref))) {
    unique(na.omit(SingleCellExperiment::rowData(ref)$ENSEMBL))
  } else {
    rownames(ref)
  }

  ref_genes <- toupper(trimws(as.character(ref_genes)))
  common_genes <- intersect(rownames(expr), ref_genes)

  expr <- expr[common_genes, , drop = FALSE]
  message("[Align] Retained ", length(common_genes), " genes overlapping reference.")
}

# ============================================================
# STEP 4: Convert log2 intensities -> linear scale
# ============================================================
message("[Transform] Converting to linear scale with 2^x ...")
expr <- pmax(2^expr, 0)
expr[!is.finite(expr)] <- 0

# ============================================================
# STEP 5: Save
# ============================================================
expr_out <- cbind(Gene = rownames(expr), as.data.frame(expr, check.names = FALSE))
out_expr <- file.path(out_dir, paste0("bulk_data_", dataset_name, ".tsv"))
out_meta <- file.path(out_dir, paste0("bulk_meta_", dataset_name, ".tsv"))

data.table::fwrite(expr_out, out_expr, sep = "\t", quote = FALSE, row.names = FALSE)

# meta might be empty; still write a file for consistent downstream behavior
if (is.null(meta)) meta <- data.frame()
data.table::fwrite(meta, out_meta, sep = "\t", quote = FALSE, row.names = FALSE)

message("[OK] Saved expression -> ", out_expr)
message("[OK] Saved metadata   -> ", out_meta)
message("[DONE] ", dataset_name, " processed successfully.")
