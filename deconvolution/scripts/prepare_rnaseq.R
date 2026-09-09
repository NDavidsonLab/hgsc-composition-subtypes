#!/usr/bin/env Rscript
# ============================================================
# Prepare bulk expression dataset for deconvolution
#   - Supports curatedOvarianData ExpressionSet inputs (as before)
#   - Supports GEO Series inputs (GSE...) via GEOquery:
#       * tries Series Matrix (getGEO) first
#       * falls back to supplementary processed matrices (getGEOSuppFiles)
#
# Usage:
#   Rscript prepare_bulk_dataset.R <config.yml> <dataset_id> [source]
#
# Outputs (local_data_path/deconvolution_input):
#   - expression_<dataset_id>.tsv
#   - expression_meta_<dataset_id>.tsv
#   - <dataset_id>_eset_cleaned.rds   (if an ExpressionSet was available)
#   - GEO cache under local_data_path/geo_cache/<dataset_id>/
# ============================================================

suppressPackageStartupMessages({
  library(Biobase)
  library(data.table)
  library(dplyr)
  library(yaml)

  suppressWarnings(library(curatedOvarianData))
  suppressWarnings(library(GEOquery))
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript prepare_bulk_dataset.R <config.yml> <dataset_id>")

config_file <- args[1]
dataset_id  <- args[2]

params <- read_yaml(config_file)
data_path       <- params$data_path
local_data_path <- params$local_data_path

out_dir <- file.path(local_data_path, "deconvolution_input")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

master_gene_file <- file.path(local_data_path, "master_gene_list.tsv")
if (!file.exists(master_gene_file)) stop("❌ Missing master_gene_list.tsv — run make_master_gene_list.R first.")

geo_cache_dir <- if (!is.null(params$geo_cache_dir)) params$geo_cache_dir else file.path(local_data_path, "geo_cache")
dir.create(geo_cache_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------
# NON-PUBLIC local RNA-seq inputs
# -------------------------------
# Up top so relocating Schildkraut dataset is a 1-line edit
SCHILDKRAUT_SALMON_RDS <- "/local/storage/Stephanie/CU/HGSC_subtype_deconvolution/rna_seq_salmon_gene_quant_full_annotated.RDS"


# Only works if added in config
ensembl_to_symbol <- isTRUE(params$ensembl_to_symbol)

clean_ids <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "?", "NA")] <- NA_character_
  x <- toupper(x)
  x <- sub("\\.\\d+$", "", x)  # drop Ensembl version suffix
  x
}

maybe_map_ensembl_to_symbol <- function(ids) {
  ids <- clean_ids(ids)
  if (!ensembl_to_symbol) return(ids)

  frac <- mean(grepl("^ENSG", ids[!is.na(ids)]))
  if (!is.finite(frac) || frac < 0.5) return(ids)

  message("[MAP] Ensembl IDs detected; mapping to SYMBOL using org.Hs.eg.db")
  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    warning("[MAP] org.Hs.eg.db not installed; keeping Ensembl IDs as-is.")
    return(ids)
  }

  mapped <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = ids,
    keytype = "ENSEMBL",
    column = "SYMBOL",
    multiVals = "first"
  )
  mapped <- toupper(as.character(mapped))
  mapped[is.na(mapped) | mapped == ""] <- ids[is.na(mapped) | mapped == ""]
  mapped
}

# ---- curatedOD loader (as before) ----
load_curatedOD <- function(dataset_name) {
  rds_path <- file.path(data_path, "0_data/sce_objects", paste0(dataset_name, "_eset.rds"))
  if (file.exists(rds_path)) {
    message("[LOAD] curatedOD cached RDS: ", rds_path)
    return(readRDS(rds_path))
  }
  message("[LOAD] curatedOD from package: ", dataset_name)
  data(list = dataset_name, package = "curatedOvarianData", envir = environment())
  get(dataset_name, envir = environment())
}

# ---- Schildkraut loader ----
load_local_summarizedexperiment_multi <- function(dataset_id, params) {
  d <- params$datasets[[dataset_id]]

  if (is.null(d$rds_keys) || length(d$rds_keys) < 1) {
    stop("❌ ", dataset_id, " missing rds_keys[] in config.")
  }
  if (is.null(params$nonpublic_paths)) stop("❌ Missing nonpublic_paths in config.")
  if (is.null(d$origin_labels) || length(d$origin_labels) != length(d$rds_keys)) {
    stop("❌ ", dataset_id, " origin_labels must match length of rds_keys.")
  }

  assay_name  <- if (!is.null(d$assay) && nzchar(d$assay)) d$assay else "counts"
  origin_field <- if (!is.null(d$origin_field) && nzchar(d$origin_field)) d$origin_field else "origin"

  mats  <- vector("list", length(d$rds_keys))
  metas <- vector("list", length(d$rds_keys))

  for (i in seq_along(d$rds_keys)) {
    key <- d$rds_keys[[i]]
    lab <- d$origin_labels[[i]]

    if (is.null(params$nonpublic_paths[[key]])) stop("❌ nonpublic_paths missing key: ", key)
    fp <- params$nonpublic_paths[[key]]
    if (!file.exists(fp)) stop("❌ RDS not found: ", fp)

    obj <- readRDS(fp)
    if (!inherits(obj, "SummarizedExperiment")) {
      stop("❌ Expected SummarizedExperiment in ", fp, " but got: ", paste(class(obj), collapse = ", "))
    }

    anms <- SummarizedExperiment::assayNames(obj)
    if (!(assay_name %in% anms)) {
      stop("❌ Assay '", assay_name, "' not found in ", fp, ". Available: ", paste(anms, collapse = ", "))
    }

    mat <- as.matrix(SummarizedExperiment::assay(obj, assay_name))
    md  <- as.data.frame(SummarizedExperiment::colData(obj))

    if (is.null(colnames(mat))) stop("❌ No sample IDs (colnames) in assay for: ", fp)

    # Add race (or other) label from file origin
    md[[origin_field]] <- lab
    if (!("sample" %in% colnames(md))) md$sample <- colnames(mat)
    if (!("dataset" %in% colnames(md))) md$dataset <- dataset_id

    mats[[i]]  <- mat
    metas[[i]] <- md

    message("[LOAD] ", dataset_id, " | ", lab, " | ",
            nrow(mat), " genes × ", ncol(mat), " samples (", basename(fp), ")")
  }

  # Ensure sample IDs are unique across files
  s1 <- colnames(mats[[1]])
  for (i in 2:length(mats)) {
    ov <- intersect(s1, colnames(mats[[i]]))
    if (length(ov) > 0) stop("❌ Sample ID overlap across files; example: ", ov[1])
    s1 <- c(s1, colnames(mats[[i]]))
  }

  # Harmonize genes across files by intersection (safe)
  genes_common <- Reduce(intersect, lapply(mats, rownames))
  if (length(genes_common) == 0) stop("❌ No common genes across files for ", dataset_id)

  mats <- lapply(mats, function(m) m[genes_common, , drop = FALSE])

  expr <- do.call(cbind, mats)

  # Row-bind meta even if the two files have different metadata columns
  meta <- data.table::rbindlist(lapply(metas, data.table::as.data.table), fill = TRUE)
  meta <- as.data.frame(meta)

  # Align meta row order to expression columns
  if (!("sample" %in% colnames(meta))) meta$sample <- rownames(meta)
  meta <- meta[match(colnames(expr), meta$sample), , drop = FALSE]
  if (any(is.na(meta$sample))) stop("❌ Meta alignment failed for ", dataset_id)

  list(expr = expr, meta = meta)
}


# ---- GEO RAW.tar handler ----
is_fastq_like <- function(files) {
  any(grepl("\\.(fastq|fq)(\\.gz)?$", files, ignore.case = TRUE))
}

# PATCH: recognize RSEM genes.results(.gz)
is_rsem_genes_results <- function(files) {
  any(grepl("\\.genes\\.results(\\.gz)?$", basename(files), ignore.case = TRUE))
}

# A permissive "count-like" check (not used for candidate selection, but for triage)
is_count_like <- function(files) {
  any(grepl("(counts|count|featurecounts|htseq)", basename(files), ignore.case = TRUE)) ||
    any(grepl("\\.(txt|tsv|csv)(\\.gz)?$", files, ignore.case = TRUE)) ||
    is_rsem_genes_results(files)
}

# PATCH: robust fread for gz via zcat (handles .gz inside untar dir)
read_dt_any <- function(fp) {
  if (grepl("\\.gz$", fp, ignore.case = TRUE)) {
    tryCatch(fread(cmd = paste("zcat", shQuote(fp))), error = function(e) NULL)
  } else {
    tryCatch(fread(fp), error = function(e) NULL)
  }
}

read_count_table <- function(fp) {
  # attempts to read a 2+ column table: gene_id + value
  dt <- read_dt_any(fp)
  if (is.null(dt) || ncol(dt) < 2) return(NULL)

  cn <- colnames(dt)

  # PATCH: RSEM genes.results parser
  if (grepl("\\.genes\\.results(\\.gz)?$", basename(fp), ignore.case = TRUE)) {
    # RSEM typical columns: gene_id, length, effective_length, expected_count, TPM, FPKM
    if (!("gene_id" %in% cn)) return(NULL)
    count_col <- if ("expected_count" %in% cn) "expected_count" else if ("count" %in% cn) "count" else NA_character_
    if (is.na(count_col)) return(NULL)

    genes <- dt[["gene_id"]]
    vals  <- suppressWarnings(as.numeric(dt[[count_col]]))
    names(vals) <- clean_ids(genes)
    return(vals)
  }

  # drop common featureCounts extra cols if present; keep gene + one numeric column
  # featureCounts typical: Geneid Chr Start End Strand Length sample1 sample2...
  # HTSeq typical: gene  count
  gene_col <- 1
  gi <- which(tolower(cn) %in% c("gene", "geneid", "gene_id", "genes", "symbol", "hgnc_symbol", "ensembl"))
  if (length(gi)) gene_col <- gi[1]

  genes <- dt[[gene_col]]
  dt[[gene_col]] <- NULL

  # If multiple columns remain (featureCounts with multiple samples),
  # keep numeric columns only.
  num_cols <- which(sapply(dt, function(z) {
    is.numeric(z) || suppressWarnings(all(!is.na(as.numeric(z[1:min(50, length(z))]))))
  }))
  if (!length(num_cols)) return(NULL)

  # If there are many columns, assume already a matrix-like file (rare in RAW.tar)
  # and return it as matrix.
  if (length(num_cols) > 1) {
    mat <- as.matrix(dt[, ..num_cols])
    mode(mat) <- "numeric"
    rownames(mat) <- clean_ids(genes)
    return(mat)
  }

  # single-sample vector
  vals <- suppressWarnings(as.numeric(dt[[num_cols[1]]]))
  names(vals) <- clean_ids(genes)
  vals
}

merge_count_vectors <- function(vlist) {
  # vlist: named list of numeric vectors (gene->count)
  all_genes <- sort(unique(unlist(lapply(vlist, names))))
  mat <- matrix(0, nrow = length(all_genes), ncol = length(vlist),
                dimnames = list(all_genes, names(vlist)))
  for (i in seq_along(vlist)) {
    v <- vlist[[i]]
    v <- v[!is.na(names(v)) & names(v) != ""]
    mat[names(v), i] <- v
  }
  mat
}

load_geo_raw_tar_as_matrix <- function(gse_id) {
  gse_id <- toupper(gse_id)
  cache_dir <- file.path(geo_cache_dir, gse_id)
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

  message("[LOAD] GEO supp files: ", gse_id)
  GEOquery::getGEOSuppFiles(gse_id, makeDirectory = FALSE, baseDir = cache_dir)

  tar_fp <- file.path(cache_dir, paste0(gse_id, "_RAW.tar"))
  if (!file.exists(tar_fp)) {
    # sometimes GEO names differ; try any *_RAW.tar
    tars <- list.files(cache_dir, pattern = "_RAW\\.tar$", full.names = TRUE)
    if (length(tars) == 1) tar_fp <- tars[1]
  }
  if (!file.exists(tar_fp)) stop("❌ Did not find RAW tar in cache dir: ", cache_dir)

  untar_dir <- file.path(cache_dir, "untar")
  dir.create(untar_dir, recursive = TRUE, showWarnings = FALSE)
  message("[UNPACK] ", basename(tar_fp), " -> ", untar_dir)
  utils::untar(tar_fp, exdir = untar_dir)

  files <- list.files(untar_dir, recursive = TRUE, full.names = TRUE)
  if (!length(files)) stop("❌ TAR extracted no files? ", tar_fp)

  # quick triage
  if (is_fastq_like(files)) {
    stop(
      "❌ ", gse_id, "_RAW.tar appears to contain FASTQ/FQ files.\n",
      "You will need a quantification step (e.g., Salmon/STAR) to produce a gene×sample matrix,\n",
      "then point this pipeline at that processed matrix.\n",
      "Tip: add a Snakemake rule for salmon quant and then feed in gene counts/TPM."
    )
  }

  # PATCH: include RSEM genes.results(.gz) as candidates
  cand <- files[
    grepl("\\.(txt|tsv|csv)(\\.gz)?$", files, ignore.case = TRUE) |
      grepl("(counts|count|featurecounts|htseq)", basename(files), ignore.case = TRUE) |
      grepl("\\.genes\\.results(\\.gz)?$", basename(files), ignore.case = TRUE)
  ]

  if (!length(cand)) {
    stop(
      "❌ RAW.tar did not contain obvious count tables (.txt/.tsv/.csv, 'counts'/'htseq'/'featurecounts', or RSEM *.genes.results).\n",
      "Files present: ", paste(unique(head(basename(files), 50)), collapse = ", "),
      if (length(files) > 50) " ..." else ""
    )
  }

  message("[INFO] Trying ", length(cand), " candidate table files from RAW.tar")

  # strategy: assume one file = one sample (common), build list of vectors
  vlist <- list()
  for (fp in cand) {
    obj <- read_count_table(fp)
    if (is.null(obj)) next

    if (is.matrix(obj)) {
      # already gene x samples
      mat <- obj
      rownames(mat) <- maybe_map_ensembl_to_symbol(rownames(mat))
      meta <- data.frame(sample = colnames(mat), dataset = gse_id, stringsAsFactors = FALSE)
      return(list(expr = mat, meta = meta))
    } else {
      # vector
      # sample name from file name
      sname <- basename(fp)
      sname <- sub("\\.(txt|tsv|csv)(\\.gz)?$", "", sname, ignore.case = TRUE)
      sname <- sub("\\.genes\\.results(\\.gz)?$", "", sname, ignore.case = TRUE)  # PATCH: RSEM
      vlist[[sname]] <- obj
    }
  }

  if (!length(vlist)) stop("❌ Failed to parse any candidate files into counts vectors/matrices.")

  mat <- merge_count_vectors(vlist)
  rownames(mat) <- maybe_map_ensembl_to_symbol(rownames(mat))
  meta <- data.frame(sample = colnames(mat), dataset = gse_id, stringsAsFactors = FALSE)
  list(expr = mat, meta = meta)
}

# -------------------------------
# Decide load route
# -------------------------------
dataset_id_upper <- toupper(dataset_id)
is_geo <- grepl("^GSE\\d+$", dataset_id_upper)

dataset_mode <- NA_character_
if (!is.null(params$datasets) && !is.null(params$datasets[[dataset_id]]$mode)) {
  dataset_mode <- params$datasets[[dataset_id]]$mode
}

is_local_se_multi <- identical(dataset_mode, "local_rnaseq_summarizedexperiment_multi")

eset <- NULL
expr <- NULL
meta <- NULL

if (is_local_se_multi) {
  loc <- load_local_summarizedexperiment_multi(dataset_id, params)
  expr <- loc$expr
  meta <- loc$meta

} else if (!is_geo) {
  eset <- load_curatedOD(dataset_id)
  expr <- Biobase::exprs(eset)
  meta <- Biobase::pData(eset)

} else {
  geo <- load_geo_raw_tar_as_matrix(dataset_id_upper)
  expr <- geo$expr
  meta <- geo$meta
}

message("[INFO] Loaded ", nrow(expr), " genes × ", ncol(expr), " samples.")

# -------------------------------
# Gene cleanup + dedup
# -------------------------------
rownames(expr) <- clean_ids(rownames(expr))
keep <- !is.na(rownames(expr)) & rownames(expr) != "?"
expr <- expr[keep, , drop = FALSE]

# map IDs if needed
rownames(expr) <- maybe_map_ensembl_to_symbol(rownames(expr))

# dedup: keep row with highest mean
if (any(duplicated(rownames(expr)))) {
  rn <- rownames(expr)
  m  <- rowMeans(expr, na.rm = TRUE)
  o  <- order(rn, -m)
  expr <- expr[o, , drop = FALSE]
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
}

message("[INFO] Retained ", nrow(expr), " genes after cleanup/dedup.")

# -------------------------------
# Harmonize to master gene list
# -------------------------------
master_gene_list <- fread(master_gene_file)
ref_genes <- unique(clean_ids(master_gene_list$bulk_name))

common <- intersect(rownames(expr), ref_genes)
expr <- expr[common, , drop = FALSE]
message("[INFO] Retained ", nrow(expr), " overlapping genes with master list.")
if (nrow(expr) == 0) stop("❌ No overlapping genes found — check gene IDs / mapping!")

# -------------------------------
# Log detection
# -------------------------------
if (max(expr, na.rm = TRUE) < 25) {
  message("[TRANSFORM] Detected likely log-scaled data — converting to linear (2^x - 1).")
  expr <- 2^expr - 1
}
expr[!is.finite(expr)] <- 0
expr[expr < 0] <- 0

# -------------------------------
# Export
# -------------------------------
expr_out <- cbind(Gene = rownames(expr), as.data.frame(expr, check.names = FALSE))
out_expr <- file.path(out_dir, paste0("expression_", dataset_id, ".tsv"))
fwrite(expr_out, out_expr, sep = "\t", quote = FALSE, row.names = FALSE)

if (!is.null(meta) && nrow(meta) > 0) {
  meta2 <- as.data.frame(meta)
  if (!("sample" %in% colnames(meta2))) meta2$sample <- rownames(meta2)
  preferred <- intersect(c("sample", "race", "sample_type", "Subtype_mRNA", "vital_status", "days_to_death"), colnames(meta2))
  if (length(preferred) < 1) preferred <- colnames(meta2)
  meta_out_dt <- as.data.table(meta2[, preferred, drop = FALSE])
} else {
  meta_out_dt <- data.table(sample = colnames(expr), dataset = dataset_id)
}

out_meta <- file.path(out_dir, paste0("expression_meta_", dataset_id, ".tsv"))
fwrite(meta_out_dt, out_meta, sep = "\t", quote = FALSE, row.names = FALSE)

if (inherits(eset, "ExpressionSet")) {
  saveRDS(eset, file.path(out_dir, paste0(dataset_id, "_eset_cleaned.rds")))
  message("[SAVE] Saved cleaned ExpressionSet RDS → ", file.path(out_dir, paste0(dataset_id, "_eset_cleaned.rds")))
}

message("[SAVE] Saved expression matrix → ", out_expr)
message("[SAVE] Saved metadata table   → ", out_meta)
