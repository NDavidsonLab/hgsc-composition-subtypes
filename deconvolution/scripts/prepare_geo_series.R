#!/usr/bin/env Rscript
# ============================================================
# Prepare a GEO Series Matrix dataset for deconvolution
#
# Why this exists:
#   prepare_rnaseq.R routes ANY dataset whose id matches ^GSE\d+$ to
#   load_geo_raw_tar_as_matrix(), which downloads GSE_RAW.tar and expects
#   per-sample count tables. That is wrong for microarray series (the tar
#   holds IDAT/CEL files) and unnecessary for series that publish a
#   processed matrix. Its header claims "tries Series Matrix (getGEO)
#   first" but no getGEO() call exists in the file. This script is that
#   missing route.
#
# What it does:
#   1. Loads the Series Matrix via GEOquery::getGEO
#   2. HARD-GATES on expression scale - refuses two-colour or gene-centred
#      data before it can reach InstaPrism (see config: scale_guard)
#   3. Applies a config-driven HGSC filter (GEO pData field names are
#      dataset-specific, so they cannot be hardcoded the way
#      curatedOvarianData's harmonised names can)
#   4. Harmonises genes to master_gene_list.tsv
#   5. Back-transforms log2 -> linear and writes the same outputs as
#      prepare_rnaseq.R so everything downstream is unchanged
#
# Usage:
#   Rscript prepare_geo_series.R <config.yml> <dataset_id>
#
# Outputs (local_data_path/deconvolution_input):
#   - expression_<dataset_id>.tsv
#   - expression_meta_<dataset_id>.tsv
#
# UNTESTED - written without network access to GEO. Expect to adjust
# field names on first run; that is what inspect_only mode is for.
# ============================================================

suppressPackageStartupMessages({
  library(Biobase)
  library(data.table)
  library(yaml)
  suppressWarnings(library(GEOquery))
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript prepare_geo_series.R <config.yml> <dataset_id>")

config_file <- args[1]
dataset_id  <- args[2]

params <- yaml::read_yaml(config_file)
d      <- params$datasets[[dataset_id]]
if (is.null(d)) stop("Dataset not in config: ", dataset_id)

local_data_path <- params$local_data_path
out_dir <- file.path(local_data_path, "deconvolution_input")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

geo_cache_dir <- params$geo_cache_dir %||% file.path(local_data_path, "geo_cache")
dir.create(geo_cache_dir, recursive = TRUE, showWarnings = FALSE)

master_gene_file <- file.path(local_data_path, "master_gene_list.tsv")
if (!file.exists(master_gene_file)) {
  stop("Missing master_gene_list.tsv - run make_master_gene_list.R first.")
}

gse_id       <- toupper(d$gse_id %||% dataset_id)
inspect_only <- isTRUE(d$inspect_only)
allow_supp   <- isTRUE(d$allow_supp_fallback)

# Shared with clean-up logic in prepare_rnaseq.R - keep identical
clean_ids <- function(x) {
  x <- as.character(x); x <- trimws(x)
  x[x %in% c("", "?", "NA")] <- NA_character_
  x <- toupper(x)
  sub("\\.\\d+$", "", x)
}

# ============================================================
# STEP 1: Load the Series Matrix
# ============================================================
message("[GEO] Fetching Series Matrix for ", gse_id)
gse_list <- GEOquery::getGEO(gse_id, GSEMatrix = TRUE, destdir = geo_cache_dir,
                             AnnotGPL = FALSE, getGPL = TRUE)

if (!length(gse_list)) stop("getGEO returned nothing for ", gse_id)

if (length(gse_list) > 1) {
  message("[GEO] ", length(gse_list), " platforms found: ",
          paste(names(gse_list), collapse = ", "))
  sel <- d$source_id %||% NULL
  if (!is.null(sel)) {
    hit <- grep(sel, names(gse_list), fixed = TRUE)
    if (!length(hit)) stop("source_id '", sel, "' matched no platform in ", gse_id)
    eset <- gse_list[[hit[1]]]
    message("[GEO] Using platform by source_id: ", names(gse_list)[hit[1]])
  } else {
    # deterministic: largest sample count, ties broken by name
    n <- vapply(gse_list, ncol, integer(1))
    pick <- order(-n, names(gse_list))[1]
    eset <- gse_list[[pick]]
    message("[GEO] No source_id given; using largest platform: ",
            names(gse_list)[pick], " (", n[pick], " samples)")
    message("[GEO] Set source_id in config to pin this deterministically.")
  }
} else {
  eset <- gse_list[[1]]
}

expr <- Biobase::exprs(eset)
meta <- Biobase::pData(eset)

if (nrow(expr) == 0 || ncol(expr) == 0) {
  if (allow_supp) {
    stop("Series Matrix for ", gse_id, " has an empty expression matrix.\n",
         "This is normal for RNA-seq series that publish counts as a\n",
         "supplementary file. Download the supplementary count table:\n",
         "  GEOquery::getGEOSuppFiles('", gse_id, "', baseDir='", geo_cache_dir, "')\n",
         "then add it to config as an explicit expr_file and switch this\n",
         "dataset to a matrix-file mode. Sample metadata from pData()\n",
         "above is still usable and has been left in the cache.")
  }
  stop("Empty expression matrix for ", gse_id, " and allow_supp_fallback is false.")
}

message("[GEO] Loaded ", nrow(expr), " features x ", ncol(expr), " samples")

# ============================================================
# STEP 2: Inspect mode - print what is available, then stop
# ============================================================
scale_flags <- function(ex) {
  ex <- ex[is.finite(rowSums(ex, na.rm = TRUE)), , drop = FALSE]
  vals <- as.numeric(ex); vals <- vals[is.finite(vals)]
  gene_med <- apply(ex, 1, median, na.rm = TRUE)
  list(
    pct_negative  = round(100 * mean(vals < 0), 1),
    min_val       = round(min(vals), 2),
    max_val       = round(max(vals), 2),
    gene_med_mean = round(mean(gene_med), 2),
    gene_med_iqr  = round(IQR(gene_med, na.rm = TRUE), 2)
  )
}

f <- scale_flags(expr)
chan <- if ("channel_count" %in% colnames(meta)) unique(as.character(meta$channel_count)) else "unknown"

message("\n=== SCALE DIAGNOSTICS: ", gse_id, " ===")
message("  channel_count : ", paste(chan, collapse = ", "), "   (want: 1)")
message("  value range   : ", f$min_val, " to ", f$max_val)
message("  pct negative  : ", f$pct_negative, "%")
message("  gene-median mean / IQR : ", f$gene_med_mean, " / ", f$gene_med_iqr)

if (inspect_only) {
  message("\n=== pData COLUMNS (", ncol(meta), ") ===")
  for (cn in colnames(meta)) {
    u <- unique(as.character(meta[[cn]]))
    if (length(u) > 1 && length(u) <= 12) {
      message("  ", cn, "  ->  ", paste(head(u, 12), collapse = " | "))
    } else if (length(u) > 12) {
      message("  ", cn, "  ->  <", length(u), " distinct values> e.g. ",
              paste(head(u, 3), collapse = " | "))
    }
  }
  message("\n[INSPECT] inspect_only is true - stopping before any output is written.")
  message("[INSPECT] Fill in hgsc_filter / survival_fields in config, then set")
  message("[INSPECT] inspect_only: false and re-run.")
  quit(save = "no", status = 0)
}

# ============================================================
# STEP 3: Scale guard - refuse two-colour / centred data
# ============================================================
guard <- params$scale_guard %||% list(max_pct_negative = 10,
                                      min_gene_median_iqr = 1.0,
                                      enforce = TRUE)

if (isTRUE(guard$enforce)) {
  bad <- character(0)
  if (f$pct_negative > (guard$max_pct_negative %||% 10)) {
    bad <- c(bad, sprintf("%.1f%% negative values (limit %.1f%%)",
                          f$pct_negative, guard$max_pct_negative %||% 10))
  }
  if (f$gene_med_iqr < (guard$min_gene_median_iqr %||% 1.0)) {
    bad <- c(bad, sprintf("per-gene median IQR %.2f (limit %.2f) - data look centred",
                          f$gene_med_iqr, guard$min_gene_median_iqr %||% 1.0))
  }
  if (identical(chan, "2")) bad <- c(bad, "GEO reports channel_count = 2 (two-colour array)")

  if (length(bad)) {
    stop("SCALE GUARD FAILED for ", gse_id, ":\n  - ",
         paste(bad, collapse = "\n  - "),
         "\n\nBack-transforming this data with 2^x yields fold-change against a\n",
         "reference, not transcript abundance. BayesPrism/InstaPrism requires\n",
         "cross-gene comparability within a sample. This is the same failure\n",
         "mode as GSE32062 and GSE49997. Do not override without a reason you\n",
         "can write into the Methods.")
  }
  message("[GUARD] Passed.")
}

# ============================================================
# STEP 4: HGSC filter (config-driven)
# ============================================================
hgsc_filter <- d$hgsc_filter %||% NULL

if (is.null(hgsc_filter)) {
  message("[WARN] ================================================")
  message("[WARN] No hgsc_filter defined for ", dataset_id, ".")
  message("[WARN] ALL ", ncol(expr), " samples retained, including any")
  message("[WARN] non-serous, low-grade, or normal tissue.")
  message("[WARN] This will silently inflate your N. Define hgsc_filter.")
  message("[WARN] ================================================")
} else {
  keep <- rep(TRUE, ncol(expr))
  for (flt in hgsc_filter) {
    fld <- flt$field
    if (!(fld %in% colnames(meta))) {
      stop("hgsc_filter field '", fld, "' not in pData for ", gse_id,
           ".\nAvailable: ", paste(colnames(meta), collapse = ", "))
    }
    v <- tolower(trimws(as.character(meta[[fld]])))
    want <- tolower(trimws(as.character(flt$values)))
    # substring match: GEO characteristics fields are often free text
    hit <- vapply(v, function(x) any(vapply(want, function(w) grepl(w, x, fixed = TRUE), logical(1))), logical(1))
    hit[is.na(hit)] <- FALSE
    message("[Filter] ", fld, " in {", paste(want, collapse = ", "), "} -> ",
            sum(hit), "/", length(hit), " samples")
    keep <- keep & hit
  }
  expr <- expr[, keep, drop = FALSE]
  meta <- meta[keep, , drop = FALSE]
  message("[Filter] Retained ", ncol(expr), " HGSC samples.")
  if (ncol(expr) == 0) stop("HGSC filter removed every sample - check field values.")
}

# ============================================================
# STEP 5: Gene IDs -> symbols, dedup, harmonise to master list
# ============================================================
# Series Matrix rownames are probe IDs. Map via the GPL feature table.
fd <- Biobase::fData(eset)
sym_col <- intersect(c("Symbol", "GENE_SYMBOL", "gene_symbol", "Gene symbol",
                       "Gene Symbol", "ILMN_Gene", "SYMBOL"), colnames(fd))

if (length(sym_col)) {
  message("[MAP] Mapping probes to symbols via fData column: ", sym_col[1])
  sym <- clean_ids(fd[rownames(expr), sym_col[1]])
  ok <- !is.na(sym)
  expr <- expr[ok, , drop = FALSE]
  rownames(expr) <- sym[ok]
} else {
  message("[WARN] No symbol column in fData (have: ",
          paste(head(colnames(fd), 15), collapse = ", "),
          "). Assuming rownames are already gene identifiers.")
  rownames(expr) <- clean_ids(rownames(expr))
  expr <- expr[!is.na(rownames(expr)), , drop = FALSE]
}

# dedup: keep the probe with highest mean signal (matches prepare_rnaseq.R)
if (any(duplicated(rownames(expr)))) {
  rn <- rownames(expr); m <- rowMeans(expr, na.rm = TRUE)
  expr <- expr[order(rn, -m), , drop = FALSE]
  expr <- expr[!duplicated(rownames(expr)), , drop = FALSE]
}
message("[INFO] ", nrow(expr), " genes after mapping/dedup.")

master <- data.table::fread(master_gene_file)
ref_genes <- unique(clean_ids(master$bulk_name))
common <- intersect(rownames(expr), ref_genes)
expr <- expr[common, , drop = FALSE]
message("[INFO] ", nrow(expr), " genes overlapping master gene list.")
if (nrow(expr) == 0) stop("No overlap with master gene list - check ID mapping.")

# ============================================================
# STEP 6: log2 -> linear
# ============================================================
# NOTE: prepare_curatedOD_microarray_local.R uses 2^x; prepare_rnaseq.R
# uses 2^x - 1. For log2 intensities 2^x is correct (there is no +1 to
# undo), so this matches the microarray route. See PIPELINE_NOTES.md.
if (max(expr, na.rm = TRUE) < 25) {
  message("[TRANSFORM] Values look log2-scaled; converting with 2^x.")
  expr <- 2^expr
} else {
  message("[TRANSFORM] Values already on a linear scale; leaving as-is.")
}
expr[!is.finite(expr)] <- 0
expr[expr < 0] <- 0

# ============================================================
# STEP 7: Write outputs (same names/shape as prepare_rnaseq.R)
# ============================================================
expr_out <- cbind(Gene = rownames(expr), as.data.frame(expr, check.names = FALSE))
out_expr <- file.path(out_dir, paste0("expression_", dataset_id, ".tsv"))
data.table::fwrite(expr_out, out_expr, sep = "\t", quote = FALSE, row.names = FALSE)

meta2 <- as.data.frame(meta)
meta2$sample  <- colnames(expr)
meta2$dataset <- dataset_id

sf <- d$survival_fields %||% NULL
if (!is.null(sf)) {
  if (!is.null(sf$time)   && sf$time   %in% colnames(meta2)) {
    meta2$surv_time <- suppressWarnings(as.numeric(as.character(meta2[[sf$time]])))
  }
  if (!is.null(sf$status) && sf$status %in% colnames(meta2)) {
    ev <- tolower(trimws(as.character(meta2[[sf$status]])))
    want <- tolower(as.character(sf$status_event_values %||% c("1", "dead", "deceased")))
    meta2$surv_event <- as.integer(ev %in% want)
  }
  message("[SURV] surv_time / surv_event added where fields resolved.")
} else {
  message("[WARN] No survival_fields for ", dataset_id,
          " - this dataset cannot enter the survival models yet.")
}

keep_cols <- unique(c("sample", "dataset", "surv_time", "surv_event",
                      unlist(d$extra_fields %||% character(0)),
                      colnames(meta2)))
keep_cols <- intersect(keep_cols, colnames(meta2))

out_meta <- file.path(out_dir, paste0("expression_meta_", dataset_id, ".tsv"))
data.table::fwrite(as.data.table(meta2[, keep_cols, drop = FALSE]),
                   out_meta, sep = "\t", quote = FALSE, row.names = FALSE)

message("[SAVE] ", out_expr)
message("[SAVE] ", out_meta)
message("[DONE] ", dataset_id, ": ", nrow(expr), " genes x ", ncol(expr), " samples.")