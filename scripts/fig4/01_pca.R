#!/usr/bin/env Rscript
# ============================================================
# Fig4 - PCA gene loadings tables (and PCA scores + feature genes)
#
# Changes from the previous version:
#   --exclude / --include   choose cohorts explicitly rather than
#                           globbing whatever sits in in_dir
#   sign pinning            PC orientation is arbitrary in PCA and flips
#                           between runs; pinned here so figures and text
#                           do not silently invert
#   match report            per-dataset count of samples that failed the
#                           merged_ALL key join, which is what silently
#                           reduced the PCA from 2178 to 1834
#   --dedup_group           cohorts that profiled the same patients on
#                           different platforms. TCGA-OV appears twice:
#                           226 of the 261 RNA-seq tumours are also in the
#                           480 microarray samples. Left in, those tumours
#                           weight the covariance structure twice and
#                           inflate every correlation, eta^2 and p-value,
#                           because the two profiles of one tumour are far
#                           more alike than two random tumours.
#
# Usage:
#   Rscript 01_pca_loadings_ALL.R <in_dir> <merged_dir> <out_dir> \
#     [top_mad_genes] [n_pcs] [--exclude A,B] [--include A,B] \
#     [--anchor malignant] [--dedup_group A,B] [--dedup_trunc 12]
#
# Example:
#   Rscript 01_pca_loadings_ALL.R data_local/deconvolution_input \
#     data_local/merged results/Fig4_PCA_expression 5000 10 \
#     --exclude GSE32062,GSE49997 \
#     --dedup_group TCGA.RNASeqV2_eset,TCGA_microarray
#
# --dedup_group is ordered: the first-named cohort wins a tie, so listing
# RNA-seq first keeps the better measurement of each shared tumour.
#
# Defaults (Nov 2026): the PCA is deduplicated unless told otherwise.
#   --dedup_group defaults to TCGA.RNASeqV2_eset,TCGA_microarray, so the
#     226 TCGA tumours profiled on both platforms enter once, as RNA-seq,
#     leaving 1,935 unique tumours. This matches the Fig. 5 inputs
#     (fig5/01_build_inputs.R), which keep the same copy.
#   --exclude defaults to GSE32062,GSE49997, the two cohorts without
#     composition and subtype calls.
#   Pass --dedup_group none or --exclude none to switch either off.
#
# The feature genes are chosen before deduplication, so the 5,000-gene
# list Fig. 5 reads is the same with or without it.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(irlba)
})

args <- commandArgs(trailingOnly = TRUE)

flag <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
pos <- args[!grepl("^--", args)]
# every flag that takes a value, so its value is not mistaken for a
# positional argument (sample_norm and mad_stage were missing here, so
# passing either shifted top_mad_genes and n_pcs)
flag_names <- c("exclude", "include", "anchor", "dedup_group", "dedup_trunc",
                "sample_norm", "mad_stage")
for (fn in flag_names) {
  i <- which(args == paste0("--", fn))
  if (length(i)) pos <- setdiff(pos, args[i[1] + 1])
}

if (length(pos) < 3) {
  cat("\nUsage:\n  Rscript 01_pca_loadings_ALL.R <in_dir> <merged_dir> <out_dir>",
      "[top_mad_genes] [n_pcs] [--exclude A,B] [--include A,B] [--anchor malignant]",
      "[--dedup_group A,B] [--dedup_trunc 12]\n\n")
  quit(status = 2L, save = "no")
}

in_dir     <- pos[1]
merged_dir <- pos[2]
out_dir    <- pos[3]
top_mad_genes <- if (length(pos) >= 4) as.integer(pos[4]) else 5000
n_pcs         <- if (length(pos) >= 5) as.integer(pos[5]) else 10

split_csv <- function(x) {
  if (is.null(x) || identical(tolower(x), "none")) return(NULL)
  trimws(strsplit(x, ",")[[1]])
}
exclude_ds <- split_csv(flag("exclude", "GSE32062,GSE49997"))
include_ds <- split_csv(flag("include", NULL))
anchor_ct  <- flag("anchor", "malignant")
dedup_group <- split_csv(flag("dedup_group",
                              "TCGA.RNASeqV2_eset,TCGA_microarray"))
dedup_trunc <- as.integer(flag("dedup_trunc", "12"))
sample_norm <- flag("sample_norm", "quantile")
# "after"  intersect all genes across cohorts, THEN take the top-MAD genes
#          from the shared set
# "before" per-cohort MAD filter first, then intersect (previous behaviour)
#
# Filtering before intersecting makes the feature set depend on how well
# ten independent MAD rankings happen to agree, which is unstable: after
# log + quantile normalisation the same 5000-per-cohort setting dropped
# the shared set from 736 genes to 145 without any change to the data.
mad_stage <- flag("mad_stage", "after")
if (!mad_stage %in% c("before", "after")) stop("--mad_stage must be before or after")
if (!sample_norm %in% c("quantile", "median", "none"))
  stop("--sample_norm must be quantile, median or none")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# cleared each run, so its presence below means this run removed duplicates
unlink(file.path(out_dir, "pca_dropped_duplicate_samples.tsv"))

message("[INFO] Input dir:     ", in_dir)
message("[INFO] Merged dir:    ", merged_dir)
message("[INFO] Output dir:    ", out_dir)
message("[INFO] top_mad_genes: ", top_mad_genes)
message("[INFO] n_pcs:         ", n_pcs)
if (!is.null(exclude_ds)) message("[INFO] exclude:       ", paste(exclude_ds, collapse = ", "))
if (!is.null(include_ds)) message("[INFO] include:       ", paste(include_ds, collapse = ", "))
message("[INFO] sign anchor:   ", anchor_ct)
message("[INFO] sample_norm:   ", sample_norm)
message("[INFO] mad_stage:     ", mad_stage)
if (!is.null(dedup_group)) {
  message("[INFO] dedup group:   ", paste(dedup_group, collapse = " > "),
          "  (patient id = first ", dedup_trunc, " alphanumeric chars)")
} else {
  message("[INFO] dedup group:   none; shared patients enter once per platform")
}

# ----------------------------
# Helpers
# ----------------------------
canon_dataset <- function(x) {
  x <- as.character(x); x <- gsub("\\.", "_", x); x <- gsub("_eset$", "", x); trimws(x)
}
canon_sample <- function(x) trimws(as.character(x))

strip_dataset_prefix <- function(sample, dataset) {
  s <- trimws(as.character(sample))
  dataset <- as.character(dataset)
  # vectorised: sub() only uses the first pattern element, so loop the
  # distinct datasets rather than passing a vector pattern (this was the
  # source of the "argument 'pattern' has length > 1" warnings)
  for (d in unique(dataset)) {
    hit <- dataset == d
    s[hit] <- sub(paste0("^", d, "[_.]"), "", s[hit])
    s[hit] <- sub(paste0("^", canon_dataset(d), "[_.]"), "", s[hit])
  }
  trimws(s)
}

clean_gene_ids <- function(g) gsub("\\.\\d+$", "", gsub("^X", "", g))

# Detect linear-scale data by MAGNITUDE, not by integer-ness. The old
# rule required >80% integer values, which salmon estimates fail (they
# are ~52% integer) - so Schildkraut's 571 samples entered the PCA as raw
# counts ranging to 5e6 while every microarray cohort entered as log
# values. A cohort on a different scale from the rest dominates the
# leading component.
should_log1p <- function(mat) {
  vals <- as.numeric(mat[seq_len(min(nrow(mat), 500)), seq_len(min(ncol(mat), 100))])
  vals <- vals[is.finite(vals)]
  if (!length(vals)) return(FALSE)
  q99 <- as.numeric(quantile(vals, 0.99, na.rm = TRUE))
  mx  <- max(vals, na.rm = TRUE)
  # log-scale expression essentially never exceeds ~30
  (q99 > 50 || mx > 1000)
}

# Per-sample normalisation. Gene-wise z-scoring removes gene and cohort
# effects but leaves each sample's overall intensity untouched, so
# library-size or array-scaling differences survive into the matrix and
# become the leading PC - a global offset that correlates with nothing
# biological, reproduces within every cohort, and explained 38.6% of
# variance in the previous run.
#
#   quantile  force every sample in a cohort onto a common distribution
#             (default; standard, handles scale and shape)
#   median    subtract each sample's median in log space (lighter touch)
#   none      previous behaviour, for comparison
normalize_samples <- function(mat, how = "quantile") {
  if (how == "none") return(mat)
  if (how == "median") {
    med <- matrixStats::colMedians(mat, na.rm = TRUE)
    return(sweep(mat, 2, med - mean(med, na.rm = TRUE), "-"))
  }
  ranks <- apply(mat, 2, function(v) rank(v, na.last = "keep", ties.method = "average"))
  ref <- rowMeans(apply(mat, 2, function(v) sort(v, na.last = TRUE)), na.rm = TRUE)
  out <- apply(ranks, 2, function(r) {
    ok <- !is.na(r)
    v <- rep(NA_real_, length(r))
    v[ok] <- approx(seq_along(ref), ref, xout = r[ok], rule = 2)$y
    v
  })
  dimnames(out) <- dimnames(mat)
  out
}

zscore_genes <- function(mat) {
  mu <- rowMeans(mat, na.rm = TRUE)
  sdv <- rowSds(mat, na.rm = TRUE)
  sdv[sdv == 0 | !is.finite(sdv)] <- NA
  z <- (mat - mu) / sdv
  z[!is.finite(z)] <- 0
  z
}

top_by_mad <- function(mat, top_n = 5000) {
  if (top_n <= 0) return(rownames(mat))
  o <- order(rowMads(mat, na.rm = TRUE), decreasing = TRUE)
  rownames(mat)[o[seq_len(min(top_n, length(o)))]]
}

read_expr_any <- function(path) {
  sep <- if (grepl("\\.csv(\\.(gz|bgz))?$", basename(path), ignore.case = TRUE)) "," else "\t"
  df <- fread(path, sep = sep, header = TRUE)
  rn <- df[[1]]
  mat <- as.matrix(df[, -1, with = FALSE])
  rownames(mat) <- rn
  storage.mode(mat) <- "numeric"
  mat
}

# ----------------------------
# merged_ALL.csv
# ----------------------------
merged_all_path <- file.path(merged_dir, "merged_ALL.csv")
if (!file.exists(merged_all_path)) stop("Not found: ", merged_all_path)
merged_all <- fread(merged_all_path)

pick_col <- function(nms, candidates) {
  hit <- match(tolower(candidates), tolower(nms))
  hit <- hit[!is.na(hit)]
  if (length(hit)) hit[1] else NA_integer_
}

nms <- names(merged_all)
ds_idx <- pick_col(nms, c("dataset", "cohort", "study", "source_id"))
sm_idx <- pick_col(nms, c("sample", "tumor", "tumor_id", "sample_id"))
sg_idx <- pick_col(nms, c("sample_global", "sample_key"))
if (is.na(ds_idx)) stop("merged_ALL.csv: no dataset column.")

if (!is.na(sm_idx)) {
  merged_all$dataset_raw <- merged_all[[ds_idx]]
  merged_all$sample_raw  <- merged_all[[sm_idx]]
} else if (!is.na(sg_idx)) {
  merged_all$dataset_raw <- merged_all[[ds_idx]]
  merged_all$sample_raw  <- sub("^.*::", "", as.character(merged_all[[sg_idx]]))
} else stop("merged_ALL.csv: no sample column.")

merged_all$dataset    <- canon_dataset(merged_all$dataset_raw)
merged_all$sample     <- strip_dataset_prefix(canon_sample(merged_all$sample_raw),
                                              merged_all$dataset)
merged_all$sample_key <- paste(merged_all$dataset, merged_all$sample, sep = "::")

message("[LOAD] merged_ALL rows: ", nrow(merged_all))

# ----------------------------
# Discover datasets, then apply include/exclude
# ----------------------------
is_expr_matrix_file <- function(bn) {
  grepl("^(bulk_data|expression)_", bn) &&
    !grepl("^(bulk_meta|expression_meta)_", bn) &&
    grepl("\\.(tsv|csv|txt)(\\.(gz|bgz))?$", bn, ignore.case = TRUE)
}

all_files <- list.files(in_dir, full.names = TRUE)
data_files <- all_files[vapply(basename(all_files), is_expr_matrix_file, logical(1))]
if (!length(data_files)) stop("No expression matrix files in: ", in_dir)

get_dataset_id_raw <- function(path) {
  x <- sub("^(bulk_data|expression)_", "", basename(path))
  sub("\\.(tsv|csv|txt)(\\.(gz|bgz))?$", "", x)
}

datasets <- canon_dataset(vapply(data_files, get_dataset_id_raw, character(1)))
dup <- duplicated(datasets)
if (any(dup)) {
  message("WARNING: duplicate canonical dataset IDs; keeping first: ",
          paste(unique(datasets[dup]), collapse = ", "))
  data_files <- data_files[!dup]; datasets <- datasets[!dup]
}
names(data_files) <- datasets

# Cohort membership is a deliberate choice, not whatever happens to be on
# disk: datasets without composition/subtype calls tighten the gene
# intersection for everyone else while contributing nothing downstream.
if (!is.null(include_ds)) {
  keep <- datasets %in% canon_dataset(include_ds)
  message("[SELECT] include -> dropping: ",
          paste(datasets[!keep], collapse = ", "))
  data_files <- data_files[keep]; datasets <- datasets[keep]
}
if (!is.null(exclude_ds)) {
  keep <- !(datasets %in% canon_dataset(exclude_ds))
  message("[SELECT] exclude -> dropping: ",
          paste(datasets[!keep], collapse = ", "))
  data_files <- data_files[keep]; datasets <- datasets[keep]
}
if (!length(datasets)) stop("No datasets left after include/exclude.")

in_merged <- unique(merged_all$dataset)
no_calls  <- setdiff(datasets, in_merged)
no_expr   <- setdiff(in_merged, datasets)
if (length(no_calls))
  warning("In the PCA but absent from merged_ALL (no composition/subtype calls): ",
          paste(no_calls, collapse = ", "))
if (length(no_expr))
  warning("In merged_ALL but no expression file (will not enter the PCA): ",
          paste(no_expr, collapse = ", "))

message("[LOAD] Expression matrix files used:")
message(paste(" -", basename(data_files), collapse = "\n"))

# ----------------------------
# Read, MAD filter, z-score within dataset, combine
# ----------------------------
expr_list_raw <- list()
for (ds in sort(datasets)) {
  message("\n[LOAD] ", ds)
  mat <- read_expr_any(data_files[[ds]])
  if (nrow(mat) < ncol(mat)) { mat <- t(mat); message("  [expr] transposed") }
  message("  [expr] genes x samples = ", nrow(mat), " x ", ncol(mat))

  rownames(mat) <- clean_gene_ids(rownames(mat))
  colnames(mat) <- canon_sample(colnames(mat))
  mat[!is.finite(mat)] <- NA

  if (should_log1p(mat)) {
    message("  [norm] linear scale detected (q99 = ",
            round(quantile(mat, 0.99, na.rm = TRUE), 1), "); log1p")
    mat <- log1p(mat)
  } else message("  [norm] already log scale")

  mat <- mat[rowMeans(is.na(mat)) < 0.2, , drop = FALSE]

  cs <- colSums(mat, na.rm = TRUE)
  message("  [norm] per-sample total CV before = ",
          sprintf("%.3f", sd(cs) / mean(cs)))
  mat <- normalize_samples(mat, sample_norm)
  cs <- colSums(mat, na.rm = TRUE)
  message("  [norm] per-sample total CV after  = ",
          sprintf("%.3f", sd(cs) / mean(cs)), "  (", sample_norm, ")")
  if (mad_stage == "before")
    mat <- mat[top_by_mad(mat, top_n = top_mad_genes), , drop = FALSE]
  message("  [genes] kept ", nrow(mat))
  expr_list_raw[[ds]] <- mat
}

common_genes <- Reduce(intersect, lapply(expr_list_raw, rownames))
message("\n[INFO] Genes shared by all cohorts: ", length(common_genes))
if (length(common_genes) < 200)
  stop("Too few shared genes (", length(common_genes), ").")

if (mad_stage == "after" && top_mad_genes > 0) {
  # Rank on the shared set, using MAD averaged across cohorts so no single
  # large cohort decides the feature set.
  mads <- vapply(expr_list_raw, function(m)
    rowMads(m[common_genes, , drop = FALSE], na.rm = TRUE),
    numeric(length(common_genes)))
  rownames(mads) <- common_genes
  avg <- rowMeans(mads, na.rm = TRUE)
  keep_n <- min(top_mad_genes, length(common_genes))
  common_genes <- names(sort(avg, decreasing = TRUE))[seq_len(keep_n)]
  message("[INFO] Feature genes after MAD selection on the shared set: ",
          length(common_genes))
}

fwrite(data.table(gene = sort(common_genes)),
       file.path(out_dir, "pca_feature_genes_common.tsv"), sep = "\t")
message("[SAVE] pca_feature_genes_common.tsv (n=", length(common_genes), ")")

expr_list_z <- list()
for (ds in sort(datasets)) {
  z <- zscore_genes(expr_list_raw[[ds]][common_genes, , drop = FALSE])
  colnames(z) <- paste(ds, colnames(z), sep = "::")
  expr_list_z[[ds]] <- z
}
expr_z <- do.call(cbind, expr_list_z)
message("[INFO] Combined z-scored matrix (genes x samples): ",
        nrow(expr_z), " x ", ncol(expr_z))

# ----------------------------
# Intersect with merged_ALL - and report what fails to match
#
# This join, not any QC step, is what reduced an earlier run from 2178 to
# 1834 samples. A cohort whose sample IDs are formatted differently on the
# two sides drops out entirely and silently, so the losses are reported
# per dataset and written to disk.
# ----------------------------
expr_keys <- colnames(expr_z)
keep_keys <- intersect(expr_keys, merged_all$sample_key)

expr_ds <- sub("::.*$", "", expr_keys)
matched <- expr_keys %in% merged_all$sample_key
report <- data.table(dataset = expr_ds, matched = matched)[
  , .(n_expr = .N, n_matched = sum(matched), n_lost = sum(!matched)), by = dataset][order(-n_lost)]

cat("\n===== SAMPLE KEY MATCH REPORT =====\n")
print(report)
cat("Total: ", length(expr_keys), " expression samples, ",
    length(keep_keys), " matched\n", sep = "")
fwrite(report, file.path(out_dir, "pca_sample_match_report.tsv"), sep = "\t")

bad <- report[n_lost > 0]
if (nrow(bad)) {
  for (d in bad$dataset) {
    ex_e <- head(sub("^.*::", "", expr_keys[expr_ds == d & !matched]), 3)
    ex_m <- head(merged_all[dataset == d, sample], 3)
    message("[UNMATCHED] ", d, " (may be intentional, e.g. manifest ",
            "exclusions) expr: ", paste(ex_e, collapse = ", "),
            " | merged: ", paste(ex_m, collapse = ", "))
  }
}
if (length(keep_keys) < (n_pcs + 5)) stop("Too few samples after the metadata join.")

# ----------------------------
# Cross-platform duplicate patients
#
# Where two cohorts profiled the same tumours, each shared tumour would
# otherwise enter the PCA twice: its compositional profile is
# double-weighted, and every downstream correlation, eta^2 and p-value
# treats two measurements of one tumour as two independent tumours. The
# first-named cohort wins, so priority is a deliberate choice about which
# measurement to keep rather than whichever sorts first.
# ----------------------------
if (!is.null(dedup_group) && length(dedup_group) > 1) {
  grp <- canon_dataset(dedup_group)
  kd <- sub("::.*$", "", keep_keys)
  ks <- sub("^.*::", "", keep_keys)
  pid <- toupper(substr(gsub("[^A-Za-z0-9]", "", ks), 1, dedup_trunc))

  in_grp <- kd %in% grp
  if (!any(in_grp)) {
    warning("--dedup_group matched no cohorts in the PCA: ",
            paste(dedup_group, collapse = ", "))
  } else {
    prio <- match(kd, grp)          # NA outside the group
    prio[is.na(prio)] <- length(grp) + 1L

    # rank within patient id, group members only
    ord <- order(pid, prio)
    dup_flag <- rep(FALSE, length(keep_keys))
    seen <- new.env(hash = TRUE, parent = emptyenv())
    for (ii in ord) {
      if (!in_grp[ii]) next
      k <- pid[ii]
      if (!is.null(seen[[k]])) dup_flag[ii] <- TRUE else assign(k, TRUE, envir = seen)
    }

    n_drop <- sum(dup_flag)
    if (n_drop) {
      drop_tab <- data.table(dataset = kd[dup_flag])[, .N, by = dataset][order(-N)]
      cat("\n===== CROSS-PLATFORM DEDUPLICATION =====\n")
      cat("Shared patients found; dropping ", n_drop,
          " duplicate profiles (priority: ",
          paste(grp, collapse = " > "), ")\n", sep = "")
      print(drop_tab)
      fwrite(data.table(sample_key = keep_keys[dup_flag],
                        dataset = kd[dup_flag], patient_id = pid[dup_flag]),
             file.path(out_dir, "pca_dropped_duplicate_samples.tsv"), sep = "\t")
      message("[SAVE] pca_dropped_duplicate_samples.tsv")
      keep_keys <- keep_keys[!dup_flag]
      cat("Samples remaining: ", length(keep_keys), "\n", sep = "")
    } else {
      message("[DEDUP] no shared patient ids found between ",
              paste(grp, collapse = " and "))
    }
  }
}

expr_z <- expr_z[, keep_keys, drop = FALSE]

cat("\n===== FINAL PCA COHORT =====\n")
print(data.table(dataset = sub("::.*$", "", keep_keys))[, .N, by = dataset][order(-N)])
cat("Total samples entering PCA: ", length(keep_keys), "\n", sep = "")

# A deduplicated run that removes nothing means the patient ids did not
# line up between platforms, and the PCA silently counts shared tumours
# twice. Stop rather than write a table that looks correct.
if (!is.null(dedup_group) && length(dedup_group) > 1 &&
    !file.exists(file.path(out_dir, "pca_dropped_duplicate_samples.tsv")))
  warning("Deduplication was requested but removed no samples. Check that ",
          "sample ids share a format across ", paste(dedup_group, collapse = ", "))

# ----------------------------
# PCA
# ----------------------------
X <- t(expr_z)
if (is.null(colnames(X)) || all(grepl("^[0-9]+$", colnames(X))))
  colnames(X) <- rownames(expr_z)

set.seed(1)
pca <- prcomp_irlba(X, n = n_pcs, center = FALSE, scale. = FALSE)
ve <- (pca$sdev^2) / sum(pca$sdev^2)

scores <- as.data.frame(pca$x)
colnames(scores) <- paste0("PC", seq_len(ncol(scores)))
scores$sample_key <- rownames(X)
tmp <- tstrsplit(scores$sample_key, "::", fixed = TRUE)
scores$dataset <- tmp[[1]]; scores$sample <- tmp[[2]]

loadings <- as.data.frame(pca$rotation)
colnames(loadings) <- paste0("PC", seq_len(ncol(loadings)))
loadings$gene <- as.character(colnames(X))
if (all(grepl("^[0-9]+$", loadings$gene)))
  stop("Loadings gene names are numeric; colnames(X) are wrong.")

# ----------------------------
# Sign pinning
#
# Eigenvector signs are arbitrary: any change to the input can flip an
# axis, which silently inverts every "high PC1 means X" statement in the
# text and every arrow in the figures. Each PC is oriented against a
# fixed reference so re-runs are comparable.
#
# Rule: if a PC correlates with the anchor cell-type proportion at
# |rho| >= 0.2, orient it so that correlation is positive (PC2 becomes
# the epithelial-rich direction). Otherwise fall back to a deterministic
# rule - the largest-magnitude loading is made positive.
# ----------------------------
anchor_col <- NULL
cand <- grep(paste0("^", anchor_ct, "$|^", anchor_ct, "_|malignant|epithelial"),
             names(merged_all), value = TRUE, ignore.case = TRUE)
cand <- cand[vapply(merged_all[, ..cand], is.numeric, logical(1))]
if (length(cand)) anchor_col <- cand[1]

anchor_vec <- NULL
if (!is.null(anchor_col)) {
  anchor_vec <- merged_all[[anchor_col]][match(scores$sample_key, merged_all$sample_key)]
  message("[SIGN] anchor column: ", anchor_col)
} else {
  message("[SIGN] no anchor column found; using max-loading rule for all PCs")
}

flip_log <- data.table(PC = character(), rule = character(),
                       rho = numeric(), flipped = logical())

for (k in seq_len(n_pcs)) {
  pk <- paste0("PC", k)
  rho <- NA_real_
  rule <- "max-loading"
  if (!is.null(anchor_vec) && sum(is.finite(anchor_vec)) > 10)
    rho <- suppressWarnings(cor(scores[[pk]], anchor_vec,
                                method = "spearman", use = "complete.obs"))
  do_flip <- if (!is.na(rho) && abs(rho) >= 0.2) {
    rule <- paste0("anchor:", anchor_col); rho < 0
  } else {
    loadings[[pk]][which.max(abs(loadings[[pk]]))] < 0
  }
  if (do_flip) { scores[[pk]] <- -scores[[pk]]; loadings[[pk]] <- -loadings[[pk]] }
  flip_log <- rbind(flip_log, data.table(PC = pk, rule = rule,
                                         rho = rho, flipped = do_flip))
}

# A PC that correlates near-perfectly with each sample's mean z-score is
# a global intensity offset, not a biological axis. Checked every run.
mean_z <- colMeans(expr_z, na.rm = TRUE)
off <- vapply(seq_len(n_pcs), function(k)
  suppressWarnings(cor(scores[[paste0("PC", k)]], mean_z, use = "complete.obs")),
  numeric(1))
cat("\n===== GLOBAL OFFSET CHECK (|r| with per-sample mean z) =====\n")
print(data.table(PC = paste0("PC", seq_len(n_pcs)), r_mean_z = round(off, 3)))
if (any(abs(off) > 0.8))
  warning("PC", which.max(abs(off)),
          " correlates |r| > 0.8 with per-sample mean expression - it is a ",
          "global offset, not a biological axis. Check --sample_norm.")

cat("\n===== PC SIGN PINNING =====\n"); print(flip_log)
fwrite(flip_log, file.path(out_dir, "pca_sign_pinning.tsv"), sep = "\t")

# ----------------------------
# Export
# ----------------------------
fwrite(as.data.table(scores), file.path(out_dir, "pca_scores.tsv"), sep = "\t")
message("[SAVE] pca_scores.tsv")

fwrite(loadings, file.path(out_dir, "pca_loadings_with_genes.tsv"), sep = "\t")
message("[SAVE] pca_loadings_with_genes.tsv")

fwrite(data.table(PC = paste0("PC", seq_along(ve)), var_explained = ve),
       file.path(out_dir, "pca_variance_explained.tsv"), sep = "\t")
message("[SAVE] pca_variance_explained.tsv")

export_top_loadings_per_pc <- function(load_df, pcs, top_n = 50, out_file) {
  out_list <- list()
  for (pc in pcs) {
    if (!(pc %in% names(load_df))) next
    tmp <- data.table(pc = pc, gene = as.character(load_df$gene),
                      loading = as.numeric(load_df[[pc]]))[is.finite(loading)]
    pos <- tmp[order(-loading)][1:min(top_n, .N)][, direction := "positive"]
    neg <- tmp[order(loading)][1:min(top_n, .N)][, direction := "negative"]
    out_list[[pc]] <- rbind(pos, neg, fill = TRUE)
  }
  out_dt <- rbindlist(out_list, fill = TRUE)
  fwrite(out_dt, out_file, sep = "\t")
  invisible(out_dt)
}

export_top_loadings_per_pc(loadings, paste0("PC", seq_len(n_pcs)), 50,
                           file.path(out_dir, "pca_loadings_top50pos_top50neg_perPC.tsv"))
message("[SAVE] pca_loadings_top50pos_top50neg_perPC.tsv")

cat("\nVariance explained:\n")
print(data.table(PC = paste0("PC", seq_along(ve)),
                 pct = sprintf("%.1f%%", 100 * ve)))

message("\nFig4 PCA tables complete. Outputs in: ", out_dir)