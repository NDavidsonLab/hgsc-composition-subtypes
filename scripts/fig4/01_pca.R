#!/usr/bin/env Rscript
# ============================================================
# Figure 4, step 1: principal component analysis of the primary tumors
#
# Builds the PCA every other Figure 4 script reads. No panel is drawn
# here.
#
# Processing, as in the Methods:
#
#   1. Each cohort's expression matrix is log1p-transformed if it is on a
#      linear scale, filtered to genes measured in at least 80% of its
#      samples, and quantile normalized across its samples.
#   2. Genes are intersected across the cohorts, ranked by median absolute
#      deviation (MAD) averaged across cohorts, so no single large cohort
#      sets the feature list, and reduced to the top 5,000.
#   3. Each cohort is z-scored per gene and the cohorts are concatenated.
#   4. Only tumors present in merged_ALL.csv are kept. The 226 TCGA
#      patients profiled on both platforms enter once, by their RNA-seq
#      profile, leaving 1,935 unique tumors.
#   5. Principal components are computed by truncated SVD (irlba).
#   6. Eigenvector signs are arbitrary, so each component is oriented to
#      correlate positively with epithelial cell proportion where
#      |rho| >= 0.2, and otherwise so that its largest loading is positive.
#      This keeps the direction of every axis the same between runs.
#
# Variance explained. var_explained is each component's share of the
# variance captured by the n_pcs components computed, which is what the
# axis labels in Figure 4 and Fig. S11 show. var_explained_total is the
# share of the total variance in the z-scored matrix, written alongside
# for reference.
#
# Outputs, written to <out_dir>:
#
#   pca_scores.tsv                 tumor x PC scores, with sample_key,
#                                  dataset and sample
#   pca_loadings_with_genes.tsv    gene x PC loadings
#   pca_variance_explained.tsv     per PC: var_explained and
#                                  var_explained_total
#   pca_feature_genes_common.tsv   the 5,000 feature genes (Figure 5
#                                  reads this, so Figure 4 runs first)
#   pca_loadings_top50pos_top50neg_perPC.tsv   top genes per direction
#   pca_sign_pinning.tsv           how each PC was oriented
#   pca_sample_match_report.tsv    per cohort: expression samples, how
#                                  many matched merged_ALL.csv, how many
#                                  did not
#   pca_dropped_duplicate_samples.tsv   the TCGA array profiles removed
#
# Usage, from the repository root (normally run through 99_run_Fig4.R):
#
#   Rscript scripts/fig4/01_pca.R <expr_dir> <merged_dir> <out_dir> \
#     [top_mad_genes] [n_pcs] \
#     [--exclude GSE32062,GSE49997] \
#     [--dedup_group TCGA.RNASeqV2_eset,TCGA_microarray] [--dedup_trunc 12]
#
#   expr_dir       per-cohort expression matrices, named bulk_data_<cohort>
#                  or expression_<cohort> (.tsv, .csv or .txt, optionally
#                  gzipped), genes in rows
#   merged_dir     the folder holding merged_ALL.csv
#   top_mad_genes  feature genes kept (default 5000)
#   n_pcs          components computed (default 10)
#   --exclude      cohorts on disk to leave out; the default drops the two
#                  without composition and subtype calls. "none" keeps all.
#   --dedup_group  cohorts that profiled the same patients, in priority
#                  order: the first-named keeps the shared tumor. "none"
#                  turns deduplication off.
#   --dedup_trunc  characters of the sample id that identify a patient
#                  (12 for TCGA barcodes)
# ============================================================

suppressPackageStartupMessages({
  library(data.table)    # fread, fwrite
  library(matrixStats)   # rowSds, rowMads, colMedians
  library(irlba)         # prcomp_irlba
})

# ------------------------------------------------------------
# 1. Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

# Value following --<name>, or the default if the flag is absent.
flag <- function(name, default = NULL) {
  i <- which(args == paste0("--", name))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else default
}

# Positional arguments are everything that is not a flag or a flag's value.
FLAGS <- c("exclude", "dedup_group", "dedup_trunc")
pos <- args[!grepl("^--", args)]
for (fn in FLAGS) {
  i <- which(args == paste0("--", fn))
  if (length(i)) pos <- setdiff(pos, args[i[1] + 1])
}
if (length(pos) < 3) {
  cat("\nUsage:\n  Rscript 01_pca.R <expr_dir> <merged_dir> <out_dir>",
      "[top_mad_genes] [n_pcs] [--exclude A,B] [--dedup_group A,B]",
      "[--dedup_trunc 12]\n\n")
  quit(status = 2L, save = "no")
}

in_dir        <- pos[1]
merged_dir    <- pos[2]
out_dir       <- pos[3]
top_mad_genes <- if (length(pos) >= 4) as.integer(pos[4]) else 5000
n_pcs         <- if (length(pos) >= 5) as.integer(pos[5]) else 10

split_csv <- function(x) {
  if (is.null(x) || identical(tolower(x), "none")) return(NULL)
  trimws(strsplit(x, ",")[[1]])
}
exclude_ds  <- split_csv(flag("exclude", "GSE32062,GSE49997"))
dedup_group <- split_csv(flag("dedup_group", "TCGA.RNASeqV2_eset,TCGA_microarray"))
dedup_trunc <- as.integer(flag("dedup_trunc", "12"))

# Compartment whose proportion sets each PC's sign (step 6 above).
ANCHOR <- "malignant"

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# Cleared each run, so its presence at the end means this run removed
# duplicates.
unlink(file.path(out_dir, "pca_dropped_duplicate_samples.tsv"))

message("[INFO] expr_dir      ", in_dir)
message("[INFO] merged_dir    ", merged_dir)
message("[INFO] out_dir       ", out_dir)
message("[INFO] top_mad_genes ", top_mad_genes, ", n_pcs ", n_pcs)
if (!is.null(exclude_ds))  message("[INFO] exclude       ", paste(exclude_ds, collapse = ", "))
if (!is.null(dedup_group)) message("[INFO] dedup group   ", paste(dedup_group, collapse = " > "))

# ------------------------------------------------------------
# 2. Helpers
# ------------------------------------------------------------

# Dataset names differ between the expression files and merged_ALL.csv
# ("TCGA.RNASeqV2_eset" against "TCGA_RNASeqV2"), so both sides are put in
# one canonical form before joining.
canon_dataset <- function(x) {
  x <- as.character(x); x <- gsub("\\.", "_", x); x <- gsub("_eset$", "", x); trimws(x)
}
canon_sample <- function(x) trimws(as.character(x))

# Some sample ids carry their dataset as a prefix; strip it.
strip_dataset_prefix <- function(sample, dataset) {
  s <- trimws(as.character(sample))
  dataset <- as.character(dataset)
  for (d in unique(dataset)) {
    hit <- dataset == d
    s[hit] <- sub(paste0("^", d, "[_.]"), "", s[hit])
    s[hit] <- sub(paste0("^", canon_dataset(d), "[_.]"), "", s[hit])
  }
  trimws(s)
}

# Gene ids: drop an "X" prefix added by R and any Ensembl version suffix.
clean_gene_ids <- function(g) gsub("\\.\\d+$", "", gsub("^X", "", g))

# Linear-scale data are detected by magnitude: log-scale expression
# essentially never exceeds about 30. (Detecting by the fraction of integer
# values fails on salmon estimates, which are only about half integers.)
should_log1p <- function(mat) {
  vals <- as.numeric(mat[seq_len(min(nrow(mat), 500)), seq_len(min(ncol(mat), 100))])
  vals <- vals[is.finite(vals)]
  if (!length(vals)) return(FALSE)
  quantile(vals, 0.99, na.rm = TRUE) > 50 || max(vals, na.rm = TRUE) > 1000
}

# Quantile normalization within a cohort: every sample is put on that
# cohort's mean sorted distribution. Without it, per-sample scaling
# differences survive the gene-wise z-score and form a leading component
# of their own.
quantile_normalize <- function(mat) {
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
  mu  <- rowMeans(mat, na.rm = TRUE)
  sdv <- rowSds(mat, na.rm = TRUE)
  sdv[sdv == 0 | !is.finite(sdv)] <- NA
  z <- (mat - mu) / sdv
  z[!is.finite(z)] <- 0
  z
}

read_expr_any <- function(path) {
  sep <- if (grepl("\\.csv(\\.(gz|bgz))?$", basename(path), ignore.case = TRUE)) "," else "\t"
  df <- fread(path, sep = sep, header = TRUE)
  mat <- as.matrix(df[, -1, with = FALSE])
  rownames(mat) <- df[[1]]
  storage.mode(mat) <- "numeric"
  mat
}

# ------------------------------------------------------------
# 3. merged_ALL.csv, keyed as <dataset>::<sample>
# ------------------------------------------------------------
merged_all_path <- file.path(merged_dir, "merged_ALL.csv")
if (!file.exists(merged_all_path)) stop("Not found: ", merged_all_path)
merged_all <- fread(merged_all_path)

if (!all(c("dataset", "sample") %in% names(merged_all)))
  stop("merged_ALL.csv needs dataset and sample columns.")
merged_all$dataset    <- canon_dataset(merged_all$dataset)
merged_all$sample     <- strip_dataset_prefix(canon_sample(merged_all$sample),
                                              merged_all$dataset)
merged_all$sample_key <- paste(merged_all$dataset, merged_all$sample, sep = "::")
message("[LOAD] merged_ALL rows: ", nrow(merged_all))

# ------------------------------------------------------------
# 4. Expression files: find them, then apply --exclude
# ------------------------------------------------------------
is_expr_matrix_file <- function(bn) {
  grepl("^(bulk_data|expression)_", bn) &&
    !grepl("^(bulk_meta|expression_meta)_", bn) &&
    grepl("\\.(tsv|csv|txt)(\\.(gz|bgz))?$", bn, ignore.case = TRUE)
}
data_files <- list.files(in_dir, full.names = TRUE)
data_files <- data_files[vapply(basename(data_files), is_expr_matrix_file, logical(1))]
if (!length(data_files)) stop("No expression matrix files in: ", in_dir)

datasets <- canon_dataset(sub("\\.(tsv|csv|txt)(\\.(gz|bgz))?$", "",
                              sub("^(bulk_data|expression)_", "", basename(data_files))))
if (anyDuplicated(datasets)) {
  message("[WARN] duplicate dataset files; keeping the first of: ",
          paste(unique(datasets[duplicated(datasets)]), collapse = ", "))
  data_files <- data_files[!duplicated(datasets)]
  datasets <- datasets[!duplicated(datasets)]
}
names(data_files) <- datasets

if (!is.null(exclude_ds)) {
  keep <- !(datasets %in% canon_dataset(exclude_ds))
  message("[SELECT] excluded: ", paste(datasets[!keep], collapse = ", "))
  data_files <- data_files[keep]; datasets <- datasets[keep]
}
if (!length(datasets)) stop("No datasets left after --exclude.")

no_calls <- setdiff(datasets, unique(merged_all$dataset))
no_expr  <- setdiff(unique(merged_all$dataset), datasets)
if (length(no_calls))
  warning("Expression file but no rows in merged_ALL: ", paste(no_calls, collapse = ", "))
if (length(no_expr))
  warning("Rows in merged_ALL but no expression file: ", paste(no_expr, collapse = ", "))

# ------------------------------------------------------------
# 5. Per cohort: log scale, gene filter, quantile normalization
# ------------------------------------------------------------
expr_list <- list()
for (ds in sort(datasets)) {
  message("\n[LOAD] ", ds)
  mat <- read_expr_any(data_files[[ds]])
  if (nrow(mat) < ncol(mat)) { mat <- t(mat); message("  transposed to genes x samples") }
  rownames(mat) <- clean_gene_ids(rownames(mat))
  colnames(mat) <- canon_sample(colnames(mat))
  mat[!is.finite(mat)] <- NA
  message("  ", nrow(mat), " genes x ", ncol(mat), " samples")

  if (should_log1p(mat)) {
    message("  linear scale detected; log1p")
    mat <- log1p(mat)
  }
  # genes measured in at least 80% of samples
  mat <- mat[rowMeans(is.na(mat)) < 0.2, , drop = FALSE]
  mat <- quantile_normalize(mat)
  message("  ", nrow(mat), " genes after filtering")
  expr_list[[ds]] <- mat
}

# ------------------------------------------------------------
# 6. Feature genes: shared by every cohort, top by mean MAD
# ------------------------------------------------------------
common_genes <- Reduce(intersect, lapply(expr_list, rownames))
message("\n[GENES] shared by all cohorts: ", length(common_genes))
if (length(common_genes) < 200) stop("Too few shared genes (", length(common_genes), ").")

mads <- vapply(expr_list, function(m) rowMads(m[common_genes, , drop = FALSE], na.rm = TRUE),
               numeric(length(common_genes)))
rownames(mads) <- common_genes
avg_mad <- rowMeans(mads, na.rm = TRUE)
common_genes <- names(sort(avg_mad, decreasing = TRUE))[seq_len(min(top_mad_genes, length(common_genes)))]
message("[GENES] feature genes: ", length(common_genes))

fwrite(data.table(gene = sort(common_genes)),
       file.path(out_dir, "pca_feature_genes_common.tsv"), sep = "\t")

# ------------------------------------------------------------
# 7. z-score within cohort, then concatenate
# ------------------------------------------------------------
expr_z <- do.call(cbind, lapply(sort(datasets), function(ds) {
  z <- zscore_genes(expr_list[[ds]][common_genes, , drop = FALSE])
  colnames(z) <- paste(ds, colnames(z), sep = "::")
  z
}))
message("[MATRIX] ", nrow(expr_z), " genes x ", ncol(expr_z), " samples")

# ------------------------------------------------------------
# 8. Keep tumors present in merged_ALL.csv, and report what does not match
#
# A cohort whose sample ids are formatted differently on the two sides
# would otherwise drop out without any error, so losses are reported per
# cohort and written to disk.
# ------------------------------------------------------------
expr_keys <- colnames(expr_z)
matched   <- expr_keys %in% merged_all$sample_key
keep_keys <- expr_keys[matched]

report <- data.table(dataset = sub("::.*$", "", expr_keys), matched = matched)[
  , .(n_expr = .N, n_matched = sum(matched), n_lost = sum(!matched)), by = dataset][order(-n_lost)]
cat("\n===== SAMPLE MATCH TO merged_ALL =====\n")
print(report)
fwrite(report, file.path(out_dir, "pca_sample_match_report.tsv"), sep = "\t")

for (d in report[n_lost > 0, dataset]) {
  ex_e <- head(sub("^.*::", "", expr_keys[startsWith(expr_keys, paste0(d, "::")) & !matched]), 3)
  ex_m <- head(merged_all[dataset == d, sample], 3)
  message("[UNMATCHED] ", d, " expression ids: ", paste(ex_e, collapse = ", "),
          " | merged_ALL ids: ", paste(ex_m, collapse = ", "))
}
if (length(keep_keys) < n_pcs + 5) stop("Too few samples after matching merged_ALL.")

# ------------------------------------------------------------
# 9. Patients profiled on two platforms enter once
#
# The patient id is the first dedup_trunc letters and digits of the sample
# id. Within the dedup group, the first-named cohort keeps the tumor.
# ------------------------------------------------------------
if (length(dedup_group) > 1) {
  grp <- canon_dataset(dedup_group)
  kd  <- sub("::.*$", "", keep_keys)
  pid <- toupper(substr(gsub("[^A-Za-z0-9]", "", sub("^.*::", "", keep_keys)), 1, dedup_trunc))
  in_grp <- kd %in% grp
  prio <- match(kd, grp)
  prio[is.na(prio)] <- length(grp) + 1L

  # walk tumors in priority order; any later profile of a seen patient
  # in the group is a duplicate
  dup_flag <- rep(FALSE, length(keep_keys))
  seen <- character(0)
  for (ii in order(pid, prio)) {
    if (!in_grp[ii]) next
    if (pid[ii] %in% seen) dup_flag[ii] <- TRUE else seen <- c(seen, pid[ii])
  }

  if (any(dup_flag)) {
    cat("\n===== CROSS-PLATFORM DEDUPLICATION =====\n")
    cat("Dropping ", sum(dup_flag), " duplicate profiles (priority ",
        paste(grp, collapse = " > "), ")\n", sep = "")
    print(data.table(dataset = kd[dup_flag])[, .N, by = dataset])
    fwrite(data.table(sample_key = keep_keys[dup_flag], dataset = kd[dup_flag],
                      patient_id = pid[dup_flag]),
           file.path(out_dir, "pca_dropped_duplicate_samples.tsv"), sep = "\t")
    keep_keys <- keep_keys[!dup_flag]
  } else {
    # nothing removed means the patient ids did not line up across
    # platforms, and shared tumors would be counted twice
    warning("Deduplication removed no samples. Check that sample ids share a ",
            "format across ", paste(dedup_group, collapse = ", "))
  }
}

expr_z <- expr_z[, keep_keys, drop = FALSE]
cat("\n===== TUMORS ENTERING THE PCA =====\n")
print(data.table(dataset = sub("::.*$", "", keep_keys))[, .N, by = dataset][order(-N)])
cat("Total: ", length(keep_keys), "\n", sep = "")

# ------------------------------------------------------------
# 10. PCA
# ------------------------------------------------------------
X <- t(expr_z)   # tumors x genes
set.seed(1)
pca <- prcomp_irlba(X, n = n_pcs, center = FALSE, scale. = FALSE)

ve <- pca$sdev^2 / sum(pca$sdev^2)                 # share of the n_pcs computed
ve_total <- pca$sdev^2 / sum(apply(X, 2, var))     # share of total variance

scores <- as.data.frame(pca$x)
colnames(scores) <- paste0("PC", seq_len(ncol(scores)))
scores$sample_key <- rownames(X)
scores$dataset <- sub("::.*$", "", scores$sample_key)
scores$sample  <- sub("^.*::", "", scores$sample_key)

loadings <- as.data.frame(pca$rotation)
colnames(loadings) <- paste0("PC", seq_len(ncol(loadings)))
loadings$gene <- colnames(X)

# ------------------------------------------------------------
# 11. Orient each PC (step 6 in the header)
# ------------------------------------------------------------
anchor_col <- grep(paste0("^", ANCHOR, "$"), names(merged_all), value = TRUE, ignore.case = TRUE)[1]
anchor_vec <- if (!is.na(anchor_col))
  merged_all[[anchor_col]][match(scores$sample_key, merged_all$sample_key)] else NULL
if (is.null(anchor_vec)) message("[SIGN] no '", ANCHOR, "' column; using the largest loading for every PC")

flip_log <- rbindlist(lapply(seq_len(n_pcs), function(k) {
  pk <- paste0("PC", k)
  rho <- if (!is.null(anchor_vec))
    suppressWarnings(cor(scores[[pk]], anchor_vec, method = "spearman", use = "complete.obs"))
    else NA_real_
  if (is.finite(rho) && abs(rho) >= 0.2) {
    rule <- paste0("anchor: ", anchor_col); flip <- rho < 0
  } else {
    rule <- "largest loading"; flip <- loadings[[pk]][which.max(abs(loadings[[pk]]))] < 0
  }
  if (flip) {
    scores[[pk]]   <<- -scores[[pk]]
    loadings[[pk]] <<- -loadings[[pk]]
  }
  data.table(PC = pk, rule = rule, rho = rho, flipped = flip)
}))
cat("\n===== PC ORIENTATION =====\n"); print(flip_log)
fwrite(flip_log, file.path(out_dir, "pca_sign_pinning.tsv"), sep = "\t")

# A component that tracks each sample's mean z-score is a global intensity
# offset rather than biology; quantile normalization should prevent one.
mean_z <- colMeans(expr_z, na.rm = TRUE)
off <- vapply(seq_len(n_pcs), function(k)
  suppressWarnings(cor(scores[[paste0("PC", k)]], mean_z, use = "complete.obs")), numeric(1))
if (any(abs(off) > 0.8))
  warning("PC", which.max(abs(off)), " correlates |r| > 0.8 with per-sample mean ",
          "expression, so it is a global offset rather than a biological axis.")

# ------------------------------------------------------------
# 12. Write
# ------------------------------------------------------------
fwrite(as.data.table(scores), file.path(out_dir, "pca_scores.tsv"), sep = "\t")
fwrite(loadings, file.path(out_dir, "pca_loadings_with_genes.tsv"), sep = "\t")
fwrite(data.table(PC = paste0("PC", seq_along(ve)), var_explained = ve,
                  var_explained_total = ve_total),
       file.path(out_dir, "pca_variance_explained.tsv"), sep = "\t")

# top 50 genes in each direction of each PC (Fig. S12 draws from these)
top_tab <- rbindlist(lapply(paste0("PC", seq_len(n_pcs)), function(pc) {
  d <- data.table(pc = pc, gene = loadings$gene, loading = loadings[[pc]])
  rbind(d[order(-loading)][1:min(50, .N)][, direction := "positive"],
        d[order(loading)][1:min(50, .N)][, direction := "negative"])
}))
fwrite(top_tab, file.path(out_dir, "pca_loadings_top50pos_top50neg_perPC.tsv"), sep = "\t")

cat("\n===== VARIANCE EXPLAINED =====\n")
print(data.table(PC = paste0("PC", seq_along(ve)),
                 of_computed_pcs = sprintf("%.1f%%", 100 * ve),
                 of_total = sprintf("%.1f%%", 100 * ve_total)))
message("\n[SAVE] PCA tables written to ", out_dir)
