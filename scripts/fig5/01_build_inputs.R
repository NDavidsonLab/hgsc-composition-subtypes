# scripts/fig5/01_load_and_build_exprz.R
# ============================================================
# Fig5 inputs - now built ON TOP OF the Fig4 PCA rather than a second,
# independently computed one.
#
# Why this changed. This script used to run its own PCA over its own
# gene set with its own preprocessing. That meant "PC1" in Fig5 was not
# the same quantity as "PC1" in Fig4, and it inherited three problems
# that Fig4's 01 has since fixed:
#
#   - log detection keyed on integer-ness, so salmon-quantified cohorts
#     were never log transformed
#   - no per-sample normalisation, so library-size and array-scaling
#     differences became the leading component - a global intensity
#     offset correlating with per-sample mean expression at r = 0.99
#   - variable genes chosen per cohort before intersecting, so the
#     shared feature set depended on ten MAD rankings agreeing
#
# Fig5's whole argument now rests on comparing composition against the
# PCs, so the PCs must be the ones Fig4 defines and defends. This script
# reads them.
#
# It also inherits Fig4's sample set: the manifest-filtered Schildkraut
# cohort, the excluded cohorts, and the cross-platform TCGA
# deduplication. The ad hoc TCGA dedup in 04 is therefore redundant and
# should be removed (it is harmless - the samples are already gone - but
# it duplicates a decision that now lives in one place).
#
# Usage:
#   Rscript scripts/fig5/01_load_and_build_exprz.R \
#     <merged_ALL.csv> <fig4_dir> <out_dir> [n_expr_pcs] [expr_dir]
#
# Example:
#   Rscript scripts/fig5/01_load_and_build_exprz.R \
#     data_local/merged/merged_ALL.csv \
#     results/Fig4_PCA_expression \
#     results/Fig5_prediction 10 data_local/deconvolution_input
# ============================================================

source("scripts/fig5/00_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3)
  stop("Usage: Rscript 01_load_and_build_exprz.R <merged_ALL.csv> <fig4_dir> <out_dir> [n_expr_pcs]")

merged_all_path <- args[1]
fig4_dir        <- args[2]
out_dir         <- args[3]
n_expr_pcs      <- if (length(args) >= 4) as.integer(args[4]) else 10

dir.create(file.path(out_dir, "objects"), recursive = TRUE, showWarnings = FALSE)

message("[INFO] merged_ALL:  ", merged_all_path)
message("[INFO] fig4_dir:    ", fig4_dir)
message("[INFO] out_dir:     ", out_dir)
message("[INFO] n_expr_pcs:  ", n_expr_pcs)

scores_path <- file.path(fig4_dir, "pca_scores.tsv")
if (!file.exists(scores_path))
  stop("Missing ", scores_path, " - run scripts/fig4/01_pca_loadings_ALL.R first.")
if (!file.exists(merged_all_path)) stop("Missing: ", merged_all_path)

# ----------------------------
# Fig4 PCA scores: the authoritative PCs AND the authoritative sample set
# ----------------------------
scores <- fread(scores_path)
pc_cols <- paste0("PC", seq_len(n_expr_pcs))
pc_cols <- pc_cols[pc_cols %in% names(scores)]
if (length(pc_cols) < 2) stop("pca_scores.tsv has fewer than 2 PCs.")
message("[LOAD] Fig4 scores: ", nrow(scores), " samples, using ",
        paste(pc_cols, collapse = ", "))

# ----------------------------
# merged_ALL + standardised keys
# ----------------------------
merged_all <- fread(merged_all_path)
nms <- names(merged_all)

ds_idx <- pick_col(nms, c("dataset", "cohort", "study", "source_id"))
sm_idx <- pick_col(nms, c("sample", "tumor", "tumor_id", "sample_id"))
sg_idx <- pick_col(nms, c("sample_global", "sample_key"))
if (is.na(ds_idx)) stop("No dataset column in merged_ALL.")

if (!is.na(sm_idx)) {
  merged_all$dataset_raw <- merged_all[[ds_idx]]
  merged_all$sample_raw  <- merged_all[[sm_idx]]
} else if (!is.na(sg_idx)) {
  merged_all$dataset_raw <- merged_all[[ds_idx]]
  merged_all$sample_raw  <- sub("^.*::", "", as.character(merged_all[[sg_idx]]))
} else stop("No sample column in merged_ALL.")

merged_all$dataset <- canon_dataset(merged_all$dataset_raw)
merged_all$sample  <- canon_sample(merged_all$sample_raw)
merged_all$sample  <- strip_dataset_prefix(merged_all$sample, merged_all$dataset)
merged_all$sample_key <- paste(merged_all$dataset, merged_all$sample, sep = "::")

if (!("subtype" %in% names(merged_all))) stop("merged_ALL missing 'subtype'.")

merged_all$subtype_simple <- as.character(merged_all$subtype)
merged_all$subtype_simple[merged_all$subtype_simple == "Immunoreactive"] <- "IMR"
merged_all$subtype_simple[merged_all$subtype_simple == "Differentiated"] <- "DIF"
merged_all$subtype_simple[merged_all$subtype_simple == "Proliferative"]  <- "PRO"
merged_all$subtype_simple[merged_all$subtype_simple == "Mesenchymal"]    <- "MES"
merged_all$subtype_simple <- factor(merged_all$subtype_simple,
                                    levels = c("IMR", "DIF", "PRO", "MES"))

message("[LOAD] merged_ALL rows: ", nrow(merged_all))

# ----------------------------
# Proportion columns
# ----------------------------
exclude_cols <- unique(c("dataset_raw", "sample_raw", "dataset", "sample",
                         "sample_key", "subtype", "subtype_simple", "margin",
                         "IMR", "DIF", "PRO", "MES"))

looks_like_prop <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) < 20) return(FALSE)
  q <- quantile(v, c(0.01, 0.99), na.rm = TRUE)
  (q[[1]] >= -0.05 && q[[2]] <= 1.05)
}

prop_cols <- character(0)
for (cn in setdiff(names(merged_all), exclude_cols)) {
  v <- merged_all[[cn]]
  v <- if (is.numeric(v) || is.integer(v)) v else coerce_numeric(v)
  if (looks_like_prop(v)) prop_cols <- c(prop_cols, cn)
}
prop_cols <- unique(prop_cols)
if (!length(prop_cols)) stop("No cell-type proportion columns detected.")
message("[INFO] prop_cols (n=", length(prop_cols), "): ",
        paste(prop_cols, collapse = ", "))

# ----------------------------
# Join. The Fig4 sample set is the constraint: any tumour not in the
# Fig4 PCA is not in Fig5 either, so the two figures describe the same
# cohort.
# ----------------------------
dt <- merged_all[, c("sample_key", "dataset", "subtype_simple",
                     "IMR", "DIF", "PRO", "MES", prop_cols), with = FALSE]
for (cn in c(prop_cols, "IMR", "DIF", "PRO", "MES"))
  if (cn %in% names(dt)) dt[[cn]] <- coerce_numeric(dt[[cn]])

# Prefixed with "g" (global) because 04 refits a PCA per LODO fold and
# names those columns PC1..PCn. Merging fold scores into a dt that
# already had PC1..PCn produced PC1.x / PC1.y, so the model formulas
# referenced columns that no longer existed and every fold silently
# returned NULL. The two are different quantities and now have
# different names.
i <- match(dt$sample_key, scores$sample_key)
gpc_cols <- paste0("g", pc_cols)
for (k in seq_along(pc_cols)) dt[[gpc_cols[k]]] <- scores[[pc_cols[k]]][i]

n_before <- nrow(dt)
dt <- dt[!is.na(subtype_simple) & !is.na(dt[[gpc_cols[1]]])]

# ------------------------------------------------------------
# TCGA is profiled on two platforms, and 226 patients appear on both.
# Left in, every pooled analysis counts those patients twice: once in
# the prediction folds, and once more in the survival meta-analysis,
# where their events are also double counted.
#
# For a patient on both, the RNA-seq profile is kept and the microarray
# copy dropped. Dropping it here rather than in each analysis means one
# decision, applied once, that everything downstream inherits.
# ------------------------------------------------------------
dt[, .bare := sub("^[^:]+::", "", sample_key)]
tcga_rnaseq <- dt[dataset == "TCGA_RNASeqV2", .bare]
dup_array   <- dt$dataset == "TCGA_microarray" & dt$.bare %in% tcga_rnaseq
if (any(dup_array)) {
  message("[DEDUP] ", sum(dup_array), " TCGA patients appear on both ",
          "platforms; keeping the RNA-seq profile")
  dt <- dt[!dup_array]
}
dt[, .bare := NULL]
message("[JOIN] ", n_before, " -> ", nrow(dt),
        " tumours with both a subtype call and Fig4 PC coordinates")
if (nrow(dt) < 100) stop("Too few tumours after the join.")

cat("\nPer-cohort counts entering Fig5:\n")
print(dt[, .N, by = dataset][order(-N)])
cat("\nSubtype counts:\n"); print(table(dt$subtype_simple))

classes <- levels(dt$subtype_simple)

# ============================================================
# expr_z - rebuilt with the corrected preprocessing
#
# 04 refits the PCA inside each LODO fold on training data only, which is
# the right design: using the globally fitted Fig4 PCs as model features
# would leak the held-out cohort into the projection. So the expression
# matrix is still needed - but it must be built the same way Fig4 builds
# it, or the fold-wise PCs inherit the problems Fig4's PCA no longer has.
#
# Same three rules as scripts/fig4/01_pca_loadings_ALL.R: detect linear
# scale by magnitude, quantile normalise per sample within cohort, and
# use Fig4's shared feature gene set rather than re-deriving one.
# ============================================================
feat_path <- file.path(fig4_dir, "pca_feature_genes_common.tsv")
if (!file.exists(feat_path)) stop("Missing ", feat_path)
feat_genes <- as.character(fread(feat_path)[[1]])
message("\n[EXPR] Fig4 feature genes: ", length(feat_genes))

in_dir <- if (length(args) >= 5) args[5] else "data_local/deconvolution_input"
message("[EXPR] expression dir: ", in_dir)

should_log1p_mag <- function(mat) {
  vals <- as.numeric(mat[seq_len(min(nrow(mat), 500)), seq_len(min(ncol(mat), 100))])
  vals <- vals[is.finite(vals)]
  if (!length(vals)) return(FALSE)
  (as.numeric(quantile(vals, 0.99, na.rm = TRUE)) > 50 || max(vals, na.rm = TRUE) > 1000)
}

quantile_normalize <- function(mat) {
  ranks <- apply(mat, 2, function(v) rank(v, na.last = "keep", ties.method = "average"))
  ref <- rowMeans(apply(mat, 2, function(v) sort(v, na.last = TRUE)), na.rm = TRUE)
  out <- apply(ranks, 2, function(r) {
    ok <- !is.na(r); v <- rep(NA_real_, length(r))
    v[ok] <- approx(seq_along(ref), ref, xout = r[ok], rule = 2)$y
    v
  })
  dimnames(out) <- dimnames(mat)
  out
}

all_files <- list.files(in_dir, full.names = TRUE)
data_files <- all_files[vapply(basename(all_files), is_expr_matrix_file, logical(1))]
ds_ids <- canon_dataset(vapply(data_files, get_dataset_id_raw, character(1)))
keep_ds <- !duplicated(ds_ids) & ds_ids %in% unique(dt$dataset)
data_files <- data_files[keep_ds]; ds_ids <- ds_ids[keep_ds]
names(data_files) <- ds_ids
message("[EXPR] cohorts: ", paste(sort(ds_ids), collapse = ", "))

expr_list <- list()
for (ds in sort(ds_ids)) {
  mat <- read_expr_any(data_files[[ds]])
  if (nrow(mat) < ncol(mat)) mat <- t(mat)
  rownames(mat) <- clean_gene_ids(rownames(mat))
  colnames(mat) <- canon_sample(colnames(mat))
  mat[!is.finite(mat)] <- NA
  if (should_log1p_mag(mat)) mat <- log1p(mat)
  mat <- mat[rowMeans(is.na(mat)) < 0.2, , drop = FALSE]
  mat <- quantile_normalize(mat)

  g <- intersect(feat_genes, rownames(mat))
  if (length(g) < 100) { message("[EXPR] skip ", ds, ": ", length(g), " genes"); next }
  z <- zscore_genes(mat[g, , drop = FALSE])
  colnames(z) <- paste(ds, colnames(z), sep = "::")
  expr_list[[ds]] <- z
  message("[EXPR] ", ds, ": ", length(g), " genes x ", ncol(z), " samples")
}

common_genes <- Reduce(intersect, lapply(expr_list, rownames))
expr_z <- do.call(cbind, lapply(expr_list, function(m) m[common_genes, , drop = FALSE]))
expr_z <- expr_z[, intersect(colnames(expr_z), dt$sample_key), drop = FALSE]
message("[EXPR] expr_z: ", nrow(expr_z), " genes x ", ncol(expr_z), " samples")

dt <- dt[sample_key %in% colnames(expr_z)]
message("[EXPR] dt after expr overlap: ", nrow(dt))

saveRDS(list(
  merged_all    = merged_all,
  dt            = dt,
  expr_z        = expr_z,
  prop_cols     = prop_cols,
  pc_cols       = pc_cols,      # names in the Fig4 scores file
  gpc_cols      = gpc_cols,     # the same PCs as columns of dt
  classes       = classes,
  n_expr_pcs    = length(pc_cols),
  fig4_dir      = fig4_dir
), file.path(out_dir, "objects", "inputs_exprz_dt.rds"))

fwrite(data.table(sample_key = colnames(expr_z)),
       file.path(out_dir, "objects", "expr_sample_keys.tsv"), sep = "\t")

message("[SAVE] ", file.path(out_dir, "objects", "inputs_exprz_dt.rds"))
message("\nNOTE: 02's pooled PCA is now redundant - the Fig4 PCs are ",
        "already columns of dt as gPC1..gPCn. The TCGA dedup block at the top of ",
        "04 is also redundant: those samples never enter, because the Fig4 ",
        "sample set already excludes them.")