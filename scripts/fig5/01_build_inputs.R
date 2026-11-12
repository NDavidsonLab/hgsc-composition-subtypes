#!/usr/bin/env Rscript
# ============================================================
# Figure 5, step 1: the analysis table and expression matrix
#
# Builds the inputs every later Figure 5 script reads. No panel is drawn
# here.
#
# The tumor set is the one the Figure 4 PCA used: 1,935 unique tumors,
# each TCGA patient profiled on both platforms represented once by its
# RNA-seq profile. Tumors outside the Figure 4 PCA are not in Figure 5
# either, so the two figures describe the same cohort.
#
# The expression matrix is rebuilt from the per-cohort files with the
# same processing as scripts/fig4/01_pca.R (log1p where linear, genes
# measured in at least 80% of samples, quantile normalization, z-score
# within cohort) and restricted to the Figure 4 feature genes. It is needed
# because 03_lodo_models.R refits the PCA inside each leave-one-dataset-out
# fold on the training cohorts only; using the Figure 4 PCs as features
# would let the held-out cohort shape the components.
#
# Outputs, written to <out_dir>/objects:
#
#   inputs_exprz_dt.rds    a list holding
#                            dt         one row per tumor: sample_key,
#                                       dataset, consensusOV call
#                                       (subtype_simple), the four subtype
#                                       probabilities, the nine inferred
#                                       proportions and the Figure 4 PCs
#                                       (gPC1 to gPCn)
#                            expr_z     z-scored expression, feature
#                                       genes x tumors
#                            prop_cols, pc_cols, gpc_cols, classes,
#                            n_expr_pcs, fig4_dir
#   expr_sample_keys.tsv   the tumors in expr_z
#
# Usage, from the repository root (normally run through 99_run_Fig5.R):
#
#   Rscript scripts/fig5/01_build_inputs.R \
#     <merged_ALL.csv> <fig4_dir> <out_dir> [n_expr_pcs] [expr_dir]
#
#   fig4_dir    where scripts/fig4/01_pca.R wrote pca_scores.tsv and
#               pca_feature_genes_common.tsv
#   n_expr_pcs  expression PCs per fold (default 10)
#   expr_dir    per-cohort expression matrices (default
#               data_local/deconvolution_input)
# ============================================================

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
source(file.path(get_script_dir(), "00_helpers.R"))

# ------------------------------------------------------------
# 1. Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3)
  stop("Usage: Rscript 01_build_inputs.R <merged_ALL.csv> <fig4_dir> <out_dir> [n_expr_pcs] [expr_dir]")

merged_all_path <- args[1]
fig4_dir        <- args[2]
out_dir         <- args[3]
n_expr_pcs      <- if (length(args) >= 4) as.integer(args[4]) else 10
in_dir          <- if (length(args) >= 5) args[5] else "data_local/deconvolution_input"

dir.create(file.path(out_dir, "objects"), recursive = TRUE, showWarnings = FALSE)

scores_path <- file.path(fig4_dir, "pca_scores.tsv")
feat_path   <- file.path(fig4_dir, "pca_feature_genes_common.tsv")
for (p in c(scores_path, feat_path, merged_all_path))
  if (!file.exists(p)) stop("Not found: ", p,
                            if (p != merged_all_path) "  (run Figure 4 first)")

# ------------------------------------------------------------
# 2. Figure 4 PCs, which also define the tumor set
# ------------------------------------------------------------
scores  <- fread(scores_path)
pc_cols <- intersect(paste0("PC", seq_len(n_expr_pcs)), names(scores))
if (length(pc_cols) < 2) stop("pca_scores.tsv has fewer than 2 PCs.")
message("[LOAD] Figure 4 scores: ", nrow(scores), " tumors, ", paste(pc_cols, collapse = ", "))

# ------------------------------------------------------------
# 3. merged_ALL.csv, keyed <dataset>::<sample> as in Figure 4
# ------------------------------------------------------------
merged_all <- fread(merged_all_path)
nms <- names(merged_all)
ds_idx <- pick_col(nms, c("dataset", "cohort", "study", "source_id"))
sm_idx <- pick_col(nms, c("sample", "tumor", "tumor_id", "sample_id"))
sg_idx <- pick_col(nms, c("sample_global", "sample_key"))
if (is.na(ds_idx)) stop("No dataset column in merged_ALL.")

# sample id from a sample column, or from a <dataset>::<sample> column
if (!is.na(sm_idx)) {
  sample_raw <- merged_all[[sm_idx]]
} else if (!is.na(sg_idx)) {
  sample_raw <- sub("^.*::", "", as.character(merged_all[[sg_idx]]))
} else stop("No sample column in merged_ALL.")

merged_all$dataset    <- canon_dataset(merged_all[[ds_idx]])
merged_all$sample     <- strip_dataset_prefix(canon_sample(sample_raw), merged_all$dataset)
merged_all$sample_key <- paste(merged_all$dataset, merged_all$sample, sep = "::")

# consensusOV call as IMR / DIF / PRO / MES
if (!"subtype" %in% names(merged_all)) stop("merged_ALL is missing 'subtype'.")
long_names <- c(Immunoreactive = "IMR", Differentiated = "DIF",
                Proliferative = "PRO", Mesenchymal = "MES")
call <- as.character(merged_all$subtype)
call[call %in% names(long_names)] <- long_names[call[call %in% names(long_names)]]
merged_all$subtype_simple <- factor(call, levels = c("IMR", "DIF", "PRO", "MES"))
message("[LOAD] merged_ALL rows: ", nrow(merged_all))

# Proportion columns: every remaining numeric-like column whose values lie
# between 0 and 1.
non_prop <- c("dataset", "sample", "sample_key", "subtype", "subtype_simple",
              "margin", "IMR", "DIF", "PRO", "MES", nms[na.omit(c(ds_idx, sm_idx, sg_idx))])
looks_like_prop <- function(v) {
  v <- v[is.finite(v)]
  if (length(v) < 20) return(FALSE)
  q <- quantile(v, c(0.01, 0.99))
  q[[1]] >= -0.05 && q[[2]] <= 1.05
}
prop_cols <- Filter(function(cn) looks_like_prop(coerce_numeric(merged_all[[cn]])),
                    setdiff(names(merged_all), non_prop))
if (!length(prop_cols)) stop("No proportion columns detected.")
message("[INFO] proportion columns (", length(prop_cols), "): ", paste(prop_cols, collapse = ", "))

# ------------------------------------------------------------
# 4. One row per tumor in the Figure 4 PCA
#
# The Figure 4 PCs are named gPC1 to gPCn ("global") so they cannot be
# confused with the PCs 03_lodo_models.R fits within each fold.
# ------------------------------------------------------------
dt <- merged_all[, c("sample_key", "dataset", "subtype_simple",
                     "IMR", "DIF", "PRO", "MES", prop_cols), with = FALSE]
for (cn in c(prop_cols, "IMR", "DIF", "PRO", "MES")) dt[[cn]] <- coerce_numeric(dt[[cn]])

gpc_cols <- paste0("g", pc_cols)
i <- match(dt$sample_key, scores$sample_key)
for (k in seq_along(pc_cols)) dt[[gpc_cols[k]]] <- scores[[pc_cols[k]]][i]

n_before <- nrow(dt)
dt <- dt[!is.na(subtype_simple) & !is.na(dt[[gpc_cols[1]]])]

# Check: no TCGA patient should appear on both platforms, since Figure 4
# already kept one profile each. A nonzero count means the Figure 4
# deduplication and this sample keying disagree.
bare <- sub("^[^:]+::", "", dt$sample_key)
dup_array <- dt$dataset == "TCGA_microarray" & bare %in% bare[dt$dataset == "TCGA_RNASeqV2"]
if (any(dup_array)) {
  warning(sum(dup_array), " TCGA patients are on both platforms after the Figure 4 ",
          "join; dropping their array profiles. Check the Figure 4 deduplication.")
  dt <- dt[!dup_array]
}
message("[JOIN] ", n_before, " -> ", nrow(dt), " tumors with a subtype call and Figure 4 PCs")
if (nrow(dt) < 100) stop("Too few tumors after the join.")

cat("\nTumors per cohort:\n"); print(dt[, .N, by = dataset][order(-N)])
cat("\nSubtype counts:\n");   print(table(dt$subtype_simple))
classes <- levels(dt$subtype_simple)

# ------------------------------------------------------------
# 5. Expression matrix, processed as in scripts/fig4/01_pca.R
# ------------------------------------------------------------
feat_genes <- as.character(fread(feat_path)[[1]])
message("\n[EXPR] Figure 4 feature genes: ", length(feat_genes), "; reading ", in_dir)

data_files <- list.files(in_dir, full.names = TRUE)
data_files <- data_files[vapply(basename(data_files), is_expr_matrix_file, logical(1))]
ds_ids <- canon_dataset(vapply(data_files, get_dataset_id_raw, character(1)))
keep <- !duplicated(ds_ids) & ds_ids %in% unique(dt$dataset)
data_files <- data_files[keep]; ds_ids <- ds_ids[keep]
names(data_files) <- ds_ids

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
  message("[EXPR] ", ds, ": ", length(g), " genes x ", ncol(z), " tumors")
}

common_genes <- Reduce(intersect, lapply(expr_list, rownames))
expr_z <- do.call(cbind, lapply(expr_list, function(m) m[common_genes, , drop = FALSE]))
expr_z <- expr_z[, intersect(colnames(expr_z), dt$sample_key), drop = FALSE]
dt <- dt[sample_key %in% colnames(expr_z)]
message("[EXPR] ", nrow(expr_z), " genes x ", ncol(expr_z), " tumors; ",
        nrow(dt), " tumors in the analysis table")

# ------------------------------------------------------------
# 6. Write
# ------------------------------------------------------------
saveRDS(list(merged_all = merged_all, dt = dt, expr_z = expr_z,
             prop_cols = prop_cols, pc_cols = pc_cols, gpc_cols = gpc_cols,
             classes = classes, n_expr_pcs = length(pc_cols), fig4_dir = fig4_dir),
        file.path(out_dir, "objects", "inputs_exprz_dt.rds"))
fwrite(data.table(sample_key = colnames(expr_z)),
       file.path(out_dir, "objects", "expr_sample_keys.tsv"), sep = "\t")
message("[SAVE] ", file.path(out_dir, "objects", "inputs_exprz_dt.rds"))
