# Load, clean, and integrate metadata and expression data to generate z-scored expression matrices and modeling inputs (dt, expr_z) for downstream analyses.
source("scripts/fig5/00_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
merged_all_path <- args[1]
in_dir          <- args[2]
out_dir         <- args[3]
top_mad_genes   <- as.integer(args[4])
n_expr_pcs      <- as.integer(args[5])

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out_dir, "objects"), recursive = TRUE, showWarnings = FALSE)

message("[INFO] merged_ALL: ", merged_all_path)
message("[INFO] in_dir:     ", in_dir)
message("[INFO] out_dir:    ", out_dir)
message("[INFO] top_mad:    ", top_mad_genes)
message("[INFO] n_expr_pcs: ", n_expr_pcs)

if (!file.exists(merged_all_path)) stop("Missing: ", merged_all_path)
if (!dir.exists(in_dir)) stop("Missing directory: ", in_dir)

# ----------------------------
# Load merged_ALL + standardize keys
# ----------------------------
merged_all <- fread(merged_all_path)
nms <- names(merged_all)

ds_idx <- pick_col(nms, c("dataset", "cohort", "study", "source_id"))
sm_idx <- pick_col(nms, c("sample", "tumor", "tumor_id", "sample_id"))
sg_idx <- pick_col(nms, c("sample_global", "sample_key"))

if (is.na(ds_idx)) stop("Could not find dataset column in merged_ALL. Columns: ", paste(nms, collapse = ", "))

if (!is.na(sm_idx)) {
  merged_all$dataset_raw <- merged_all[[ds_idx]]
  merged_all$sample_raw  <- merged_all[[sm_idx]]
} else if (!is.na(sg_idx)) {
  merged_all$dataset_raw <- merged_all[[ds_idx]]
  merged_all$sample_raw  <- sub("^.*::", "", as.character(merged_all[[sg_idx]]))
} else {
  stop("Could not find sample column in merged_ALL (need sample or sample_global/sample_key).")
}

merged_all$dataset <- canon_dataset(merged_all$dataset_raw)
merged_all$sample  <- canon_sample(merged_all$sample_raw)
merged_all$sample  <- strip_dataset_prefix(merged_all$sample, merged_all$dataset)
merged_all$sample_key <- paste(merged_all$dataset, merged_all$sample, sep = "::")

if (!("subtype" %in% names(merged_all))) stop("merged_ALL missing 'subtype' column.")

merged_all$subtype_simple <- as.character(merged_all$subtype)
merged_all$subtype_simple[merged_all$subtype_simple %in% c("Immunoreactive")] <- "IMR"
merged_all$subtype_simple[merged_all$subtype_simple %in% c("Differentiated")] <- "DIF"
merged_all$subtype_simple[merged_all$subtype_simple %in% c("Proliferative")]  <- "PRO"
merged_all$subtype_simple[merged_all$subtype_simple %in% c("Mesenchymal")]    <- "MES"
merged_all$subtype_simple <- factor(merged_all$subtype_simple, levels = c("IMR", "DIF", "PRO", "MES"))

message("[LOAD] merged_ALL rows: ", nrow(merged_all))
message("[LOAD] datasets: ", paste(sort(unique(merged_all$dataset)), collapse = ", "))

# ----------------------------
# Identify prop columns
# ----------------------------
exclude_cols <- unique(c(
  "dataset_raw","sample_raw","dataset","sample","sample_key",
  "subtype","subtype_simple","margin",
  "IMR","DIF","PRO","MES"
))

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
if (length(prop_cols) == 0) stop("No cell-type proportion columns detected. Check merged_ALL.csv.")
message("[INFO] prop_cols (n=", length(prop_cols), "): ", paste(prop_cols, collapse = ", "))

# ----------------------------
# Build expr_z from in_dir
# ----------------------------
all_files <- list.files(in_dir, full.names = TRUE)
bn_all <- basename(all_files)
data_files <- all_files[vapply(bn_all, is_expr_matrix_file, logical(1))]
if (length(data_files) == 0) {
  stop("No expression matrix files found in: ", in_dir,
       "\nExpected bulk_data_<DATASET>.tsv or expression_<DATASET>.tsv (not meta files).")
}

datasets_raw <- vapply(data_files, get_dataset_id_raw, character(1))
datasets <- canon_dataset(datasets_raw)

dup <- duplicated(datasets)
if (any(dup)) {
  message("[WARN] duplicate canonical dataset IDs; keeping first: ", paste(unique(datasets[dup]), collapse = ", "))
  data_files <- data_files[!dup]
  datasets <- datasets[!dup]
}
names(data_files) <- datasets

message("[INFO] expression matrix files:")
message(paste(" -", basename(data_files), collapse = "\n"))

expr_list_raw <- list()
for (ds in sort(datasets)) {
  message("[LOAD] expr: ", ds)
  mat <- read_expr_any(data_files[[ds]])

  if (nrow(mat) < ncol(mat)) {
    mat <- t(mat)
    message("  [expr] transposed to genes x samples")
  }
  message("  [expr] dim = ", nrow(mat), " x ", ncol(mat))

  rownames(mat) <- clean_gene_ids(rownames(mat))
  colnames(mat) <- canon_sample(colnames(mat))
  mat[!is.finite(mat)] <- NA

  if (should_log1p(mat)) {
    message("  [norm] count-like; applying log1p")
    mat <- log1p(mat)
  } else {
    message("  [norm] treating as already continuous/log")
  }

  mat <- mat[rowMeans(is.na(mat)) < 0.2, , drop = FALSE]
  keep <- top_by_mad(mat, top_n = top_mad_genes)
  mat <- mat[keep, , drop = FALSE]

  expr_list_raw[[ds]] <- mat
}

common_genes <- Reduce(intersect, lapply(expr_list_raw, rownames))
message("[INFO] common genes after MAD filter: ", length(common_genes))
if (length(common_genes) < 500) {
  stop("Too few common genes (", length(common_genes), "). Increase top_mad_genes or set top_mad_genes=0.")
}

expr_list_z <- list()
for (ds in sort(datasets)) {
  mat <- expr_list_raw[[ds]][common_genes, , drop = FALSE]
  z <- zscore_genes(mat)
  colnames(z) <- paste(ds, colnames(z), sep = "::")
  expr_list_z[[ds]] <- z
}

expr_z <- do.call(cbind, expr_list_z)
message("[INFO] expr_z dim (genes x samples): ", nrow(expr_z), " x ", ncol(expr_z))

keep_keys <- intersect(colnames(expr_z), merged_all$sample_key)
message("[INFO] sample_key intersection: ", length(keep_keys))
if (length(keep_keys) < 100) stop("Too few overlapping sample_keys between expr_z and merged_ALL.")

expr_z <- expr_z[, keep_keys, drop = FALSE]

# ----------------------------
# Modeling dt (restricted to expr overlap)
# ----------------------------
dt <- merged_all[, c("sample_key", "dataset", "subtype_simple", "IMR","DIF","PRO","MES", prop_cols), with = FALSE]
for (cn in prop_cols) dt[[cn]] <- coerce_numeric(dt[[cn]])
for (cn in c("IMR","DIF","PRO","MES")) if (cn %in% names(dt)) dt[[cn]] <- coerce_numeric(dt[[cn]])
dt <- dt[!is.na(subtype_simple)]
dt <- dt[sample_key %in% colnames(expr_z)]
classes <- levels(dt$subtype_simple)
message("[INFO] dt rows after expr overlap: ", nrow(dt))

# ----------------------------
# Save objects
# ----------------------------
saveRDS(list(
  merged_all = merged_all,
  dt = dt,
  expr_z = expr_z,
  prop_cols = prop_cols,
  classes = classes,
  n_expr_pcs = n_expr_pcs,
  top_mad_genes = top_mad_genes
), file.path(out_dir, "objects", "inputs_exprz_dt.rds"))

fwrite(data.table(sample_key = colnames(expr_z)),
       file.path(out_dir, "objects", "expr_sample_keys.tsv"), sep = "\t")

message("[SAVE] ", file.path(out_dir, "objects", "inputs_exprz_dt.rds"))
