#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(nnet)        # multinom()
  library(matrixStats) # rowMads, rowSds
  library(irlba)       # prcomp_irlba
})

# Try to use ranger (fast RF). If not available, fall back to randomForest.
has_ranger <- requireNamespace("ranger", quietly = TRUE)
has_rf     <- requireNamespace("randomForest", quietly = TRUE)
if (!has_ranger && !has_rf) {
  stop("Need either 'ranger' or 'randomForest' installed for random forest models.")
}

# ============================================================
# Figure 5 (Option A): LODO prediction using:
#   - Composition features (cell-type proportions)
#   - Expression PCs computed *within each LODO split* (no leakage)
#   - Reads expression matrices from in_dir and constructs expr_z here
# ============================================================

# ----------------------------
# Args (Option A)
# ----------------------------
args <- commandArgs(trailingOnly = TRUE)

merged_all_path <- ifelse(length(args) >= 1, args[1],
  "data_local/merged/merged_ALL.csv"
)

in_dir <- ifelse(length(args) >= 2, args[2],
  "data_local/deconvolution_input"
)

out_dir <- ifelse(length(args) >= 3, args[3],
  "results/Fig5_prediction"
)

top_mad_genes <- ifelse(length(args) >= 4, as.integer(args[4]), 5000)
n_expr_pcs    <- ifelse(length(args) >= 5, as.integer(args[5]), 10)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("Merged ALL:     ", merged_all_path)
message("Expr input dir: ", in_dir)
message("Output dir:     ", out_dir)
message("top_mad_genes:  ", top_mad_genes)
message("n_expr_pcs:     ", n_expr_pcs)
message("RF backend:     ", if (has_ranger) "ranger" else "randomForest")

if (!file.exists(merged_all_path)) stop("Missing: ", merged_all_path)
if (!dir.exists(in_dir)) stop("Missing directory: ", in_dir)

# ----------------------------
# Helpers
# ----------------------------
subtype_colors <- c(
  IMR = "#6A3D9A",
  DIF = "#4D4D4D",
  PRO = "#1F4E79",
  MES = "#8C2D23"
)

bt <- function(x) paste0("`", x, "`")  # backtick-quote for formula safety
coerce_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

canon_dataset <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.", "_", x)
  x <- gsub("_eset$", "", x)
  trimws(x)
}

canon_sample <- function(x) trimws(as.character(x))

# IMPORTANT: must work elementwise (dataset is vector)
strip_dataset_prefix <- function(sample, dataset) {
  s  <- trimws(as.character(sample))
  ds <- as.character(dataset)

  # remove "DATASET_" or "DATASET." at start (elementwise)
  s <- mapply(function(si, dsi) sub(paste0("^", dsi, "[_.]"), "", si), s, ds, USE.NAMES = FALSE)

  # also try canonicalized dataset id (dots->underscores)
  ds_us <- canon_dataset(ds)
  s <- mapply(function(si, dsi) sub(paste0("^", dsi, "[_.]"), "", si), s, ds_us, USE.NAMES = FALSE)

  trimws(s)
}

# Derive sample_key the same way as Fig4 did (robust to different columns)
pick_col <- function(nms, candidates) {
  nms_l <- tolower(nms)
  cand_l <- tolower(candidates)
  hit <- match(cand_l, nms_l)
  hit <- hit[!is.na(hit)]
  if (length(hit)) return(hit[1])
  NA_integer_
}

# balanced accuracy for multiclass
balanced_accuracy <- function(y_true, y_pred, classes) {
  y_true <- factor(y_true, levels = classes)
  y_pred <- factor(y_pred, levels = classes)
  tab <- table(y_true, y_pred)
  rec <- rep(NA_real_, length(classes))
  names(rec) <- classes
  for (cl in classes) {
    denom <- sum(tab[cl, ])
    rec[cl] <- if (denom == 0) NA_real_ else tab[cl, cl] / denom
  }
  mean(rec, na.rm = TRUE)
}

macro_f1 <- function(y_true, y_pred, classes) {
  y_true <- factor(y_true, levels = classes)
  y_pred <- factor(y_pred, levels = classes)
  tab <- table(y_true, y_pred)
  f1s <- rep(NA_real_, length(classes))
  names(f1s) <- classes
  for (cl in classes) {
    tp <- tab[cl, cl]
    fp <- sum(tab[, cl]) - tp
    fn <- sum(tab[cl, ]) - tp
    prec <- if ((tp + fp) == 0) NA_real_ else tp / (tp + fp)
    rec  <- if ((tp + fn) == 0) NA_real_ else tp / (tp + fn)
    f1s[cl] <- if (is.na(prec) || is.na(rec) || (prec + rec) == 0) NA_real_ else 2 * prec * rec / (prec + rec)
  }
  mean(f1s, na.rm = TRUE)
}

# Residualize y on X (+ optional dataset fixed effects)
residualize <- function(df, y_col, x_cols, add_dataset = TRUE) {
  d <- df[, c("dataset", y_col, x_cols), with = FALSE]
  keep <- is.finite(d[[y_col]])
  for (cc in x_cols) keep <- keep & is.finite(d[[cc]])
  d <- d[keep]
  if (nrow(d) < 30) return(rep(NA_real_, nrow(df)))

  fml <- if (add_dataset) {
    as.formula(paste0(bt(y_col), " ~ ", paste(c(bt(x_cols), "dataset"), collapse = " + ")))
  } else {
    as.formula(paste0(bt(y_col), " ~ ", paste(bt(x_cols), collapse = " + ")))
  }

  fit <- lm(fml, data = d)
  res <- rep(NA_real_, nrow(df))
  res[keep] <- residuals(fit)
  res
}

# ----------------------------
# Expression helpers (build expr_z like Fig4)
# ----------------------------
clean_gene_ids <- function(g) {
  g <- gsub("^X", "", g)
  g <- gsub("\\.\\d+$", "", g) # strip Ensembl version
  g
}

should_log1p <- function(mat) {
  vals <- as.numeric(mat[seq_len(min(nrow(mat), 200)),
                        seq_len(min(ncol(mat), 50))])
  vals <- vals[is.finite(vals)]
  if (length(vals) == 0) return(FALSE)
  frac_int <- mean(abs(vals - round(vals)) < 1e-6)
  q99 <- as.numeric(quantile(vals, 0.99, na.rm = TRUE))
  (frac_int > 0.8 && q99 > 50)
}

zscore_genes <- function(mat) {
  mu <- rowMeans(mat, na.rm = TRUE)
  sdv <- matrixStats::rowSds(mat, na.rm = TRUE)
  sdv[sdv == 0 | !is.finite(sdv)] <- NA
  z <- (mat - mu) / sdv
  z[!is.finite(z)] <- 0
  z
}

top_by_mad <- function(mat, top_n = 5000) {
  if (top_n <= 0) return(rownames(mat))
  mads <- matrixStats::rowMads(mat, na.rm = TRUE)
  o <- order(mads, decreasing = TRUE)
  rownames(mat)[o[seq_len(min(top_n, length(o)))]]
}

read_expr_any <- function(path) {
  bn <- basename(path)
  sep <- "\t"
  if (grepl("\\.csv(\\.(gz|bgz))?$", bn, ignore.case = TRUE)) sep <- ","
  df <- fread(path, sep = sep, header = TRUE)
  rn <- df[[1]]
  mat <- as.matrix(df[, -1, with = FALSE])
  rownames(mat) <- rn
  storage.mode(mat) <- "numeric"
  mat
}

is_expr_matrix_file <- function(bn) {
  is_matrix <- grepl("^(bulk_data|expression)_", bn)
  is_meta   <- grepl("^(bulk_meta|expression_meta)_", bn)
  has_ext   <- grepl("\\.(tsv|csv|txt)(\\.(gz|bgz))?$", bn, ignore.case = TRUE)
  is_matrix && !is_meta && has_ext
}

get_dataset_id_raw <- function(path) {
  bn <- basename(path)
  x <- sub("^(bulk_data|expression)_", "", bn)
  x <- sub("\\.(tsv|csv|txt)(\\.(gz|bgz))?$", "", x)
  x
}

# ----------------------------
# Load merged_ALL.csv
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

message("Merged_ALL rows: ", nrow(merged_all))
message("Datasets: ", paste(sort(unique(merged_all$dataset)), collapse = ", "))

# ----------------------------
# Identify cell-type proportion columns (exclude subtype probs + metadata)
# ----------------------------
exclude_cols <- unique(c(
  "dataset_raw","sample_raw","dataset","sample","sample_key",
  "subtype","subtype_simple","margin",
  "IMR","DIF","PRO","MES"  # subtype probability columns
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

message("Cell-type proportion features (n=", length(prop_cols), "): ",
        paste(prop_cols, collapse = ", "))

# ----------------------------
# Build expr_z (genes x samples) from in_dir (Option A)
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

# Deduplicate after canonicalization
dup <- duplicated(datasets)
if (any(dup)) {
  message("WARNING: Duplicate canonical dataset IDs; keeping first occurrence for: ",
          paste(unique(datasets[dup]), collapse = ", "))
  data_files <- data_files[!dup]
  datasets <- datasets[!dup]
}
names(data_files) <- datasets

message("Expression matrix files detected:")
message(paste(" -", basename(data_files), collapse = "\n"))

expr_list_raw <- list()

for (ds in sort(datasets)) {
  message("\n--- Loading expression for ", ds, " ---")
  mat <- read_expr_any(data_files[[ds]])

  # Heuristic: if samples x genes, transpose
  if (nrow(mat) < ncol(mat)) {
    mat <- t(mat)
    message("  [expr] Transposed to genes x samples")
  }
  message("  [expr] dim genes x samples = ", nrow(mat), " x ", ncol(mat))

  rownames(mat) <- clean_gene_ids(rownames(mat))
  colnames(mat) <- canon_sample(colnames(mat))
  mat[!is.finite(mat)] <- NA

  if (should_log1p(mat)) {
    message("  [norm] Detected count-like data; applying log1p.")
    mat <- log1p(mat)
  } else {
    message("  [norm] Treating as already on continuous/log scale.")
  }

  # Drop genes with too many NAs
  mat <- mat[rowMeans(is.na(mat)) < 0.2, , drop = FALSE]

  keep <- top_by_mad(mat, top_n = top_mad_genes)
  mat <- mat[keep, , drop = FALSE]

  expr_list_raw[[ds]] <- mat
}

common_genes <- Reduce(intersect, lapply(expr_list_raw, rownames))
message("\nCommon genes across datasets (after MAD filter): ", length(common_genes))
if (length(common_genes) < 500) {
  stop("Too few common genes (", length(common_genes),
       "). Increase top_mad_genes or set top_mad_genes=0.")
}

expr_list_z <- list()
for (ds in sort(datasets)) {
  mat <- expr_list_raw[[ds]][common_genes, , drop = FALSE]
  z <- zscore_genes(mat)
  colnames(z) <- paste(ds, colnames(z), sep = "::")  # sample_key format
  expr_list_z[[ds]] <- z
}

expr_z <- do.call(cbind, expr_list_z)  # genes x samples
message("Combined z-scored matrix dim (genes x samples): ", nrow(expr_z), " x ", ncol(expr_z))

# Intersect to samples with metadata
keep_keys <- intersect(colnames(expr_z), merged_all$sample_key)
message("Samples with metadata (intersection): ", length(keep_keys))
if (length(keep_keys) < 100) {
  stop("Too few overlapping sample_keys between expr_z and merged_all.\n",
       "Example expr keys: ", paste(head(colnames(expr_z), 5), collapse = ", "), "\n",
       "Example merged keys: ", paste(head(merged_all$sample_key, 5), collapse = ", "))
}
expr_z <- expr_z[, keep_keys, drop = FALSE]

# ----------------------------
# Build modeling dt (NO PCs joined here; PCs created per LODO split)
# ----------------------------
dt <- merged_all[, c("sample_key", "dataset", "subtype_simple", "IMR","DIF","PRO","MES", prop_cols), with = FALSE]

# Coerce numeric
for (cn in prop_cols) dt[[cn]] <- coerce_numeric(dt[[cn]])
for (cn in c("IMR","DIF","PRO","MES")) if (cn %in% names(dt)) dt[[cn]] <- coerce_numeric(dt[[cn]])

classes <- levels(dt$subtype_simple)
dt <- dt[!is.na(subtype_simple)]

# Restrict dt to samples we have expression for (helps downstream)
dt <- dt[sample_key %in% colnames(expr_z)]
message("Modeling rows after restricting to expr_z overlap: ", nrow(dt))

# -------------------------------------------
# Fig5A: Variance explained (Adjusted R^2) of subtype probabilities by composition
# -------------------------------------------
subprob_cols <- intersect(c("IMR","DIF","PRO","MES"), names(dt))
if (length(subprob_cols) < 4) {
  message("WARNING: Did not find all subtype probability columns IMR/DIF/PRO/MES. Found: ",
          paste(subprob_cols, collapse = ", "))
}

r2_rows <- list()
for (sp in subprob_cols) {
  d <- dt[is.finite(get(sp))]
  if (nrow(d) < 50) next
  fml <- as.formula(paste0(bt(sp), " ~ ", paste(c(bt(prop_cols), "dataset"), collapse = " + ")))
  fit <- lm(fml, data = d)
  r2_rows[[sp]] <- data.table(
    subtype_prob = sp,
    adj_r2 = summary(fit)$adj.r.squared,
    n = nrow(d)
  )
}
r2_dt <- rbindlist(r2_rows, fill = TRUE)
if (nrow(r2_dt) == 0) stop("Fig5A: no R^2 rows computed (check subtype prob columns / filtering).")

r2_dt[, subtype_prob := factor(subtype_prob, levels = c("IMR","DIF","PRO","MES"))]
fwrite(r2_dt, file.path(out_dir, "Fig5A_subtypeprob_R2_by_props.tsv"), sep = "\t")

r2_dt[, subtype_prob := factor(
  subtype_prob,
  levels = c("MES", "PRO", "DIF", "IMR")
)]

p5a <- ggplot(r2_dt, aes(y = subtype_prob, x = adj_r2, color = subtype_prob)) +
  geom_vline(xintercept = c(0.25, 0.5, 0.75),
             linetype = "dotted", alpha = 0.5) +

  geom_segment(
    aes(x = 0, xend = adj_r2, yend = subtype_prob),
    linewidth = 1.6,
    alpha = 0.85
  ) +

  geom_point(size = 5.2) +

  scale_color_manual(values = subtype_colors) +

  scale_x_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    labels = c("0", "0.25", "0.5", "0.75", "1")
  ) +

  theme_bw() +
  theme(
    axis.title = element_blank(),
    axis.text.x  = element_text(size = 22),
    axis.text.y  = element_text(size = 24),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    legend.position = "none"
  ) +
  labs(
    x = "Adjusted R² (variance explained by cell-type composition)"
  )

ggsave(file.path(out_dir, "Fig5A_R2_subtypeprob_by_composition.pdf"),
       p5a, width = 3.8, height = 3.9, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig5A_R2_subtypeprob_by_composition.png"),
       p5a, width = 3.8, height = 3.9, dpi = 600)

# -------------------------------------------
# Fig5B: Correlations before vs after residualizing subtype probabilities on composition
# -------------------------------------------
corr_long <- function(df, y_cols, x_cols, label) {
  out <- list()
  for (y in y_cols) {
    for (x in x_cols) {
      yy <- df[[y]]; xx <- df[[x]]
      ok <- is.finite(yy) & is.finite(xx)
      if (sum(ok) < 30) next
      rho <- suppressWarnings(cor(yy[ok], xx[ok], method = "spearman"))
      out[[paste(y, x, sep = "::")]] <- data.table(
        panel = label,
        subtype_prob = y,
        cell_type = x,
        rho = as.numeric(rho)
      )
    }
  }
  rbindlist(out, fill = TRUE)
}

res_dt <- copy(dt)
for (sp in subprob_cols) {
  res_dt[[paste0(sp, "_resid")]] <- residualize(res_dt, sp, prop_cols, add_dataset = TRUE)
}

raw_corr <- corr_long(dt, subprob_cols, prop_cols, "Raw subtype probabilities")
res_corr <- corr_long(res_dt, paste0(subprob_cols, "_resid"), prop_cols, "Residualized on composition + dataset")
res_corr[, subtype_prob := gsub("_resid$", "", subtype_prob)]
corr_dt <- rbind(raw_corr, res_corr)
fwrite(corr_dt, file.path(out_dir, "Fig5B_corr_subtypeprob_vs_props_raw_vs_resid.tsv"), sep = "\t")

p5b <- ggplot(corr_dt, aes(x = subtype_prob, y = cell_type, fill = rho)) +
  geom_tile() +
  facet_wrap(~panel, nrow = 1) +
  theme_bw() +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 12),
    strip.text = element_text(size = 14),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  ) +
  labs(fill = "Spearman ρ")

ggsave(file.path(out_dir, "Fig5B_corr_heatmap_raw_vs_resid.pdf"),
       p5b, width = 11.5, height = 5.6, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig5B_corr_heatmap_raw_vs_resid.png"),
       p5b, width = 11.5, height = 5.6, dpi = 600)

# -------------------------------------------
# Model fitting: multinom + RF
# -------------------------------------------
fit_predict_multinom <- function(train_df, test_df, y_col, x_cols, classes) {
  keep_cols <- intersect(c("sample_key", y_col, x_cols), names(train_df))
  train <- train_df[, keep_cols, with = FALSE]
  keep_cols2 <- intersect(c("sample_key", y_col, x_cols), names(test_df))
  test  <- test_df[, keep_cols2, with = FALSE]

  ok_train <- !is.na(train[[y_col]])
  for (cc in x_cols) ok_train <- ok_train & is.finite(train[[cc]])
  train <- train[ok_train]

  ok_test <- !is.na(test[[y_col]])
  for (cc in x_cols) ok_test <- ok_test & is.finite(test[[cc]])
  test <- test[ok_test]

  if (nrow(train) < 50 || nrow(test) < 20) return(NULL)

  train[[y_col]] <- factor(train[[y_col]], levels = classes)
  test[[y_col]]  <- factor(test[[y_col]],  levels = classes)
  if (any(table(train[[y_col]]) == 0)) return(NULL)

  fml <- as.formula(paste0(bt(y_col), " ~ ", paste(bt(x_cols), collapse = " + ")))
  fit <- suppressWarnings(nnet::multinom(fml, data = as.data.frame(train), trace = FALSE, MaxNWts = 20000))

  pred_class <- predict(fit, newdata = as.data.frame(test), type = "class")
  pred_prob  <- predict(fit, newdata = as.data.frame(test), type = "probs")

  if (is.vector(pred_prob)) {
    pred_prob <- matrix(pred_prob, ncol = length(classes), byrow = TRUE)
    colnames(pred_prob) <- classes
  } else {
    pred_prob <- as.matrix(pred_prob)
    miss <- setdiff(classes, colnames(pred_prob))
    if (length(miss)) {
      add <- matrix(0, nrow = nrow(pred_prob), ncol = length(miss))
      colnames(add) <- miss
      pred_prob <- cbind(pred_prob, add)
    }
    pred_prob <- pred_prob[, classes, drop = FALSE]
  }

  list(
    sample_key = as.character(test$sample_key),
    y_true = test[[y_col]],
    y_pred = factor(pred_class, levels = classes),
    probs  = pred_prob
  )
}

fit_predict_rf <- function(train_df, test_df, y_col, x_cols, classes, seed = 1L) {
  keep_cols <- intersect(c("sample_key", y_col, x_cols), names(train_df))
  train <- train_df[, keep_cols, with = FALSE]
  keep_cols2 <- intersect(c("sample_key", y_col, x_cols), names(test_df))
  test  <- test_df[, keep_cols2, with = FALSE]

  ok_train <- !is.na(train[[y_col]])
  for (cc in x_cols) ok_train <- ok_train & is.finite(train[[cc]])
  train <- train[ok_train]

  ok_test <- !is.na(test[[y_col]])
  for (cc in x_cols) ok_test <- ok_test & is.finite(test[[cc]])
  test <- test[ok_test]

  if (nrow(train) < 50 || nrow(test) < 20) return(NULL)

  train[[y_col]] <- factor(train[[y_col]], levels = classes)
  test[[y_col]]  <- factor(test[[y_col]],  levels = classes)
  if (any(table(train[[y_col]]) == 0)) return(NULL)

  set.seed(seed)

  if (has_ranger) {
    df_tr <- as.data.frame(train)
    df_te <- as.data.frame(test)
    fml <- as.formula(paste0(y_col, " ~ ", paste(x_cols, collapse = " + ")))

    fit <- ranger::ranger(
      formula = fml,
      data = df_tr,
      classification = TRUE,
      num.trees = 1000,
      mtry = max(1, floor(sqrt(length(x_cols)))),
      min.node.size = 1,
      importance = "none",
      probability = TRUE,
      respect.unordered.factors = "order"
    )

    pr <- as.matrix(predict(fit, data = df_te)$predictions)

    miss <- setdiff(classes, colnames(pr))
    if (length(miss)) {
      add <- matrix(0, nrow = nrow(pr), ncol = length(miss))
      colnames(add) <- miss
      pr <- cbind(pr, add)
    }
    pr <- pr[, classes, drop = FALSE]

    pred_class <- colnames(pr)[max.col(pr, ties.method = "first")]
    pred_class <- factor(pred_class, levels = classes)

  } else {
    df_tr <- as.data.frame(train)
    df_te <- as.data.frame(test)
    names(df_tr) <- make.names(names(df_tr), unique = TRUE)
    names(df_te) <- make.names(names(df_te), unique = TRUE)

    yname <- make.names(y_col)
    xnames <- setdiff(names(df_tr), yname)
    fml <- as.formula(paste0(yname, " ~ ", paste(xnames, collapse = " + ")))

    fit <- randomForest::randomForest(fml, data = df_tr, ntree = 1000)

    pr <- as.matrix(predict(fit, newdata = df_te, type = "prob"))
    miss <- setdiff(classes, colnames(pr))
    if (length(miss)) {
      add <- matrix(0, nrow = nrow(pr), ncol = length(miss))
      colnames(add) <- miss
      pr <- cbind(pr, add)
    }
    pr <- pr[, classes, drop = FALSE]

    pred_class <- predict(fit, newdata = df_te, type = "class")
    pred_class <- factor(as.character(pred_class), levels = classes)
  }

  list(
    sample_key = as.character(test$sample_key),
    y_true = test[[y_col]],
    y_pred = pred_class,
    probs  = pr
  )
}

# -------------------------------------------
# LODO-safe PCA helper (TRAIN-only fit; TEST projection)
# -------------------------------------------
fit_project_pca <- function(expr_z, train_keys, test_keys, n_pcs = 10, seed = 1L) {
  stopifnot(is.matrix(expr_z))
  stopifnot(all(train_keys %in% colnames(expr_z)))
  stopifnot(all(test_keys  %in% colnames(expr_z)))

  Xtr <- t(expr_z[, train_keys, drop = FALSE]) # samples x genes
  Xte <- t(expr_z[, test_keys,  drop = FALSE])

  Xtr[!is.finite(Xtr)] <- 0
  Xte[!is.finite(Xte)] <- 0

  set.seed(seed)
  pca <- irlba::prcomp_irlba(Xtr, n = n_pcs, center = FALSE, scale. = FALSE)

  te_scores <- Xte %*% pca$rotation

  pc_names <- paste0("PC", seq_len(n_pcs))

  tr_dt <- as.data.table(pca$x)
  setnames(tr_dt, colnames(tr_dt), pc_names)
  tr_dt[, sample_key := train_keys]

  te_dt <- as.data.table(te_scores)
  setnames(te_dt, colnames(te_dt), pc_names)
  te_dt[, sample_key := test_keys]

  list(train_pcs = tr_dt, test_pcs = te_dt, pc_names = pc_names)
}

# -------------------------------------------
# Probability table helper for ROC/AUC
# -------------------------------------------
add_probs <- function(out, algorithm, model, ds_hold, classes) {
  # out must be list(sample_key, y_true, y_pred, probs)
  if (is.null(out) || is.null(out$probs)) return(NULL)

  pr <- out$probs

  # Ensure pr is a matrix
  if (is.vector(pr)) {
    pr <- matrix(pr, ncol = length(classes), byrow = TRUE)
    colnames(pr) <- classes
  } else {
    pr <- as.matrix(pr)
    # If no colnames, assume class order
    if (is.null(colnames(pr)) || any(colnames(pr) == "")) {
      colnames(pr) <- classes[seq_len(min(ncol(pr), length(classes)))]
    }
  }

  # Ensure all classes exist as columns; fill missing with 0
  miss <- setdiff(classes, colnames(pr))
  if (length(miss)) {
    add <- matrix(0, nrow = nrow(pr), ncol = length(miss))
    colnames(add) <- miss
    pr <- cbind(pr, add)
  }

  # Reorder columns to match classes exactly
  pr <- pr[, classes, drop = FALSE]

  # Build output DT
  dtp <- data.table(
    dataset_holdout = ds_hold,
    algorithm = algorithm,
    model = model,
    sample_key = if (!is.null(out$sample_key)) as.character(out$sample_key) else as.character(seq_len(nrow(pr))),
    y_true = as.character(out$y_true)
  )

  # Attach p_<class> columns
  for (cl in classes) {
    dtp[[paste0("p_", cl)]] <- as.numeric(pr[, cl])
  }

  dtp
}


# -------------------------------------------
# Fig5C: Prediction (leave-one-dataset-out), with PCA per split
# -------------------------------------------
datasets <- sort(unique(dt$dataset))
pred_rows <- list()
pred_all  <- list()
prob_all  <- list()

# overlap sanity
overlap_keys <- intersect(colnames(expr_z), dt$sample_key)
if (length(overlap_keys) < 50) stop("Too few overlapping sample_keys between expr_z and dt.")

for (ds_hold in datasets) {
  train_df <- dt[dataset != ds_hold]
  test_df  <- dt[dataset == ds_hold]

  train_keys <- intersect(train_df$sample_key, colnames(expr_z))
  test_keys  <- intersect(test_df$sample_key,  colnames(expr_z))

  if (length(train_keys) < 60 || length(test_keys) < 20) {
    message("Skipping holdout ", ds_hold, " (too few expr samples for PCA/projection).")
    next
  }

  # TRAIN-only PCA, TEST projection
  pca_out <- fit_project_pca(expr_z, train_keys, test_keys, n_pcs = n_expr_pcs, seed = 1L)
  pc_names_split <- pca_out$pc_names

  train_df2 <- merge(train_df, pca_out$train_pcs, by = "sample_key", all.x = FALSE)
  test_df2  <- merge(test_df,  pca_out$test_pcs,  by = "sample_key", all.x = FALSE)

  out_comp_mn <- fit_predict_multinom(train_df2, test_df2, "subtype_simple", prop_cols, classes)
  out_expr_mn <- fit_predict_multinom(train_df2, test_df2, "subtype_simple", pc_names_split, classes)

  out_comp_rf <- fit_predict_rf(train_df2, test_df2, "subtype_simple", prop_cols, classes, seed = 1001L)
  out_expr_rf <- fit_predict_rf(train_df2, test_df2, "subtype_simple", pc_names_split, classes, seed = 1001L)
  out_both_rf <- fit_predict_rf(train_df2, test_df2, "subtype_simple", c(prop_cols, pc_names_split), classes, seed = 1001L)

  if (is.null(out_comp_mn) || is.null(out_expr_mn) ||
      is.null(out_comp_rf) || is.null(out_expr_rf) || is.null(out_both_rf)) {
    message("Skipping holdout ", ds_hold, " (one or more models not viable: class missing / too few samples).")
    next
  }

  met <- data.table(
    dataset_holdout = ds_hold,
    n_test = length(out_comp_mn$y_true),

    acc_mn_comp    = mean(out_comp_mn$y_pred == out_comp_mn$y_true),
    balacc_mn_comp = balanced_accuracy(out_comp_mn$y_true, out_comp_mn$y_pred, classes),
    f1_mn_comp     = macro_f1(out_comp_mn$y_true, out_comp_mn$y_pred, classes),

    acc_mn_expr    = mean(out_expr_mn$y_pred == out_expr_mn$y_true),
    balacc_mn_expr = balanced_accuracy(out_expr_mn$y_true, out_expr_mn$y_pred, classes),
    f1_mn_expr     = macro_f1(out_expr_mn$y_true, out_expr_mn$y_pred, classes),

    acc_rf_comp    = mean(out_comp_rf$y_pred == out_comp_rf$y_true),
    balacc_rf_comp = balanced_accuracy(out_comp_rf$y_true, out_comp_rf$y_pred, classes),
    f1_rf_comp     = macro_f1(out_comp_rf$y_true, out_comp_rf$y_pred, classes),

    acc_rf_expr    = mean(out_expr_rf$y_pred == out_expr_rf$y_true),
    balacc_rf_expr = balanced_accuracy(out_expr_rf$y_true, out_expr_rf$y_pred, classes),
    f1_rf_expr     = macro_f1(out_expr_rf$y_true, out_expr_rf$y_pred, classes),

    acc_rf_both    = mean(out_both_rf$y_pred == out_both_rf$y_true),
    balacc_rf_both = balanced_accuracy(out_both_rf$y_true, out_both_rf$y_pred, classes),
    f1_rf_both     = macro_f1(out_both_rf$y_true, out_both_rf$y_pred, classes)
  )
  pred_rows[[ds_hold]] <- met

  pred_all[[paste0(ds_hold, "::mn_comp")]] <- data.table(
    dataset_holdout = ds_hold, algorithm = "Multinomial logit", model = "Composition",
    y_true = as.character(out_comp_mn$y_true), y_pred = as.character(out_comp_mn$y_pred)
  )
  pred_all[[paste0(ds_hold, "::mn_expr")]] <- data.table(
    dataset_holdout = ds_hold, algorithm = "Multinomial logit", model = "Expression PCs",
    y_true = as.character(out_expr_mn$y_true), y_pred = as.character(out_expr_mn$y_pred)
  )
  pred_all[[paste0(ds_hold, "::rf_comp")]] <- data.table(
    dataset_holdout = ds_hold, algorithm = "Random forest", model = "Composition",
    y_true = as.character(out_comp_rf$y_true), y_pred = as.character(out_comp_rf$y_pred)
  )
  pred_all[[paste0(ds_hold, "::rf_expr")]] <- data.table(
    dataset_holdout = ds_hold, algorithm = "Random forest", model = "Expression PCs",
    y_true = as.character(out_expr_rf$y_true), y_pred = as.character(out_expr_rf$y_pred)
  )
  pred_all[[paste0(ds_hold, "::rf_both")]] <- data.table(
    dataset_holdout = ds_hold, algorithm = "Random forest", model = "Props + Expression PCs",
    y_true = as.character(out_both_rf$y_true), y_pred = as.character(out_both_rf$y_pred)
  )

  prob_all[[paste0(ds_hold, "::mn_comp")]] <- add_probs(out_comp_mn, "Multinomial logit", "Composition", ds_hold, classes)
  prob_all[[paste0(ds_hold, "::mn_expr")]] <- add_probs(out_expr_mn, "Multinomial logit", "Expression PCs", ds_hold, classes)

  prob_all[[paste0(ds_hold, "::rf_comp")]] <- add_probs(out_comp_rf, "Random forest", "Composition", ds_hold, classes)
  prob_all[[paste0(ds_hold, "::rf_expr")]] <- add_probs(out_expr_rf, "Random forest", "Expression PCs", ds_hold, classes)
  prob_all[[paste0(ds_hold, "::rf_both")]] <- add_probs(out_both_rf, "Random forest", "Props + Expression PCs", ds_hold, classes)
}

perf_dt <- rbindlist(pred_rows, fill = TRUE)
if (nrow(perf_dt) == 0) stop("No holdout datasets produced predictions. (Check class balance / missing features.)")

pred_dt <- rbindlist(pred_all, fill = TRUE)
prob_dt <- rbindlist(prob_all, fill = TRUE)

fwrite(perf_dt, file.path(out_dir, "Fig5C_LODO_performance_multinom_and_RF.tsv"), sep = "\t")
fwrite(pred_dt, file.path(out_dir, "Fig5C_LODO_all_predictions_multinom_and_RF.tsv"), sep = "\t")
fwrite(prob_dt, file.path(out_dir, "Fig5C_LODO_all_probabilities.tsv"), sep = "\t")

# Plot balanced accuracy (points per held-out dataset)
perf_long <- melt(
  perf_dt,
  id.vars = c("dataset_holdout", "n_test"),
  measure.vars = c("balacc_mn_comp","balacc_mn_expr","balacc_rf_comp","balacc_rf_expr","balacc_rf_both"),
  variable.name = "metric",
  value.name = "balacc"
)

perf_long[, `:=`(
  algorithm = fifelse(grepl("^balacc_mn_", metric), "Multinomial logit", "Random forest"),
  model = fcase(
    metric == "balacc_mn_comp", "Composition",
    metric == "balacc_mn_expr", "Expression PCs",
    metric == "balacc_rf_comp", "Composition",
    metric == "balacc_rf_expr", "Expression PCs",
    metric == "balacc_rf_both", "Props + Expression PCs",
    default = metric
  )
)]
perf_long[, model := factor(model, levels = c("Composition","Expression PCs","Props + Expression PCs"))]

p5c <- ggplot(perf_long, aes(x = model, y = balacc, group = dataset_holdout)) +
  geom_point(size = 2.6, alpha = 0.9) +
  geom_line(alpha = 0.35) +
  facet_wrap(~algorithm, nrow = 1, scales = "free_x") +
  theme_bw() +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 22),
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 16),
    strip.text   = element_text(size = 14),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  ) +
  labs(y = "Leave-one-dataset-out balanced accuracy")

ggsave(file.path(out_dir, "Fig5C_LODO_balanced_accuracy_multinom_and_RF.pdf"),
       p5c, width = 11.0, height = 5.2, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig5C_LODO_balanced_accuracy_multinom_and_RF.png"),
       p5c, width = 11.0, height = 5.2, dpi = 600)

message("\n✅ Figure 5 (Option A) complete so far: Fig5A, Fig5B, Fig5C written to: ", out_dir)
message(" - Fig5A_*")
message(" - Fig5B_*")
message(" - Fig5C_* (performance/predictions/probabilities + plot)")

# -------------------------------------------
# Fig5D: Confusion matrices (heatmaps)
#   Uses pred_dt written in Fig5C Option A
# -------------------------------------------
conf_to_long <- function(df, algorithm_name, model_name, classes) {
  d <- df[algorithm == algorithm_name & model == model_name]
  if (nrow(d) == 0) return(NULL)

  d[, y_true := factor(y_true, levels = classes)]
  d[, y_pred := factor(y_pred, levels = classes)]

  tab <- table(d$y_true, d$y_pred)

  row_sum <- rowSums(tab)
  prop <- tab
  for (i in seq_len(nrow(prop))) {
    prop[i, ] <- if (row_sum[i] == 0) 0 else tab[i, ] / row_sum[i]
  }

  out <- as.data.table(as.table(prop))
  setnames(out, c("True", "Pred", "Frac"))
  out[, `:=`(Algorithm = algorithm_name, Model = model_name)]
  out
}

# NOTE: algorithm/model names must match what Fig5C Option A wrote
cm_list <- list(
  conf_to_long(pred_dt, "Multinomial logit", "Composition", classes),
  conf_to_long(pred_dt, "Multinomial logit", "Expression PCs", classes),
  conf_to_long(pred_dt, "Random forest",     "Composition", classes),
  conf_to_long(pred_dt, "Random forest",     "Expression PCs", classes),
  conf_to_long(pred_dt, "Random forest",     "Props + Expression PCs", classes)
)
cm_list <- Filter(Negate(is.null), cm_list)
cm_long <- rbindlist(cm_list, fill = TRUE)

# enforce ordering for facets/axes
cm_long[, `:=`(
  True = factor(True, levels = classes),
  Pred = factor(Pred, levels = classes),
  Algorithm = factor(Algorithm, levels = c("Multinomial logit", "Random forest")),
  Model = factor(Model, levels = c("Composition", "Expression PCs", "Props + Expression PCs"))
)]

p5d <- ggplot(cm_long, aes(x = Pred, y = True, fill = Frac)) +
  geom_tile() +
  facet_grid(Algorithm ~ Model) +
  theme_bw() +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(size = 11),
    axis.text.y = element_text(size = 11),
    strip.text.x = element_text(size = 11),
    strip.text.y = element_text(size = 11),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  ) +
  labs(fill = "Row-normalized\nfraction")

ggsave(file.path(out_dir, "Fig5D_confusion_matrices_multinom_and_RF.pdf"),
       p5d, width = 12.5, height = 7.0, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig5D_confusion_matrices_multinom_and_RF.png"),
       p5d, width = 12.5, height = 7.0, dpi = 600)

# -------------------------------------------
# Fig5E: Per-subtype ROC curves (one-vs-rest)
#   Uses prob_dt written in Fig5C Option A
# -------------------------------------------
roc_from_scores <- function(y_true_bin, score) {
  ok <- is.finite(score) & !is.na(y_true_bin)
  y <- y_true_bin[ok]
  s <- score[ok]

  if (length(unique(y)) < 2) return(NULL)

  ord <- order(s, decreasing = TRUE)
  y <- y[ord]

  tp <- cumsum(y == 1)
  fp <- cumsum(y == 0)

  P <- sum(y == 1)
  N <- sum(y == 0)

  tpr <- tp / P
  fpr <- fp / N

  tpr <- c(0, tpr, 1)
  fpr <- c(0, fpr, 1)

  auc <- sum(diff(fpr) * (head(tpr, -1) + tail(tpr, -1)) / 2)

  data.table(FPR = fpr, TPR = tpr, AUC = auc)
}

# --------------------------
# ROC fold-averaging helpers
# --------------------------
interp_roc_to_grid <- function(fpr, tpr, grid_fpr) {
  # Ensure increasing FPR
  o <- order(fpr)
  fpr <- fpr[o]; tpr <- tpr[o]

  # Remove duplicate FPRs (keep max TPR at each FPR)
  dt0 <- data.table(FPR = fpr, TPR = tpr)
  dt0 <- dt0[, .(TPR = max(TPR, na.rm = TRUE)), by = FPR]
  setorder(dt0, FPR)

  fpr <- dt0$FPR
  tpr <- dt0$TPR

  # Step interpolation: at each grid FPR, take the last TPR where FPR <= grid
  idx <- findInterval(grid_fpr, fpr, rightmost.closed = TRUE)
  out <- rep(0, length(grid_fpr))
  ok <- idx > 0
  out[ok] <- tpr[idx[ok]]
  out
}

summarize_roc_folds_sd <- function(roc_fold_dt, grid_fpr) {
  # roc_fold_dt columns: dataset_holdout, FPR, TPR (plus grouping cols)
  folds <- sort(unique(roc_fold_dt$dataset_holdout))

  # Build matrix of TPRs: rows = grid points, cols = folds
  tpr_mat <- sapply(folds, function(ds) {
    d <- roc_fold_dt[dataset_holdout == ds]
    interp_roc_to_grid(d$FPR, d$TPR, grid_fpr)
  })

  # If only one fold, sapply returns a vector; coerce to matrix
  if (is.null(dim(tpr_mat))) tpr_mat <- matrix(tpr_mat, ncol = 1)

  mean_tpr <- rowMeans(tpr_mat, na.rm = TRUE)
  sd_tpr   <- apply(tpr_mat, 1, sd, na.rm = TRUE)

  lo_tpr <- pmax(0, mean_tpr - sd_tpr)
  hi_tpr <- pmin(1, mean_tpr + sd_tpr)

  data.table(
    FPR = grid_fpr,
    TPR_mean = mean_tpr,
    TPR_lo   = lo_tpr,
    TPR_hi   = hi_tpr,
    n_folds  = ncol(tpr_mat)
  )
}


# sanity: ensure probability columns exist
need_p <- paste0("p_", classes)
miss_p <- setdiff(need_p, names(prob_dt))
if (length(miss_p)) stop("Missing prob columns for ROC: ", paste(miss_p, collapse = ", "))

# --------------------------
# Fig5E: Per-subtype ROC curves (one-vs-rest), averaged across LODO folds
# --------------------------

# Common FPR grid for averaging across folds
grid_fpr <- seq(0, 1, by = 0.01)

roc_fold_list <- list()
auc_fold_list <- list()

for (alg in unique(prob_dt$algorithm)) {
  for (mod in unique(prob_dt[algorithm == alg]$model)) {

    d0 <- prob_dt[algorithm == alg & model == mod]
    if (nrow(d0) == 0) next

    for (cl in classes) {

      # ROC within each LODO fold (held-out dataset)
      for (ds_hold in unique(d0$dataset_holdout)) {

        d <- d0[dataset_holdout == ds_hold]
        if (nrow(d) == 0) next

        ybin  <- ifelse(d$y_true == cl, 1, 0)
        score <- d[[paste0("p_", cl)]]

        roc <- roc_from_scores(ybin, score)
        if (is.null(roc)) next

        roc[, `:=`(
          algorithm = alg,
          model = mod,
          subtype = cl,
          dataset_holdout = ds_hold
        )]
        roc_fold_list[[paste(alg, mod, cl, ds_hold, sep = "::")]] <- roc

        auc_fold_list[[paste(alg, mod, cl, ds_hold, sep = "::")]] <- data.table(
          algorithm = alg,
          model = mod,
          subtype = cl,
          dataset_holdout = ds_hold,
          AUC = roc$AUC[1],
          n_pos = sum(ybin == 1, na.rm = TRUE),
          n_neg = sum(ybin == 0, na.rm = TRUE)
        )
      }
    }
  }
}

roc_fold_dt <- rbindlist(roc_fold_list, fill = TRUE)
auc_fold_dt <- rbindlist(auc_fold_list, fill = TRUE)

if (nrow(roc_fold_dt) == 0) stop("No per-fold ROC curves computed (check probabilities / class balance).")

# Save fold-level ROC/AUC
fwrite(roc_fold_dt, file.path(out_dir, "Fig5E_ROC_points_by_fold.tsv"), sep = "\t")
fwrite(auc_fold_dt, file.path(out_dir, "Fig5E_AUC_by_subtype_by_fold.tsv"), sep = "\t")

# Summarize to mean ± 1 SD across folds
roc_sum_list <- list()

for (alg in unique(roc_fold_dt$algorithm)) {
  for (mod in unique(roc_fold_dt[algorithm == alg]$model)) {
    for (cl in classes) {

      d <- roc_fold_dt[algorithm == alg & model == mod & subtype == cl]
      if (nrow(d) == 0) next

      sum_dt <- summarize_roc_folds_sd(d, grid_fpr)
      sum_dt[, `:=`(algorithm = alg, model = mod, subtype = cl)]
      roc_sum_list[[paste(alg, mod, cl, sep = "::")]] <- sum_dt
    }
  }
}

roc_sum_dt <- rbindlist(roc_sum_list, fill = TRUE)

# Ordering for facets
roc_sum_dt[, `:=`(
  subtype = factor(subtype, levels = classes),
  algorithm = factor(algorithm, levels = c("Multinomial logit", "Random forest")),
  model = factor(model, levels = c("Composition", "Expression PCs", "Props + Expression PCs"))
)]

# (Optional) write summary table
fwrite(roc_sum_dt, file.path(out_dir, "Fig5E_ROC_mean_plusminusSD.tsv"), sep = "\t")

# Ordering for facets
roc_fold_dt[, `:=`(
  subtype = factor(subtype, levels = classes),
  algorithm = factor(algorithm, levels = c("Multinomial logit", "Random forest")),
  model = factor(model, levels = c("Composition", "Expression PCs", "Props + Expression PCs"))
)]

# (Keep your manual palette if you want)
model_colors <- c(
  "Composition" = "#0072B2",
  "Expression PCs" = "#009E73",
  "Props + Expression PCs" = "#D55E00"
)

# Optional small padding to separate curves
roc_plot_dt <- copy(roc_fold_dt)
roc_plot_dt[, tpr_pad := TPR + fcase(
  model == "Composition",            -0.01,
  model == "Expression PCs",          0.00,
  model == "Props + Expression PCs",  0.01,
  default = 0
)]
roc_plot_dt[tpr_pad < 0, tpr_pad := 0]
roc_plot_dt[tpr_pad > 1, tpr_pad := 1]

p5e <- ggplot(roc_sum_dt, aes(x = FPR, color = model, fill = model)) +
  geom_ribbon(aes(ymin = TPR_lo, ymax = TPR_hi), alpha = 0.20, color = NA) +
  geom_line(aes(y = TPR_mean), linewidth = 1.3, alpha = 0.95) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50", alpha = 0.7) +
  facet_grid(algorithm ~ subtype) +
  coord_equal() +
  scale_x_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    labels = c("0", "0.25", "0.5", "0.75", "1"),
    limits = c(0, 1)
  ) +
  scale_y_continuous(
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    labels = c("0", "0.25", "0.5", "0.75", "1"),
    limits = c(0, 1)
  ) +
  scale_color_manual(values = model_colors) +
  scale_fill_manual(values = model_colors) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 22),
    axis.text  = element_text(size = 20),
    strip.text = element_text(size = 20),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  ) +
  labs(x = "False positive rate", y = "True positive rate")

ggsave(file.path(out_dir, "Fig5E_subtype_ROC_curves_LODO_meanSD.pdf"),
       p5e, width = 13.5, height = 6.8, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig5E_subtype_ROC_curves_LODO_meanSD.png"),
       p5e, width = 13.5, height = 6.8, dpi = 600)
ggsave(file.path(out_dir, "Fig5E_subtype_ROC_curves_LODO_meanSD.tiff"),
       p5e, width = 13.5, height = 6.8, units = "in", dpi = 600, compression = "lzw")

# -------------------------------------------
# Fig5F: Paired AUC dot plot per subtype (Composition vs Expression PCs)
#   Uses auc_fold_dt created above
# -------------------------------------------
delta_auc_for_algorithm <- function(auc_fold_dt, algorithm_name) {
  d <- auc_fold_dt[algorithm == algorithm_name & model %in% c("Composition", "Expression PCs"),
              .(AUC = AUC), by = .(subtype, model)]
  wide <- dcast(d, subtype ~ model, value.var = "AUC")

  if (!("Composition" %in% names(wide)) || !("Expression PCs" %in% names(wide))) return(NULL)

  wide[, `:=`(
    algorithm = algorithm_name,
    delta_auc = `Expression PCs` - Composition
  )]
  wide
}

delta_mn <- delta_auc_for_algorithm(auc_fold_dt, "Multinomial logit")
delta_rf <- delta_auc_for_algorithm(auc_fold_dt, "Random forest")
delta_dt <- rbindlist(list(delta_mn, delta_rf), fill = TRUE)
if (nrow(delta_dt) == 0) stop("Fig5F: Could not compute AUC pairs (missing Composition/Expression AUC).")

delta_dt[, `:=`(
  subtype = factor(subtype, levels = classes),
  algorithm = factor(algorithm, levels = c("Multinomial logit", "Random forest"))
)]

fwrite(delta_dt[, .(algorithm, subtype, Composition, `Expression PCs`, delta_auc)],
       file.path(out_dir, "Fig5F_AUCpairs_and_delta.tsv"),
       sep = "\t")

pair_long <- melt(
  delta_dt,
  id.vars = c("algorithm", "subtype"),
  measure.vars = c("Composition", "Expression PCs"),
  variable.name = "feature_set",
  value.name = "AUC"
)
pair_long[, feature_set := factor(feature_set, levels = c("Composition", "Expression PCs"))]

p5f <- ggplot(pair_long, aes(x = feature_set, y = AUC, group = subtype)) +
  geom_line(alpha = 0.55, linewidth = 0.7) +
  geom_point(size = 2.8, alpha = 0.95) +
  facet_grid(algorithm ~ subtype) +
  theme_bw() +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 18),
    axis.text.x  = element_text(size = 11),
    axis.text.y  = element_text(size = 12),
    strip.text   = element_text(size = 12),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  ) +
  labs(y = "AUC (one-vs-rest, LODO out-of-dataset)")

ggsave(file.path(out_dir, "Fig5F_AUC_paired_composition_vs_expression.pdf"),
       p5f, width = 12.2, height = 5.6, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig5F_AUC_paired_composition_vs_expression.png"),
       p5f, width = 12.2, height = 5.6, dpi = 600)

message("\n✅ Fig5D–F complete. Outputs in: ", out_dir)
message(" - Fig5D_confusion_matrices_multinom_and_RF.*")
message(" - Fig5E_subtype_ROC_curves.* + Fig5E_AUC_by_subtype.tsv")
message(" - Fig5F_AUC_paired_composition_vs_expression.* + Fig5F_AUCpairs_and_delta.tsv")

# -------------------------------------------
# Fig5G (Option A): Rescue-set biology
# Define "rescued" tumors as those misclassified by Composition
# but correctly classified by Props + Expression PCs (both LODO, same algorithm).
# Then visualize: among rescued tumors, what did Composition predict? (transition map)
# -------------------------------------------

# Choose algorithm + models (must match pred_dt entries)
alg_use    <- "Random forest"
model_comp <- "Composition"
model_both <- "Props + Expression PCs"

# Basic checks
need_cols_pred <- c("dataset_holdout", "algorithm", "model", "y_true", "y_pred")
miss_cols_pred <- setdiff(need_cols_pred, names(pred_dt))
if (length(miss_cols_pred)) stop("Fig5G: pred_dt missing columns: ", paste(miss_cols_pred, collapse = ", "))

# Extract predictions for the two models
pred_comp <- pred_dt[algorithm == alg_use & model == model_comp]
pred_both <- pred_dt[algorithm == alg_use & model == model_both]

if (nrow(pred_comp) == 0) stop("Fig5G: no rows for ", alg_use, " / ", model_comp)
if (nrow(pred_both) == 0) stop("Fig5G: no rows for ", alg_use, " / ", model_both)

# Add a synthetic row id so we can merge safely even though pred_dt doesn't store sample_key
# (Within each holdout, predictions are aligned rowwise because you constructed pred_dt directly from model outputs.)
pred_comp[, row_id := seq_len(.N)]
pred_both[, row_id := seq_len(.N)]

# Merge on (dataset_holdout, algorithm, row_id) and y_true for safety
m <- merge(
  pred_comp[, .(dataset_holdout, algorithm, row_id, y_true, y_pred_comp = y_pred)],
  pred_both[, .(dataset_holdout, algorithm, row_id, y_true, y_pred_both = y_pred)],
  by = c("dataset_holdout", "algorithm", "row_id", "y_true")
)

# Factorize
m[, y_true := factor(y_true, levels = classes)]
m[, y_pred_comp := factor(y_pred_comp, levels = classes)]
m[, y_pred_both := factor(y_pred_both, levels = classes)]

# Define rescue set
m[, correct_comp := (y_pred_comp == y_true)]
m[, correct_both := (y_pred_both == y_true)]

resc <- m[correct_comp == FALSE & correct_both == TRUE]
message("Fig5G rescue set size: ", nrow(resc), " tumors (", alg_use, ": ", model_comp, " -> ", model_both, ")")

if (nrow(resc) < 30) {
  message("WARNING: Rescue set is small (n<30). Fig5G may be noisy; consider supplement or aggregating.")
}

# Save rescued sample table
fwrite(resc[, .(dataset_holdout, y_true, y_pred_comp, y_pred_both)],
       file.path(out_dir, "Fig5G_rescue_set_samples.tsv"), sep = "\t")

# --- Transition map: what did Composition call these rescued tumors? ---
tab <- table(resc$y_true, resc$y_pred_comp)

# Row-normalize (within true subtype)
row_sum <- rowSums(tab)
prop <- tab
for (i in seq_len(nrow(prop))) {
  prop[i, ] <- if (row_sum[i] == 0) 0 else tab[i, ] / row_sum[i]
}

heat <- as.data.table(as.table(prop))
setnames(heat, c("True", "Pred_Comp", "Frac"))
heat[, `:=`(
  True = factor(True, levels = classes),
  Pred_Comp = factor(Pred_Comp, levels = classes)
)]

# Add counts for annotation
cnt <- as.data.table(as.table(tab))
setnames(cnt, c("True", "Pred_Comp", "N"))
cnt[, `:=`(
  True = factor(True, levels = classes),
  Pred_Comp = factor(Pred_Comp, levels = classes)
)]
heat <- merge(heat, cnt, by = c("True", "Pred_Comp"), all.x = TRUE)
heat[is.na(N), N := 0L]

fwrite(heat, file.path(out_dir, "Fig5G_rescue_transition_true_vs_predComp.tsv"), sep = "\t")

# Plot: heatmap of composition miscalls among rescued tumors
p5g <- ggplot(heat, aes(x = Pred_Comp, y = True, fill = Frac)) +
  geom_tile() +
  geom_text(aes(label = ifelse(N > 0, N, "")), size = 12) +
  theme_bw() +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(size = 20),
    axis.text.y = element_text(size = 20),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    plot.title = element_blank()
  ) +
  labs(
    title = "Rescue-set biology: Composition miscalls corrected by adding expression",
    fill = "Row-normalized\nfraction"
  )

ggsave(file.path(out_dir, "Fig5G_rescue_transition_heatmap.pdf"),
       p5g, width = 6.8, height = 4.4, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig5G_rescue_transition_heatmap.png"),
       p5g, width = 6.8, height = 4.4, dpi = 600)

# Optional: summary counts per true subtype (simple barplot, useful for caption)
resc_sum <- resc[, .N, by = y_true][order(y_true)]
fwrite(resc_sum, file.path(out_dir, "Fig5G_rescue_counts_by_true_subtype.tsv"), sep = "\t")

p5g_bar <- ggplot(resc_sum, aes(x = y_true, y = N)) +
  geom_col() +
  theme_bw() +
  theme(
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 22),
    axis.text.x = element_text(size = 20),
    axis.text.y = element_text(size = 20),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    plot.title = element_blank()
  ) +
  labs(title = "Rescued tumors by true subtype", y = "Number rescued")

ggsave(file.path(out_dir, "Fig5G_rescue_counts_barplot.pdf"),
       p5g_bar, width = 4.6, height = 3.8, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig5G_rescue_counts_barplot.png"),
       p5g_bar, width = 4.6, height = 3.8, dpi = 600)

message("\n✅ Fig5G complete (rescue set biology). Outputs in: ", out_dir)
message(" - Fig5G_rescue_transition_heatmap.*")
message(" - Fig5G_rescue_set_samples.tsv")
message(" - Fig5G_rescue_transition_true_vs_predComp.tsv")
message(" - (optional) Fig5G_rescue_counts_barplot.*")
