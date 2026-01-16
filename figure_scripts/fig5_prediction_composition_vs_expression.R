#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(nnet)      # multinom()
})

# Try to use ranger (fast RF). If not available, fall back to randomForest.
has_ranger <- requireNamespace("ranger", quietly = TRUE)
has_rf     <- requireNamespace("randomForest", quietly = TRUE)
if (!has_ranger && !has_rf) {
  stop("Need either 'ranger' or 'randomForest' installed for random forest models.")
}

# ----------------------------
# Args
# ----------------------------
args <- commandArgs(trailingOnly = TRUE)

merged_all_path <- ifelse(length(args) >= 1, args[1],
  "data_local/merged/merged_ALL.csv"
)

pca_scores_path <- ifelse(length(args) >= 2, args[2],
  "results/Fig4_PCA_expression/pca_scores.tsv"
)

out_dir <- ifelse(length(args) >= 3, args[3],
  "results/Fig5_prediction"
)

# how many expression PCs to use as features
n_expr_pcs <- ifelse(length(args) >= 4, as.integer(args[4]), 10)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("Merged ALL:   ", merged_all_path)
message("PCA scores:   ", pca_scores_path)
message("Output dir:   ", out_dir)
message("n_expr_pcs:   ", n_expr_pcs)
message("RF backend:   ", if (has_ranger) "ranger" else "randomForest")

if (!file.exists(merged_all_path)) stop("Missing: ", merged_all_path)
if (!file.exists(pca_scores_path)) stop("Missing: ", pca_scores_path)

# ----------------------------
# Helpers
# ----------------------------
coerce_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

canon_dataset <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.", "_", x)
  x <- gsub("_eset$", "", x)
  trimws(x)
}

canon_sample <- function(x) trimws(as.character(x))

strip_dataset_prefix <- function(sample, dataset) {
  sample <- as.character(sample)
  dataset <- as.character(dataset)
  s <- trimws(sample)
  s <- sub(paste0("^", dataset, "[_.]"), "", s)
  ds_us <- canon_dataset(dataset)
  s <- sub(paste0("^", ds_us, "[_.]"), "", s)
  trimws(s)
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
  # drop rows with missing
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

# Derive sample_key the same way as Fig4 did (robust to different columns)
pick_col <- function(nms, candidates) {
  nms_l <- tolower(nms)
  cand_l <- tolower(candidates)
  hit <- match(cand_l, nms_l)
  hit <- hit[!is.na(hit)]
  if (length(hit)) return(hit[1])
  NA_integer_
}

bt <- function(x) paste0("`", x, "`")  # backtick-quote for formula safety

# ----------------------------
# Load merged_ALL.csv
# ----------------------------
merged_all <- fread(merged_all_path)
nms <- names(merged_all)

ds_idx <- pick_col(nms, c("dataset", "cohort", "study", "source_id"))
sm_idx <- pick_col(nms, c("sample", "tumor", "tumor_id", "sample_id"))
sg_idx <- pick_col(nms, c("sample_global", "sample_key"))

if (is.na(ds_idx)) stop("Could not find dataset column in merged_ALL. Columns: ", paste(nms, collapse=", "))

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
merged_all$subtype_simple <- factor(merged_all$subtype_simple, levels = c("IMR","DIF","PRO","MES"))

message("Merged_ALL rows: ", nrow(merged_all))
message("Datasets: ", paste(sort(unique(merged_all$dataset)), collapse=", "))

# ----------------------------
# Identify cell-type proportion columns
#   exclude subtype probs + metadata
# ----------------------------
exclude_cols <- unique(c(
  "dataset_raw","sample_raw","dataset","sample","sample_key",
  "subtype","subtype_simple","margin",
  "IMR","DIF","PRO","MES"  # subtype probability columns
))

# Prefer numeric or coercible numeric between ~0 and 1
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

if (length(prop_cols) == 0) {
  stop("No cell-type proportion columns detected. Check merged_ALL.csv.")
}

message("Cell-type proportion features (n=", length(prop_cols), "): ",
        paste(prop_cols, collapse=", "))

# ----------------------------
# Load PCA scores from expression (Fig4 output)
# ----------------------------
scores <- fread(pca_scores_path)
if (!("sample_key" %in% names(scores))) stop("pca_scores.tsv must have sample_key column.")
pc_names <- paste0("PC", seq_len(n_expr_pcs))
missing_pcs <- setdiff(pc_names, names(scores))
if (length(missing_pcs)) stop("pca_scores.tsv missing PCs: ", paste(missing_pcs, collapse=", "))

expr_feat <- scores[, c("sample_key", pc_names), with = FALSE]

# ----------------------------
# Build modeling table: join merged_all with expr PCs on sample_key
# ----------------------------
dt <- merge(
  merged_all[, c("sample_key", "dataset", "subtype_simple", "IMR","DIF","PRO","MES", prop_cols), with = FALSE],
  expr_feat,
  by = "sample_key",
  all.x = FALSE,
  all.y = FALSE
)

# Coerce numeric
for (cn in prop_cols) dt[[cn]] <- coerce_numeric(dt[[cn]])
for (cn in c("IMR","DIF","PRO","MES")) if (cn %in% names(dt)) dt[[cn]] <- coerce_numeric(dt[[cn]])
for (cn in pc_names) dt[[cn]] <- coerce_numeric(dt[[cn]])

classes <- levels(dt$subtype_simple)
dt <- dt[!is.na(subtype_simple)]
dt <- dt[is.finite(get(pc_names[1]))]  # cheap check for PCA present

message("Modeling rows after joining expression PCs: ", nrow(dt))

# -------------------------------------------
# Fig5A: Variance explained (Adjusted R^2) of subtype probabilities by composition
#   - Dot (lollipop-style) plot
# -------------------------------------------
subprob_cols <- intersect(c("IMR","DIF","PRO","MES"), names(dt))
if (length(subprob_cols) < 4) {
  message("WARNING: Did not find all subtype probability columns IMR/DIF/PRO/MES in merged_ALL join. Found: ",
          paste(subprob_cols, collapse=", "))
}

r2_rows <- list()
for (sp in subprob_cols) {
  d <- dt[is.finite(get(sp))]
  if (nrow(d) < 50) next
  fml <- as.formula(paste0(bt(sp), " ~ ", paste(c(bt(prop_cols), "dataset"), collapse=" + ")))
  fit <- lm(fml, data = d)
  r2_rows[[sp]] <- data.table(
    subtype_prob = sp,
    adj_r2 = summary(fit)$adj.r.squared,
    n = nrow(d)
  )
}
r2_dt <- rbindlist(r2_rows, fill = TRUE)
if (nrow(r2_dt) == 0) stop("Fig5A: no R^2 rows computed (check subtype prob columns / filtering).")

# consistent ordering
r2_dt[, subtype_prob := factor(subtype_prob, levels = c("IMR","DIF","PRO","MES"))]

# Save table
fwrite(r2_dt, file.path(out_dir, "Fig5A_subtypeprob_R2_by_props.tsv"), sep="\t")

# Dot plot (horizontal lollipop)
p5a <- ggplot(r2_dt, aes(y = subtype_prob, x = adj_r2)) +
  geom_vline(xintercept = c(0.25, 0.5, 0.75), linetype = "dotted", alpha = 0.5) +
  geom_segment(aes(x = 0, xend = adj_r2, yend = subtype_prob), linewidth = 1.1, alpha = 0.8) +
  geom_point(size = 3.4) +
  scale_x_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    labels = c("0", "0.25", "0.5", "0.75", "1")
  ) +
  theme_bw() +
  theme(
    axis.title.x = element_text(size = 18),
    axis.title.y = element_blank(),
    axis.text.x  = element_text(size = 14),
    axis.text.y  = element_text(size = 16),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color="black", fill=NA, linewidth=1)
  ) +
  labs(x = "Adjusted R² (subtype probability explained by composition + dataset)")

ggsave(file.path(out_dir, "Fig5A_R2_subtypeprob_by_composition.pdf"),
       p5a, width=6.2, height=3.9, useDingbats=FALSE)
ggsave(file.path(out_dir, "Fig5A_R2_subtypeprob_by_composition.png"),
       p5a, width=6.2, height=3.9, dpi=600)A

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
      rho <- suppressWarnings(cor(yy[ok], xx[ok], method="spearman"))
      out[[paste(y,x,sep="::")]] <- data.table(
        panel = label,
        subtype_prob = y,
        cell_type = x,
        rho = as.numeric(rho)
      )
    }
  }
  rbindlist(out, fill=TRUE)
}

res_dt <- copy(dt)
for (sp in subprob_cols) {
  res_dt[[paste0(sp, "_resid")]] <- residualize(res_dt, sp, prop_cols, add_dataset = TRUE)
}

raw_corr  <- corr_long(dt, subprob_cols, prop_cols, "Raw subtype probabilities")
res_corr  <- corr_long(res_dt, paste0(subprob_cols, "_resid"), prop_cols, "Residualized on composition + dataset")

res_corr[, subtype_prob := gsub("_resid$", "", subtype_prob)]
corr_dt <- rbind(raw_corr, res_corr)
fwrite(corr_dt, file.path(out_dir, "Fig5B_corr_subtypeprob_vs_props_raw_vs_resid.tsv"), sep="\t")

p5b <- ggplot(corr_dt, aes(x = subtype_prob, y = cell_type, fill = rho)) +
  geom_tile() +
  facet_wrap(~panel, nrow = 1) +
  theme_bw() +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(size=14, angle=45, hjust=1),
    axis.text.y = element_text(size=12),
    strip.text = element_text(size=14),
    panel.grid = element_blank(),
    panel.border = element_rect(color="black", fill=NA, linewidth=1)
  ) +
  labs(fill = "Spearman ρ")

ggsave(file.path(out_dir, "Fig5B_corr_heatmap_raw_vs_resid.pdf"),
       p5b, width=11.5, height=5.6, useDingbats=FALSE)
ggsave(file.path(out_dir, "Fig5B_corr_heatmap_raw_vs_resid.png"),
       p5b, width=11.5, height=5.6, dpi=600)

# -------------------------------------------
# Fig5C: Prediction (leave-one-dataset-out)
#   - Multinom (composition vs expression PCs)
#   - Random Forest: composition vs expression PCs vs composition+expression PCs 
# -------------------------------------------

fit_predict_multinom <- function(train_df, test_df, y_col, x_cols) {
  keep_cols <- intersect(c("sample_key", y_col, x_cols), names(train_df))
  train <- train_df[, keep_cols, with=FALSE]
  keep_cols2 <- intersect(c("sample_key", y_col, x_cols), names(test_df))
  test  <- test_df[, keep_cols2, with=FALSE]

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

  fml <- as.formula(paste0(bt(y_col), " ~ ", paste(bt(x_cols), collapse=" + ")))
  fit <- suppressWarnings(nnet::multinom(fml, data = train, trace = FALSE, MaxNWts = 20000))

  pred_class <- predict(fit, newdata = test, type = "class")
  pred_prob  <- predict(fit, newdata = test, type = "probs")

  # normalize probs into a matrix with columns == classes
  if (is.vector(pred_prob)) {
    # should not happen for 4-class, but keep safe
    pred_prob <- matrix(pred_prob, ncol = length(classes), byrow = TRUE)
    colnames(pred_prob) <- classes
  } else {
    pred_prob <- as.matrix(pred_prob)
    # ensure all classes exist as columns (fill missing with 0)
    miss <- setdiff(classes, colnames(pred_prob))
    if (length(miss)) {
      add <- matrix(0, nrow = nrow(pred_prob), ncol = length(miss))
      colnames(add) <- miss
      pred_prob <- cbind(pred_prob, add)
    }
    pred_prob <- pred_prob[, classes, drop = FALSE]
  }

  list(
    sample_key = if ("sample_key" %in% names(test)) as.character(test$sample_key) else as.character(seq_len(nrow(test))),
    y_true = test[[y_col]],
    y_pred = factor(pred_class, levels = classes),
    probs  = pred_prob
  )
}

fit_predict_rf <- function(train_df, test_df, y_col, x_cols, seed = 1L) {
  keep_cols <- intersect(c("sample_key", y_col, x_cols), names(train_df))
  train <- train_df[, keep_cols, with=FALSE]
  keep_cols2 <- intersect(c("sample_key", y_col, x_cols), names(test_df))
  test  <- test_df[, keep_cols2, with=FALSE]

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
      probability = TRUE,  # <-- KEY for ROC
      respect.unordered.factors = "order"
    )

    pr <- predict(fit, data = df_te)$predictions
    pr <- as.matrix(pr)

    # ensure columns == classes (fill missing with 0)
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

    # make.names safety for randomForest
    names(df_tr) <- make.names(names(df_tr), unique = TRUE)
    names(df_te) <- make.names(names(df_te), unique = TRUE)
    yname <- make.names(y_col)
    xnames <- setdiff(names(df_tr), yname)
    fml <- as.formula(paste0(yname, " ~ ", paste(xnames, collapse = " + ")))

    fit <- randomForest::randomForest(fml, data = df_tr, ntree = 1000)

    pr <- predict(fit, newdata = df_te, type = "prob")
    pr <- as.matrix(pr)

    # ensure columns == classes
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
    sample_key = if ("sample_key" %in% names(test)) as.character(test$sample_key) else as.character(seq_len(nrow(test))),
    y_true = test[[y_col]],
    y_pred = pred_class,
    probs  = pr
  )
}

datasets <- sort(unique(dt$dataset))
pred_rows <- list()
pred_all  <- list()
prob_all <- list()

# -------------------------------------------
# LODO-safe PCA helper
#   - fits PCA on TRAIN samples only
#   - projects TEST samples into the same PC space
# -------------------------------------------
fit_project_pca <- function(expr_z, train_keys, test_keys, n_pcs = 10, seed = 1L) {
  stopifnot(is.matrix(expr_z))
  stopifnot(all(train_keys %in% colnames(expr_z)))
  stopifnot(all(test_keys  %in% colnames(expr_z)))

  # samples x genes
  Xtr <- t(expr_z[, train_keys, drop = FALSE])
  Xte <- t(expr_z[, test_keys,  drop = FALSE])

  # prcomp_irlba expects finite
  Xtr[!is.finite(Xtr)] <- 0
  Xte[!is.finite(Xte)] <- 0

  set.seed(seed)

  # Fit PCA on TRAIN only
  pca <- irlba::prcomp_irlba(Xtr, n = n_pcs, center = FALSE, scale. = FALSE)

  # Project TEST into TRAIN PCA space:
  # For prcomp-style PCA, scores = X %*% rotation (since center=FALSE)
  te_scores <- Xte %*% pca$rotation

  # Return as data.table with sample_key
  pc_names <- paste0("PC", seq_len(n_pcs))

  tr_dt <- data.table::as.data.table(pca$x)
  data.table::setnames(tr_dt, colnames(tr_dt), pc_names)
  tr_dt[, sample_key := train_keys]

  te_dt <- data.table::as.data.table(te_scores)
  data.table::setnames(te_dt, colnames(te_dt), pc_names)
  te_dt[, sample_key := test_keys]

  list(train_pcs = tr_dt, test_pcs = te_dt, pc_names = pc_names)
}

# -------------------------------------------
# Fig5C: Prediction (leave-one-dataset-out)
#   - Multinom (composition vs expression PCs)
#   - Random Forest: composition vs expression PCs vs composition+expression PCs
#   - UPDATED: recompute PCA within each LODO split (no leakage)
# -------------------------------------------

# REQUIRE: expr_z exists (genes x samples) with colnames = sample_key
if (!exists("expr_z")) {
  stop("expr_z not found. Provide the genes x samples matrix with colnames == dt$sample_key.")
}

# (Optional) sanity overlap
overlap_keys <- intersect(colnames(expr_z), dt$sample_key)
if (length(overlap_keys) < 50) {
  stop("Too few overlapping sample_keys between expr_z and dt. Check naming/format.")
}

datasets <- sort(unique(dt$dataset))
pred_rows <- list()
pred_all  <- list()
prob_all  <- list()

for (ds_hold in datasets) {
  train_df <- dt[dataset != ds_hold]
  test_df  <- dt[dataset == ds_hold]

  # Align to samples we actually have expression for
  train_keys <- intersect(train_df$sample_key, colnames(expr_z))
  test_keys  <- intersect(test_df$sample_key,  colnames(expr_z))

  # Need enough samples to fit PCA and models
  if (length(train_keys) < 60 || length(test_keys) < 20) {
    message("Skipping holdout ", ds_hold, " (too few expr samples for PCA/projection).")
    next
  }

  # --- Fit PCA on TRAIN, project TEST ---
  pca_out <- fit_project_pca(expr_z, train_keys, test_keys, n_pcs = n_pcs, seed = 1L)
  pc_names_split <- pca_out$pc_names

  # Attach split-specific PCs to train/test frames
  train_df2 <- merge(train_df, pca_out$train_pcs, by = "sample_key", all.x = FALSE)
  test_df2  <- merge(test_df,  pca_out$test_pcs,  by = "sample_key", all.x = FALSE)

  # --------------------------
  # Fit / predict: multinom
  # --------------------------
  out_comp_mn <- fit_predict_multinom(train_df2, test_df2, "subtype_simple", prop_cols)
  out_expr_mn <- fit_predict_multinom(train_df2, test_df2, "subtype_simple", pc_names_split)

  # --------------------------
  # Fit / predict: random forest (3)
  # --------------------------
  out_comp_rf <- fit_predict_rf(train_df2, test_df2, "subtype_simple", prop_cols, seed = 1001L)
  out_expr_rf <- fit_predict_rf(train_df2, test_df2, "subtype_simple", pc_names_split, seed = 1001L)
  out_both_rf <- fit_predict_rf(train_df2, test_df2, "subtype_simple", c(prop_cols, pc_names_split), seed = 1001L)

  # --------------------------
  # Require all models viable for fair per-dataset comparison
  # --------------------------
  if (is.null(out_comp_mn) || is.null(out_expr_mn) ||
      is.null(out_comp_rf) || is.null(out_expr_rf) || is.null(out_both_rf)) {
    message("Skipping holdout ", ds_hold, " (one or more models not viable: class missing / too few samples).")
    next
  }

  # --------------------------
  # Metrics table (per holdout dataset)
  # --------------------------
  met <- data.table(
    dataset_holdout = ds_hold,
    n_test = length(out_comp_mn$y_true),

    # Multinom
    acc_mn_comp    = mean(out_comp_mn$y_pred == out_comp_mn$y_true),
    balacc_mn_comp = balanced_accuracy(out_comp_mn$y_true, out_comp_mn$y_pred, classes),
    f1_mn_comp     = macro_f1(out_comp_mn$y_true, out_comp_mn$y_pred, classes),

    acc_mn_expr    = mean(out_expr_mn$y_pred == out_expr_mn$y_true),
    balacc_mn_expr = balanced_accuracy(out_expr_mn$y_true, out_expr_mn$y_pred, classes),
    f1_mn_expr     = macro_f1(out_expr_mn$y_true, out_expr_mn$y_pred, classes),

    # RF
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

  # --------------------------
  # Store hard predictions
  # --------------------------
  pred_all[[paste0(ds_hold,"::mn_comp")]] <- data.table(
    dataset_holdout = ds_hold,
    algorithm = "Multinom",
    model = "Composition",
    y_true = as.character(out_comp_mn$y_true),
    y_pred = as.character(out_comp_mn$y_pred)
  )
  pred_all[[paste0(ds_hold,"::mn_expr")]] <- data.table(
    dataset_holdout = ds_hold,
    algorithm = "Multinom",
    model = "Expression PCs",
    y_true = as.character(out_expr_mn$y_true),
    y_pred = as.character(out_expr_mn$y_pred)
  )
  pred_all[[paste0(ds_hold,"::rf_comp")]] <- data.table(
    dataset_holdout = ds_hold,
    algorithm = "Random forest",
    model = "Composition",
    y_true = as.character(out_comp_rf$y_true),
    y_pred = as.character(out_comp_rf$y_pred)
  )
  pred_all[[paste0(ds_hold,"::rf_expr")]] <- data.table(
    dataset_holdout = ds_hold,
    algorithm = "Random forest",
    model = "Expression PCs",
    y_true = as.character(out_expr_rf$y_true),
    y_pred = as.character(out_expr_rf$y_pred)
  )
  pred_all[[paste0(ds_hold,"::rf_both")]] <- data.table(
    dataset_holdout = ds_hold,
    algorithm = "Random forest",
    model = "Props + Expression PCs",
    y_true = as.character(out_both_rf$y_true),
    y_pred = as.character(out_both_rf$y_pred)
  )

  # --------------------------
  # Store probabilities (for ROC / AUC)
  # --------------------------
  prob_all[[paste0(ds_hold,"::mn_comp")]] <- add_probs(out_comp_mn, "Multinomial logit", "Composition", ds_hold, classes)
  prob_all[[paste0(ds_hold,"::mn_expr")]] <- add_probs(out_expr_mn, "Multinomial logit", "Expression PCs", ds_hold, classes)

  prob_all[[paste0(ds_hold,"::rf_comp")]] <- add_probs(out_comp_rf, "Random forest", "Composition", ds_hold, classes)
  prob_all[[paste0(ds_hold,"::rf_expr")]] <- add_probs(out_expr_rf, "Random forest", "Expression PCs", ds_hold, classes)
  prob_all[[paste0(ds_hold,"::rf_both")]] <- add_probs(out_both_rf, "Random forest", "Props + Expression PCs", ds_hold, classes)
}

perf_dt <- data.table::rbindlist(pred_rows, fill=TRUE)
if (nrow(perf_dt) == 0) stop("No holdout datasets produced predictions. (Check class balance / missing features.)")

data.table::fwrite(perf_dt, file.path(out_dir, "Fig5C_LODO_performance_multinom_and_RF.tsv"), sep="\t")
pred_dt <- data.table::rbindlist(pred_all, fill=TRUE)
data.table::fwrite(pred_dt, file.path(out_dir, "Fig5C_LODO_all_predictions_multinom_and_RF.tsv"), sep="\t")


# Plot balanced accuracy: 5 models (2 multinom + 3 RF), points per held-out dataset
perf_long <- melt(
  perf_dt,
  id.vars = c("dataset_holdout","n_test"),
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

# order x-axis consistently within facets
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
    panel.border = element_rect(color="black", fill=NA, linewidth=1)
  ) +
  labs(y = "Leave-one-dataset-out balanced accuracy")

ggsave(file.path(out_dir, "Fig5C_LODO_balanced_accuracy_multinom_and_RF.pdf"),
       p5c, width=11.0, height=5.2, useDingbats=FALSE)
ggsave(file.path(out_dir, "Fig5C_LODO_balanced_accuracy_multinom_and_RF.png"),
       p5c, width=11.0, height=5.2, dpi=600)

# -------------------------------------------
# Fig5D: Confusion matrices (heatmaps)
#   (UPDATED to use all predictions from Fig5C above)
# -------------------------------------------
conf_to_long <- function(df, algorithm_name, model_name) {
  d <- df[algorithm == algorithm_name & model == model_name]
  d$y_true <- factor(d$y_true, levels = classes)
  d$y_pred <- factor(d$y_pred, levels = classes)
  tab <- table(d$y_true, d$y_pred)

  row_sum <- rowSums(tab)
  prop <- tab
  for (i in seq_len(nrow(prop))) {
    prop[i, ] <- if (row_sum[i] == 0) 0 else tab[i, ] / row_sum[i]
  }

  out <- as.data.table(as.table(prop))
  setnames(out, c("True","Pred","Frac"))
  out[, `:=`(Algorithm = algorithm_name, Model = model_name)]
  out
}

cm_list <- list(
  conf_to_long(pred_dt, "Multinom",       "Composition"),
  conf_to_long(pred_dt, "Multinom",       "Expression PCs"),
  conf_to_long(pred_dt, "Random forest",  "Composition"),
  conf_to_long(pred_dt, "Random forest",  "Expression PCs"),
  conf_to_long(pred_dt, "Random forest",  "Props + Expression PCs")
)
cm_long <- rbindlist(cm_list, fill=TRUE)

p5d <- ggplot(cm_long, aes(x = Pred, y = True, fill = Frac)) +
  geom_tile() +
  facet_grid(Algorithm ~ Model) +
  theme_bw() +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_text(size=11),
    axis.text.y = element_text(size=11),
    strip.text.x = element_text(size=11),
    strip.text.y = element_text(size=11),
    panel.grid = element_blank(),
    panel.border = element_rect(color="black", fill=NA, linewidth=1)
  ) +
  labs(fill = "Row-normalized\nfraction")

ggsave(file.path(out_dir, "Fig5D_confusion_matrices_multinom_and_RF.pdf"),
       p5d, width=12.5, height=7.0, useDingbats=FALSE)
ggsave(file.path(out_dir, "Fig5D_confusion_matrices_multinom_and_RF.png"),
       p5d, width=12.5, height=7.0, dpi=600)

# -------------------------------------------
# Fig5E: Per-subtype ROC curves (one-vs-rest)
#   - Uses LODO out-of-dataset probabilities pooled across datasets
# -------------------------------------------

roc_from_scores <- function(y_true_bin, score) {
  ok <- is.finite(score) & !is.na(y_true_bin)
  y <- y_true_bin[ok]
  s <- score[ok]

  if (length(unique(y)) < 2) return(NULL)  # need both pos and neg

  ord <- order(s, decreasing = TRUE)
  y <- y[ord]
  s <- s[ord]

  # cumulative TP/FP as threshold sweeps down
  tp <- cumsum(y == 1)
  fp <- cumsum(y == 0)

  P <- sum(y == 1)
  N <- sum(y == 0)

  tpr <- tp / P
  fpr <- fp / N

  # prepend (0,0) and append (1,1) for a complete curve
  tpr <- c(0, tpr, 1)
  fpr <- c(0, fpr, 1)

  # trapezoidal AUC
  auc <- sum(diff(fpr) * (head(tpr, -1) + tail(tpr, -1)) / 2)

  data.table(FPR = fpr, TPR = tpr, AUC = auc)
}

prob_dt <- rbindlist(prob_all, fill = TRUE)
if (nrow(prob_dt) == 0) stop("No probability predictions collected for ROC (prob_dt is empty).")

# sanity: ensure probability columns exist
need_p <- paste0("p_", classes)
miss_p <- setdiff(need_p, names(prob_dt))
if (length(miss_p)) stop("Missing prob columns for ROC: ", paste(miss_p, collapse=", "))

# Build ROC curves for each subtype, for each algorithm/model
roc_list <- list()
auc_list <- list()

for (alg in unique(prob_dt$algorithm)) {
  for (mod in unique(prob_dt[algorithm == alg]$model)) {
    d <- prob_dt[algorithm == alg & model == mod]
    for (cl in classes) {
      ybin <- ifelse(d$y_true == cl, 1, 0)
      score <- d[[paste0("p_", cl)]]
      roc <- roc_from_scores(ybin, score)
      if (is.null(roc)) next
      roc[, `:=`(algorithm = alg, model = mod, subtype = cl)]
      roc_list[[paste(alg, mod, cl, sep="::")]] <- roc
      auc_list[[paste(alg, mod, cl, sep="::")]] <- data.table(
        algorithm = alg, model = mod, subtype = cl, AUC = roc$AUC[1],
        n_pos = sum(ybin == 1, na.rm = TRUE),
        n_neg = sum(ybin == 0, na.rm = TRUE)
      )
    }
  }
}

roc_dt <- rbindlist(roc_list, fill = TRUE)
auc_dt <- rbindlist(auc_list, fill = TRUE)

fwrite(roc_dt, file.path(out_dir, "Fig5E_ROC_points.tsv"), sep = "\t")
fwrite(auc_dt, file.path(out_dir, "Fig5E_AUC_by_subtype.tsv"), sep = "\t")

# Nice ordering
roc_dt[, subtype := factor(subtype, levels = classes)]
roc_dt[, algorithm := factor(algorithm, levels = c("Multinomial logit", "Random forest"))]

# Order models per algorithm
roc_dt[, model := factor(model, levels = c("Composition", "Expression PCs", "Props + Expression PCs"))]

# Labels with AUC in legend: create a joinable label map
auc_dt[, model_label := sprintf("%s (AUC=%.2f)", as.character(model), AUC)]
label_map <- unique(auc_dt[, .(algorithm, model, subtype, model_label)])

roc_plot_dt <- merge(
  roc_dt,
  label_map,
  by = c("algorithm","model","subtype"),
  all.x = TRUE
)

# Fixed color mapping for feature sets
model_colors <- c(
  "Composition" = "#0072B2",          # blue
  "Expression PCs" = "#009E73",        # green
  "Props + Expression PCs" = "#D55E00" # orange
)

# Small visual padding to separate overlapping ROC curves
roc_plot_dt <- copy(roc_dt)

roc_plot_dt[, tpr_pad := TPR + fcase(
  model == "Composition",           -0.01,
  model == "Expression PCs",          0.000,
  model == "Props + Expression PCs",  0.01,
  default = 0
)]

# Clamp to [0, 1] so we don't exceed bounds
roc_plot_dt[tpr_pad < 0, tpr_pad := 0]
roc_plot_dt[tpr_pad > 1, tpr_pad := 1]


p5e <- ggplot(roc_plot_dt, aes(x = FPR, y = tpr_pad, color = model)) +
  geom_line(linewidth = 1.3, alpha = 0.95) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "grey50", alpha = 0.7) +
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
  theme_classic() +
  theme(
    axis.title = element_text(size = 22),
    axis.text  = element_text(size = 20),
    strip.text = element_text(size = 20),
    legend.position = "none",          # remove legend
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  ) +
  labs(
    x = "False positive rate",
    y = "True positive rate"
  )

ggsave(file.path(out_dir, "Fig5E_subtype_ROC_curves.pdf"),
       p5e, width = 13.5, height = 6.8, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig5E_subtype_ROC_curves.png"),
       p5e, width = 13.5, height = 6.8, dpi = 600)

# -------------------------------------------
# Fig5F: Paired AUC dot plot per subtype (Composition vs Expression PCs)
#   - Uses Fig5E's auc_dt (already built above)
#   - Shows AUC(Composition) and AUC(Expression PCs) as paired points per subtype
#   - Also writes out ΔAUC table (Expression - Composition)
# -------------------------------------------

# Build wide table (per algorithm x subtype): Composition AUC, Expression AUC, Δ
delta_auc_for_algorithm <- function(auc_dt, algorithm_name) {
  d <- auc_dt[algorithm == algorithm_name & model %in% c("Composition", "Expression PCs"),
              .(AUC = AUC),
              by = .(subtype, model)]
  wide <- dcast(d, subtype ~ model, value.var = "AUC")

  if (!("Composition" %in% names(wide)) || !("Expression PCs" %in% names(wide))) return(NULL)

  wide[, `:=`(
    algorithm = algorithm_name,
    delta_auc = `Expression PCs` - Composition
  )]
  wide
}

delta_mn <- delta_auc_for_algorithm(auc_dt, "Multinomial logit")
delta_rf <- delta_auc_for_algorithm(auc_dt, "Random forest")

delta_dt <- rbindlist(list(delta_mn, delta_rf), fill = TRUE)
if (nrow(delta_dt) == 0) stop("Fig5F: Could not compute AUC pairs (missing Composition/Expression AUC).")

# Ordering
delta_dt[, subtype := factor(subtype, levels = classes)]
delta_dt[, algorithm := factor(algorithm, levels = c("Multinomial logit", "Random forest"))]

# Save exact values (table for supplement)
fwrite(delta_dt[, .(algorithm, subtype, Composition, `Expression PCs`, delta_auc)],
       file.path(out_dir, "Fig5F_AUCpairs_and_delta.tsv"),
       sep = "\t")

# Long-format for recall-friendly paired dot plot
pair_long <- melt(
  delta_dt,
  id.vars = c("algorithm", "subtype"),
  measure.vars = c("Composition", "Expression PCs"),
  variable.name = "feature_set",
  value.name = "AUC"
)
pair_long[, feature_set := factor(feature_set, levels = c("Composition", "Expression PCs"))]

# Paired dot plot:
# - two points per subtype (composition vs expression)
# - line connecting them (visual Δ)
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
    panel.border = element_rect(color="black", fill=NA, linewidth=1)
  ) +
  labs(y = "AUC (one-vs-rest, LODO out-of-dataset)")

ggsave(file.path(out_dir, "Fig5F_AUC_paired_composition_vs_expression.pdf"),
       p5f, width = 12.2, height = 5.6, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig5F_AUC_paired_composition_vs_expression.png"),
       p5f, width = 12.2, height = 5.6, dpi = 600)

message("\n - Figure 5 complete. Outputs in: ", out_dir)
message(" - Fig5A_R2_subtypeprob_by_composition.*")
message(" - Fig5B_corr_heatmap_raw_vs_resid.*")
message(" - Fig5C_LODO_balanced_accuracy_multinom_and_RF.* + TSVs")
message(" - Fig5D_confusion_matrices_multinom_and_RF.* + predictions TSV")
message(" - Fig5E complete: per-subtype ROC curves + AUC tables saved in ", out_dir)
message(" - Fig5F complete: ΔAUC per subtype saved in ", out_dir)
message(" - Fig5F_deltaAUC_expression_minus_composition.*")
message(" - Fig5F_deltaAUC_expression_minus_composition.tsv")
