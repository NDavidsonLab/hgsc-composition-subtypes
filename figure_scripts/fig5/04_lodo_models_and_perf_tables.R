# Performs leave-one-dataset-out (LODO) classification to compare composition vs expression-based prediction of subtypes, outputting performance metrics and predicted probabilities.
source("scripts/fig5/00_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]

obj <- readRDS(file.path(out_dir, "objects", "inputs_exprz_dt.rds"))
dt <- obj$dt
expr_z <- obj$expr_z
prop_cols <- obj$prop_cols
classes <- obj$classes
n_expr_pcs <- obj$n_expr_pcs

# ----------------------------
# Build sample_key -> TCGA patient_id map
# ----------------------------
tcga_rnaseq_file <- "data_local/merged/merged_TCGA.RNASeqV2_eset.csv"
tcga_micro_file  <- "data_local/merged/merged_TCGA_microarray.csv"

tcga_map_rna <- build_tcga_patient_map_from_file(tcga_rnaseq_file)
tcga_map_ma  <- build_tcga_patient_map_from_file(tcga_micro_file)

patient_map_dt <- unique(rbindlist(list(tcga_map_rna, tcga_map_ma), fill = TRUE))

message("[INFO] TCGA patient map rows: ", nrow(patient_map_dt))
message("[INFO] Unique TCGA patients in map: ", uniqueN(patient_map_dt$patient_id))

# Optional diagnostic: how many overlap between the two TCGA datasets?
rna_patients <- unique(tcga_map_rna$patient_id)
ma_patients  <- unique(tcga_map_ma$patient_id)
overlap_patients <- intersect(rna_patients, ma_patients)

message("[INFO] TCGA RNA-seq unique patients: ", length(rna_patients))
message("[INFO] TCGA microarray unique patients: ", length(ma_patients))
message("[INFO] Overlapping TCGA patients across platforms: ", length(overlap_patients))

# ----------------------------
# Model fitters
# ----------------------------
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

  list(sample_key = as.character(test$sample_key),
       y_true = test[[y_col]],
       y_pred = factor(pred_class, levels = classes),
       probs  = pred_prob)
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

  list(sample_key = as.character(test$sample_key),
       y_true = test[[y_col]],
       y_pred = pred_class,
       probs  = pr)
}

fit_project_pca <- function(expr_z, train_keys, test_keys, n_pcs = 10, seed = 1L) {
  Xtr <- t(expr_z[, train_keys, drop = FALSE])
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

add_probs <- function(out, algorithm, model, ds_hold, classes) {
  if (is.null(out) || is.null(out$probs)) return(NULL)

  pr <- out$probs
  if (is.vector(pr)) {
    pr <- matrix(pr, ncol = length(classes), byrow = TRUE)
    colnames(pr) <- classes
  } else {
    pr <- as.matrix(pr)
    if (is.null(colnames(pr)) || any(colnames(pr) == "")) {
      colnames(pr) <- classes[seq_len(min(ncol(pr), length(classes)))]
    }
  }

  miss <- setdiff(classes, colnames(pr))
  if (length(miss)) {
    add <- matrix(0, nrow = nrow(pr), ncol = length(miss))
    colnames(add) <- miss
    pr <- cbind(pr, add)
  }
  pr <- pr[, classes, drop = FALSE]

  dtp <- data.table(
    dataset_holdout = ds_hold,
    algorithm = algorithm,
    model = model,
    sample_key = as.character(out$sample_key),
    y_true = as.character(out$y_true)
  )
  for (cl in classes) dtp[[paste0("p_", cl)]] <- as.numeric(pr[, cl])
  dtp
}

# ----------------------------
# Run LODO
# ----------------------------
datasets <- sort(unique(dt$dataset))
pred_rows <- list()
pred_all  <- list()
prob_all  <- list()

for (ds_hold in datasets) {
  train_df_raw <- dt[dataset != ds_hold]
  test_df_raw  <- dt[dataset == ds_hold]

  # Remove any training samples belonging to patients present in the held-out set
  filt <- drop_overlap_patients_from_training(
    train_df = train_df_raw,
    test_df = test_df_raw,
    patient_map_dt = patient_map_dt
  )

  train_df <- filt$train_df
  test_df  <- filt$test_df

  message("[INFO] holdout ", ds_hold,
          " | holdout patients with TCGA IDs = ", filt$n_holdout_patients,
          " | training rows removed due to overlap = ", filt$n_train_removed)

  train_keys <- intersect(train_df$sample_key, colnames(expr_z))
  test_keys  <- intersect(test_df$sample_key,  colnames(expr_z))

  if (length(train_keys) < 60 || length(test_keys) < 20) {
    message("[SKIP] holdout ", ds_hold, " (too few expr samples after overlap filtering).")
    next
  }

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
    message("[SKIP] holdout ", ds_hold, " (model not viable).")
    next
  }

    met <- data.table(
    dataset_holdout = ds_hold,
    n_test = length(out_comp_mn$y_true),
    n_holdout_patients_tcga = filt$n_holdout_patients,
    n_train_removed_overlap = filt$n_train_removed,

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

  prob_all[[paste0(ds_hold, "::mn_comp")]] <- add_probs(out_comp_mn, "Multinomial logit", "Composition", ds_hold, classes)
  prob_all[[paste0(ds_hold, "::mn_expr")]] <- add_probs(out_expr_mn, "Multinomial logit", "Expression PCs", ds_hold, classes)
  prob_all[[paste0(ds_hold, "::rf_comp")]] <- add_probs(out_comp_rf, "Random forest", "Composition", ds_hold, classes)
  prob_all[[paste0(ds_hold, "::rf_expr")]] <- add_probs(out_expr_rf, "Random forest", "Expression PCs", ds_hold, classes)
  prob_all[[paste0(ds_hold, "::rf_both")]] <- add_probs(out_both_rf, "Random forest", "Props + Expression PCs", ds_hold, classes)
}

perf_dt <- rbindlist(pred_rows, fill = TRUE)
prob_dt <- rbindlist(prob_all, fill = TRUE)

if (nrow(perf_dt) == 0) stop("No holdout datasets produced predictions.")
if (nrow(prob_dt) == 0) stop("No probabilities produced.")

fwrite(perf_dt, file.path(out_dir, "LODO_performance_multinom_and_RF.tsv"), sep = "\t")
fwrite(prob_dt, file.path(out_dir, "LODO_all_probabilities.tsv"), sep = "\t")

saveRDS(list(perf_dt = perf_dt, prob_dt = prob_dt),
        file.path(out_dir, "objects", "lodo_perf_prob.rds"))

message("[SAVE] LODO tables written to: ", out_dir)
