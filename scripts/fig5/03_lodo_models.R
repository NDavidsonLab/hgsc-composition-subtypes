#!/usr/bin/env Rscript
# ============================================================
# Figure 5, step 3: leave-one-dataset-out subtype classifiers
#
# Predicts the consensusOV call of each primary tumor from a model trained
# on every other cohort. No panel is drawn here; 04_fig5BCDE_performance.R
# plots what this writes.
#
# For each held-out cohort:
#
#   1. Any training tumor from a TCGA patient who is also in the held-out
#      cohort is removed (zero, since 01_build_inputs.R keeps one profile
#      per patient; the count is logged).
#   2. A PCA is fitted on the training cohorts' expression only and the
#      held-out cohort projected onto it, so the held-out cohort never
#      shapes the components.
#   3. Six models are fitted, two algorithms by three feature sets:
#
#        algorithms     multinomial logistic regression (nnet::multinom)
#                       random forest, 1,000 trees
#        feature sets   Composition             eight proportions
#                                               (endothelial cell left out
#                                               as the reference, since the
#                                               nine sum to 1)
#                       Expression PCs          the fold's first n PCs
#                       Props + Expression PCs  both
#
# The random forest uses ranger when it is installed and randomForest
# otherwise (see 00_helpers.R); the backend is recorded in the output.
#
# Outputs, written to <out_dir>:
#
#   LODO_performance_multinom_and_RF.tsv  per held-out cohort: n, overlap
#                                         removals, and accuracy, balanced
#                                         accuracy and macro F1 for each
#                                         of the six models
#   LODO_all_probabilities.tsv            per held-out tumor and model:
#                                         true call and the four predicted
#                                         probabilities
#   objects/lodo_perf_prob.rds            both tables, for 04
#
# Usage, from the repository root (normally run through 99_run_Fig5.R):
#
#   Rscript scripts/fig5/03_lodo_models.R <out_dir>
#
# Input: <out_dir>/objects/inputs_exprz_dt.rds from 01_build_inputs.R.
# ============================================================

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
source(file.path(get_script_dir(), "00_helpers.R"))

# ------------------------------------------------------------
# 1. Arguments and inputs
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 03_lodo_models.R <out_dir>")
out_dir <- args[1]

in_rds <- file.path(out_dir, "objects", "inputs_exprz_dt.rds")
if (!file.exists(in_rds)) stop("Not found: ", in_rds, "  (run 01_build_inputs.R first)")
obj <- readRDS(in_rds)
dt         <- obj$dt
expr_z     <- obj$expr_z
prop_cols  <- obj$prop_cols
classes    <- obj$classes
n_expr_pcs <- obj$n_expr_pcs

message("[INFO] random forest backend: ", RF_BACKEND)

# ------------------------------------------------------------
# 2. Model fitters
#
# Both take the training and held-out tables, the outcome column and the
# feature columns, and return the held-out tumors' keys, true calls,
# predicted calls and a probability matrix with one column per class.
# Either returns NULL when the fold is too small or a class is missing
# from training.
# ------------------------------------------------------------

# Complete cases on the outcome and features, outcome as a factor.
prep_fold <- function(train_df, test_df, y_col, x_cols, classes) {
  cols <- c("sample_key", y_col, x_cols)
  train <- train_df[, intersect(cols, names(train_df)), with = FALSE]
  test  <- test_df[,  intersect(cols, names(test_df)),  with = FALSE]

  complete <- function(d) {
    ok <- !is.na(d[[y_col]])
    for (cc in x_cols) ok <- ok & is.finite(d[[cc]])
    d[ok]
  }
  train <- complete(train); test <- complete(test)
  if (nrow(train) < 50 || nrow(test) < 20) return(NULL)

  train[[y_col]] <- factor(train[[y_col]], levels = classes)
  test[[y_col]]  <- factor(test[[y_col]],  levels = classes)
  if (any(table(train[[y_col]]) == 0)) return(NULL)
  list(train = train, test = test)
}

# Probability matrix with exactly the columns in `classes`, in that order.
align_probs <- function(pr, classes) {
  pr <- as.matrix(pr)
  if (is.null(colnames(pr)) || any(colnames(pr) == ""))
    colnames(pr) <- classes[seq_len(min(ncol(pr), length(classes)))]
  miss <- setdiff(classes, colnames(pr))
  if (length(miss))
    pr <- cbind(pr, matrix(0, nrow(pr), length(miss), dimnames = list(NULL, miss)))
  pr[, classes, drop = FALSE]
}

fit_predict_multinom <- function(train_df, test_df, y_col, x_cols, classes) {
  f <- prep_fold(train_df, test_df, y_col, x_cols, classes)
  if (is.null(f)) return(NULL)

  fml <- as.formula(paste0(bt(y_col), " ~ ", paste(bt(x_cols), collapse = " + ")))
  fit <- suppressWarnings(nnet::multinom(fml, data = as.data.frame(f$train),
                                         trace = FALSE, MaxNWts = 20000))

  pred_class <- predict(fit, newdata = as.data.frame(f$test), type = "class")
  pred_prob  <- predict(fit, newdata = as.data.frame(f$test), type = "probs")
  # a single held-out row comes back as a vector
  if (is.vector(pred_prob))
    pred_prob <- matrix(pred_prob, ncol = length(classes), byrow = TRUE,
                        dimnames = list(NULL, classes))

  list(sample_key = as.character(f$test$sample_key),
       y_true = f$test[[y_col]],
       y_pred = factor(pred_class, levels = classes),
       probs  = align_probs(pred_prob, classes))
}

fit_predict_rf <- function(train_df, test_df, y_col, x_cols, classes, seed = 1L) {
  f <- prep_fold(train_df, test_df, y_col, x_cols, classes)
  if (is.null(f)) return(NULL)

  # syntactic names, since proportion columns can contain spaces
  df_tr <- as.data.frame(f$train); df_te <- as.data.frame(f$test)
  names(df_tr) <- make.names(names(df_tr), unique = TRUE)
  names(df_te) <- make.names(names(df_te), unique = TRUE)
  yname  <- make.names(y_col)
  xnames <- make.names(x_cols, unique = TRUE)
  fml <- as.formula(paste0(yname, " ~ ", paste(xnames, collapse = " + ")))

  set.seed(seed)
  if (RF_BACKEND == "ranger") {
    fit <- ranger::ranger(
      formula = fml, data = df_tr,
      classification = TRUE, probability = TRUE,
      num.trees = 1000,
      mtry = max(1, floor(sqrt(length(xnames)))),
      min.node.size = 1,
      importance = "none",
      respect.unordered.factors = "order"
    )
    pr <- align_probs(predict(fit, data = df_te)$predictions, classes)
    # called class = highest probability
    pred_class <- factor(colnames(pr)[max.col(pr, ties.method = "first")], levels = classes)
  } else {
    fit <- randomForest::randomForest(fml, data = df_tr, ntree = 1000)
    pr <- align_probs(predict(fit, newdata = df_te, type = "prob"), classes)
    pred_class <- factor(as.character(predict(fit, newdata = df_te, type = "class")),
                         levels = classes)
  }

  list(sample_key = as.character(f$test$sample_key),
       y_true = f$test[[y_col]],
       y_pred = pred_class,
       probs  = pr)
}

# PCA on the training tumors only; held-out tumors projected onto its
# rotation. expr_z is already z-scored within cohort, so no centering.
fit_project_pca <- function(expr_z, train_keys, test_keys, n_pcs = 10, seed = 1L) {
  Xtr <- t(expr_z[, train_keys, drop = FALSE])
  Xte <- t(expr_z[, test_keys,  drop = FALSE])
  Xtr[!is.finite(Xtr)] <- 0
  Xte[!is.finite(Xte)] <- 0

  set.seed(seed)
  pca <- irlba::prcomp_irlba(Xtr, n = n_pcs, center = FALSE, scale. = FALSE)
  pc_names <- paste0("PC", seq_len(n_pcs))

  tr_dt <- as.data.table(pca$x);              setnames(tr_dt, pc_names)
  te_dt <- as.data.table(Xte %*% pca$rotation); setnames(te_dt, pc_names)
  tr_dt[, sample_key := train_keys]
  te_dt[, sample_key := test_keys]
  list(train_pcs = tr_dt, test_pcs = te_dt, pc_names = pc_names)
}

# One model's held-out predictions as long rows for LODO_all_probabilities.
prob_rows <- function(out, algorithm, model, ds_hold, classes) {
  dtp <- data.table(dataset_holdout = ds_hold, algorithm = algorithm, model = model,
                    sample_key = out$sample_key, y_true = as.character(out$y_true))
  for (cl in classes) dtp[[paste0("p_", cl)]] <- as.numeric(out$probs[, cl])
  dtp
}

# ------------------------------------------------------------
# 3. Composition features: endothelial cell is the reference
# ------------------------------------------------------------
omit_prop <- prop_cols[grepl("endoth", prop_cols, ignore.case = TRUE)]
if (length(omit_prop) != 1)
  stop("Could not uniquely identify the endothelial column among: ",
       paste(prop_cols, collapse = ", "))
prop_use <- setdiff(prop_cols, omit_prop)
message("[INFO] composition features (", length(prop_use), "): ",
        paste(prop_use, collapse = ", "))
message("[INFO] reference compartment: ", omit_prop)

# The six models: short id -> algorithm, feature-set label, fitter
MODELS <- list(
  mn_comp = list(alg = "Multinomial logit", model = "Composition",            fit = "mn", x = "comp"),
  mn_expr = list(alg = "Multinomial logit", model = "Expression PCs",         fit = "mn", x = "expr"),
  mn_both = list(alg = "Multinomial logit", model = "Props + Expression PCs", fit = "mn", x = "both"),
  rf_comp = list(alg = "Random forest",     model = "Composition",            fit = "rf", x = "comp"),
  rf_expr = list(alg = "Random forest",     model = "Expression PCs",         fit = "rf", x = "expr"),
  rf_both = list(alg = "Random forest",     model = "Props + Expression PCs", fit = "rf", x = "both")
)

# ------------------------------------------------------------
# 4. Leave one dataset out
# ------------------------------------------------------------
datasets  <- sort(unique(dt$dataset))
perf_rows <- list()
prob_all  <- list()

for (ds_hold in datasets) {
  # remove training tumors from TCGA patients in the held-out cohort
  filt <- drop_overlap_patients_from_training(train_df = dt[dataset != ds_hold],
                                              test_df  = dt[dataset == ds_hold])
  train_df <- filt$train_df
  test_df  <- filt$test_df
  message("[FOLD] ", ds_hold, ": TCGA patients held out = ", filt$n_holdout_patients,
          ", training tumors removed for overlap = ", filt$n_train_removed)

  train_keys <- intersect(train_df$sample_key, colnames(expr_z))
  test_keys  <- intersect(test_df$sample_key,  colnames(expr_z))
  if (length(train_keys) < 60 || length(test_keys) < 20) {
    message("[SKIP] ", ds_hold, ": too few tumors with expression")
    next
  }

  # fold PCA, then the PCs joined onto the tables
  pca_out  <- fit_project_pca(expr_z, train_keys, test_keys, n_pcs = n_expr_pcs, seed = 1L)
  train_df <- merge(train_df, pca_out$train_pcs, by = "sample_key")
  test_df  <- merge(test_df,  pca_out$test_pcs,  by = "sample_key")

  features <- list(comp = prop_use, expr = pca_out$pc_names,
                   both = c(prop_use, pca_out$pc_names))

  outs <- lapply(MODELS, function(m) {
    if (m$fit == "mn")
      fit_predict_multinom(train_df, test_df, "subtype_simple", features[[m$x]], classes)
    else
      fit_predict_rf(train_df, test_df, "subtype_simple", features[[m$x]], classes, seed = 1001L)
  })
  if (any(vapply(outs, is.null, logical(1)))) {
    message("[SKIP] ", ds_hold, ": a model could not be fitted")
    next
  }

  # metrics: columns acc_<id>, balacc_<id>, f1_<id>
  met <- data.table(dataset_holdout = ds_hold,
                    n_test = length(outs$mn_comp$y_true),
                    n_holdout_patients_tcga = filt$n_holdout_patients,
                    n_train_removed_overlap = filt$n_train_removed)
  for (id in names(outs)) {
    o <- outs[[id]]
    met[[paste0("acc_", id)]]    <- mean(o$y_pred == o$y_true)
    met[[paste0("balacc_", id)]] <- balanced_accuracy(o$y_true, o$y_pred, classes)
    met[[paste0("f1_", id)]]     <- macro_f1(o$y_true, o$y_pred, classes)
  }
  perf_rows[[ds_hold]] <- met

  for (id in names(outs))
    prob_all[[paste0(ds_hold, "::", id)]] <-
      prob_rows(outs[[id]], MODELS[[id]]$alg, MODELS[[id]]$model, ds_hold, classes)
}

perf_dt <- rbindlist(perf_rows, fill = TRUE)
prob_dt <- rbindlist(prob_all, fill = TRUE)
if (!nrow(perf_dt)) stop("No held-out cohort produced predictions.")

perf_dt[, composition_covariates := paste(prop_use, collapse = ";")]
perf_dt[, reference_compartment  := omit_prop]
perf_dt[, rf_backend             := RF_BACKEND]

# ------------------------------------------------------------
# 5. Write
# ------------------------------------------------------------
fwrite(perf_dt, file.path(out_dir, "LODO_performance_multinom_and_RF.tsv"), sep = "\t")
fwrite(prob_dt, file.path(out_dir, "LODO_all_probabilities.tsv"), sep = "\t")
saveRDS(list(perf_dt = perf_dt, prob_dt = prob_dt),
        file.path(out_dir, "objects", "lodo_perf_prob.rds"))

cat("\n=== Composition only, multinomial logit ===\n")
print(perf_dt[, .(dataset_holdout, n_test,
                  bal_acc  = round(balacc_mn_comp, 3),
                  macro_f1 = round(f1_mn_comp, 3))][order(-n_test)])
cat(sprintf("\nmean balanced accuracy = %.3f  (chance = %.2f)\n",
            mean(perf_dt$balacc_mn_comp, na.rm = TRUE), 1 / length(classes)))
message("[SAVE] LODO tables written to: ", out_dir)
