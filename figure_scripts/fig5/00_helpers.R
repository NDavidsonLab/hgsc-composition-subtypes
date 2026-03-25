# Helper functions supporting Figure 5 analysis, modeling, and evaluation.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(matrixStats)
  library(irlba)
  library(nnet)
})

# RF backend detection (used by LODO script)
has_ranger <- requireNamespace("ranger", quietly = TRUE)
has_rf     <- requireNamespace("randomForest", quietly = TRUE)
if (!has_ranger && !has_rf) {
  stop("Need either 'ranger' or 'randomForest' installed for random forest models.")
}

# ----------------------------
# Small utilities
# ----------------------------
bt <- function(x) paste0("`", x, "`")
coerce_numeric <- function(x) suppressWarnings(as.numeric(as.character(x)))

canon_dataset <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.", "_", x)
  x <- gsub("_eset$", "", x)
  trimws(x)
}
canon_sample <- function(x) trimws(as.character(x))

strip_dataset_prefix <- function(sample, dataset) {
  s  <- trimws(as.character(sample))
  ds <- as.character(dataset)

  s <- mapply(function(si, dsi) sub(paste0("^", dsi, "[_.]"), "", si), s, ds, USE.NAMES = FALSE)
  ds_us <- canon_dataset(ds)
  s <- mapply(function(si, dsi) sub(paste0("^", dsi, "[_.]"), "", si), s, ds_us, USE.NAMES = FALSE)

  trimws(s)
}

pick_col <- function(nms, candidates) {
  nms_l <- tolower(nms)
  cand_l <- tolower(candidates)
  hit <- match(cand_l, nms_l)
  hit <- hit[!is.na(hit)]
  if (length(hit)) return(hit[1])
  NA_integer_
}

# ----------------------------
# Metrics
# ----------------------------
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

# ----------------------------
# Residualization + partial eta^2
# ----------------------------
residualize <- function(df, y_col, x_cols, add_dataset = TRUE, drop_last = TRUE) {
  d <- df[, c("dataset", y_col, x_cols), with = FALSE]
  keep <- is.finite(d[[y_col]])
  for (cc in x_cols) keep <- keep & is.finite(d[[cc]])
  d <- d[keep]
  if (nrow(d) < 30) return(rep(NA_real_, nrow(df)))

  x_use <- x_cols
  if (drop_last && length(x_use) > 1) {
    x_use <- x_use[-length(x_use)]
  }

  fml <- if (add_dataset) {
    as.formula(paste0(bt(y_col), " ~ ", paste(c(bt(x_use), "dataset"), collapse = " + ")))
  } else {
    as.formula(paste0(bt(y_col), " ~ ", paste(bt(x_use), collapse = " + ")))
  }

  fit <- lm(fml, data = d)
  res <- rep(NA_real_, nrow(df))
  res[keep] <- residuals(fit)
  res
}

partial_eta2_term <- function(fit_full, term) {
  fit_red <- update(fit_full, as.formula(paste(". ~ . -", term)))
  ss_term <- as.numeric(deviance(fit_red) - deviance(fit_full))
  ss_err  <- as.numeric(deviance(fit_full))
  eta2_p  <- ss_term / (ss_term + ss_err)
  list(
    partial_eta2 = eta2_p, ss_term = ss_term, ss_error = ss_err,
    df_term = df.residual(fit_red) - df.residual(fit_full),
    df_error = df.residual(fit_full)
  )
}

# ----------------------------
# Expression helpers
# ----------------------------
clean_gene_ids <- function(g) {
  g <- gsub("^X", "", g)
  g <- gsub("\\.\\d+$", "", g)
  g
}

should_log1p <- function(mat) {
  vals <- as.numeric(mat[seq_len(min(nrow(mat), 200)), seq_len(min(ncol(mat), 50))])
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

# ------------------------------------------------------------
# TCGA patient-overlap helpers
# ------------------------------------------------------------

extract_tcga_patient_id <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x == ""] <- NA_character_

  out <- rep(NA_character_, length(x))

  # match TCGA.xx.xxxx or TCGA-xx-xxxx anywhere in the string
  m <- regexpr("TCGA[.-][A-Za-z0-9]{2}[.-][A-Za-z0-9]{4}", x,
               ignore.case = TRUE, perl = TRUE)

  hit <- m > 0
  if (any(hit)) {
    out[hit] <- regmatches(x, m)
    out[hit] <- gsub("\\.", "-", out[hit])
    out[hit] <- toupper(out[hit])
  }

  out
}

build_tcga_patient_map_from_file <- function(infile) {
  if (!file.exists(infile)) {
    stop("TCGA mapping file does not exist: ", infile)
  }

  message("[INFO] Reading TCGA mapping file: ", infile)
  x <- data.table::fread(infile)

  if (nrow(x) == 0) {
    stop("TCGA mapping file has 0 rows: ", infile)
  }

  nms <- names(x)
  nms_low <- tolower(nms)

  # Try to find a column already containing the sample key
  sample_candidates <- c(
    "sample_key", "sample", "sample_id", "id", "aliquot_barcode",
    "submitter_id", "barcode", "hybridization ref", "hybridization_ref",
    "x", "...1"
  )

  sample_col <- nms[match(sample_candidates, nms_low, nomatch = 0)]
  sample_col <- sample_col[sample_col != ""][1]

  # If no obvious sample column, use first column if it looks barcode-like
  if (is.na(sample_col) || length(sample_col) == 0) {
    first_col <- nms[1]
    first_vals <- as.character(x[[first_col]])
    frac_tcga <- mean(grepl("^TCGA[-.]", first_vals, ignore.case = TRUE), na.rm = TRUE)

    if (is.finite(frac_tcga) && frac_tcga > 0.2) {
      sample_col <- first_col
      message("[INFO] Using first column as sample identifier: ", sample_col)
    } else {
      stop(
        "Could not identify a sample identifier column in: ", infile,
        "\nColumns were: ", paste(nms, collapse = ", ")
      )
    }
  }

  dt <- data.table::data.table(sample_key = as.character(x[[sample_col]]))
  dt[, sample_key := trimws(sample_key)]
  dt[sample_key == "", sample_key := NA_character_]

  # If a patient column already exists, prefer it
  patient_candidates <- c(
    "patient_id", "patient", "case_id", "case", "submitter_patient_id"
  )
  patient_col <- nms[match(patient_candidates, nms_low, nomatch = 0)]
  patient_col <- patient_col[patient_col != ""][1]

  if (!is.na(patient_col) && length(patient_col) > 0) {
    dt[, patient_id := as.character(x[[patient_col]])]
    dt[, patient_id := trimws(patient_id)]
    dt[patient_id == "", patient_id := NA_character_]
    dt[, patient_id := toupper(gsub("\\.", "-", patient_id))]
  } else {
    dt[, patient_id := extract_tcga_patient_id(sample_key)]
  }

  dt <- unique(dt[!is.na(sample_key) & !is.na(patient_id), .(sample_key, patient_id)])

  message(
    "[INFO] Built TCGA map from ", basename(infile),
    ": ", nrow(dt), " sample rows, ",
    data.table::uniqueN(dt$patient_id), " unique patients"
  )

  dt
}

drop_overlap_patients_from_training <- function(train_df, test_df, patient_map_dt = NULL) {
  train_df <- data.table::as.data.table(data.table::copy(train_df))
  test_df  <- data.table::as.data.table(data.table::copy(test_df))

  if (!("sample_key" %in% names(train_df))) stop("train_df must contain sample_key")
  if (!("sample_key" %in% names(test_df)))  stop("test_df must contain sample_key")

  train_df[, patient_id := extract_tcga_patient_id(sample_key)]
  test_df[,  patient_id := extract_tcga_patient_id(sample_key)]

  holdout_patients <- unique(test_df$patient_id)
  holdout_patients <- holdout_patients[!is.na(holdout_patients)]

  if (length(holdout_patients) == 0) {
    return(list(
      train_df = train_df[, !"patient_id"],
      test_df = test_df[, !"patient_id"],
      n_holdout_patients = 0L,
      n_train_removed = 0L
    ))
  }

  n_before <- nrow(train_df)
  train_df_filt <- train_df[is.na(patient_id) | !(patient_id %in% holdout_patients)]
  n_removed <- n_before - nrow(train_df_filt)

  list(
    train_df = train_df_filt[, !"patient_id"],
    test_df = test_df[, !"patient_id"],
    n_holdout_patients = length(holdout_patients),
    n_train_removed = n_removed
  )
}

# ----------------------------
# ROC helpers (one-vs-rest) + fold averaging
# ----------------------------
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

interp_roc_to_grid <- function(fpr, tpr, grid_fpr) {
  o <- order(fpr)
  fpr <- fpr[o]; tpr <- tpr[o]

  dt0 <- data.table(FPR = fpr, TPR = tpr)
  dt0 <- dt0[, .(TPR = max(TPR, na.rm = TRUE)), by = FPR]
  setorder(dt0, FPR)

  fpr <- dt0$FPR
  tpr <- dt0$TPR

  idx <- findInterval(grid_fpr, fpr, rightmost.closed = TRUE)
  out <- rep(0, length(grid_fpr))
  ok <- idx > 0
  out[ok] <- tpr[idx[ok]]
  out
}

summarize_roc_folds_sd <- function(roc_fold_dt, grid_fpr) {
  folds <- sort(unique(roc_fold_dt$dataset_holdout))
  tpr_mat <- sapply(folds, function(ds) {
    d <- roc_fold_dt[dataset_holdout == ds]
    interp_roc_to_grid(d$FPR, d$TPR, grid_fpr)
  })
  if (is.null(dim(tpr_mat))) tpr_mat <- matrix(tpr_mat, ncol = 1)

  mean_tpr <- rowMeans(tpr_mat, na.rm = TRUE)
  sd_tpr   <- apply(tpr_mat, 1, sd, na.rm = TRUE)

  data.table(
    FPR = grid_fpr,
    TPR_mean = mean_tpr,
    TPR_lo   = pmax(0, mean_tpr - sd_tpr),
    TPR_hi   = pmin(1, mean_tpr + sd_tpr),
    n_folds  = ncol(tpr_mat)
  )
}
