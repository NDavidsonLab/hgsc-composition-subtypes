# Performs leave-one-dataset-out (LODO) classification across gene sets (all genes, published markers, non-markers) to compare their ability to predict subtypes.
# This is specifically to generate LODO curves for Supp Fig 9
source("scripts/fig5/00_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]

# ============================================================
# USER INPUT: published marker genes from the scRNA-seq paper
# ============================================================
MARKER_GENES_PUBLISHED <- unique(c(
  # Supplementary Table #4 from Vazquez-Garcia et al, Nature 2022

  # B.cell
  "PTPRC","MS4A1","CD79A","CD19","BANK1","IGKC","IGHM",

  # Dendritic.cell
  "PTPRC","IL3RA","IRF7","IRF8","GZMB","CD4","CLEC4C","PTGDS","JCHAIN","PLAC8",
  "PLD4","TCF4","BCL11A","GPR183","CCDC50","LILRA4","TSPAN13","CLIC3","MPEG1",

  # Endothelial.cell
  "CLEC14A","PECAM1","VWF","CAV1","EMCN","CDH5","MCAM","IL3RA","IGFBP7","COL4A1",
  "COL4A2","COL15A1","SPARCL1","A2M","HSPG2","PLVAP","AQP1","ENG","RAMP2","GNG11",
  "EGFL7","CLDN5","INSR",

  # Fibroblast
  "COL1A1","COL3A1","WT1","ACTA2","CAV1","COL1A2","DCN","SPARC","COL6A1","CCDC80",
  "LUM","COL6A2","COL6A3","CALD1","RARRES2","MGP","CTHRC1","AEBP1","POSTN","COL5A2",
  "FBLN1","TAGLN","C1S","C1R","NNMT","MMP2","IGFBP5","TIMP1","FN1","IGFBP7","C3",
  "COL5A1","LGALS1",

  # Myeloid.cell
  "PTPRC","CD14","FCER1G","FCGR3A","LYZ","CTSS","CD33","CD68","CD163","ITGAX",
  "ITGAM","CD4","MRC1","VSIG4","SPP1","APOE","C1QA","C1QB","C1QC","APOC1","FTL",
  "S100A9","TYROBP","AIF1","CD74","PSAP","CTSB",

  # Ovarian.cancer.cell
  "WFDC2","CD24","CLDN3","KRT7","KRT8","KRT17","KRT18","KRT19","EPCAM","WT1",
  "CLDN4","MSLN","FOLR1","MUC1",

  # Plasma.cell
  "PTPRC","IGKC","IGHG1","CD79A","IGHG2","IGLC2","IGLC3","IGHG3","IGHG4","JCHAIN",
  "MZB1","XBP1",

  # T.cell
  "PTPRC","CD2","CD3D","TRAC","GZMA","NKG7","CD3E","CD3G","CD4","TCF7","CD8A",
  "PRF1","GZMB","CCL5","CCL4","IL32","CD52",

  # Mast.cell
  "PTPRC","KIT","CPA3","CTSG","MS4A2","TPSAB1","TPSB2","HPGD","HPGDS","GATA2"
))

if (length(MARKER_GENES_PUBLISHED) == 0) {
  stop("MARKER_GENES_PUBLISHED is empty. Please paste in the published marker genes.")
}

# ----------------------------
# Inputs
# ----------------------------
obj <- readRDS(file.path(out_dir, "objects", "inputs_exprz_dt.rds"))
dt <- obj$dt
expr_z <- obj$expr_z
classes <- obj$classes
n_expr_pcs <- obj$n_expr_pcs

# ----------------------------
# Build sample_key -> TCGA patient_id map (diagnostics only)
# ----------------------------
tcga_rnaseq_file <- "data_local/merged/merged_TCGA.RNASeqV2_eset.csv"
tcga_micro_file  <- "data_local/merged/merged_TCGA_microarray.csv"

tcga_map_rna <- build_tcga_patient_map_from_file(tcga_rnaseq_file)
tcga_map_ma  <- build_tcga_patient_map_from_file(tcga_micro_file)

patient_map_dt <- unique(rbindlist(list(tcga_map_rna, tcga_map_ma), fill = TRUE))

message("[INFO] TCGA patient map rows: ", nrow(patient_map_dt))
message("[INFO] Unique TCGA patients in map: ", uniqueN(patient_map_dt$patient_id))

rna_patients <- unique(tcga_map_rna$patient_id)
ma_patients  <- unique(tcga_map_ma$patient_id)
overlap_patients <- intersect(rna_patients, ma_patients)

message("[INFO] TCGA RNA-seq unique patients: ", length(rna_patients))
message("[INFO] TCGA microarray unique patients: ", length(ma_patients))
message("[INFO] Overlapping TCGA patients across platforms: ", length(overlap_patients))

# ----------------------------
# Gene-set construction (based on expr_z)
# ----------------------------
if (is.null(rownames(expr_z))) {
  stop("expr_z must have rownames corresponding to gene symbols.")
}

all_genes <- unique(rownames(expr_z))

marker_genes_raw <- unique(trimws(as.character(MARKER_GENES_PUBLISHED)))
marker_genes_raw <- marker_genes_raw[nzchar(marker_genes_raw)]

marker_genes <- intersect(all_genes, marker_genes_raw)
nonmarker_genes <- setdiff(all_genes, marker_genes)

if (length(all_genes) == 0) stop("expr_z has no genes.")
if (length(marker_genes) == 0) stop("No overlap between marker genes and expr_z.")
if (length(nonmarker_genes) == 0) stop("Non-marker gene set is empty.")

gene_set_list <- list(
  "All genes" = all_genes,
  "Marker genes" = marker_genes,
  "Non-marker genes" = nonmarker_genes
)

gene_set_counts <- data.table(
  gene_set = names(gene_set_list),
  n_genes = vapply(gene_set_list, length, integer(1))
)

dir.create(file.path(out_dir, "objects"), recursive = TRUE, showWarnings = FALSE)

fwrite(
  gene_set_counts,
  file.path(out_dir, "S7_gene_set_counts.tsv"),
  sep = "\t"
)

fwrite(
  data.table(gene = all_genes),
  file.path(out_dir, "S7_all_genes_used.tsv"),
  sep = "\t"
)

fwrite(
  data.table(gene = marker_genes),
  file.path(out_dir, "S7_marker_genes_used.tsv"),
  sep = "\t"
)

fwrite(
  data.table(gene = nonmarker_genes),
  file.path(out_dir, "S7_nonmarker_genes_used.tsv"),
  sep = "\t"
)

message("[INFO] Gene-set sizes:")
print(gene_set_counts)

message("[INFO] Fraction marker genes: ",
        round(length(marker_genes) / length(all_genes), 4))

missing_markers <- setdiff(marker_genes_raw, all_genes)

message("[INFO] Published markers not found in expr_z: ",
        length(missing_markers))

fwrite(
  data.table(gene = missing_markers),
  file.path(out_dir, "S7_published_markers_not_in_exprz.tsv"),
  sep = "\t"
)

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
  test[[y_col]]  <- factor(test[[y_col]], levels = classes)
  if (any(table(train[[y_col]]) == 0)) return(NULL)

  fml <- as.formula(paste0(bt(y_col), " ~ ", paste(bt(x_cols), collapse = " + ")))
  fit <- suppressWarnings(
    nnet::multinom(fml, data = as.data.frame(train), trace = FALSE, MaxNWts = 20000)
  )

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
  test[[y_col]]  <- factor(test[[y_col]], levels = classes)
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

fit_project_pca_subset <- function(expr_z, genes_use, train_keys, test_keys, n_pcs = 10, seed = 1L) {
  genes_use <- intersect(genes_use, rownames(expr_z))
  if (length(genes_use) < 2) return(NULL)

  Xtr <- t(expr_z[genes_use, train_keys, drop = FALSE])
  Xte <- t(expr_z[genes_use, test_keys, drop = FALSE])

  Xtr[!is.finite(Xtr)] <- 0
  Xte[!is.finite(Xte)] <- 0

  max_pcs <- min(
    n_pcs,
    ncol(Xtr) - 1,
    nrow(Xtr) - 1
  )

  if (!is.finite(max_pcs) || max_pcs < 1) return(NULL)

  set.seed(seed)
  pca <- irlba::prcomp_irlba(Xtr, n = max_pcs, center = FALSE, scale. = FALSE)
  te_scores <- Xte %*% pca$rotation

  pc_names <- paste0("PC", seq_len(max_pcs))

  tr_dt <- as.data.table(pca$x)
  setnames(tr_dt, colnames(tr_dt), pc_names)
  tr_dt[, sample_key := train_keys]

  te_dt <- as.data.table(te_scores)
  setnames(te_dt, colnames(te_dt), pc_names)
  te_dt[, sample_key := test_keys]

  list(train_pcs = tr_dt, test_pcs = te_dt, pc_names = pc_names)
}

add_probs <- function(out, algorithm, gene_set, ds_hold, classes) {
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
    gene_set = gene_set,
    sample_key = as.character(out$sample_key),
    y_true = as.character(out$y_true)
  )
  for (cl in classes) dtp[[paste0("p_", cl)]] <- as.numeric(pr[, cl])
  dtp
}

# ----------------------------
# Run LODO for each gene set
# ----------------------------
datasets <- sort(unique(dt$dataset))
perf_list <- list()
prob_list <- list()

for (gene_set_name in names(gene_set_list)) {
  genes_use <- gene_set_list[[gene_set_name]]

  message("[RUN] Gene set: ", gene_set_name, " (n = ", length(genes_use), " genes)")

  for (ds_hold in datasets) {
    train_df_raw <- dt[dataset != ds_hold]
    test_df_raw  <- dt[dataset == ds_hold]

    filt <- drop_overlap_patients_from_training(
      train_df = train_df_raw,
      test_df = test_df_raw,
      patient_map_dt = patient_map_dt
    )

    train_df <- filt$train_df
    test_df  <- filt$test_df

    message("[INFO] ", gene_set_name,
            " | holdout ", ds_hold,
            " | holdout patients with TCGA IDs = ", filt$n_holdout_patients,
            " | training rows removed due to overlap = ", filt$n_train_removed)

    train_keys <- intersect(train_df$sample_key, colnames(expr_z))
    test_keys  <- intersect(test_df$sample_key, colnames(expr_z))

    if (length(train_keys) < 60 || length(test_keys) < 20) {
      message("[SKIP] ", gene_set_name, " | holdout ", ds_hold,
              " (too few expr samples after overlap filtering).")
      next
    }

    pca_out <- fit_project_pca_subset(
      expr_z = expr_z,
      genes_use = genes_use,
      train_keys = train_keys,
      test_keys = test_keys,
      n_pcs = n_expr_pcs,
      seed = 1L
    )

    if (is.null(pca_out)) {
      message("[SKIP] ", gene_set_name, " | holdout ", ds_hold, " (PCA not viable).")
      next
    }

    pc_names_split <- pca_out$pc_names

    train_df2 <- merge(train_df, pca_out$train_pcs, by = "sample_key", all.x = FALSE)
    test_df2  <- merge(test_df,  pca_out$test_pcs,  by = "sample_key", all.x = FALSE)

    out_mn <- fit_predict_multinom(train_df2, test_df2, "subtype_simple", pc_names_split, classes)
    out_rf <- fit_predict_rf(train_df2, test_df2, "subtype_simple", pc_names_split, classes, seed = 1001L)

    if (is.null(out_mn) || is.null(out_rf)) {
      message("[SKIP] ", gene_set_name, " | holdout ", ds_hold, " (model not viable).")
      next
    }

    met <- data.table(
      gene_set = gene_set_name,
      dataset_holdout = ds_hold,
      n_test = length(out_mn$y_true),
      n_pcs_used = length(pc_names_split),
      n_holdout_patients_tcga = filt$n_holdout_patients,
      n_train_removed_overlap = filt$n_train_removed,

      acc_mn = mean(out_mn$y_pred == out_mn$y_true),
      balacc_mn = balanced_accuracy(out_mn$y_true, out_mn$y_pred, classes),
      f1_mn = macro_f1(out_mn$y_true, out_mn$y_pred, classes),

      acc_rf = mean(out_rf$y_pred == out_rf$y_true),
      balacc_rf = balanced_accuracy(out_rf$y_true, out_rf$y_pred, classes),
      f1_rf = macro_f1(out_rf$y_true, out_rf$y_pred, classes)
    )
    perf_list[[paste(gene_set_name, ds_hold, sep = "::")]] <- met

    prob_list[[paste(gene_set_name, ds_hold, "mn", sep = "::")]] <-
      add_probs(out_mn, "Multinomial logit", gene_set_name, ds_hold, classes)

    prob_list[[paste(gene_set_name, ds_hold, "rf", sep = "::")]] <-
      add_probs(out_rf, "Random forest", gene_set_name, ds_hold, classes)
  }
}

perf_dt <- rbindlist(perf_list, fill = TRUE)
prob_dt <- rbindlist(prob_list, fill = TRUE)

if (nrow(perf_dt) == 0) stop("No holdout datasets produced predictions.")
if (nrow(prob_dt) == 0) stop("No probabilities produced.")

fwrite(perf_dt, file.path(out_dir, "S7_LODO_performance_by_gene_set.tsv"), sep = "\t")
fwrite(prob_dt, file.path(out_dir, "S7_LODO_all_probabilities_by_gene_set.tsv"), sep = "\t")

saveRDS(
  list(
    perf_dt = perf_dt,
    prob_dt = prob_dt,
    gene_set_counts = gene_set_counts
  ),
  file.path(out_dir, "objects", "S7_lodo_gene_sets_perf_prob.rds")
)

message("[SAVE] S7 LODO gene-set tables written to: ", out_dir)