# Aggregates LODO predictions across gene sets to compute ROC curves and AUC, summarizes performance across datasets, and outputs Supplementary Fig S7 and tables.
source("scripts/fig5/00_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]

obj_in <- readRDS(file.path(out_dir, "objects", "inputs_exprz_dt.rds"))
classes <- obj_in$classes

obj <- readRDS(file.path(out_dir, "objects", "S7_lodo_gene_sets_perf_prob.rds"))
prob_dt <- obj$prob_dt

need_p <- paste0("p_", classes)
miss_p <- setdiff(need_p, names(prob_dt))
if (length(miss_p)) stop("Missing prob columns: ", paste(miss_p, collapse = ", "))

grid_fpr <- seq(0, 1, by = 0.01)

roc_fold_list <- list()
auc_fold_list <- list()

for (alg in unique(prob_dt$algorithm)) {
  for (gset in unique(prob_dt[algorithm == alg]$gene_set)) {

    d0 <- prob_dt[algorithm == alg & gene_set == gset]
    if (nrow(d0) == 0) next

    for (cl in classes) {
      for (ds_hold in unique(d0$dataset_holdout)) {

        d <- d0[dataset_holdout == ds_hold]
        if (nrow(d) == 0) next

        ybin  <- ifelse(d$y_true == cl, 1, 0)
        score <- d[[paste0("p_", cl)]]

        roc <- roc_from_scores(ybin, score)
        if (is.null(roc)) next

        roc[, `:=`(
          algorithm = alg,
          gene_set = gset,
          subtype = cl,
          dataset_holdout = ds_hold
        )]
        roc_fold_list[[paste(alg, gset, cl, ds_hold, sep = "::")]] <- roc

        auc_fold_list[[paste(alg, gset, cl, ds_hold, sep = "::")]] <- data.table(
          algorithm = alg,
          gene_set = gset,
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

if (nrow(roc_fold_dt) == 0) stop("No per-fold ROC curves computed.")

fwrite(roc_fold_dt, file.path(out_dir, "S7_ROC_points_by_fold.tsv"), sep = "\t")
fwrite(auc_fold_dt, file.path(out_dir, "S7_AUC_by_subtype_by_fold.tsv"), sep = "\t")

# ----------------------------
# Fold table + summary table
# ----------------------------
auc_fold_dt[, n_test := n_pos + n_neg]
auc_fold_dt[, `:=`(
  algorithm = factor(algorithm, levels = c("Multinomial logit", "Random forest")),
  gene_set  = factor(gene_set, levels = c("All genes", "Marker genes", "Non-marker genes")),
  subtype   = factor(subtype, levels = classes)
)]

suppS7_fold <- auc_fold_dt[
  order(algorithm, gene_set, subtype, dataset_holdout),
  .(algorithm, gene_set, subtype, dataset_holdout, AUC, n_test, n_pos, n_neg)
]
fwrite(suppS7_fold, file.path(out_dir, "SuppTable_S7_LODO_AUC_by_fold_gene_sets.tsv"), sep = "\t")

suppS7_sum <- suppS7_fold[
  , .(
    n_folds   = .N,
    mean_AUC  = mean(AUC, na.rm = TRUE),
    sd_AUC    = sd(AUC, na.rm = TRUE),
    min_AUC   = min(AUC, na.rm = TRUE),
    max_AUC   = max(AUC, na.rm = TRUE),
    IQR_AUC   = IQR(AUC, na.rm = TRUE),
    cv_AUC    = sd(AUC, na.rm = TRUE) / mean(AUC, na.rm = TRUE)
  ),
  by = .(algorithm, gene_set, subtype)
][order(algorithm, gene_set, subtype)]
fwrite(suppS7_sum, file.path(out_dir, "SuppTable_S7_LODO_AUC_summary_gene_sets.tsv"), sep = "\t")

# ----------------------------
# ROC mean ± SD across folds
# ----------------------------
roc_sum_list <- list()
for (alg in unique(roc_fold_dt$algorithm)) {
  for (gset in unique(roc_fold_dt[algorithm == alg]$gene_set)) {
    for (cl in classes) {
      d <- roc_fold_dt[algorithm == alg & gene_set == gset & subtype == cl]
      if (nrow(d) == 0) next
      sum_dt <- summarize_roc_folds_sd(d, grid_fpr)
      sum_dt[, `:=`(
        algorithm = alg,
        gene_set = gset,
        subtype = cl
      )]
      roc_sum_list[[paste(alg, gset, cl, sep = "::")]] <- sum_dt
    }
  }
}
roc_sum_dt <- rbindlist(roc_sum_list, fill = TRUE)

roc_sum_dt[, `:=`(
  subtype   = factor(subtype, levels = classes),
  algorithm = factor(algorithm, levels = c("Multinomial logit", "Random forest")),
  gene_set  = factor(gene_set, levels = c("All genes", "Marker genes", "Non-marker genes"))
)]

fwrite(roc_sum_dt, file.path(out_dir, "S7_ROC_mean_plusminusSD.tsv"), sep = "\t")

gene_set_colors <- c(
  "All genes" = "#0072B2",
  "Marker genes" = "#009E73",
  "Non-marker genes" = "#D55E00"
)

p <- ggplot(roc_sum_dt, aes(x = FPR, color = gene_set, fill = gene_set)) +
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
  scale_color_manual(values = gene_set_colors) +
  scale_fill_manual(values = gene_set_colors) +
  theme_classic() +
  theme(
    axis.title = element_text(size = 22),
    axis.text  = element_text(size = 20),
    strip.text = element_text(size = 20),
    legend.title = element_blank(),
    legend.text = element_text(size = 18),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1)
  ) +
  labs(x = "False positive rate", y = "True positive rate")

ggsave(
  file.path(out_dir, "SuppFig_S7_subtype_ROC_curves_gene_sets_LODO_meanSD.pdf"),
  p, width = 13.5, height = 8.0, useDingbats = FALSE
)
ggsave(
  file.path(out_dir, "SuppFig_S7_subtype_ROC_curves_gene_sets_LODO_meanSD.png"),
  p, width = 13.5, height = 8.0, dpi = 600
)
ggsave(
  file.path(out_dir, "SuppFig_S7_subtype_ROC_curves_gene_sets_LODO_meanSD.tiff"),
  p, width = 13.5, height = 8.0, units = "in", dpi = 600, compression = "lzw"
)

message("[SAVE] Supp Fig S7 + tables written to: ", out_dir)