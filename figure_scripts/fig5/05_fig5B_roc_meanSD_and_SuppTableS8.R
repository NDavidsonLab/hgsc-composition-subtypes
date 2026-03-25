# Derives ROC curves and AUC from LODO predictions, summarizes performance across folds, and outputs Fig5B and Supplementary Table S8.
source("scripts/fig5/00_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]

obj_in <- readRDS(file.path(out_dir, "objects", "inputs_exprz_dt.rds"))
classes <- obj_in$classes

obj <- readRDS(file.path(out_dir, "objects", "lodo_perf_prob.rds"))
prob_dt <- obj$prob_dt

need_p <- paste0("p_", classes)
miss_p <- setdiff(need_p, names(prob_dt))
if (length(miss_p)) stop("Missing prob columns: ", paste(miss_p, collapse = ", "))

grid_fpr <- seq(0, 1, by = 0.01)

roc_fold_list <- list()
auc_fold_list <- list()

for (alg in unique(prob_dt$algorithm)) {
  for (mod in unique(prob_dt[algorithm == alg]$model)) {

    d0 <- prob_dt[algorithm == alg & model == mod]
    if (nrow(d0) == 0) next

    for (cl in classes) {
      for (ds_hold in unique(d0$dataset_holdout)) {

        d <- d0[dataset_holdout == ds_hold]
        if (nrow(d) == 0) next

        ybin  <- ifelse(d$y_true == cl, 1, 0)
        score <- d[[paste0("p_", cl)]]

        roc <- roc_from_scores(ybin, score)
        if (is.null(roc)) next

        roc[, `:=`(algorithm = alg, model = mod, subtype = cl, dataset_holdout = ds_hold)]
        roc_fold_list[[paste(alg, mod, cl, ds_hold, sep="::")]] <- roc

        auc_fold_list[[paste(alg, mod, cl, ds_hold, sep="::")]] <- data.table(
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
if (nrow(roc_fold_dt) == 0) stop("No per-fold ROC curves computed.")

fwrite(roc_fold_dt, file.path(out_dir, "Fig5B_ROC_points_by_fold.tsv"), sep = "\t")
fwrite(auc_fold_dt, file.path(out_dir, "Fig5B_AUC_by_subtype_by_fold.tsv"), sep = "\t")

# ---- Supp Table S8 (fold values + summary) ----
auc_fold_dt[, n_test := n_pos + n_neg]
auc_fold_dt[, `:=`(
  algorithm = factor(algorithm, levels = c("Multinomial logit", "Random forest")),
  model     = factor(model, levels = c("Composition", "Expression PCs", "Props + Expression PCs")),
  subtype   = factor(subtype, levels = classes)
)]

suppS8_fold <- auc_fold_dt[
  order(algorithm, model, subtype, dataset_holdout),
  .(algorithm, model, subtype, dataset_holdout, AUC, n_test, n_pos, n_neg)
]
fwrite(suppS8_fold, file.path(out_dir, "SuppTable_S8_LODO_AUC_by_fold.tsv"), sep = "\t")

suppS8_sum <- suppS8_fold[
  , .(
    n_folds   = .N,
    mean_AUC  = mean(AUC, na.rm = TRUE),
    sd_AUC    = sd(AUC, na.rm = TRUE),
    min_AUC   = min(AUC, na.rm = TRUE),
    max_AUC   = max(AUC, na.rm = TRUE),
    IQR_AUC   = IQR(AUC, na.rm = TRUE),
    cv_AUC    = sd(AUC, na.rm = TRUE) / mean(AUC, na.rm = TRUE)
  ),
  by = .(algorithm, model, subtype)
][order(algorithm, model, subtype)]
fwrite(suppS8_sum, file.path(out_dir, "SuppTable_S8_LODO_AUC_summary.tsv"), sep = "\t")

# ---- ROC mean ± SD across folds ----
roc_sum_list <- list()
for (alg in unique(roc_fold_dt$algorithm)) {
  for (mod in unique(roc_fold_dt[algorithm == alg]$model)) {
    for (cl in classes) {
      d <- roc_fold_dt[algorithm == alg & model == mod & subtype == cl]
      if (nrow(d) == 0) next
      sum_dt <- summarize_roc_folds_sd(d, grid_fpr)
      sum_dt[, `:=`(algorithm = alg, model = mod, subtype = cl)]
      roc_sum_list[[paste(alg, mod, cl, sep="::")]] <- sum_dt
    }
  }
}
roc_sum_dt <- rbindlist(roc_sum_list, fill = TRUE)

roc_sum_dt[, `:=`(
  subtype = factor(subtype, levels = classes),
  algorithm = factor(algorithm, levels = c("Multinomial logit", "Random forest")),
  model = factor(model, levels = c("Composition", "Expression PCs", "Props + Expression PCs"))
)]

fwrite(roc_sum_dt, file.path(out_dir, "Fig5B_ROC_mean_plusminusSD.tsv"), sep = "\t")

# Plot (kept your palette)
model_colors <- c(
  "Composition" = "#0072B2",
  "Expression PCs" = "#009E73",
  "Props + Expression PCs" = "#D55E00"
)

p <- ggplot(roc_sum_dt, aes(x = FPR, color = model, fill = model)) +
  geom_ribbon(aes(ymin = TPR_lo, ymax = TPR_hi), alpha = 0.20, color = NA) +
  geom_line(aes(y = TPR_mean), linewidth = 1.3, alpha = 0.95) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50", alpha = 0.7) +
  facet_grid(algorithm ~ subtype) +
  coord_equal() +
  scale_x_continuous(breaks = c(0,0.25,0.5,0.75,1), labels = c("0","0.25","0.5","0.75","1"), limits = c(0,1)) +
  scale_y_continuous(breaks = c(0,0.25,0.5,0.75,1), labels = c("0","0.25","0.5","0.75","1"), limits = c(0,1)) +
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

ggsave(file.path(out_dir, "Fig5B_subtype_ROC_curves_LODO_meanSD.pdf"),
       p, width = 13.5, height = 6.8, useDingbats = FALSE)
ggsave(file.path(out_dir, "Fig5B_subtype_ROC_curves_LODO_meanSD.png"),
       p, width = 13.5, height = 6.8, dpi = 600)
ggsave(file.path(out_dir, "Fig5B_subtype_ROC_curves_LODO_meanSD.tiff"),
       p, width = 13.5, height = 6.8, units = "in", dpi = 600, compression = "lzw")

message("[SAVE] Fig5B + SuppTable S8 written to: ", out_dir)
