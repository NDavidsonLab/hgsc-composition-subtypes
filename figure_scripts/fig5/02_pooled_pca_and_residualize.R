# Runs pooled PCA, residualizes PC1/PC2 against composition and dataset, and computes subtype-associated variance (partial eta^2) for adjusted and unadjusted PCs.
source("scripts/fig5/00_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]

obj <- readRDS(file.path(out_dir, "objects", "inputs_exprz_dt.rds"))
dt <- obj$dt
expr_z <- obj$expr_z
prop_cols <- obj$prop_cols
classes <- obj$classes
n_expr_pcs <- obj$n_expr_pcs

# pooled PCA (for residualization + density + supp scatters)
X_all <- t(expr_z)
X_all[!is.finite(X_all)] <- 0
sample_keys_all <- rownames(X_all)

set.seed(1L)
pca_all <- irlba::prcomp_irlba(X_all, n = max(2, n_expr_pcs), center = FALSE, scale. = FALSE)

pc_all <- as.data.table(pca_all$x[, 1:2, drop = FALSE])
setnames(pc_all, c("PC1", "PC2"))
pc_all[, sample_key := sample_keys_all]

dt_pc <- merge(dt, pc_all, by = "sample_key", all.x = FALSE)

dt_pc[, PC1_resid := residualize(dt_pc, "PC1", prop_cols, add_dataset = TRUE)]
dt_pc[, PC2_resid := residualize(dt_pc, "PC2", prop_cols, add_dataset = TRUE)]

# partial eta^2 for subtype on residual PCs (and unadjusted PCs)
d_eta <- dt_pc[is.finite(PC1_resid) & is.finite(PC2_resid) & !is.na(subtype_simple)]
d_eta[, subtype_simple := factor(subtype_simple, levels = classes)]

op <- options(contrasts = c("contr.sum", "contr.poly"))
fit_pc1 <- lm(PC1_resid ~ subtype_simple, data = as.data.frame(d_eta))
fit_pc2 <- lm(PC2_resid ~ subtype_simple, data = as.data.frame(d_eta))
eta_pc1 <- partial_eta2_term(fit_pc1, "subtype_simple")
eta_pc2 <- partial_eta2_term(fit_pc2, "subtype_simple")

d_eta_unadj <- dt_pc[is.finite(PC1) & is.finite(PC2) & !is.na(subtype_simple)]
d_eta_unadj[, subtype_simple := factor(subtype_simple, levels = classes)]
fit_pc1_unadj <- lm(PC1 ~ subtype_simple, data = as.data.frame(d_eta_unadj))
fit_pc2_unadj <- lm(PC2 ~ subtype_simple, data = as.data.frame(d_eta_unadj))
eta_pc1_unadj <- partial_eta2_term(fit_pc1_unadj, "subtype_simple")
eta_pc2_unadj <- partial_eta2_term(fit_pc2_unadj, "subtype_simple")
options(op$contrasts)

eta_out <- rbindlist(list(
  data.table(PC = "PC1_resid", term = "subtype_simple", partial_eta2 = eta_pc1$partial_eta2,
             ss_term = eta_pc1$ss_term, ss_error = eta_pc1$ss_error,
             df_term = eta_pc1$df_term, df_error = eta_pc1$df_error),
  data.table(PC = "PC2_resid", term = "subtype_simple", partial_eta2 = eta_pc2$partial_eta2,
             ss_term = eta_pc2$ss_term, ss_error = eta_pc2$ss_error,
             df_term = eta_pc2$df_term, df_error = eta_pc2$df_error),
  data.table(PC = "PC1_unadjusted", term = "subtype_simple", partial_eta2 = eta_pc1_unadj$partial_eta2,
             ss_term = eta_pc1_unadj$ss_term, ss_error = eta_pc1_unadj$ss_error,
             df_term = eta_pc1_unadj$df_term, df_error = eta_pc1_unadj$df_error),
  data.table(PC = "PC2_unadjusted", term = "subtype_simple", partial_eta2 = eta_pc2_unadj$partial_eta2,
             ss_term = eta_pc2_unadj$ss_term, ss_error = eta_pc2_unadj$ss_error,
             df_term = eta_pc2_unadj$df_term, df_error = eta_pc2_unadj$df_error)
))
fwrite(eta_out, file.path(out_dir, "PC_subtype_partial_eta2.tsv"), sep = "\t")

saveRDS(list(dt_pc = dt_pc, pca_all = pca_all),
        file.path(out_dir, "objects", "pooled_pca_dtpc.rds"))

fwrite(dt_pc[, .(sample_key, dataset, subtype_simple, PC1, PC2, PC1_resid, PC2_resid)],
       file.path(out_dir, "objects", "dt_pc_scores.tsv"), sep = "\t")

message("[SAVE] pooled PCA + dt_pc: ", file.path(out_dir, "objects", "pooled_pca_dtpc.rds"))
