# Fits linear models of subtype probabilities on cell type composition (with dataset covariate) to quantify variance explained (adjusted R²).
source("scripts/fig5/00_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]

obj <- readRDS(file.path(out_dir, "objects", "inputs_exprz_dt.rds"))
dt <- obj$dt
prop_cols <- obj$prop_cols

subtype_colors <- c(
  IMR = "#000000",  # black
  DIF = "#CC2C7A",  # magenta
  PRO = "#00A9A5",  # turquoise
  MES = "#6E6E6E"   # medium gray
)

subprob_cols <- intersect(c("IMR","DIF","PRO","MES"), names(dt))
if (length(subprob_cols) < 4) {
  message("[WARN] subtype prob cols found: ", paste(subprob_cols, collapse = ", "))
}

# ------------------------------------------------------------
# Use a non-redundant set of proportion covariates
# Drop one cell type because proportions sum to 1
# ------------------------------------------------------------
if (length(prop_cols) < 2) {
  stop("Need at least 2 proportion columns to fit composition models.")
}

# choose endothelial as reference cell type
omit_prop <- prop_cols[grepl("endoth", prop_cols, ignore.case = TRUE)]

if (length(omit_prop) != 1) {
  stop("Could not uniquely identify endothelial proportion column in prop_cols.")
}

prop_use <- setdiff(prop_cols, omit_prop)

message("[INFO] Using non-redundant composition covariates.")
message("[INFO] Omitted reference proportion: ", omit_prop)
message("[INFO] Included proportion covariates: ", paste(prop_use, collapse = ", "))

r2_rows <- list()

for (sp in subprob_cols) {
  cols_needed <- c(sp, prop_use, "dataset")
  d <- dt[, ..cols_needed]

  keep <- is.finite(d[[sp]])
  for (cc in prop_use) keep <- keep & is.finite(d[[cc]])
  d <- d[keep]

  if (nrow(d) < 50) next

  fml <- as.formula(
    paste0(bt(sp), " ~ ", paste(c(bt(prop_use), "dataset"), collapse = " + "))
  )

  fit <- lm(fml, data = d)

  r2_rows[[sp]] <- data.table(
    subtype_prob = sp,
    adj_r2 = summary(fit)$adj.r.squared,
    r2 = summary(fit)$r.squared,
    n = nrow(d),
    omitted_prop = omit_prop
  )
}

r2_dt <- rbindlist(r2_rows, fill = TRUE)
if (nrow(r2_dt) == 0) stop("Fig5A: no R^2 rows computed.")

fwrite(r2_dt, file.path(out_dir, "Fig5A_subtypeprob_R2_by_props.tsv"), sep = "\t")

r2_dt[, subtype_prob := factor(subtype_prob, levels = c("MES","PRO","DIF","IMR"))]

p <- ggplot(r2_dt, aes(y = subtype_prob, x = adj_r2, color = subtype_prob)) +
  geom_vline(xintercept = c(0.25, 0.5, 0.75), linetype = "dotted", alpha = 0.5) +
  geom_segment(aes(x = 0, xend = adj_r2, yend = subtype_prob), linewidth = 1.6, alpha = 0.85) +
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
    axis.text.x = element_text(size = 22),
    axis.text.y = element_text(size = 24),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    legend.position = "none"
  ) +
  labs(x = "Adjusted R² (variance explained by cell-type composition)")

ggsave(
  file.path(out_dir, "Fig5A_R2_subtypeprob_by_composition.pdf"),
  p, width = 3.6, height = 4.1, useDingbats = FALSE
)
ggsave(
  file.path(out_dir, "Fig5A_R2_subtypeprob_by_composition.png"),
  p, width = 3.6, height = 4.1, dpi = 600
)

message("[SAVE] Fig5A written to: ", out_dir)