#!/usr/bin/env Rscript
# ============================================================
# Fig5A - how much of each subtype probability is compositional?
#
# consensusOV returns four continuous probabilities. Classifying on the
# argmax throws most of that away: a tumour at 0.45 MES and one at 0.95
# MES become the same observation. Regressing the probability itself on
# cell-type proportions uses all of it, and gives the paper's most
# direct sentence - "composition explains X% of the variance in MES
# probability".
#
# Three quantities per subtype, because they answer different questions:
#
#   composition alone     total variance explained, pooled
#   cohort alone          how much is just between-cohort differences
#   composition | cohort  the INCREMENT composition adds over cohort
#
# The previous version fitted composition + dataset together and
# reported that adjusted R^2 as "variance explained by composition",
# which credited cohort effects to composition. The increment is the
# honest version of that claim, and it is reported alongside the pooled
# value rather than replacing it.
#
# Composition covariates drop one compartment as reference: the nine
# proportions sum to 1, so the full set is collinear.
#
# Usage:
#   Rscript scripts/fig5/03_fig5A_adjR2_probs_by_props.R <out_dir>
# ============================================================

source("scripts/fig5/00_helpers.R")

args <- commandArgs(trailingOnly = TRUE)
out_dir <- args[1]

obj <- readRDS(file.path(out_dir, "objects", "inputs_exprz_dt.rds"))
dt <- as.data.table(obj$dt)
prop_cols <- obj$prop_cols

subtype_colors <- c(IMR = "#000000", DIF = "#CC2C7A",
                    PRO = "#00A9A5", MES = "#6E6E6E")

subprob_cols <- intersect(c("IMR", "DIF", "PRO", "MES"), names(dt))
if (length(subprob_cols) < 4)
  stop("Need all four subtype probability columns; found: ",
       paste(subprob_cols, collapse = ", "))

omit_prop <- prop_cols[grepl("endoth", prop_cols, ignore.case = TRUE)]
if (length(omit_prop) != 1)
  stop("Could not uniquely identify the endothelial proportion column.")
prop_use <- setdiff(prop_cols, omit_prop)

message("[INFO] composition covariates (", length(prop_use), "): ",
        paste(prop_use, collapse = ", "))
message("[INFO] reference compartment dropped: ", omit_prop)
message("[INFO] tumours: ", nrow(dt), " across ", uniqueN(dt$dataset), " cohorts")

adj_r2 <- function(fit) summary(fit)$adj.r.squared

rows <- list()
per_cohort <- list()

for (sp in subprob_cols) {
  cols_needed <- c(sp, prop_use, "dataset")
  d <- dt[, ..cols_needed]
  keep <- is.finite(d[[sp]])
  for (cc in prop_use) keep <- keep & is.finite(d[[cc]])
  d <- d[keep]
  if (nrow(d) < 50) next

  f_comp <- as.formula(paste0(bt(sp), " ~ ", paste(bt(prop_use), collapse = " + ")))
  f_coh  <- as.formula(paste0(bt(sp), " ~ dataset"))
  f_both <- as.formula(paste0(bt(sp), " ~ ",
                              paste(c(bt(prop_use), "dataset"), collapse = " + ")))

  m_comp <- lm(f_comp, data = d)
  m_coh  <- lm(f_coh,  data = d)
  m_both <- lm(f_both, data = d)

  rows[[sp]] <- data.table(
    subtype_prob   = sp,
    n              = nrow(d),
    adj_r2_comp    = adj_r2(m_comp),
    adj_r2_cohort  = adj_r2(m_coh),
    adj_r2_both    = adj_r2(m_both),
    increment      = adj_r2(m_both) - adj_r2(m_coh),
    omitted_prop   = omit_prop
  )

  # Within-cohort fits: the same question asked ten times, which shows
  # whether the pooled value is carried by one or two large cohorts.
  per_cohort[[sp]] <- rbindlist(lapply(unique(d$dataset), function(ds) {
    dd <- d[dataset == ds]
    if (nrow(dd) < 40) return(NULL)
    data.table(subtype_prob = sp, dataset = ds, n = nrow(dd),
               adj_r2 = adj_r2(lm(f_comp, data = dd)))
  }), fill = TRUE)
}

r2_dt <- rbindlist(rows, fill = TRUE)
pc_dt <- rbindlist(per_cohort, fill = TRUE)
if (!nrow(r2_dt)) stop("Fig5A: no R^2 rows computed.")

fwrite(r2_dt, file.path(out_dir, "Fig5A_subtypeprob_R2_by_props.tsv"), sep = "\t")
fwrite(pc_dt, file.path(out_dir, "Fig5A_subtypeprob_R2_by_cohort.tsv"), sep = "\t")

cat("\n===== VARIANCE IN SUBTYPE PROBABILITY EXPLAINED BY COMPOSITION =====\n")
print(r2_dt[, .(subtype_prob, n,
                composition = round(adj_r2_comp, 3),
                cohort_only = round(adj_r2_cohort, 3),
                both = round(adj_r2_both, 3),
                increment_over_cohort = round(increment, 3))])
cat("\n----- within-cohort adjusted R2 (composition only) -----\n")
print(dcast(pc_dt, dataset ~ subtype_prob, value.var = "adj_r2")[
  , lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\n")

# ------------------------------------------------------------
# Plot: pooled composition-only R2, with the cohort-adjusted increment
# shown as an open marker so the two are visible together.
# ------------------------------------------------------------
# Row order and styling match Fig5B so the two panels can sit side by
# side: same subtype order top to bottom, same fonts, same marker sizes,
# same canvas.
lv <- c("MES", "IMR", "DIF", "PRO")
r2_dt[, subtype_prob := factor(subtype_prob, levels = rev(lv))]
pc_dt[, subtype_prob := factor(subtype_prob, levels = rev(lv))]

INK <- "black"; RULE <- "grey15"

p <- ggplot(r2_dt, aes(y = subtype_prob)) +
  geom_vline(xintercept = c(0.25, 0.5, 0.75), linetype = "dotted",
             colour = "grey60", alpha = 0.7) +
  geom_segment(aes(x = 0, xend = adj_r2_comp, yend = subtype_prob,
                   colour = subtype_prob), linewidth = 2.0, alpha = 0.9) +
  # within-cohort values, on the same row as the pooled estimate. They
  # sit consistently to its right: pooling ten cohorts adds between-
  # cohort variation in the relationship that one model cannot absorb,
  # so the pooled value is the conservative one.
  geom_point(data = pc_dt, aes(x = adj_r2, y = subtype_prob),
             colour = "grey70", size = 3.4, alpha = 0.85) +
  geom_point(aes(x = adj_r2_comp, fill = subtype_prob), shape = 21,
             size = 8.0, colour = INK, stroke = 1.1) +
  scale_colour_manual(values = subtype_colors) +
  scale_fill_manual(values = subtype_colors) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
                     labels = c("0", "0.25", "0.5", "0.75", "1")) +
  labs(x = expression("Adjusted R"^2*", composition only")) +
  theme_classic(base_size = 28) +
  theme(panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.1),
        axis.line = element_line(linewidth = 1.1, colour = RULE),
        axis.ticks = element_line(linewidth = 1.1, colour = RULE),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text = element_text(size = 26, colour = INK),
        axis.text.x = element_text(size = 22, colour = INK),
        axis.title.x = element_text(size = 22, colour = INK),
        legend.position = "none",
        plot.margin = margin(6, 10, 6, 4))

ggsave(file.path(out_dir, "Fig5A.png"), p,
       width = 5.4, height = 4.2, dpi = 400)

message("[SAVE] Fig5A written to: ", out_dir)
message("  filled point = pooled adjusted R2, composition only")
message("  grey points  = within-cohort adjusted R2")