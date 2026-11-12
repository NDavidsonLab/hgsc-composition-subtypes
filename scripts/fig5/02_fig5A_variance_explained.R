#!/usr/bin/env Rscript
# ============================================================
# Figure 5A: variance in each subtype probability explained by composition
#
# Each of the four consensusOV probabilities is regressed on the inferred
# compartment proportions across the primary tumors, using the
# probability itself rather than the argmax call.
#
# Three fits per subtype:
#
#   composition alone     probability ~ proportions
#   cohort alone          probability ~ dataset
#   composition + cohort  probability ~ proportions + dataset
#
# The increment (composition + cohort minus cohort alone) is what
# composition adds beyond between-cohort differences. The same
# composition-only model is also fitted within each cohort of at least 40
# tumors.
#
# The nine proportions sum to 1, so one compartment (endothelial cell) is
# left out as the reference.
#
# Panel:
#
#   Fig5A  pooled adjusted R2 of the composition-only model per subtype
#          (bar and filled point), with each cohort's own value (gray
#          points) on the same row
#
# Outputs, written to <out_dir>:
#
#   Fig5A.png                             the panel, PNG at 300 dpi
#   Fig5A_subtypeprob_R2_by_props.tsv     per subtype: n and adjusted R2
#                                         for each of the three fits, and
#                                         the increment
#   Fig5A_subtypeprob_R2_by_cohort.tsv    per subtype and cohort: n and
#                                         adjusted R2, composition only
#
# Usage, from the repository root (normally run through 99_run_Fig5.R):
#
#   Rscript scripts/fig5/02_fig5A_variance_explained.R <out_dir>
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
if (length(args) < 1) stop("Usage: Rscript 02_fig5A_variance_explained.R <out_dir>")
out_dir <- args[1]

in_rds <- file.path(out_dir, "objects", "inputs_exprz_dt.rds")
if (!file.exists(in_rds)) stop("Not found: ", in_rds, "  (run 01_build_inputs.R first)")
obj <- readRDS(in_rds)
dt <- as.data.table(obj$dt)
prop_cols <- obj$prop_cols

# Same palette as scripts/plot_helpers.R
subtype_colors <- c(IMR = "#000000", DIF = "#CC2C7A",
                    PRO = "#00A9A5", MES = "#6E6E6E")

subprob_cols <- intersect(c("IMR", "DIF", "PRO", "MES"), names(dt))
if (length(subprob_cols) < 4)
  stop("Need all four subtype probability columns; found: ",
       paste(subprob_cols, collapse = ", "))

# Reference compartment: endothelial cell
omit_prop <- prop_cols[grepl("endoth", prop_cols, ignore.case = TRUE)]
if (length(omit_prop) != 1)
  stop("Could not uniquely identify the endothelial proportion column.")
prop_use <- setdiff(prop_cols, omit_prop)

message("[INFO] composition covariates (", length(prop_use), "): ",
        paste(prop_use, collapse = ", "))
message("[INFO] reference compartment: ", omit_prop)
message("[INFO] tumors: ", nrow(dt), " across ", uniqueN(dt$dataset), " cohorts")

adj_r2 <- function(fit) summary(fit)$adj.r.squared

# ------------------------------------------------------------
# 2. Fits per subtype, pooled and within cohort
# ------------------------------------------------------------
rows <- list()
per_cohort <- list()

for (sp in subprob_cols) {
  # complete cases for this subtype and the covariates
  d <- dt[, c(sp, prop_use, "dataset"), with = FALSE]
  keep <- is.finite(d[[sp]])
  for (cc in prop_use) keep <- keep & is.finite(d[[cc]])
  d <- d[keep]
  if (nrow(d) < 50) next

  f_comp <- as.formula(paste0(bt(sp), " ~ ", paste(bt(prop_use), collapse = " + ")))
  f_coh  <- as.formula(paste0(bt(sp), " ~ dataset"))
  f_both <- as.formula(paste0(bt(sp), " ~ ",
                              paste(c(bt(prop_use), "dataset"), collapse = " + ")))

  r2_comp <- adj_r2(lm(f_comp, data = d))
  r2_coh  <- adj_r2(lm(f_coh,  data = d))
  r2_both <- adj_r2(lm(f_both, data = d))

  rows[[sp]] <- data.table(
    subtype_prob  = sp,
    n             = nrow(d),
    adj_r2_comp   = r2_comp,
    adj_r2_cohort = r2_coh,
    adj_r2_both   = r2_both,
    increment     = r2_both - r2_coh,
    omitted_prop  = omit_prop
  )

  # the composition-only model within each cohort of at least 40 tumors
  per_cohort[[sp]] <- rbindlist(lapply(unique(d$dataset), function(ds) {
    dd <- d[dataset == ds]
    if (nrow(dd) < 40) return(NULL)
    data.table(subtype_prob = sp, dataset = ds, n = nrow(dd),
               adj_r2 = adj_r2(lm(f_comp, data = dd)))
  }), fill = TRUE)
}

r2_dt <- rbindlist(rows, fill = TRUE)
pc_dt <- rbindlist(per_cohort, fill = TRUE)
if (!nrow(r2_dt)) stop("No subtype had enough complete tumors to fit.")

fwrite(r2_dt, file.path(out_dir, "Fig5A_subtypeprob_R2_by_props.tsv"), sep = "\t")
fwrite(pc_dt, file.path(out_dir, "Fig5A_subtypeprob_R2_by_cohort.tsv"), sep = "\t")

cat("\n=== Adjusted R2 of subtype probability ===\n")
print(r2_dt[, .(subtype_prob, n,
                composition = round(adj_r2_comp, 3),
                cohort_only = round(adj_r2_cohort, 3),
                both        = round(adj_r2_both, 3),
                increment   = round(increment, 3))])
cat("\n=== Within-cohort adjusted R2, composition only ===\n")
print(dcast(pc_dt, dataset ~ subtype_prob, value.var = "adj_r2")[
  , lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
cat("\n")

# ============================================================
# Panel A
#
# Rows run MES, IMR, DIF, PRO from the top, the order of Fig. 5B, so the
# two panels line up side by side.
# ============================================================
lv <- c("MES", "IMR", "DIF", "PRO")
r2_dt[, subtype_prob := factor(subtype_prob, levels = rev(lv))]
pc_dt[, subtype_prob := factor(subtype_prob, levels = rev(lv))]

INK <- "black"; RULE <- "gray15"

p <- ggplot(r2_dt, aes(y = subtype_prob)) +
  geom_vline(xintercept = c(0.25, 0.5, 0.75), linetype = "dotted",
             color = "gray60", alpha = 0.7) +
  # bar from zero to the pooled value
  geom_segment(aes(x = 0, xend = adj_r2_comp, yend = subtype_prob,
                   color = subtype_prob), linewidth = 2.0, alpha = 0.9) +
  # each cohort's own value
  geom_point(data = pc_dt, aes(x = adj_r2, y = subtype_prob),
             color = "gray70", size = 3.4, alpha = 0.85) +
  # pooled value
  geom_point(aes(x = adj_r2_comp, fill = subtype_prob), shape = 21,
             size = 8.0, color = INK, stroke = 1.1) +
  scale_color_manual(values = subtype_colors) +
  scale_fill_manual(values = subtype_colors) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1),
                     labels = c("0", "0.25", "0.5", "0.75", "1")) +
  labs(x = expression("Adjusted R"^2*", composition only")) +
  theme_classic(base_size = 28) +
  theme(panel.border = element_rect(fill = NA, color = RULE, linewidth = 1.1),
        axis.line    = element_line(linewidth = 1.1, color = RULE),
        axis.ticks   = element_line(linewidth = 1.1, color = RULE),
        axis.ticks.y = element_blank(),
        axis.title.y = element_blank(),
        axis.text    = element_text(size = 26, color = INK),
        axis.text.x  = element_text(size = 22, color = INK),
        axis.title.x = element_text(size = 22, color = INK),
        legend.position = "none",
        plot.margin = margin(6, 10, 6, 4))

ggsave(file.path(out_dir, "Fig5A.png"), p, width = 5.4, height = 4.2, dpi = 300)
message("[SAVE] ", file.path(out_dir, "Fig5A.png"))
