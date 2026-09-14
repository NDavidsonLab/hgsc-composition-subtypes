#!/usr/bin/env Rscript
# ============================================================
# 06  Supplementary Figure 3: what the epithelial-only build does to
#     classifier confidence
#
# consensusOV was trained on bulk tumours, all of which contain stroma and
# immune cells. A profile built from epithelial cells alone is outside
# that domain, and this figure asks whether the calls it returns should be
# read as subtype assignments at all.
#
# Panels:
#   A  call margin per patient, whole tumour against epithelial only, with
#      the identity line. Points below the line lost confidence when the
#      other cells were removed.
#   B  margin distribution in each build, split by the call made, so a
#      collapse concentrated in one subtype is visible
#
# The call and margin are computed per patient from the probabilities
# averaged over that patient's replicate mixtures, not averaged from the
# per-mixture call and margin the subtype tables also carry. A patient's
# call is the subtype of its mean profile.
#
# Inputs:
#   results/simulation/subtypes_native.csv
#   results/simulation/subtypes_epithelial.csv
#
# Outputs (results/supp_fig):
#   SuppFig3A.png  SuppFig3B.png
#   SuppFig3A_paired_calls.tsv  SuppFig3B_margins.tsv
#
# Usage (from the repo root):
#   Rscript scripts/supp_fig/06_suppfig3_margins.R \
#     [--native results/simulation/subtypes_native.csv] \
#     [--epithelial results/simulation/subtypes_epithelial.csv] \
#     [--out_dir results/supp_fig]
#
# Seed 302 fixes the horizontal jitter in panel B.
# ============================================================

suppressPackageStartupMessages({
  library(tidyr)
  library(patchwork)
  library(grid)
})
.here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
source(file.path(.here, "00_helpers.R"))

native_f <- opt("native", subtypes_path("native"))
epi_f    <- opt("epithelial", subtypes_path("epithelial"))
out_dir  <- opt("out_dir", PATHS$out_dir)

base_theme <- function(base = 38) {
  theme_classic(base_size = base) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text  = element_text(size = base * 1.15, colour = INK,
                                 margin = margin(2, 4, 10, 4)),
      axis.text   = element_text(size = base * 1.05, colour = INK),
      axis.title  = element_blank(),
      axis.line   = element_line(linewidth = 1, colour = "black"),
      axis.ticks  = element_line(linewidth = 1, colour = "black"),
      axis.ticks.length = unit(3, "pt"),
      panel.border = element_rect(fill = NA, colour = "black", linewidth = 1),
      panel.spacing = unit(2.2, "lines"),
      plot.title  = element_text(size = base * 1.2, hjust = 0.5,
                                 face = "plain", colour = INK),
      plot.margin = margin(12, 18, 12, 14)
    )
}

per_patient <- function(path, label) {
  load_subtypes(path, label,
                need = c("id", "cell_type", "subtype", "values_ov", "donor")) %>%
    distinct(id, subtype, .keep_all = TRUE) %>%
    group_by(donor, subtype) %>%
    summarise(prob = mean(values_ov), .groups = "drop")
}

nat <- per_patient(native_f, "native")
epi <- per_patient(epi_f, "epithelial")

call_of <- function(d, tag) {
  d %>% group_by(donor) %>%
    summarise(call = as.character(subtype)[which.max(prob)],
              top = max(prob),
              margin = max(prob) - sort(prob, decreasing = TRUE)[2],
              .groups = "drop") %>%
    rename_with(~ paste0(tag, "_", .x), c("call", "top", "margin"))
}
nc <- call_of(nat, "native")
ec <- call_of(epi, "epi")

paired <- inner_join(nc, ec, by = "donor") %>%
  mutate(switched = native_call != epi_call,
         native_call = factor(native_call, levels = subtype_levels),
         epi_call    = factor(epi_call,    levels = subtype_levels))
message("[PAIR] ", nrow(paired), " patients in both builds; ",
        sum(paired$switched), " change call")

cat("\n=== CALL MARGIN IN EACH BUILD ===\n")
print(summary(paired[, c("native_margin", "epi_margin")]))
cat(sprintf("\n  median whole tumor %.3f, median epithelial only %.3f\n",
            median(paired$native_margin), median(paired$epi_margin)))
w <- suppressWarnings(wilcox.test(paired$epi_margin, paired$native_margin,
                                  paired = TRUE))
cat(sprintf("  paired Wilcoxon on the change in margin, p = %.3g\n\n", w$p.value))
save_tsv(paired, "SuppFig3A_paired_calls", out_dir)

# ------------------------------------------------------------
# A: margin, whole tumour against epithelial only
# ------------------------------------------------------------
pA <- ggplot(paired, aes(native_margin, epi_margin)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey55", linewidth = 1.6) +
  geom_point(aes(fill = epi_call), shape = 21, colour = "black",
             stroke = 0.8, size = 11, alpha = 0.9) +
  scale_fill_subtype() +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_x_continuous(breaks = c(0, .5, 1),
                     labels = label_number(accuracy = 0.01)) +
  scale_y_continuous(breaks = c(0, .5, 1),
                     labels = label_number(accuracy = 0.01)) +
  base_theme() +
  theme(aspect.ratio = 1, legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 40, colour = INK),
        legend.key = element_blank()) +
  guides(fill = guide_legend(override.aes = list(size = 12))) +
  # titles and axis labels are written by hand on the assembled figure
  labs(title = NULL)

# ------------------------------------------------------------
# B: margin by call, in each build
# ------------------------------------------------------------
mg <- bind_rows(
  paired %>% transmute(donor, build = "Whole tumor",
                       call = native_call, margin = native_margin),
  paired %>% transmute(donor, build = "Epithelial cells only",
                       call = epi_call, margin = epi_margin)
) %>%
  mutate(build = factor(build, levels = c("Whole tumor",
                                          "Epithelial cells only")))

med <- mg %>% group_by(build, call) %>%
  summarise(m = median(margin), n = n(), .groups = "drop")

cat("=== MARGIN BY CALL ===\n")
print(as.data.frame(med %>% transmute(build, call, n, median = round(m, 3))),
      row.names = FALSE)
save_tsv(mg, "SuppFig3B_margins", out_dir)

pB <- ggplot(mg, aes(call, margin, fill = call)) +
  geom_point(position = position_jitter(width = 0.16, height = 0, seed = SEED),
             shape = 21, colour = "black", stroke = 0.7,
             size = 8.5, alpha = 0.85) +
  geom_crossbar(data = med, inherit.aes = FALSE,
                aes(x = call, y = m, ymin = m, ymax = m),
                width = 0.55, linewidth = 1.4, colour = "black", fatten = 0) +
  scale_fill_subtype() +
  facet_wrap(~ build, nrow = 1) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0),
                     labels = label_number(accuracy = 0.01)) +
  base_theme() +
  labs(title = NULL)

save_png(pA, "SuppFig3A", 12.0, 10.0, out_dir)
save_png(pB, "SuppFig3B", 18.0,  9.5, out_dir)
