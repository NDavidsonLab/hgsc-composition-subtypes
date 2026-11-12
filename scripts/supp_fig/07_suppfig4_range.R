#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 4: composition of the reconstituted tumors against
# the primary cohorts, and deconvolution recovery
#
# The reconstituted tumors (counted composition) are compared with the
# primary cohorts (inferred composition), and InstaPrism is scored against
# simulated mixtures of known composition.
#
# Panels:
#
#   S4A  proportion per compartment, primary tumors and reconstituted
#        tumors side by side (box plots); the legend is saved separately
#   S4B  ratio of medians, reconstituted over primary (log scale)
#   S4C  deconvolution recovery: fitted slope of inferred on true
#        proportion per compartment, 1 marked, with slope and R2 printed to
#        the right of the panel
#   S4D  inferred against true proportion, one panel per compartment, with
#        the identity line and the fit
#
# S4A, S4B and S4C share their rows (compartments ordered by median in the
# reconstituted tumors) and their panel height, and only S4A carries the
# compartment names, so the three line up side by side. S4B and S4C are
# saved with a fixed panel size.
#
# Outputs, written to [--out_dir] (default results/supp_fig):
#
#   SuppFig4A.png to SuppFig4D.png   PNG at 300 dpi
#   SuppFig4A_legend.png             the S4A legend, for the assembly
#   SuppFig4AB_summary.tsv           per compartment and source: n, 5th
#                                    percentile, median, 95th percentile
#   SuppFig4AB_ratios.tsv            per compartment: both medians, ratio,
#                                    Wilcoxon p and BH p
#   SuppFig4C_recovery_fits.tsv      per compartment: n, slope, intercept,
#                                    R2, Spearman rho
#
# Usage, from the repository root (normally run through 99_run_SuppFigs.R):
#
#   Rscript scripts/supp_fig/07_suppfig4_range.R \
#     [--native results/simulation/subtypes_native.csv] \
#     [--donor_subset results/simulation/subtypes_epithelial.csv] \
#     [--primary data_local/deconvolution/merged/merged_ALL.csv] \
#     [--recovery results/simulation/recovery_titration_all_proportions.tsv] \
#     [--out_dir results/supp_fig]
#
# Inputs: the native and epithelial subtype tables, merged_ALL.csv, and
# the recovery table from 03_deconvolution_recovery.R. Without the
# recovery table S4A and S4B are drawn and S4C and S4D are skipped.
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

native_f     <- opt("native", subtypes_path("native"))
donor_subset <- opt("donor_subset", subtypes_path("epithelial"))
primary_f    <- opt("primary", PATHS$merged_all)
recovery_f   <- opt("recovery", file.path(PATHS$sim_results,
                                          "recovery_titration_all_proportions.tsv"))
out_dir      <- opt("out_dir", PATHS$out_dir)

need_file(primary_f, "the deconvolution pipeline (deconvolution/)")

base_theme <- function(base = 58) {
  theme_classic(base_size = base) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text  = element_text(size = base * 1.1, color = INK,
                                 margin = margin(2, 4, 10, 4)),
      axis.text   = element_text(size = base * 1.0, color = INK),
      axis.title  = element_blank(),
      axis.line   = element_line(linewidth = 1, color = "black"),
      axis.ticks  = element_line(linewidth = 1, color = "black"),
      axis.ticks.length = unit(3, "pt"),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 1),
      panel.spacing = unit(2.2, "lines"),
      plot.title  = element_blank(),
      plot.margin = margin(12, 60, 12, 50)
    )
}

fill_of <- function(x) {
  v <- celltype_colors[[as.character(x)]]
  if (is.null(v) || is.na(v)) "gray60" else v
}

# Panel size a plot would get on a w x h inch canvas: the canvas minus
# everything that is not the panel (axis text, margins, legend).
measure_panel <- function(p, w, h) {
  pdf(NULL); on.exit(dev.off())
  gt <- ggplotGrob(p)
  wn <- grid::unitType(gt$widths) == "null"
  hn <- grid::unitType(gt$heights) == "null"
  c(w = w - sum(grid::convertWidth(gt$widths[!wn], "in", valueOnly = TRUE)),
    h = h - sum(grid::convertHeight(gt$heights[!hn], "in", valueOnly = TRUE)))
}

# Save with the panel fixed at a given size; the canvas is whatever that
# panel plus the plot's own axis text and margins needs.
save_fixed_panel <- function(p, name, panel, out_dir) {
  pdf(NULL)
  gt <- ggplotGrob(p)
  wn <- grid::unitType(gt$widths) == "null"
  hn <- grid::unitType(gt$heights) == "null"
  gt$widths[wn]  <- unit(panel[["w"]], "in")
  gt$heights[hn] <- unit(panel[["h"]], "in")
  W <- sum(grid::convertWidth(gt$widths, "in", valueOnly = TRUE))
  H <- sum(grid::convertHeight(gt$heights, "in", valueOnly = TRUE))
  dev.off()
  f <- file.path(out_dir, paste0(name, ".png"))
  ggsave(f, gt, width = W, height = H, units = "in", dpi = 300,
         limitsize = FALSE)
  message(sprintf("[SAVE] %s  (%.2f x %.2f in, panel %.2f x %.2f in)",
                  f, W, H, panel[["w"]], panel[["h"]]))
}

# y axis off, for the panels that sit to the right of A
no_y <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

# ------------------------------------------------------------
# Counted composition, reconstituted tumors
# ------------------------------------------------------------
d <- load_subtypes(native_f, "native",
                   need = c("id", "cell_type", "cell_type_proportion",
                            "subtype", "values_ov", "donor"))

if (!identical(tolower(donor_subset), "none")) {
  need_file(donor_subset, "the simulation pipeline (simulation/snakemake)")
  keep <- unique(as.character(fread(donor_subset, select = "donor")$donor))
  d <- d %>% filter(donor %in% keep)
}

sc <- d %>% filter(!is.na(ct)) %>%
  distinct(id, cell_type_raw, .keep_all = TRUE) %>%
  group_by(donor, cell_type_raw, ct) %>%
  summarize(proportion = mean(cell_type_proportion), .groups = "drop") %>%
  filter(is.finite(proportion)) %>%
  group_by(donor, ct) %>%
  summarize(proportion = sum(proportion), .groups = "drop") %>%
  mutate(source = "Reconstituted single-cell tumors")

message("[SC] ", length(unique(sc$donor)), " reconstituted tumors")

# ------------------------------------------------------------
# Inferred composition, primary cohorts
# ------------------------------------------------------------
pm <- as.data.frame(fread(primary_f))
bulk <- bind_rows(lapply(names(BULK_COL), function(lab) {
  b <- BULK_COL[[lab]]
  if (!(b %in% names(pm))) { message("[SKIP] ", lab, ": no '", b, "' column"); return(NULL) }
  v <- suppressWarnings(as.numeric(pm[[b]])); v <- v[is.finite(v)]
  data.frame(donor = paste0("bulk", seq_along(v)), ct = lab, proportion = v)
})) %>% mutate(source = "Primary tumors")

message("[BULK] ", length(unique(bulk$donor)), " primary tumors")

CT_ORDER <- sc %>% group_by(ct) %>% summarize(m = median(proportion)) %>%
  arrange(m) %>% pull(ct)

long <- bind_rows(sc, bulk) %>%
  filter(ct %in% CT_ORDER) %>%
  mutate(ct = factor(ct, levels = CT_ORDER),
         source = factor(source, levels = c("Primary tumors",
                                            "Reconstituted single-cell tumors")))

# ------------------------------------------------------------
# Summary and test
# ------------------------------------------------------------
summ <- long %>% group_by(ct, source) %>%
  summarize(n = n(), p05 = quantile(proportion, 0.05),
            med = median(proportion), p95 = quantile(proportion, 0.95),
            .groups = "drop")

wide <- summ %>% select(ct, source, med) %>%
  pivot_wider(names_from = source, values_from = med) %>%
  rename(primary_med = `Primary tumors`,
         sc_med = `Reconstituted single-cell tumors`) %>%
  mutate(ratio = sc_med / primary_med)

tests <- long %>% group_by(ct) %>%
  summarize(p = suppressWarnings(
    wilcox.test(proportion ~ source)$p.value), .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"))

wide <- wide %>% left_join(tests, by = "ct") %>% arrange(desc(ratio))

cat("\n=== COMPOSITION, RECONSTITUTED vs PRIMARY ===\n")
cat("  medians, and the ratio of the two; Wilcoxon rank sum, BH-adjusted\n\n")
print(as.data.frame(wide %>%
        transmute(compartment = ct,
                  primary_med = round(primary_med, 4),
                  sc_med = round(sc_med, 4),
                  ratio = round(ratio, 2),
                  p_adj = signif(p_adj, 3))), row.names = FALSE)
save_tsv(summ, "SuppFig4AB_summary", out_dir)
save_tsv(wide, "SuppFig4AB_ratios",  out_dir)

# ------------------------------------------------------------
# A: distributions, both sources on one axis
# ------------------------------------------------------------
pA <- ggplot(long, aes(proportion, ct, fill = source)) +
  geom_boxplot(outlier.shape = NA, width = 0.62, linewidth = 0.9,
               color = "black", position = position_dodge(width = 0.72),
               alpha = 0.9) +
  scale_fill_manual(values = c("Primary tumors" = "gray80",
                               "Reconstituted single-cell tumors" = "gray35")) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0),
                     breaks = c(0, .25, .5, .75, 1),
                     labels = label_number(accuracy = 0.01)) +
  base_theme() +
  theme(legend.position = "top", legend.title = element_blank(),
        legend.text = element_text(size = 56, color = INK),
        legend.key = element_blank(),
        legend.direction = "vertical",
        axis.text.y = element_text(size = 56, color = INK)) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(x = NULL, y = NULL)

# ------------------------------------------------------------
# B: ratio of medians
# ------------------------------------------------------------
rat <- wide %>% mutate(ct = factor(ct, levels = CT_ORDER))

pB <- ggplot(rat, aes(ratio, ct, fill = ct)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray55",
             linewidth = 1.6) +
  geom_point(shape = 21, color = "black", stroke = 1.0, size = 15) +
  scale_fill_manual(values = celltype_colors, guide = "none") +
  scale_x_log10(breaks = c(0.5, 1, 2, 5, 10, 25),
                labels = label_number(accuracy = 0.01, drop0trailing = TRUE)) +
  base_theme() +
  theme(axis.text.y = element_text(size = 56, color = INK)) +
  labs(x = NULL, y = NULL)

# A is drawn without its legend, so A, B and C stand at the same height.
# The panel keeps the size it had with the legend; only the canvas gets
# shorter. The legend is saved on its own for placing in the assembly.
panel_A <- measure_panel(pA, 15.0, 12.5)
save_fixed_panel(pA + theme(legend.position = "none"), "SuppFig4A",
                 panel_A, out_dir)

local({
  pdf(NULL); on.exit(dev.off())
  gt  <- ggplotGrob(pA)
  # "guide-box-top" in ggplot2 >= 3.5, "guide-box" before it
  leg <- gt$grobs[[which(gt$layout$name %in% c("guide-box-top", "guide-box"))[1]]]
  W <- grid::convertWidth(sum(leg$widths),  "in", valueOnly = TRUE)
  H <- grid::convertHeight(sum(leg$heights), "in", valueOnly = TRUE)
  f <- file.path(out_dir, "SuppFig4A_legend.png")
  ggsave(f, leg, width = W + 0.2, height = H + 0.2, units = "in", dpi = 300,
         limitsize = FALSE, bg = "white")
  message(sprintf("[SAVE] %s", f))
})

# A sets the shared panel height; B keeps its own panel width
panel_B <- measure_panel(pB, 13.0, 11.0)
panel_B[["h"]] <- panel_A[["h"]]
save_fixed_panel(pB + no_y, "SuppFig4B", panel_B, out_dir)

# ------------------------------------------------------------
# C and D: deconvolution recovery, from 03_deconvolution_recovery.R
#
# 03 writes one row per mixture per compartment with the true and the
# inferred proportion, both closed over the compartments the simulation
# and the reference share. The fits are recomputed here so the slope
# and R2 drawn are the ones in the table this script writes.
# ------------------------------------------------------------
if (!file.exists(recovery_f)) {
  message("[SKIP] C and D: ", recovery_f, " not found. It is written by ",
          "scripts/supp_fig/03_deconvolution_recovery.R.")
  quit(save = "no", status = 0)
}

rec_raw <- as.data.frame(fread(recovery_f))
rec_raw$ct <- to_display(rec_raw$cell_type)
unmapped <- unique(as.character(rec_raw$cell_type[is.na(rec_raw$ct)]))
if (length(unmapped))
  message("[RECOVERY] not one of the nine compartments, not drawn: ",
          paste(unmapped, collapse = ", "))
rec_long <- rec_raw %>% filter(!is.na(ct), is.finite(true), is.finite(inferred))
rm(rec_raw)

rec_fits <- rec_long %>% group_by(ct) %>%
  summarize(n = n(),
            slope = coef(lm(inferred ~ true))[2],
            intercept = coef(lm(inferred ~ true))[1],
            r2 = summary(lm(inferred ~ true))$r.squared,
            rho = suppressWarnings(cor(true, inferred, method = "spearman")),
            .groups = "drop")
message("[RECOVERY] ", length(unique(rec_long$sample)), " mixtures across ",
        nrow(rec_fits), " compartments")

rec_fits <- rec_fits %>%
  # same row order as A and B, so the three panels line up side by side
  mutate(ct = factor(ct, levels = intersect(CT_ORDER, ct)),
         lab = sprintf("slope %.2f, R\u00B2 %.3f", slope, r2))
rec_fits$fill <- vapply(as.character(rec_fits$ct), fill_of, character(1))

cat("\n=== DECONVOLUTION RECOVERY AGAINST KNOWN PROPORTIONS ===\n")
print(as.data.frame(rec_fits %>%
        transmute(compartment = ct, n, slope = round(slope, 3),
                  r2 = round(r2, 4), rho = round(rho, 3))), row.names = FALSE)
save_tsv(rec_fits %>% select(-fill, -lab), "SuppFig4C_recovery_fits", out_dir)

# Labels sit outside the panel, to its right, so they never overlap the
# points or the parity line. The panel keeps its size and x range; the
# canvas is widened by exactly the room the labels need (LAB_IN). Raise
# LAB_IN if the longest label is clipped, lower it if there is spare white.
LAB_IN <- 8.5

pC <- ggplot(rec_fits, aes(slope, ct, fill = fill)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray55",
             linewidth = 1.6) +
  geom_point(shape = 21, color = "black", stroke = 1.0, size = 15) +
  geom_text(aes(x = Inf, label = lab), hjust = -0.04,
            size = 18, color = INK) +
  scale_fill_identity() +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.55))) +
  coord_cartesian(clip = "off") +
  base_theme() +
  theme(axis.text.y = element_text(size = 56, color = INK),
        plot.margin = margin(12, LAB_IN * 72, 12, 50)) +
  labs(x = NULL, y = NULL)

rec_long$fill <- vapply(rec_long$ct, fill_of, character(1))
rec_long$ct <- factor(rec_long$ct, levels = levels(rec_fits$ct))

# Every compartment was titrated over 0 to 1, so the panels share fixed
# 0-1 axes with three ticks; free scales gave each panel its own breaks,
# which collided at this size.
lab_01 <- label_number(accuracy = 0.1, drop0trailing = TRUE)
pD <- ggplot(rec_long, aes(true, inferred)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              color = "gray55", linewidth = 1.2) +
  geom_point(aes(fill = fill), shape = 21, color = "black",
             stroke = 0.25, size = 2.6, alpha = 0.5) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = "black",
              linewidth = 1.2) +
  scale_fill_identity() +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1), labels = lab_01) +
  scale_y_continuous(limits = c(0, 1.1), breaks = c(0, 0.5, 1), labels = lab_01) +
  facet_wrap(~ ct, nrow = 3) +
  base_theme(base = 40) +
  theme(aspect.ratio = 1,
        strip.text = element_text(size = 40, color = INK,
                                  margin = margin(2, 4, 10, 4))) +
  labs(x = NULL, y = NULL)

# C keeps the panel width it had with its y labels, and A's panel height
panel_C <- measure_panel(pC, 14.0 + LAB_IN - 60 / 72, 11.0)
panel_C[["h"]] <- panel_A[["h"]]
save_fixed_panel(pC + no_y, "SuppFig4C", panel_C, out_dir)

save_png(pD, "SuppFig4D", 20.0, 20.0, out_dir)