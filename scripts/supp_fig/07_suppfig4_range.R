#!/usr/bin/env Rscript
# ============================================================
# 07  Supplementary Figure 4: the compositional difference between the
#     reconstituted tumours and the primary cohorts is a property of the
#     tissue, not of the measurement
#
# The reconstituted tumours are far less epithelial and far more immune
# than the bulk cohorts. Deconvolution is not the reason: run against
# known proportions it recovers these compartments with slopes near one.
#
# The two datasets are biased in opposite directions for known reasons.
# Tissue dissociation depletes epithelium, and the bulk cohorts were
# assembled under tumour-content criteria, TCGA requiring 70% tumour
# nuclei by pathology review. Neither is a random sample of HGSC
# composition, so the figure reports both rather than treating either as
# truth.
#
# Panels:
#   A  counted proportion per compartment in the reconstituted tumours
#      against the inferred proportion in the primary cohorts
#   B  the same comparison as a ratio of medians
#   C  deconvolution recovery against known proportions: fitted slope per
#      compartment, with 1.0 marked
#   D  the recovery scatter itself, one panel per compartment
#
# Recovery (C, D) is read from 03_deconvolution_recovery.R, run on
# titration_all by default. The titration is the right design for this
# claim: it steps every compartment across its whole range, including the
# immune-rich, epithelium-poor region the reconstituted tumours occupy,
# which the empirical design, centred on primary compositions, does not
# reach.
#
# Inputs:
#   results/simulation/subtypes_native.csv
#   results/simulation/subtypes_epithelial.csv          patient set
#   data_local/deconvolution/merged/merged_ALL.csv      primary cohorts
#   results/simulation/recovery_titration_all_proportions.tsv   from 03
#
# Outputs (results/supp_fig):
#   SuppFig4A.png  SuppFig4B.png  SuppFig4C.png  SuppFig4D.png
#   SuppFig4AB_summary.tsv  SuppFig4AB_ratios.tsv
#   SuppFig4C_recovery_fits.tsv
#
# Usage (from the repo root):
#   Rscript scripts/supp_fig/07_suppfig4_range.R \
#     [--native results/simulation/subtypes_native.csv] \
#     [--donor_subset results/simulation/subtypes_epithelial.csv] \
#     [--primary data_local/deconvolution/merged/merged_ALL.csv] \
#     [--recovery results/simulation/recovery_titration_all_proportions.tsv] \
#     [--out_dir results/supp_fig]
#
# If the recovery table is absent, A and B are drawn and C and D are
# skipped with a message naming the step that builds it.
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
      strip.text  = element_text(size = base * 1.1, colour = INK,
                                 margin = margin(2, 4, 10, 4)),
      axis.text   = element_text(size = base * 1.0, colour = INK),
      axis.title  = element_blank(),
      axis.line   = element_line(linewidth = 1, colour = "black"),
      axis.ticks  = element_line(linewidth = 1, colour = "black"),
      axis.ticks.length = unit(3, "pt"),
      panel.border = element_rect(fill = NA, colour = "black", linewidth = 1),
      panel.spacing = unit(2.2, "lines"),
      plot.title  = element_blank(),
      plot.margin = margin(12, 60, 12, 50)
    )
}

fill_of <- function(x) {
  v <- celltype_colors[[as.character(x)]]
  if (is.null(v) || is.na(v)) "grey60" else v
}

# ------------------------------------------------------------
# Counted composition, reconstituted tumours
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
  summarise(proportion = mean(cell_type_proportion), .groups = "drop") %>%
  filter(is.finite(proportion)) %>%
  group_by(donor, ct) %>%
  summarise(proportion = sum(proportion), .groups = "drop") %>%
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

CT_ORDER <- sc %>% group_by(ct) %>% summarise(m = median(proportion)) %>%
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
  summarise(n = n(), p05 = quantile(proportion, 0.05),
            med = median(proportion), p95 = quantile(proportion, 0.95),
            .groups = "drop")

wide <- summ %>% select(ct, source, med) %>%
  pivot_wider(names_from = source, values_from = med) %>%
  rename(primary_med = `Primary tumors`,
         sc_med = `Reconstituted single-cell tumors`) %>%
  mutate(ratio = sc_med / primary_med)

tests <- long %>% group_by(ct) %>%
  summarise(p = suppressWarnings(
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
               colour = "black", position = position_dodge(width = 0.72),
               alpha = 0.9) +
  scale_fill_manual(values = c("Primary tumors" = "grey80",
                               "Reconstituted single-cell tumors" = "grey35")) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0),
                     breaks = c(0, .25, .5, .75, 1),
                     labels = label_number(accuracy = 0.01)) +
  base_theme() +
  theme(legend.position = "top", legend.title = element_blank(),
        legend.text = element_text(size = 56, colour = INK),
        legend.key = element_blank(),
        legend.direction = "vertical",
        axis.text.y = element_text(size = 56, colour = INK)) +
  guides(fill = guide_legend(ncol = 1)) +
  labs(x = NULL, y = NULL)

# ------------------------------------------------------------
# B: ratio of medians
# ------------------------------------------------------------
rat <- wide %>% mutate(ct = factor(ct, levels = CT_ORDER))

pB <- ggplot(rat, aes(ratio, ct, fill = ct)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55",
             linewidth = 1.6) +
  geom_point(shape = 21, colour = "black", stroke = 1.0, size = 15) +
  scale_fill_manual(values = celltype_colors, guide = "none") +
  scale_x_log10(breaks = c(0.5, 1, 2, 5, 10, 25),
                labels = label_number(accuracy = 0.01, drop0trailing = TRUE)) +
  base_theme() +
  theme(axis.text.y = element_text(size = 56, colour = INK)) +
  labs(x = NULL, y = NULL)

save_png(pA, "SuppFig4A", 15.0, 12.5, out_dir)
save_png(pB, "SuppFig4B", 13.0, 11.0, out_dir)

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
  summarise(n = n(),
            slope = coef(lm(inferred ~ true))[2],
            intercept = coef(lm(inferred ~ true))[1],
            r2 = summary(lm(inferred ~ true))$r.squared,
            rho = suppressWarnings(cor(true, inferred, method = "spearman")),
            .groups = "drop")
message("[RECOVERY] ", length(unique(rec_long$sample)), " mixtures across ",
        nrow(rec_fits), " compartments")

rec_fits <- rec_fits %>%
  mutate(ct = factor(ct, levels = ct[order(slope)]),
         lab = sprintf("R\u00B2 %.3f", r2))
rec_fits$fill <- vapply(as.character(rec_fits$ct), fill_of, character(1))

cat("\n=== DECONVOLUTION RECOVERY AGAINST KNOWN PROPORTIONS ===\n")
print(as.data.frame(rec_fits %>%
        transmute(compartment = ct, n, slope = round(slope, 3),
                  r2 = round(r2, 4), rho = round(rho, 3))), row.names = FALSE)
save_tsv(rec_fits %>% select(-fill, -lab), "SuppFig4C_recovery_fits", out_dir)

pC <- ggplot(rec_fits, aes(slope, ct, fill = fill)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55",
             linewidth = 1.6) +
  geom_point(shape = 21, colour = "black", stroke = 1.0, size = 15) +
  # each label sits the same distance to the right of its own point; the
  # right-hand expansion is what keeps the furthest one on the panel
  geom_text(aes(label = lab), hjust = 0, nudge_x = 0.035,
            size = 18, colour = INK) +
  scale_fill_identity() +
  scale_x_continuous(expand = expansion(mult = c(0.15, 0.55))) +
  base_theme() +
  theme(axis.text.y = element_text(size = 56, colour = INK)) +
  labs(x = NULL, y = NULL)

rec_long$fill <- vapply(rec_long$ct, fill_of, character(1))
rec_long$ct <- factor(rec_long$ct, levels = levels(rec_fits$ct))

pD <- ggplot(rec_long, aes(true, inferred)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey55", linewidth = 1.2) +
  geom_point(aes(fill = fill), shape = 21, colour = "black",
             stroke = 0.25, size = 2.6, alpha = 0.5) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "black",
              linewidth = 1.2) +
  scale_fill_identity() +
  facet_wrap(~ ct, nrow = 3, scales = "free") +
  base_theme(base = 44) +
  theme(aspect.ratio = 1) +
  labs(x = NULL, y = NULL)

save_png(pC, "SuppFig4C", 14.0, 11.0, out_dir)
save_png(pD, "SuppFig4D", 14.0, 13.0, out_dir)
