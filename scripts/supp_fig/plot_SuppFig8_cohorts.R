#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 8: what the primary cohorts look like
#
# One idea: the compositional space the ten primary cohorts occupy, and
# how similar they are to each other. This is where the observed window
# shaded in Fig. 2B, 2C and S5 is defined, and where the claim that the
# subtypes recur across independent cohorts is shown rather than cited.
#
# It also carries the point the paper leans on twice: these cohorts were
# assembled under tumor-content criteria, so their compositional range is
# narrower and more epithelial than tumors at large. Composition still
# organizes the leading axes of expression within it, which is the range
# in which consensusOV was defined and is applied.
#
# Panels, all in the grammar of Fig. 5C and 5F, cohorts on the y axis:
#   A  inferred proportion per compartment per cohort, median with the
#      5th to 95th percentile, pooled median marked
#   B  median composition per cohort, three compartments stacked
#   C  subtype frequency per cohort
#   D  call margin per cohort, the highest subtype probability minus the
#      second
#
# Usage:
#   Rscript plot_SuppFig8_cohorts.R \
#     --merged     data_local/merged/merged_ALL.csv \
#     --out_prefix results/SuppFig8 \
#     [--cohort_col dataset] [--limit_q 0.99] \
#     [--platforms "TCGA_array:Microarray,Schildkraut:RNA-seq,..."]
#
# --platforms is optional and orders the cohorts by platform in every
# panel when given. Without it cohorts are ordered by sample count.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
.helpers <- c(file.path(get_script_dir(), "plot_helpers.R"),
              file.path(dirname(get_script_dir()), "plot_helpers.R"))
.hit <- .helpers[file.exists(.helpers)]
if (!length(.hit))
  stop("plot_helpers.R not found in ",
       paste(unique(dirname(.helpers)), collapse = " or "))
source(.hit[1])

INK <- "grey20"

# column name in merged_ALL -> the name used in the paper
BULK_DISPLAY <- c(
  "malignant"        = "Epithelial cell",
  "fibroblast"       = "Fibroblast",
  "monocyte"         = "Monocyte",
  "T cell"           = "T cell",
  "endothelial cell" = "Endothelial cell",
  "B cell"           = "B cell",
  "plasma cell"      = "Plasma cell",
  "dendritic cell"   = "Dendritic cell",
  "mast cell"        = "Mast cell"
)
CT_ORDER <- c("Epithelial cell", "Fibroblast", "Monocyte", "T cell",
              "Endothelial cell", "B cell", "Plasma cell",
              "Dendritic cell", "Mast cell")

COMPARTMENT_3 <- c(
  "Epithelial cell"  = "Epithelial",
  "Fibroblast"       = "Stromal",
  "Endothelial cell" = "Stromal",
  "Monocyte"         = "Immune",
  "T cell"           = "Immune",
  "B cell"           = "Immune",
  "Plasma cell"      = "Immune",
  "Dendritic cell"   = "Immune",
  "Mast cell"        = "Immune"
)
COMPARTMENT_COLS <- c(Epithelial = "#CC79A7", Stromal = "#C9A000",
                      Immune = "#0072B2")

if (!is.null(celltype_colors) && "Malignant cell" %in% names(celltype_colors))
  celltype_colors[["Epithelial cell"]] <- celltype_colors[["Malignant cell"]]

# cohort names as they appear in merged_ALL, and as they should read in
# the figure. Anything not listed is left alone.
COHORT_DISPLAY <- c(
  "TCGA_microarray"      = "TCGA (array)",
  "TCGA.RNASeqV2_eset"   = "TCGA (RNA-seq)",
  "TCGA_RNAseq"          = "TCGA (RNA-seq)",
  "TCGA.mRNAseq_eset"    = "TCGA (RNA-seq)"
)
display_cohort <- function(x) {
  out <- unname(COHORT_DISPLAY[as.character(x)])
  ifelse(is.na(out), as.character(x), out)
}

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
merged_in  <- opt("merged")
cohort_col <- opt("cohort_col", "dataset")
limit_q    <- as.numeric(opt("limit_q", 0.99))
plat_in    <- opt("platforms", NULL)
out_prefix <- opt("out_prefix", "SuppFig8")

if (is.null(merged_in)) stop("--merged is required")
if (!file.exists(merged_in)) stop("Not found: ", merged_in)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

base_theme <- function(base = 26) {
  theme_classic(base_size = base) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text  = element_text(size = base * 1.05, colour = INK,
                                 margin = margin(2, 4, 10, 4)),
      axis.title  = element_blank(),
      axis.text   = element_text(size = base, colour = INK),
      axis.line   = element_line(linewidth = 1, colour = "black"),
      axis.ticks  = element_line(linewidth = 1, colour = "black"),
      axis.ticks.length = unit(3, "pt"),
      panel.border = element_rect(fill = NA, colour = "black", linewidth = 1),
      panel.spacing = unit(2.0, "lines"),
      plot.title  = element_blank(),
      plot.margin = margin(12, 20, 12, 16)
    )
}

save_all <- function(p, base, w, h) {
  ggsave(paste0(base, ".pdf"),  p, width = w, height = h,
         units = "in", useDingbats = FALSE)
  ggsave(paste0(base, ".png"),  p, width = w, height = h,
         units = "in", dpi = 300)
  ggsave(paste0(base, ".tiff"), p, width = w, height = h,
         units = "in", dpi = 600, compression = "lzw")
  message("[SAVE] ", base, ".pdf / .png / .tiff")
}

# ------------------------------------------------------------
# Load and reshape
# ------------------------------------------------------------
m <- as.data.frame(fread(merged_in))
if (!(cohort_col %in% names(m)))
  stop("No '", cohort_col, "' column. Have: ", paste(names(m), collapse = ", "))

meta_cols <- c(cohort_col, "dataset", "sample", "sample_global", "subtype",
               "Immunoreactive", "Differentiated", "Proliferative",
               "Mesenchymal", "IMR", "DIF", "PRO", "MES", "margin",
               "consensusOV", "source", "V1", "X")
ct_cols <- intersect(names(BULK_DISPLAY), setdiff(names(m), meta_cols))
if (!length(ct_cols))
  stop("No compartment columns found. Have: ", paste(names(m), collapse = ", "))
message("[LOAD] ", nrow(m), " tumors, ", length(ct_cols), " compartments, ",
        length(unique(m[[cohort_col]])), " cohorts")

comp <- m %>%
  transmute(cohort = display_cohort(.data[[cohort_col]]),
            subtype = if ("subtype" %in% names(m)) as.character(subtype) else NA_character_,
            across(all_of(ct_cols))) %>%
  pivot_longer(all_of(ct_cols), names_to = "col", values_to = "proportion") %>%
  mutate(ct = factor(unname(BULK_DISPLAY[col]), levels = CT_ORDER)) %>%
  filter(is.finite(proportion), !is.na(ct))

n_by_cohort <- m %>% count(.data[[cohort_col]], name = "n") %>%
  rename(cohort = 1) %>% mutate(cohort = display_cohort(cohort))

# cohort order: by platform when given, otherwise by size
plat <- NULL
if (!is.null(plat_in)) {
  kv <- strsplit(trimws(strsplit(plat_in, ",")[[1]]), ":")
  plat <- data.frame(cohort = display_cohort(vapply(kv, `[`, "", 1)),
                     platform = vapply(kv, `[`, "", 2))
  miss <- setdiff(n_by_cohort$cohort, plat$cohort)
  if (length(miss))
    message("[PLATFORM] not named, ordered last: ", paste(miss, collapse = ", "))
  n_by_cohort <- n_by_cohort %>% left_join(plat, by = "cohort")
  ord <- n_by_cohort %>% arrange(platform, desc(n)) %>% pull(cohort)
} else {
  ord <- n_by_cohort %>% arrange(desc(n)) %>% pull(cohort)
}
comp$cohort <- factor(comp$cohort, levels = rev(ord))
n_by_cohort$cohort <- factor(n_by_cohort$cohort, levels = rev(ord))

# ------------------------------------------------------------
# A: proportion per compartment per cohort
# ------------------------------------------------------------
rng <- comp %>% group_by(ct, cohort) %>%
  summarise(n = n(), p05 = quantile(proportion, 0.05),
            med = median(proportion), p95 = quantile(proportion, 0.95),
            .groups = "drop")

pooled <- comp %>% group_by(ct) %>%
  summarise(pooled_med = median(proportion),
            window = quantile(proportion, limit_q), .groups = "drop")

cat("\n=== COMPOSITION BY COHORT ===\n")
print(as.data.frame(rng %>% left_join(pooled, by = "ct") %>%
        transmute(compartment = ct, cohort, n,
                  p05 = round(p05, 3), median = round(med, 3),
                  p95 = round(p95, 3))), row.names = FALSE)
cat("\n=== POOLED, AND THE OBSERVED WINDOW USED IN FIG 2 AND S5 ===\n")
print(as.data.frame(pooled %>%
        transmute(compartment = ct, pooled_median = round(pooled_med, 3),
                  window_upper = round(window, 3))), row.names = FALSE)
fwrite(rng,    paste0(out_prefix, "A_by_cohort.tsv"), sep = "\t")
fwrite(pooled, paste0(out_prefix, "A_window.tsv"),    sep = "\t")

fill_of <- function(x) {
  v <- celltype_colors[[as.character(x)]]
  if (is.null(v) || is.na(v)) "grey60" else v
}
rng$fill <- vapply(as.character(rng$ct), fill_of, character(1))

# Breaks are chosen from each panel's own range, except where the rounding
# lands badly on the very narrow compartments; those three are set here.
X_BREAKS <- list(
  "Plasma cell"    = c(0, 0.025, 0.05),
  "Dendritic cell" = c(0, 0.02, 0.04),
  "B cell"         = c(0, 0.01),
  "Mast cell"      = c(0, 0.01)
)

auto_breaks <- function(hi) {
  if (!is.finite(hi) || hi <= 0) return(c(0, 0.5, 1))
  step <- if (hi <= 0.012) { 0.005 } else if (hi <= 0.05) { 0.02
    } else if (hi <= 0.12) { 0.05 } else if (hi <= 0.3) { 0.1
    } else if (hi <= 0.6) { 0.2 } else { 0.25 }
  b <- seq(0, ceiling(hi / step) * step, by = step)
  b <- b[b <= hi + 1e-9]
  if (length(b) < 2) b <- c(0, signif(hi / 2, 1), signif(hi, 1))
  unique(b[b <= hi + 1e-9])
}

lab_prop <- label_number(accuracy = 0.01)

one_comp <- function(cc, show_y) {
  d <- rng %>% filter(ct == cc)
  pl <- pooled %>% filter(ct == cc)
  hi <- max(d$p95, na.rm = TRUE)
  brks <- if (!is.null(X_BREAKS[[as.character(cc)]]))
    X_BREAKS[[as.character(cc)]] else auto_breaks(hi)

  ggplot(d, aes(med, cohort)) +
    geom_vline(data = pl, aes(xintercept = pooled_med),
               linetype = "dashed", colour = "grey55", linewidth = 1.2) +
    geom_segment(aes(x = p05, xend = p95, y = cohort, yend = cohort),
                 colour = INK, linewidth = 1.0) +
    geom_point(aes(fill = fill, size = n), shape = 21, colour = "black",
               stroke = 0.8) +
    scale_fill_identity() +
    # point size tracks cohort n, as in Fig. 3C and 5C; the range is set
    # from the full cohort set so it is the same in every panel
    scale_size_area(max_size = 11, limits = c(0, max(rng$n)),
                    guide = "none") +
    scale_x_continuous(breaks = brks, labels = lab_prop,
                       limits = c(0, max(c(hi, brks)) * 1.04),
                       expand = c(0, 0)) +
    base_theme() +
    theme(axis.text.y = if (show_y) element_text(size = 26, colour = INK)
                        else element_blank(),
          axis.ticks.y = if (show_y) element_line(linewidth = 1,
                                                  colour = "black")
                         else element_blank()) +
    labs(title = as.character(cc), x = NULL, y = NULL) +
    theme(plot.title = element_text(size = 30, hjust = 0.5, face = "plain",
                                    colour = INK,
                                    margin = margin(0, 0, 8, 0)))
}

pA <- wrap_plots(
  lapply(seq_along(CT_ORDER), function(i)
    one_comp(CT_ORDER[i], show_y = ((i - 1) %% 3) == 0)),
  nrow = 3, ncol = 3)

# ------------------------------------------------------------
# B: median composition per cohort, three compartments
# ------------------------------------------------------------
comp3 <- comp %>%
  mutate(grp = unname(COMPARTMENT_3[as.character(ct)])) %>%
  group_by(cohort, grp) %>%
  summarise(med = median(proportion), .groups = "drop") %>%
  group_by(cohort) %>% mutate(frac = med / sum(med)) %>% ungroup() %>%
  mutate(grp = factor(grp, levels = c("Epithelial", "Stromal", "Immune")))

cat("\n=== MEDIAN COMPOSITION PER COHORT, THREE COMPARTMENTS ===\n")
print(as.data.frame(comp3 %>% select(cohort, grp, frac) %>%
        pivot_wider(names_from = grp, values_from = frac) %>%
        mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
fwrite(comp3, paste0(out_prefix, "B_composition.tsv"), sep = "\t")

# B, C and D sit in one row and carry the cohort names only once, so they
# are set smaller than panel A rather than inheriting its base size
bcd_theme <- function(show_y) {
  # cohort names inherit the base size, so they match the x-axis numbers
  base_theme(base = 24) +
    theme(axis.text.y = if (show_y) element_text(size = 24, colour = INK)
                        else element_blank(),
          axis.ticks.y = if (show_y) element_line(linewidth = 1,
                                                  colour = "black")
                         else element_blank())
}

pB <- ggplot(comp3, aes(frac, cohort, fill = grp)) +
  geom_col(width = 0.78, colour = INK, linewidth = 0.5) +
  scale_fill_manual(values = COMPARTMENT_COLS, name = NULL) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0),
                     breaks = c(0, .5, 1),
                     labels = label_number(accuracy = 0.01)) +
  coord_cartesian(expand = FALSE) +
  bcd_theme(show_y = TRUE) +
  theme(legend.position = "top",
        legend.text = element_text(size = 18, colour = INK),
        legend.key = element_blank()) +
  labs(x = NULL, y = NULL)

# ------------------------------------------------------------
# C: subtype frequency per cohort
# ------------------------------------------------------------
pC <- NULL
if ("subtype" %in% names(m)) {
  sub_f <- m %>%
    transmute(cohort = factor(display_cohort(.data[[cohort_col]]),
                              levels = rev(ord)),
              subtype = as.character(subtype)) %>%
    filter(!is.na(subtype), subtype != "") %>%
    count(cohort, subtype, name = "n") %>%
    group_by(cohort) %>% mutate(frac = n / sum(n)) %>% ungroup() %>%
    mutate(subtype = factor(subtype, levels = subtype_levels))

  cat("\n=== SUBTYPE FREQUENCY PER COHORT ===\n")
  print(as.data.frame(sub_f %>% select(cohort, subtype, frac) %>%
          pivot_wider(names_from = subtype, values_from = frac) %>%
          mutate(across(where(is.numeric), ~ round(.x, 3)))), row.names = FALSE)
  fwrite(sub_f, paste0(out_prefix, "C_subtype_freq.tsv"), sep = "\t")

  pC <- ggplot(sub_f, aes(frac, cohort, fill = subtype)) +
    geom_col(width = 0.78, colour = INK, linewidth = 0.5) +
    scale_fill_subtype() +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0),
                       breaks = c(0, .5, 1),
                       labels = label_number(accuracy = 0.01)) +
    coord_cartesian(expand = FALSE) +
    bcd_theme(show_y = FALSE) +
    theme(legend.position = "top", legend.title = element_blank(),
          legend.text = element_text(size = 18, colour = INK),
          legend.key = element_blank()) +
    labs(x = NULL, y = NULL)
}

# ------------------------------------------------------------
# D: call margin per cohort
# ------------------------------------------------------------
pD <- NULL
prob_cols <- intersect(c("IMR", "DIF", "PRO", "MES"), names(m))
marg <- NULL
if ("margin" %in% names(m)) {
  marg <- m %>% transmute(cohort = display_cohort(.data[[cohort_col]]),
                          subtype = as.character(subtype),
                          margin = suppressWarnings(as.numeric(margin)))
} else if (length(prob_cols) == 4) {
  # margin is the top probability minus the second, computed here when the
  # merged file does not already carry it
  pm <- as.matrix(m[, prob_cols])
  srt <- t(apply(pm, 1, sort, decreasing = TRUE))
  marg <- data.frame(cohort = display_cohort(m[[cohort_col]]),
                     subtype = as.character(m$subtype),
                     margin = srt[, 1] - srt[, 2])
}

if (!is.null(marg)) {
  marg <- marg %>% filter(is.finite(margin)) %>%
    mutate(cohort = factor(cohort, levels = rev(ord)),
           subtype = factor(subtype, levels = subtype_levels))
  med_m <- marg %>% group_by(cohort) %>%
    summarise(m = median(margin), n = n(), .groups = "drop")

  cat("\n=== CALL MARGIN PER COHORT ===\n")
  print(as.data.frame(med_m %>% transmute(cohort, n, median = round(m, 3))),
        row.names = FALSE)
  cat(sprintf("\n  pooled median margin %.3f; %.1f%% of tumors below 0.25\n\n",
              median(marg$margin), 100 * mean(marg$margin < 0.25)))
  fwrite(marg, paste0(out_prefix, "D_margins.tsv"), sep = "\t")

  pD <- ggplot(marg, aes(margin, cohort)) +
    geom_vline(xintercept = median(marg$margin), linetype = "dashed",
               colour = "grey55", linewidth = 1.2) +
    geom_point(aes(fill = subtype), shape = 21, colour = INK, stroke = 0.3,
               size = 3.2, alpha = 0.55,
               position = position_jitter(height = 0.22, width = 0)) +
    geom_crossbar(data = med_m, inherit.aes = FALSE,
                  aes(x = m, y = cohort, xmin = m, xmax = m),
                  width = 0.62, linewidth = 1.3, colour = "#C1272D",
                  fatten = 0) +
    scale_fill_subtype() +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0),
                       breaks = c(0, .25, .5, .75, 1),
                       labels = label_number(accuracy = 0.01)) +
    bcd_theme(show_y = FALSE) +
    labs(x = NULL, y = NULL)
}

# ------------------------------------------------------------
# Save
# ------------------------------------------------------------
nr <- length(ord)
save_all(pA, paste0(out_prefix, "A_range"), 20.0, 5.0 * 3)

# B, C and D share a cohort axis, so the names are drawn once on B and the
# other two get the width back, as in the assembled Fig. S4
save_all(pB, paste0(out_prefix, "B_composition"), 6.6, 1.0 + 0.43 * nr)
if (!is.null(pC))
  save_all(pC, paste0(out_prefix, "C_subtype_freq"), 3.3, 1.0 + 0.43 * nr)
if (!is.null(pD))
  save_all(pD, paste0(out_prefix, "D_margin"), 3.7, 1.0 + 0.43 * nr)

# patchwork lays these out as separate plots, so the gap between them comes
# from each plot's own margin rather than from panel.spacing
gap <- theme(plot.margin = margin(12, 42, 12, 42))

bcd <- pB + gap
if (!is.null(pC)) bcd <- bcd | (pC + gap)
if (!is.null(pD)) bcd <- bcd | (pD + gap)
save_all(bcd, paste0(out_prefix, "BCD_cohorts"), 17.7, 1.0 + 0.43 * nr)