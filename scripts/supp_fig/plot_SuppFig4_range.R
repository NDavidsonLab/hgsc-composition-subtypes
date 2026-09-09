#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 4: the compositional difference between the
# reconstituted tumours and the primary cohorts is a property of the
# tissue, not of the measurement
#
# One idea, in two halves. The reconstituted tumours are far less
# epithelial and far more immune than the bulk cohorts, and deconvolution
# is not the reason: run against known proportions it recovers these
# compartments with slopes near one.
#
# The two datasets are biased in opposite directions for known reasons.
# Tissue dissociation depletes epithelium, and the bulk cohorts were
# assembled under tumour-content criteria, TCGA requiring 70% tumour
# nuclei by pathology review. Neither is a random sample of HGSC
# composition, which is why the figure reports both rather than treating
# either as truth.
#
# Panels:
#   A  counted proportion per compartment in the 39 reconstituted tumours
#      against the inferred proportion in the primary cohorts, as paired
#      distributions on one axis
#   B  the same comparison as a ratio of medians, so the direction and
#      size of each shift is on one scale
#   C  deconvolution recovery against known proportions on simulated
#      pseudobulks: fitted slope per compartment, with 1.0 marked
#   D  the recovery scatter itself, drawn only when the per-pseudobulk
#      values are supplied rather than just the fits
#
# Usage:
#   Rscript plot_SuppFig4_range.R \
#     --native_merged  results/BuDDI_ConsensusOV_merged_native.csv \
#     --native_meta    2_outputs/native/metadata_df.csv \
#     --primary_merged data_local/merged/merged_ALL.csv \
#     --out_prefix     results/SuppFig4 \
#     [--donor_subset  2_outputs/epithelial/metadata_df.csv] \
#     [--recovery_fit  results/Fig3_threshold_recovery_fit.tsv] \
#     [--recovery_true 2_outputs/empirical/prop_df.csv] \
#     [--recovery_inferred results/instaprism_empirical_props.csv]
#
# --recovery_fit is the existing three-compartment fit table with columns
#   cell_type, a (intercept), b (slope), r2. It draws panel C.
# --recovery_true and --recovery_inferred are the per-pseudobulk
#   proportions, matched row for row. They draw panel D, and panel C is
#   recomputed from them across all compartments present.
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

FOCAL_DISPLAY <- c(
  "Fibroblast" = "Fibroblast", "Myeloid.cell" = "Monocyte",
  "Ovarian.cancer.cell" = "Epithelial cell", "Malignant cell" = "Epithelial cell",
  "Monocytes" = "Monocyte", "T.cell" = "T cell", "B.cell" = "B cell",
  "Endothelial.cell" = "Endothelial cell", "Plasma.cell" = "Plasma cell",
  "Dendritic.cell" = "Dendritic cell", "Mast.cell" = "Mast cell"
)
display_focal <- function(x) {
  out <- unname(FOCAL_DISPLAY[as.character(x)])
  ifelse(is.na(out), as.character(x), out)
}

# display name -> column in the primary merged file
DISPLAY_TO_BULK <- c(
  "Epithelial cell" = "malignant", "Fibroblast" = "fibroblast",
  "Monocyte" = "monocyte", "T cell" = "T cell", "B cell" = "B cell",
  "Dendritic cell" = "dendritic cell", "Mast cell" = "mast cell",
  "Plasma cell" = "plasma cell", "Endothelial cell" = "endothelial cell"
)

if (!is.null(celltype_colors) && "Malignant cell" %in% names(celltype_colors))
  celltype_colors[["Epithelial cell"]] <- celltype_colors[["Malignant cell"]]

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
nat_merged   <- opt("native_merged")
nat_meta     <- opt("native_meta")
primary_in   <- opt("primary_merged")
donor_subset <- opt("donor_subset", NULL)
rec_fit_f    <- opt("recovery_fit", NULL)
rec_true_f   <- opt("recovery_true", NULL)
rec_inf_f    <- opt("recovery_inferred", NULL)
out_prefix   <- opt("out_prefix", "SuppFig4")

if (is.null(nat_merged) || is.null(primary_in))
  stop("--native_merged and --primary_merged are required")
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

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
# Counted composition, reconstituted tumours
# ------------------------------------------------------------
m  <- as.data.frame(fread(nat_merged))
md <- as.data.frame(fread(nat_meta)); md$id <- seq_len(nrow(md))
if (length(unique(m$id)) != nrow(md))
  stop(length(unique(m$id)), " pseudobulks but ", nrow(md),
       " metadata rows; the positional join is not safe.")

d <- m %>%
  mutate(cell_type_proportion = suppressWarnings(as.numeric(cell_type_proportion))) %>%
  left_join(md, by = "id")

if (!is.null(donor_subset)) {
  ds <- as.data.frame(fread(donor_subset))
  d <- d %>% filter(donor %in% unique(as.character(ds$donor)))
}

sc <- d %>% distinct(id, cell_type, .keep_all = TRUE) %>%
  group_by(donor, cell_type) %>%
  summarise(proportion = mean(cell_type_proportion), .groups = "drop") %>%
  filter(is.finite(proportion)) %>%
  mutate(ct = display_focal(as.character(cell_type))) %>%
  group_by(donor, ct) %>%
  summarise(proportion = sum(proportion), .groups = "drop") %>%
  mutate(source = "Reconstituted single-cell tumors")

message("[SC] ", length(unique(sc$donor)), " reconstituted tumors")

# ------------------------------------------------------------
# Inferred composition, primary cohorts
# ------------------------------------------------------------
pm <- as.data.frame(fread(primary_in))
bulk <- bind_rows(lapply(names(DISPLAY_TO_BULK), function(lab) {
  b <- DISPLAY_TO_BULK[[lab]]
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
fwrite(summ, paste0(out_prefix, "_summary.tsv"), sep = "\t")
fwrite(wide, paste0(out_prefix, "_ratios.tsv"),  sep = "\t")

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

# ------------------------------------------------------------
# Deconvolution recovery
#
# Two ways in. If the per-pseudobulk proportions are supplied the fits
# are recomputed here across every compartment present, which is the
# version worth publishing. Failing that, the existing three-compartment
# fit table is read and only the slopes are drawn.
# ------------------------------------------------------------
ALIASES <- list(
  "Epithelial cell"  = c("Ovarian.cancer.cell", "malignant", "Malignant cell",
                         "Epithelial cell", "epithelial"),
  "Fibroblast"       = c("Fibroblast", "fibroblast"),
  "Monocyte"         = c("Myeloid.cell", "monocyte", "Monocyte", "Monocytes"),
  "T cell"           = c("T.cell", "T cell"),
  "B cell"           = c("B.cell", "B cell"),
  "Endothelial cell" = c("Endothelial.cell", "endothelial cell", "Endothelial cell"),
  "Plasma cell"      = c("Plasma.cell", "plasma cell", "Plasma cell"),
  "Dendritic cell"   = c("Dendritic.cell", "dendritic cell", "Dendritic cell"),
  "Mast cell"        = c("Mast.cell", "mast cell", "Mast cell")
)

rec_long <- NULL
rec_fits <- NULL

if (!is.null(rec_true_f) && !is.null(rec_inf_f)) {
  for (f in c(rec_true_f, rec_inf_f)) if (!file.exists(f)) stop("Not found: ", f)
  tr  <- as.data.frame(fread(rec_true_f));  tr[["V1"]]  <- NULL; tr[["X"]]  <- NULL
  inf <- as.data.frame(fread(rec_inf_f));   inf[["V1"]] <- NULL; inf[["X"]] <- NULL
  if (nrow(tr) != nrow(inf))
    stop("Recovery inputs differ in row count: ", nrow(tr), " and ", nrow(inf))
  norm <- function(x) { n <- x[, sapply(x, is.numeric), drop = FALSE]
                        n / rowSums(n, na.rm = TRUE) }
  tr <- norm(tr); inf <- norm(inf)
  pick <- function(x, al) { h <- intersect(al, names(x)); if (!length(h)) NULL else x[[h[1]]] }

  rec_long <- bind_rows(lapply(names(ALIASES), function(ct) {
    a <- pick(tr, ALIASES[[ct]]); b <- pick(inf, ALIASES[[ct]])
    if (is.null(a) || is.null(b)) { message("[SKIP] ", ct, ": not in both"); return(NULL) }
    data.frame(ct = ct, true = a, inferred = b)
  })) %>% filter(is.finite(true), is.finite(inferred))

  rec_fits <- rec_long %>% group_by(ct) %>%
    summarise(n = n(), slope = coef(lm(inferred ~ true))[2],
              intercept = coef(lm(inferred ~ true))[1],
              r2 = summary(lm(inferred ~ true))$r.squared, .groups = "drop")
  message("[RECOVERY] recomputed from ", nrow(rec_long) / length(unique(rec_long$ct)),
          " pseudobulks across ", length(unique(rec_long$ct)), " compartments")

} else if (!is.null(rec_fit_f)) {
  if (!file.exists(rec_fit_f)) stop("Not found: ", rec_fit_f)
  rf <- as.data.frame(fread(rec_fit_f))
  need <- c("cell_type", "b", "r2")
  if (!all(need %in% names(rf)))
    stop(rec_fit_f, " needs columns: ", paste(need, collapse = ", "))
  rec_fits <- rf %>% transmute(ct = as.character(cell_type),
                               n = NA_integer_, slope = b,
                               intercept = if ("a" %in% names(rf)) a else NA_real_,
                               r2 = r2)
  message("[RECOVERY] read ", nrow(rec_fits), " fits from ", rec_fit_f)
}

pC <- NULL; pD <- NULL
if (!is.null(rec_fits)) {
  rec_fits <- rec_fits %>%
    mutate(ct = factor(ct, levels = rec_fits$ct[order(rec_fits$slope)]),
           lab = sprintf("R\u00B2 %.3f", r2))

  cat("\n=== DECONVOLUTION RECOVERY AGAINST KNOWN PROPORTIONS ===\n")
  print(as.data.frame(rec_fits %>%
          transmute(compartment = ct, n, slope = round(slope, 3),
                    r2 = round(r2, 4))), row.names = FALSE)
  fwrite(rec_fits, paste0(out_prefix, "_recovery_fits.tsv"), sep = "\t")

  fill_of <- function(x) {
    v <- celltype_colors[[as.character(x)]]
    if (is.null(v) || is.na(v)) "grey60" else v
  }
  rec_fits$fill <- vapply(rec_fits$ct, fill_of, character(1))

  pC <- ggplot(rec_fits, aes(slope, ct, fill = fill)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55",
               linewidth = 1.6) +
    geom_point(shape = 21, colour = "black", stroke = 1.0, size = 15) +
    # each label sits the same distance to the right of its own point; the
    # right-hand expansion below is what keeps the furthest one on the panel
    geom_text(aes(label = lab), hjust = 0, nudge_x = 0.035,
              size = 18, colour = INK) +
    scale_fill_identity() +
    scale_x_continuous(expand = expansion(mult = c(0.15, 0.55))) +
    base_theme() +
    theme(axis.text.y = element_text(size = 56, colour = INK)) +
    labs(x = NULL, y = NULL)

  if (!is.null(rec_long)) {
    rec_long$fill <- vapply(rec_long$ct, fill_of, character(1))
    rec_long$ct <- factor(rec_long$ct, levels = levels(rec_fits$ct))
    fwrite(rec_long, paste0(out_prefix, "_recovery_values.tsv"), sep = "\t")

    pD <- ggplot(rec_long, aes(true, inferred)) +
      geom_abline(slope = 1, intercept = 0, linetype = "dashed",
                  colour = "grey55", linewidth = 1.2) +
      geom_point(aes(fill = fill), shape = 21, colour = "black",
                 stroke = 0.25, size = 2.6, alpha = 0.5) +
      geom_smooth(method = "lm", se = FALSE, colour = "black",
                  linewidth = 1.2) +
      scale_fill_identity() +
      facet_wrap(~ ct, nrow = 3, scales = "free") +
      base_theme(base = 44) +
      theme(aspect.ratio = 1) +
      labs(x = NULL, y = NULL)
  }
}

save_all(pA, paste0(out_prefix, "A_distributions"), 15.0, 12.5)
save_all(pB, paste0(out_prefix, "B_ratio"),         13.0, 11.0)

if (!is.null(pC)) save_all(pC, paste0(out_prefix, "C_recovery_slopes"), 14.0, 11.0)
if (!is.null(pD)) save_all(pD, paste0(out_prefix, "D_recovery_scatter"), 14.0, 13.0)

# the compartment names are identical down all three panels, so they are
# drawn once on A; at this type size repeating them three times is what
# squeezes the plot regions
drop_y <- theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
g <- if (!is.null(pC)) (pA | (pB + drop_y) | (pC + drop_y)) else (pA | (pB + drop_y))
save_all(g, paste0(out_prefix, "_assembled"),
         if (!is.null(pC)) 40.0 else 28.0, 16.5)