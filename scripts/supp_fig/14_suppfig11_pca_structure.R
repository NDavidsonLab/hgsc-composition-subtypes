#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 11: cohort and platform in the Figure 4 PCA
#
# Everything is read from the tables Figure 4 writes; nothing is
# recomputed.
#
# Panels:
#
#   S11A  tumors on PC1 and PC2, colored by cohort
#   S11B  the same, colored by platform
#   S11C  variance explained, PC1 to PC10, the three components Fig. 4
#         uses filled darker
#   S11D  for PC1 to PC3, each cohort's agreement (|r| of loadings) with
#         the global component: the within-cohort component of the same
#         index (open) and the best-matching one that Fig. 4C plots
#         (filled), joined by a segment, labeled where they differ; point
#         size by cohort n
#
# The console log gives eta squared of cohort and platform for PC1 to PC5,
# the quantity Fig. 4A reports for subtype.
#
# Outputs, written to [--out_dir] (default results/supp_fig):
#
#   SuppFig11A.png to SuppFig11D.png      PNG at 300 dpi
#   SuppFig11AB_eta2_cohort_platform.tsv  per PC: eta squared of cohort and
#                                         of platform
#   SuppFig11C_variance.tsv               variance explained per PC
#   SuppFig11D_matching.tsv               per cohort and PC: matched
#                                         component, same-index and matched
#                                         |r|
#
# Usage, from the repository root (normally run through 99_run_SuppFigs.R):
#
#   Rscript scripts/supp_fig/14_suppfig11_pca_structure.R \
#     [--fig4_dir results/Fig4_PCA_expression] \
#     [--merged data_local/deconvolution/merged/merged_ALL.csv] \
#     [--pcx PC1] [--pcy PC2] [--n_pcs 10] \
#     [--platforms "SCHILDKRAUT:RNA-seq,TCGA (array):Microarray,..."] \
#     [--out_dir results/supp_fig]
#
# Inputs, from scripts/fig4 (in --fig4_dir):
#   pca_scores.tsv, pca_variance_explained.tsv   from 01_pca.R
#   Fig4C_values.tsv                             from 04_fig4C_reproducibility.R
# --pca_scores, --pca_variance and --repro override the individual files.
# merged_ALL.csv supplies each tumor's cohort when the scores file has
# none. Platforms default to the assignment in Table S1. A plane other
# than PC1-PC2 is written with the components in the name
# (SuppFig11A_PC2_PC3.png).
#
# Variance explained on the axes and in S11C is each PC's share of the
# variance captured by the ten components computed (the var_explained
# column), as in Fig. 4.
#
# Seed 302 fixes the order points are drawn in, which decides which cohort
# sits on top where they overlap.
# ============================================================

suppressPackageStartupMessages({
  library(tidyr)
  library(grid)
})
.here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
source(file.path(.here, "00_helpers.R"))

# Figure 4's furniture, darker than the other supplementary figures
INK  <- "gray10"
RULE <- "gray15"

COHORT_DISPLAY <- c(
  "TCGA_microarray"    = "TCGA (array)",
  "TCGA.RNASeqV2_eset" = "TCGA (RNA-seq)",
  "TCGA_RNASeqV2"      = "TCGA (RNA-seq)",
  "TCGA_RNAseq"        = "TCGA (RNA-seq)",
  "TCGA.mRNAseq_eset"  = "TCGA (RNA-seq)"
)
# the reproducibility table writes its own cohort strings, which differ
# from merged_ALL's; anything TCGA and RNA-seq shaped is folded in here
# rather than maintaining two lookups
display_cohort <- function(x) {
  v <- as.character(x)
  out <- unname(COHORT_DISPLAY[v])
  out <- ifelse(is.na(out), v, out)
  out <- ifelse(grepl("^TCGA", v, ignore.case = TRUE) &
                  grepl("rnaseq|rna.seq|mrnaseq", v, ignore.case = TRUE),
                "TCGA (RNA-seq)", out)
  ifelse(grepl("^TCGA", v, ignore.case = TRUE) &
           grepl("array|microarray", v, ignore.case = TRUE),
         "TCGA (array)", out)
}
bare_id <- function(x) toupper(sub("^Sample[_-]?", "", trimws(as.character(x))))

# platform per cohort, as stated in Table S1, so the table and this
# figure cannot disagree
PLATFORMS_DEFAULT <- paste(
  "SCHILDKRAUT:RNA-seq", "TCGA (RNA-seq):RNA-seq", "GSE240929:RNA-seq",
  "TCGA (array):Microarray", "GSE140082:Microarray", "GSE26712:Microarray",
  "GSE9891:Microarray", "E.MTAB.386:Microarray", "E_MTAB_386:Microarray",
  "PMID17290060:Microarray", "GSE18520:Microarray", sep = ",")

fig4_dir   <- opt("fig4_dir", "results/Fig4_PCA_expression")
scores_in  <- opt("pca_scores", file.path(fig4_dir, "pca_scores.tsv"))
var_in     <- opt("pca_variance", file.path(fig4_dir, "pca_variance_explained.tsv"))
repro_in   <- opt("repro", file.path(fig4_dir, "Fig4C_values.tsv"))
merged_in  <- opt("merged", PATHS$merged_all)
cohort_col <- opt("cohort_col", "dataset")
plat_in    <- opt("platforms", PLATFORMS_DEFAULT)
pcx        <- opt("pcx", "PC1")
pcy        <- opt("pcy", "PC2")
n_pcs      <- as.integer(opt("n_pcs", 10))
out_dir    <- opt("out_dir", PATHS$out_dir)

need_file(scores_in, "scripts/fig4/01_pca.R")
if (!file.exists(repro_in))
  message("[REPRO] ", repro_in, " not found; panel D skipped. It is written by ",
          "scripts/fig4/04_fig4C_reproducibility.R.")

# the scatter panels are named for their plane when it is not PC1-PC2
plane <- if (pcx == "PC1" && pcy == "PC2") "" else paste0("_", pcx, "_", pcy)

base_theme <- function(base = 26) {
  theme_classic(base_size = base) +
    theme(
      strip.background = element_blank(),
      strip.text  = element_text(size = base, color = INK,
                                 margin = margin(2, 4, 10, 4)),
      axis.title  = element_blank(),
      axis.text   = element_text(size = base, color = INK),
      axis.line   = element_line(linewidth = 0.8, color = RULE),
      axis.ticks  = element_line(linewidth = 0.8, color = RULE),
      axis.ticks.length = unit(3, "pt"),
      panel.border = element_rect(fill = NA, color = RULE, linewidth = 0.8),
      panel.spacing = unit(2.0, "lines"),
      plot.title  = element_text(size = base * 1.1, hjust = 0.5,
                                 face = "plain", color = INK,
                                 margin = margin(0, 0, 8, 0)),
      plot.margin = margin(12, 20, 12, 16),
      legend.title = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = base * 0.85, color = INK)
    )
}

# ------------------------------------------------------------
# Scores, and the cohort of each sample
# ------------------------------------------------------------
sc <- as.data.frame(fread(scores_in))
if (!all(c(pcx, pcy) %in% names(sc)))
  stop(scores_in, " lacks ", pcx, " or ", pcy, ". Has: ",
       paste(names(sc), collapse = ", "))

id_col <- intersect(c("sample", "sample_global", "id", "V1"), names(sc))[1]
if (is.na(id_col)) id_col <- names(sc)[1]
sc$.id <- bare_id(sc[[id_col]])
message("[SCORES] ", nrow(sc), " samples; id column '", id_col, "'")

if (cohort_col %in% names(sc)) {
  sc$cohort <- display_cohort(sc[[cohort_col]])
  message("[COHORT] taken from the scores file")
} else if (!is.null(merged_in) && file.exists(merged_in)) {
  mm <- as.data.frame(fread(merged_in))
  mid <- intersect(c("sample", "sample_global", "id"), names(mm))[1]
  if (is.na(mid) || !(cohort_col %in% names(mm)))
    stop(merged_in, ": needs a sample id column and '", cohort_col, "'")
  key <- data.frame(.id = bare_id(mm[[mid]]),
                    cohort = display_cohort(mm[[cohort_col]]))
  key <- key[!duplicated(key$.id), ]
  sc <- left_join(sc, key, by = ".id")
  message("[COHORT] joined from ", basename(merged_in), "; ",
          sum(is.na(sc$cohort)), " samples unmatched")
} else {
  stop("No cohort column in the scores file and no --merged given.")
}
sc <- sc %>% filter(!is.na(cohort))

n_by <- sc %>% count(cohort, name = "n") %>% arrange(desc(n))
sc$cohort <- factor(sc$cohort, levels = n_by$cohort)
cat("\n=== SAMPLES PER COHORT IN THE PCA ===\n")
print(as.data.frame(n_by), row.names = FALSE)

# platform, when named
if (!is.null(plat_in)) {
  kv <- strsplit(trimws(strsplit(plat_in, ",")[[1]]), ":")
  pmap <- data.frame(cohort = display_cohort(vapply(kv, `[`, "", 1)),
                     platform = vapply(kv, `[`, "", 2))
  sc <- left_join(sc, pmap, by = "cohort")
  miss <- unique(sc$cohort[is.na(sc$platform)])
  if (length(miss))
    message("[PLATFORM] not named: ", paste(miss, collapse = ", "))
}

# axis labels carry the variance explained, as in Fig. 4
var_lab <- function(pc) pc
vex <- NULL
if (!is.null(var_in) && file.exists(var_in)) {
  vex <- as.data.frame(fread(var_in))
  num <- names(vex)[vapply(vex, is.numeric, logical(1))]
  pc_col <- setdiff(names(vex), num)[1]
  if (is.na(pc_col)) pc_col <- names(vex)[1]
  pv_col <- num[which.max(vapply(num, function(cc)
    max(vex[[cc]], na.rm = TRUE), numeric(1)))]
  vex <- data.frame(pc = as.character(vex[[pc_col]]),
                    pct = as.numeric(vex[[pv_col]]))
  if (max(vex$pct, na.rm = TRUE) <= 1) vex$pct <- vex$pct * 100
  var_lab <- function(pc) {
    v <- vex$pct[match(pc, vex$pc)]
    if (is.na(v)) pc else sprintf("%s (%.1f%%)", pc, v)
  }
  message("[VAR] variance explained read for ", nrow(vex), " components")
}

# ------------------------------------------------------------
# How much of each component cohort and platform account for
#
# eta squared: the proportion of variance in a component explained by a
# grouping. It is the same quantity Fig. 4 reports for subtype, so the
# three are directly comparable, and it is the number that puts a value
# on the overlap panels A and B show.
# ------------------------------------------------------------
eta_sq <- function(y, g) {
  ok <- is.finite(y) & !is.na(g)
  y <- y[ok]; g <- factor(g[ok])
  if (nlevels(g) < 2 || length(y) < 3) return(NA_real_)
  ss_tot <- sum((y - mean(y))^2)
  if (ss_tot <= 0) return(NA_real_)
  ss_bet <- sum(tapply(y, g, function(v) length(v) * (mean(v) - mean(y))^2))
  ss_bet / ss_tot
}

pc_cols <- grep("^PC[0-9]+$", names(sc), value = TRUE)
pc_cols <- pc_cols[order(as.integer(sub("PC", "", pc_cols)))]
pc_cols <- head(pc_cols, min(5, length(pc_cols)))

eta_tab <- bind_rows(lapply(pc_cols, function(pc) {
  row <- data.frame(pc = pc, cohort = eta_sq(sc[[pc]], sc$cohort))
  row$platform <- if ("platform" %in% names(sc))
    eta_sq(sc[[pc]], sc$platform) else NA_real_
  row
}))

cat("\n=== VARIANCE IN EACH COMPONENT EXPLAINED BY COHORT AND PLATFORM ===\n")
cat("  eta squared, the same quantity Fig. 4A reports for subtype\n\n")
print(as.data.frame(eta_tab %>%
        transmute(pc, cohort = round(cohort, 4),
                  platform = round(platform, 4))), row.names = FALSE)
cat(sprintf("\n  across PC1-PC%d, cohort accounts for at most %.1f%% of a ",
            length(pc_cols), 100 * max(eta_tab$cohort, na.rm = TRUE)))
cat("component\n")
if (any(is.finite(eta_tab$platform)))
  cat(sprintf("  and platform for at most %.1f%%\n",
              100 * max(eta_tab$platform, na.rm = TRUE)))
cat("\n")
save_tsv(eta_tab, "SuppFig11AB_eta2_cohort_platform", out_dir)

# ------------------------------------------------------------
# A and B: the PCA colored by cohort, then by platform
# ------------------------------------------------------------
# point and axis styling as in Fig. 4A: points at size 4.0 with a 0.35
# black stroke and alpha 0.9, a gray30 border at 0.8 and gray10 axis
# lines at 0.6
BUMP <- 6
BASE_P0 <- 24 + BUMP

PLATFORM_COLS <- c("Microarray" = "#CC2C7A", "RNA-seq" = "#00A9A5")

pca_theme <- function() {
  theme_classic(base_size = BASE_P0) +
    theme(
      panel.border = element_rect(color = "gray30", fill = NA,
                                  linewidth = 0.8),
      axis.line = element_line(linewidth = 0.6, color = "gray10"),
      axis.ticks = element_line(linewidth = 0.6, color = "gray10"),
      axis.text  = element_text(size = 18 + BUMP, color = "gray10"),
      axis.title = element_text(size = 18 + BUMP, color = "gray10"),
      # Fig. 4A is 7.5 x 6.5 with no legend, so its plot region is close
      # to square; the ratio is pinned here so A and B match each other
      # despite their legends differing in width
      aspect.ratio = 1.25,
      legend.position = "right",
      legend.title = element_text(size = 18 + BUMP),
      legend.text  = element_text(size = 16 + BUMP),
      plot.margin = margin(6, 6, 6, 6)
    )
}

set.seed(SEED)
sc_plot <- sc[sample(nrow(sc)), ]

pca_panel <- function(color_col, legend_title, cols = NULL) {
  d <- sc_plot %>% filter(!is.na(.data[[color_col]]))
  p <- ggplot(d, aes(.data[[pcx]], .data[[pcy]],
                     fill = .data[[color_col]])) +
    geom_point(shape = 21, color = "black", stroke = 0.35, alpha = 0.9,
               size = 4.0)
  if (!is.null(cols)) p <- p + scale_fill_manual(values = cols, drop = FALSE)
  p + pca_theme() +
    labs(x = var_lab(pcx), y = var_lab(pcy), fill = legend_title)
}

pA <- pca_panel("cohort", "Cohort")
pB <- if ("platform" %in% names(sc)) {
  pca_panel("platform", "Platform", PLATFORM_COLS)
} else NULL
if (is.null(pB))
  message("[PLATFORM] no platform assignment; panel B skipped")

# ------------------------------------------------------------
# C: variance explained
# ------------------------------------------------------------
pC <- NULL
if (!is.null(vex)) {
  sd <- vex %>% slice(seq_len(min(n_pcs, nrow(vex)))) %>%
    mutate(pc = factor(pc, levels = pc),
           used = seq_len(n()) <= 3)
  cat("\n=== VARIANCE EXPLAINED ===\n")
  print(as.data.frame(sd %>% transmute(pc, percent = round(pct, 2))),
        row.names = FALSE)
  save_tsv(sd, "SuppFig11C_variance", out_dir)

  # drawn with the components running down the y axis so the panel is the
  # same shape as one strip of D and the two can sit in a single row
  pC <- ggplot(sd, aes(pct, pc, fill = used)) +
    geom_col(width = 0.75, color = INK, linewidth = 0.6) +
    scale_fill_manual(values = c("TRUE" = "gray35", "FALSE" = "gray80"),
                      guide = "none") +
    scale_y_discrete(limits = rev(levels(sd$pc))) +
    scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
    base_theme() +
    theme(legend.position = "none") +
    labs(x = NULL, y = NULL)
}

# ------------------------------------------------------------
# D: same-index against matched-component agreement
# ------------------------------------------------------------
pD <- NULL
if (!is.null(repro_in) && file.exists(repro_in)) {
  rp <- as.data.frame(fread(repro_in))
  need <- c("dataset", "pc", "n", "r", "matched_component", "r_same_index")
  miss <- setdiff(need, names(rp))
  if (length(miss))
    stop(repro_in, ": missing ", paste(miss, collapse = ", "),
         ". Has: ", paste(names(rp), collapse = ", "))

  rp <- rp %>%
    transmute(cohort = display_cohort(dataset),
              pc = factor(as.character(pc), levels = paste0("PC", 1:3)),
              n, matched = as.character(matched_component),
              r_match = abs(as.numeric(r)),
              r_same  = abs(as.numeric(r_same_index))) %>%
    filter(!is.na(pc), is.finite(r_match)) %>%
    mutate(r_same = ifelse(is.finite(r_same), r_same, 0),
           reordered = matched != as.character(pc),
           gain = r_match - r_same,
           cohort = factor(cohort, levels = rev(n_by$cohort)))

  cat("\n=== SAME-INDEX AGAINST MATCHED COMPONENT ===\n")
  cat("  matched is the within-cohort component Fig. 4C selected\n\n")
  print(as.data.frame(rp %>% arrange(pc, desc(gain)) %>%
          transmute(pc, cohort, n, matched,
                    r_same = round(r_same, 3),
                    r_match = round(r_match, 3),
                    gain = round(gain, 3))), row.names = FALSE)
  cat(sprintf("\n  %d of %d cohort-component pairs matched a different ",
              sum(rp$reordered), nrow(rp)))
  cat("within-cohort component\n\n")
  save_tsv(rp, "SuppFig11D_matching", out_dir)

  seg <- rp %>% filter(gain > 1e-6)
  lab <- rp %>% filter(reordered)

  pD <- ggplot(rp, aes(y = cohort)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "gray55",
               linewidth = 1.0) +
    geom_segment(data = seg,
                 aes(x = r_same, xend = r_match, y = cohort, yend = cohort),
                 color = "gray55", linewidth = 1.0) +
    geom_point(aes(x = r_same, size = n), shape = 21, fill = "white",
               color = INK, stroke = 0.9) +
    geom_point(aes(x = r_match, size = n), shape = 21, fill = "gray35",
               color = INK, stroke = 0.9) +
    geom_text(data = lab, aes(x = r_match, label = matched),
              hjust = -0.45, size = 6.5, color = INK) +
    scale_size_area(max_size = 9, limits = c(0, max(rp$n)), guide = "none") +
    facet_wrap(~ pc, nrow = 1) +
    scale_x_continuous(limits = c(0, 1.18), expand = c(0, 0),
                       breaks = c(0, .5, 1),
                       labels = label_number(accuracy = 0.01)) +
    base_theme() +
    theme(legend.position = "none") +
    labs(x = NULL, y = NULL)
}

cat(sprintf("\n[AXES] %s, %s\n\n", var_lab(pcx), var_lab(pcy)))

save_png(pA, paste0("SuppFig11A", plane), 10.5, 10.5, out_dir)
if (!is.null(pB)) save_png(pB, paste0("SuppFig11B", plane), 9.5, 10.5, out_dir)
if (!is.null(pC)) save_png(pC, "SuppFig11C",  5.5, 7.5, out_dir)
if (!is.null(pD)) save_png(pD, "SuppFig11D", 15.0, 7.5, out_dir)
