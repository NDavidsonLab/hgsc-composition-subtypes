#!/usr/bin/env Rscript
# ============================================================
# 04  Supplementary Figure 1: the single-cell reference and its annotation
#
# What the reconstituted tumours in Figure 1 are made of, and which
# patients could be reconstituted at all.
#
# Panels:
#   A  cells per compartment across the whole reference
#   B  cells per patient, stacked by compartment
#   C  counted composition per patient, sorted by epithelial fraction
#   D  which patients clear the thresholds for the Figure 1 builds
#
# There is no embedding panel. The reference object carries no obsm, and
# a UMAP over 337,765 cells coloured by nine labels would add a figure
# without adding a fact.
#
# Inputs:
#   data_local/simulation/sc_cells.tsv        from 02_extract_sc_metadata.py
#   results/simulation/subtypes_native.csv    to check panel D, optional
#
# Outputs (results/supp_fig):
#   SuppFig1A.png  SuppFig1B.png  SuppFig1C.png  SuppFig1D.png
#   SuppFig1A_compartment_counts.tsv  SuppFig1BC_per_patient.tsv
#   SuppFig1D_eligibility.tsv
#
# Usage (from the repo root):
#   Rscript scripts/supp_fig/04_suppfig1_reference.R \
#     [--cells data_local/simulation/sc_cells.tsv] \
#     [--native results/simulation/subtypes_native.csv] \
#     [--out_dir results/supp_fig] \
#     [--min_patient_cells 500] [--min_patient_malignant 200]
#
# The two thresholds must match what simulate_designs.py was run with for
# the native design. Panel D is checked against that design's donors, and
# a mismatch is reported rather than drawn silently.
# ============================================================

suppressPackageStartupMessages({
  library(patchwork)
  library(grid)
})
.here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
source(file.path(.here, "00_helpers.R"))

cells_f   <- opt("cells", file.path(PATHS$sim_data, "sc_cells.tsv"))
native_f  <- opt("native", subtypes_path("native"))
out_dir   <- opt("out_dir", PATHS$out_dir)
min_cells <- as.integer(opt("min_patient_cells", 500))
min_mal   <- as.integer(opt("min_patient_malignant", 200))

need_file(cells_f, "scripts/supp_fig/02_extract_sc_metadata.py")

# stacking order: the compartments that carry the argument first
CT_ORDER <- c("Epithelial cell", "Fibroblast", "Monocyte", "T cell",
              "Endothelial cell", "Plasma cell", "B cell",
              "Dendritic cell", "Mast cell")

base_theme <- function(base = 22) {
  theme_classic(base_size = base) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text  = element_text(size = base * 1.05, colour = INK,
                                 margin = margin(2, 4, 8, 4)),
      axis.text   = element_text(size = base * 0.95, colour = INK),
      axis.title  = element_blank(),
      axis.line   = element_line(linewidth = 0.6, colour = INK),
      axis.ticks  = element_line(linewidth = 0.6, colour = INK),
      axis.ticks.length = unit(2.5, "pt"),
      panel.border = element_rect(fill = NA, colour = INK, linewidth = 0.6),
      panel.spacing = unit(1.8, "lines"),
      plot.title  = element_text(size = base * 1.1, hjust = 0.5,
                                 face = "plain", colour = INK),
      plot.margin = margin(10, 14, 10, 12)
    )
}

# ------------------------------------------------------------
# Load and annotate
# ------------------------------------------------------------
cl <- as.data.frame(fread(cells_f))
message("[LOAD] ", nrow(cl), " cells")

cl$ct <- to_display(cl$label)
dropped <- sum(is.na(cl$ct))
if (dropped) {
  lab <- sort(unique(cl$label[is.na(cl$ct)]))
  message("[FILTER] dropping ", dropped, " cells with label(s): ",
          paste(lab, collapse = ", "))
  cl <- cl[!is.na(cl$ct), ]
}
cl$ct <- factor(cl$ct, levels = CT_ORDER)

cat("\n=== REFERENCE ===\n")
cat(sprintf("  %s cells, %d patients, %d supersites, %d unique patient-site pairs\n",
            format(nrow(cl), big.mark = ","),
            length(unique(cl$patient)),
            length(unique(cl$site)),
            nrow(unique(cl[, c("patient", "site")]))))

# ------------------------------------------------------------
# A: cells per compartment
# ------------------------------------------------------------
ct_n <- cl %>% count(ct, name = "n") %>%
  mutate(frac = n / sum(n)) %>% arrange(desc(n))

cat("\n=== CELLS PER COMPARTMENT ===\n")
print(as.data.frame(ct_n %>% transmute(compartment = ct, n,
                                       frac = round(frac, 4))),
      row.names = FALSE)
save_tsv(ct_n, "SuppFig1A_compartment_counts", out_dir)

pA <- ggplot(ct_n, aes(reorder(ct, n), n, fill = ct)) +
  geom_col(width = 0.8, colour = INK, linewidth = 0.4) +
  scale_fill_manual(values = celltype_colors, guide = "none") +
  scale_y_continuous(labels = label_number(scale_cut = cut_short_scale()),
                     expand = expansion(mult = c(0, 0.08))) +
  coord_flip() +
  base_theme() +
  theme(axis.text.y = element_text(size = 24, colour = INK)) +
  labs(title = "Cells per compartment")

# ------------------------------------------------------------
# B and C: per patient, counts then proportions
# ------------------------------------------------------------
per_pat <- cl %>% count(patient, ct, name = "n") %>%
  group_by(patient) %>% mutate(frac = n / sum(n), total = sum(n)) %>%
  ungroup()

epi_ord <- per_pat %>% filter(ct == "Epithelial cell") %>%
  arrange(desc(frac)) %>% pull(patient)
epi_ord <- c(epi_ord, setdiff(unique(per_pat$patient), epi_ord))
short <- function(x) sub("^SPECTRUM-OV-", "OV-", x)
per_pat$patient <- factor(short(per_pat$patient), levels = short(epi_ord))

save_tsv(per_pat, "SuppFig1BC_per_patient", out_dir)

pat_theme <- theme(axis.text.x = element_text(angle = 90, vjust = 0.5,
                                              hjust = 1, size = 18,
                                              colour = INK),
                   axis.text.y = element_text(size = 22, colour = INK),
                   legend.position = "right", legend.title = element_blank(),
                   legend.text = element_text(size = 20, colour = INK),
                   legend.key = element_blank())

pB <- ggplot(per_pat, aes(patient, n, fill = ct)) +
  geom_col(width = 0.85, colour = INK, linewidth = 0.25) +
  scale_fill_manual(values = celltype_colors, name = NULL) +
  scale_y_continuous(labels = label_number(scale_cut = cut_short_scale()),
                     expand = expansion(mult = c(0, 0.05))) +
  base_theme() + pat_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
  labs(title = "Cells per patient")

pC <- ggplot(per_pat, aes(patient, frac, fill = ct)) +
  geom_col(width = 0.85, colour = INK, linewidth = 0.25) +
  scale_fill_manual(values = celltype_colors, name = NULL) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0),
                     breaks = c(0, .5, 1),
                     labels = label_number(accuracy = 0.01)) +
  coord_cartesian(expand = FALSE) +
  base_theme() + pat_theme +
  labs(title = "Counted composition per patient")

# ------------------------------------------------------------
# D: which patients enter the Figure 1 builds
# ------------------------------------------------------------
elig <- cl %>% group_by(patient) %>%
  summarise(total = n(),
            malignant = sum(ct == "Epithelial cell"),
            sites = n_distinct(site), .groups = "drop") %>%
  mutate(passes = total >= min_cells & malignant >= min_mal)

cat("\n=== PATIENTS ELIGIBLE FOR THE FIGURE 1 BUILDS ===\n")
cat(sprintf("  >= %d total cells and >= %d malignant cells\n", min_cells, min_mal))
cat(sprintf("  %d of %d patients pass\n\n", sum(elig$passes), nrow(elig)))
if (any(!elig$passes))
  print(as.data.frame(elig %>% filter(!passes) %>%
          transmute(patient, total, malignant, sites)), row.names = FALSE)
save_tsv(elig, "SuppFig1D_eligibility", out_dir)

# The native design applied its own thresholds when it was built. If the
# patients it kept differ from the ones passing here, panel D is drawing
# a different patient set from Figure 1.
if (file.exists(native_f)) {
  nd <- tryCatch(unique(as.character(fread(native_f, select = "donor")$donor)),
                 error = function(e) NULL)
  if (is.null(nd)) {
    message("[CHECK] no donor column in ", native_f, "; panel D not checked")
  } else {
    passed <- as.character(elig$patient[elig$passes])
    only_here <- setdiff(passed, nd); only_native <- setdiff(nd, passed)
    if (!length(only_here) && !length(only_native)) {
      message("[CHECK] panel D matches the native design: ", length(nd), " patients")
    } else {
      message("[WARN] panel D and the native design disagree. Passing here only: ",
              paste(only_here, collapse = ", "), "; in native only: ",
              paste(only_native, collapse = ", "),
              ". Check --min_patient_cells and --min_patient_malignant against ",
              "the thresholds the native design was built with.")
    }
  }
} else {
  message("[CHECK] ", native_f, " not found; panel D not checked")
}

pD <- ggplot(elig, aes(total, malignant, fill = passes)) +
  geom_vline(xintercept = min_cells, linetype = "dashed",
             colour = "grey60", linewidth = 0.8) +
  geom_hline(yintercept = min_mal, linetype = "dashed",
             colour = "grey60", linewidth = 0.8) +
  geom_point(shape = 21, colour = INK, stroke = 0.7, size = 8, alpha = 0.9) +
  scale_fill_manual(values = c("TRUE" = "grey35", "FALSE" = "white"),
                    guide = "none") +
  scale_x_log10(labels = label_number(scale_cut = cut_short_scale())) +
  scale_y_log10(labels = label_number(scale_cut = cut_short_scale())) +
  base_theme() +
  labs(title = sprintf("Eligibility: %d of %d patients",
                       sum(elig$passes), nrow(elig)))

# ------------------------------------------------------------
# Save
# ------------------------------------------------------------
save_png(pA, "SuppFig1A",  8.0, 7.0, out_dir)
save_png(pB, "SuppFig1B", 16.0, 4.2, out_dir)
save_png(pC, "SuppFig1C", 16.0, 4.8, out_dir)
save_png(pD, "SuppFig1D",  6.0, 7.0, out_dir)
