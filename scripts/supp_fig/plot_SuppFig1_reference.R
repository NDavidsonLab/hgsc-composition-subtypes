#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 1: the single-cell reference and its annotation
#
# One idea: what the reconstituted tumours in Figure 1 are made of, and
# which patients could be reconstituted at all.
#
# Panels:
#   A  cells per compartment across the whole reference
#   B  cells per patient, stacked by compartment
#   C  counted composition per patient, sorted by epithelial fraction
#   D  which patients clear the thresholds for the Figure 1 builds
#
# There is no embedding panel: the reference object carries no obsm, and
# computing a UMAP over 337,768 cells to colour it by nine labels would
# add a figure without adding a fact.
#
# Aesthetics follow the main figures: INK grey furniture, panel borders,
# shape 21 points, celltype_colors from plot_helpers.R.
#
# Usage:
#   Rscript plot_SuppFig1_reference.R \
#     --cells   2_outputs/sc_cells.tsv \
#     --out_prefix results/SuppFig1 \
#     [--min_patient_cells 500] [--min_patient_malignant 200]
#
# --cells is the TSV written by extract_sc_metadata.py: cell_id, label,
# patient, site. The two thresholds must match what simulate_designs.py
# was run with, or panel D describes a different patient set than Fig. 1.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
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

# reference label -> the names used in the paper
REF_TO_DISPLAY <- c(
  "Ovarian.cancer.cell" = "Epithelial cell",
  "Fibroblast"          = "Fibroblast",
  "Myeloid.cell"        = "Monocyte",
  "T.cell"              = "T cell",
  "B.cell"              = "B cell",
  "Endothelial.cell"    = "Endothelial cell",
  "Plasma.cell"         = "Plasma cell",
  "Dendritic.cell"      = "Dendritic cell",
  "Mast.cell"           = "Mast cell"
)
# stacking order: the compartments that carry the argument first
CT_ORDER <- c("Epithelial cell", "Fibroblast", "Monocyte", "T cell",
              "Endothelial cell", "Plasma cell", "B cell",
              "Dendritic cell", "Mast cell")

# plot_helpers.R keys its palette on "Malignant cell"; the paper calls the
# same compartment "Epithelial cell". Copy the colour across rather than
# editing the shared helper, which the main figures also use.
if (!is.null(celltype_colors) && "Malignant cell" %in% names(celltype_colors))
  celltype_colors[["Epithelial cell"]] <- celltype_colors[["Malignant cell"]]

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
cells_f    <- opt("cells")
out_prefix <- opt("out_prefix", "SuppFig1")
min_cells  <- as.integer(opt("min_patient_cells", 500))
min_mal    <- as.integer(opt("min_patient_malignant", 200))

if (is.null(cells_f)) stop("--cells is required")
if (!file.exists(cells_f)) stop("Not found: ", cells_f)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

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
# Load and annotate
# ------------------------------------------------------------
cl <- as.data.frame(fread(cells_f))
message("[LOAD] ", nrow(cl), " cells")

cl$ct <- unname(REF_TO_DISPLAY[as.character(cl$label)])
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
fwrite(ct_n, paste0(out_prefix, "A_compartment_counts.tsv"), sep = "\t")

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

fwrite(per_pat, paste0(out_prefix, "BC_per_patient.tsv"), sep = "\t")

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
fwrite(elig, paste0(out_prefix, "D_eligibility.tsv"), sep = "\t")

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
save_all(pA, paste0(out_prefix, "A_compartments"),  8.0,  7.0)
save_all(pB, paste0(out_prefix, "B_cells"),        16.0,  4.2)
save_all(pC, paste0(out_prefix, "C_composition"),  16.0,  4.8)
save_all(pD, paste0(out_prefix, "D_eligibility"),   6.0,  7.0)

top <- (pA | pD) + plot_layout(widths = c(1, 0.8))
g <- top / pB / pC + plot_layout(heights = c(1.4, 0.7, 0.8))
save_all(g, paste0(out_prefix, "_assembled"), 18.0, 15.0)