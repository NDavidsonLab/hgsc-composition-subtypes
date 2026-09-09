#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 2: every compartment against every subtype in the
# reconstituted tumours
#
# One idea: the three pairings shown in Figure 1B are the ones that carry
# signal, and this shows the other thirty-three so the selection is not
# taken on trust.
#
# Nine compartments against four subtype probabilities, one point per
# patient, R2 annotated. Panels clearing the threshold are drawn in the
# compartment colour with a black outline, fit line and bold label; the
# rest are grey and faded. Same grammar as Fig. 2F and 2G, so a reader
# who has learned to read those panels can read these.
#
# Composition is counted from the cell annotations, not inferred, so
# nothing here depends on deconvolution.
#
# Usage:
#   Rscript plot_SuppFig2_compartment_grid.R \
#     --native_merged results/BuDDI_ConsensusOV_merged_native.csv \
#     --native_meta   2_outputs/native/metadata_df.csv \
#     --out_prefix    results/SuppFig2 \
#     [--donor_subset 2_outputs/epithelial/metadata_df.csv] \
#     [--r2_threshold 0.195]
#
# --donor_subset restricts to the patients Figure 1 uses, normally the
# epithelial design's metadata, so the two figures describe the same 39.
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
  "Fibroblast"          = "Fibroblast",
  "Myeloid.cell"        = "Monocyte",
  "Ovarian.cancer.cell" = "Epithelial cell",
  "Malignant cell"      = "Epithelial cell",
  "Monocytes"           = "Monocyte",
  "T.cell"              = "T cell",
  "B.cell"              = "B cell",
  "Endothelial.cell"    = "Endothelial cell",
  "Plasma.cell"         = "Plasma cell",
  "Dendritic.cell"      = "Dendritic cell",
  "Mast.cell"           = "Mast cell"
)
display_focal <- function(x) {
  out <- unname(FOCAL_DISPLAY[as.character(x)])
  ifelse(is.na(out), as.character(x), out)
}

CT_ORDER <- c("Epithelial cell", "Fibroblast", "Endothelial cell",
              "Monocyte", "T cell", "B cell", "Plasma cell",
              "Dendritic cell", "Mast cell")

if (!is.null(celltype_colors) && "Malignant cell" %in% names(celltype_colors))
  celltype_colors[["Epithelial cell"]] <- celltype_colors[["Malignant cell"]]

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
nat_merged   <- opt("native_merged")
nat_meta     <- opt("native_meta")
donor_subset <- opt("donor_subset", NULL)
out_prefix   <- opt("out_prefix", "SuppFig2")
r2_thresh    <- as.numeric(opt("r2_threshold", 0.195))

if (is.null(nat_merged) || is.null(nat_meta))
  stop("--native_merged and --native_meta are required")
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
      panel.spacing = unit(1.6, "lines"),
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
# Load, joining metadata by position
# ------------------------------------------------------------
m  <- as.data.frame(fread(nat_merged))
md <- as.data.frame(fread(nat_meta)); md$id <- seq_len(nrow(md))
if (length(unique(m$id)) != nrow(md))
  stop(length(unique(m$id)), " pseudobulks but ", nrow(md),
       " metadata rows; the positional join is not safe.")

d <- m %>%
  mutate(values_ov = suppressWarnings(as.numeric(values_ov)),
         cell_type_proportion = suppressWarnings(as.numeric(cell_type_proportion))) %>%
  filter(is.finite(values_ov)) %>%
  left_join(md, by = "id") %>%
  apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
  filter(!is.na(subtype))

if (!is.null(donor_subset)) {
  if (!file.exists(donor_subset)) stop("Not found: ", donor_subset)
  ds <- as.data.frame(fread(donor_subset))
  keep <- unique(as.character(ds$donor))
  before <- length(unique(d$donor))
  d <- d %>% filter(donor %in% keep)
  message("[SUBSET] ", length(unique(d$donor)), " of ", before,
          " patients retained")
}

prob <- d %>% distinct(id, subtype, .keep_all = TRUE) %>%
  group_by(donor, subtype) %>%
  summarise(prob = mean(values_ov), .groups = "drop") %>%
  mutate(subtype = factor(as.character(subtype), levels = subtype_levels))

comp <- d %>% distinct(id, cell_type, .keep_all = TRUE) %>%
  group_by(donor, cell_type) %>%
  summarise(proportion = mean(cell_type_proportion), .groups = "drop") %>%
  filter(is.finite(proportion)) %>%
  mutate(ct = display_focal(as.character(cell_type))) %>%
  group_by(donor, ct) %>%
  summarise(proportion = sum(proportion), .groups = "drop")

message("[DATA] ", length(unique(prob$donor)), " patients, ",
        length(unique(comp$ct)), " compartments")

comp$ct <- factor(comp$ct, levels = CT_ORDER)

long <- comp %>% inner_join(prob, by = "donor",
                            relationship = "many-to-many") %>%
  filter(is.finite(proportion), is.finite(prob))

stats <- long %>% group_by(ct, subtype) %>%
  summarise(n = n(),
            r2 = summary(lm(prob ~ proportion))$r.squared,
            slope = coef(lm(prob ~ proportion))[2],
            rho = suppressWarnings(cor(proportion, prob, method = "spearman")),
            p = summary(lm(prob ~ proportion))$coefficients[2, 4],
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         lab = sprintf("R\u00B2 = %.3f", r2),
         pass = r2 > r2_thresh)

cat("\n=== COUNTED COMPARTMENT vs SUBTYPE PROBABILITY ===\n")
cat("  BH-adjusted across all pairs tested\n\n")
print(as.data.frame(stats %>% arrange(desc(r2)) %>%
        transmute(compartment = ct, subtype, n, r2 = round(r2, 3),
                  rho = round(rho, 3), p = signif(p, 3),
                  p_adj = signif(p_adj, 3))), row.names = FALSE)
fwrite(stats, paste0(out_prefix, "_stats.tsv"), sep = "\t")
fwrite(long,  paste0(out_prefix, "_values.tsv"), sep = "\t")

# ------------------------------------------------------------
# The grid, built panel by panel
#
# facet_grid cannot give each panel its own x limit and its own R2
# styling at once, so each of the 36 panels is a plot and they are
# assembled with patchwork, exactly as the Figure 2F and 2G grid is
# built. That also keeps the three-tick x axis scaled to each
# compartment's own range.
# ------------------------------------------------------------
round_up <- function(x, step) ceiling(x / step) * step
# Two labelled ticks per panel, the midpoint and the top. Zero is dropped:
# with nine columns the 0.00 labels collide with the panel to their left,
# and the panel border already marks the origin.
three_ticks <- function(xmax_raw) {
  if (!is.finite(xmax_raw) || xmax_raw <= 0) xmax <- 1
  else if (xmax_raw <= 0.1) xmax <- round_up(xmax_raw, 0.02)
  else xmax <- round_up(xmax_raw, 0.05)
  c(xmax / 2, xmax)
}

one_panel <- function(ct, st, show_y) {
  d <- long %>% filter(ct == !!ct, subtype == !!st)
  srow <- stats %>% filter(ct == !!ct, subtype == !!st)

  x_breaks <- three_ticks(suppressWarnings(max(d$proportion, na.rm = TRUE)))
  xmax <- max(x_breaks)   # panel still spans 0 to xmax; only the label is gone

  is_pop  <- isTRUE(srow$pass[1])
  # darker than the Fig. 2F grey60 so faded panels still read on the page
  outline <- if (is_pop) "black" else "grey45"
  # the fit line is drawn darker and heavier than the point outline: at
  # this panel size a grey45 dashed line disappears against the fill
  line_col <- if (is_pop) "black" else "grey20"
  alpha_pt <- if (is_pop) 1.0 else 0.75

  fill_col <- celltype_colors[[as.character(ct)]]
  if (is.null(fill_col) || is.na(fill_col)) fill_col <- "grey60"
  # panels clearing the threshold get a darker version of the compartment
  # colour and larger points, so the ones the text calls out are legible
  # from across the page rather than only on inspection
  darken <- function(hex, f = 0.78) {
    v <- col2rgb(hex)[, 1] * f
    rgb(v[1], v[2], v[3], maxColorValue = 255)
  }
  if (is_pop) fill_col <- darken(fill_col)
  pt_size <- if (is_pop) 8.5 else 6.5

  ggplot(d, aes(proportion, prob)) +
    geom_point(fill = fill_col, shape = 21, colour = outline,
               stroke = 0.7, alpha = alpha_pt, size = pt_size) +
    geom_smooth(method = "lm", se = FALSE, colour = line_col,
                linetype = "dashed", linewidth = 3.2) +
    geom_label(inherit.aes = FALSE, x = Inf, y = Inf,
               label = srow$lab[1], hjust = 1.05, vjust = 1.15, size = 10.5,
               colour = if (is_pop) INK else "grey40",
               fill = "white", alpha = 0.85, label.size = 0,
               fontface = if (is_pop) "bold" else "plain") +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(expand = c(0, 0), breaks = x_breaks,
                       labels = label_number(accuracy = 0.01)) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1),
                       labels = label_number(accuracy = 0.01)) +
    theme_scatter_facets(base_size = 20) +
    # compartment titles are added by hand on the assembled figure
    labs(x = NULL, y = NULL) +
    theme(panel.border = element_rect(fill = NA, colour = "black",
                                      linewidth = 1),
          axis.line = element_line(linewidth = 1, colour = "black"),
          axis.ticks = element_line(linewidth = 1.2, colour = "black"),
          axis.text.y = if (show_y) element_text(size = 31, colour = INK)
                        else element_blank(),
          axis.ticks.y = if (show_y) element_line(linewidth = 1.2,
                                                  colour = "black")
                         else element_blank(),
          axis.text.x = element_text(size = 31, colour = INK),
          # space between panels comes from the per-plot margin, since
          # patchwork lays these out as separate plots rather than facets
          plot.margin = margin(16, 34, 16, 26))
}

# four rows, one per subtype, nine columns, one per compartment
panels <- list()
for (i in seq_along(subtype_levels)) {
  st <- subtype_levels[i]
  for (j in seq_along(CT_ORDER)) {
    panels[[length(panels) + 1]] <-
      one_panel(CT_ORDER[j], st, show_y = (j == 1))
  }
}

pA <- wrap_plots(panels, nrow = length(subtype_levels),
                 ncol = length(CT_ORDER))

save_all(pA, paste0(out_prefix, "_grid"), 40.0, 19.0)