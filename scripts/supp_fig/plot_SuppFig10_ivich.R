#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 10: the same tumors against an expanded
# deconvolution reference
#
# One idea: what changes when the reference resolves fourteen cell types
# instead of nine. The Schildkraut cohort is deconvolved against the
# Ivich reference, which splits NK cell and ILC out of T cell, macrophage
# out of monocyte and pDC out of dendritic cell, and adds adipocyte.
#
# Panels:
#   A  the nine compartments shared with the primary reference, in the
#      order used throughout the paper, so the grid can be read against
#      Fig. S9
#   B  the five compartments the expanded reference adds
#
# Both panels are four subtype rows in the grammar of Fig. S2, S7 and S9.
# Cell type colours are those of the Ivich reference.
#
# Usage:
#   Rscript plot_SuppFig10_ivich.R \
#     --merged   data_local/merged/merged_ALL.csv \
#     --ivich    data/instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx \
#     --out_prefix results/SuppFig10 \
#     [--cohort SCHILDKRAUT] [--sheet 1] [--r2_threshold 0.195]
#
# --merged supplies the subtype probabilities, restricted to the cohort
# named by --cohort. --ivich supplies the fourteen proportions, matched
# by sample id.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
  library(readxl)
  library(stringr)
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

# the Ivich reference's own order and colours
IVICH_LEVELS <- c(
  "T cell", "B cell", "Plasma cell", "NK cell", "ILC", "Monocyte",
  "Macrophage", "Dendritic cell", "pDC", "Mast cell", "Endothelial cell",
  "Fibroblast", "Adipocyte", "Malignant cell"
)
IVICH_COLORS <- c(
  "T cell"           = "#08306B",
  "B cell"           = "#08519C",
  "Plasma cell"      = "#2171B5",
  "NK cell"          = "#4292C6",
  "ILC"              = "#6BAED6",
  "Monocyte"         = "#9ECAE1",
  "Macrophage"       = "#006D2C",
  "Dendritic cell"   = "#31A354",
  "pDC"              = "#74C476",
  "Mast cell"        = "#A1D99B",
  "Endothelial cell" = "#D55E00",
  "Fibroblast"       = "#C9A000",
  "Adipocyte"        = "#BDBDBD",
  "Malignant cell"   = "#CC79A7"
)
# the nine shared with the primary reference, in the order used in Fig. S2,
# S7 and S9, then the five the expanded reference adds
SHARED <- c("Malignant cell", "Fibroblast", "Endothelial cell", "Monocyte",
            "T cell", "B cell", "Plasma cell", "Dendritic cell", "Mast cell")
ADDED  <- c("Macrophage", "NK cell", "ILC", "pDC", "Adipocyte")

celltype_colors <- IVICH_COLORS

normalize_celltype <- function(x) {
  x <- str_squish(str_replace_all(str_replace_all(x, "_", " "), "\\.", " "))
  x <- str_replace(x, regex("^t\\s*cells?$", ignore_case = TRUE), "T cell")
  x <- str_replace(x, regex("^b\\s*cells?$", ignore_case = TRUE), "B cell")
  x <- str_replace(x, regex("^plasma\\s*cells?$", ignore_case = TRUE), "Plasma cell")
  x <- str_replace(x, regex("^nk\\s*cells?$", ignore_case = TRUE), "NK cell")
  x <- str_replace(x, regex("^ilc(s)?$", ignore_case = TRUE), "ILC")
  x <- str_replace(x, regex("^monocytes?$", ignore_case = TRUE), "Monocyte")
  x <- str_replace(x, regex("^macrophages?$", ignore_case = TRUE), "Macrophage")
  x <- str_replace(x, regex("^dendritic\\s*cells?$|^dc$", ignore_case = TRUE), "Dendritic cell")
  x <- str_replace(x, regex("^pdc$", ignore_case = TRUE), "pDC")
  x <- str_replace(x, regex("^mast\\s*cells?$", ignore_case = TRUE), "Mast cell")
  x <- str_replace(x, regex("^endothelial\\s*cells?$", ignore_case = TRUE), "Endothelial cell")
  x <- str_replace(x, regex("^fibroblasts?$", ignore_case = TRUE), "Fibroblast")
  x <- str_replace(x, regex("^adipocytes?$", ignore_case = TRUE), "Adipocyte")
  str_replace(x, regex("^epithelial\\s*cells?$|^malignant\\s*cells?$", ignore_case = TRUE), "Malignant cell")
}

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
merged_in  <- opt("merged")
ivich_in   <- opt("ivich")
cohort_pick<- opt("cohort", "SCHILDKRAUT")
cohort_col <- opt("cohort_col", "dataset")
sheet_in   <- opt("sheet", NULL)
out_prefix <- opt("out_prefix", "SuppFig10")
r2_thresh  <- as.numeric(opt("r2_threshold", 0.195))

if (is.null(merged_in) || is.null(ivich_in))
  stop("--merged and --ivich are both required")
for (f in c(merged_in, ivich_in)) if (!file.exists(f)) stop("Not found: ", f)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

SUB_COLS <- c("IMR", "DIF", "PRO", "MES")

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
# Subtype probabilities, from the merged file
# ------------------------------------------------------------
m <- as.data.frame(fread(merged_in))
if (!all(SUB_COLS %in% names(m)))
  stop(merged_in, ": needs columns ", paste(SUB_COLS, collapse = ", "))
id_col <- intersect(c("sample", "sample_global", "id"), names(m))[1]
if (is.na(id_col)) stop(merged_in, ": no sample id column found")

sub <- m
if (cohort_col %in% names(m) && !is.null(cohort_pick))
  sub <- sub[toupper(as.character(sub[[cohort_col]])) == toupper(cohort_pick), ]
sub <- sub %>% transmute(id = as.character(.data[[id_col]]),
                         across(all_of(SUB_COLS)))
message("[SUBTYPE] ", nrow(sub), " tumors from ", cohort_pick,
        " (id column: ", id_col, ")")

# ------------------------------------------------------------
# Ivich proportions
# ------------------------------------------------------------
ext <- tolower(tools::file_ext(ivich_in))
iv <- if (ext %in% c("xlsx", "xls")) {
  if (is.null(sheet_in)) {
    as.data.frame(read_excel(ivich_in))
  } else {
    as.data.frame(read_excel(ivich_in, sheet = sheet_in))
  }
} else {
  as.data.frame(fread(ivich_in))
}
iv <- iv[, colSums(!is.na(iv)) > 0, drop = FALSE]
names(iv)[1] <- "id"
iv$id <- as.character(iv$id)
names(iv)[-1] <- normalize_celltype(names(iv)[-1])

have <- intersect(IVICH_LEVELS, names(iv))
missing <- setdiff(IVICH_LEVELS, have)
if (length(missing))
  message("[IVICH] not in the table: ", paste(missing, collapse = ", "))
message("[IVICH] ", nrow(iv), " tumors, ", length(have), " cell types")

# merged_ALL carries "Sample_18341X11" where the InstaPrism sheet carries
# "18341X11", so both sides are stripped to the bare identifier before
# joining rather than editing either file
bare_id <- function(x) sub("^Sample[_-]?", "", as.character(x))
sub$id_join <- bare_id(sub$id)
iv$id_join  <- bare_id(iv$id)

d <- inner_join(sub, iv[, c("id_join", have)], by = "id_join")
if (!nrow(d))
  stop("No samples shared between the two tables after stripping the ",
       "'Sample_' prefix. merged uses e.g. '", sub$id[1],
       "', the sheet uses e.g. '", iv$id[1], "'.")
only_merged <- setdiff(sub$id_join, iv$id_join)
only_sheet  <- setdiff(iv$id_join, sub$id_join)
message("[JOIN] ", nrow(d), " tumors matched; ", length(only_merged),
        " only in merged, ", length(only_sheet), " only in the sheet")

long_all <- d %>%
  pivot_longer(all_of(have), names_to = "ct", values_to = "proportion") %>%
  pivot_longer(all_of(SUB_COLS), names_to = "subtype", values_to = "prob") %>%
  mutate(subtype = factor(subtype, levels = subtype_levels)) %>%
  filter(is.finite(proportion), is.finite(prob))

stats_all <- long_all %>% group_by(ct, subtype) %>%
  summarise(n = n(),
            r2 = summary(lm(prob ~ proportion))$r.squared,
            slope = coef(lm(prob ~ proportion))[2],
            rho = suppressWarnings(cor(proportion, prob, method = "spearman")),
            p = summary(lm(prob ~ proportion))$coefficients[2, 4],
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         lab = sprintf("R\u00B2 = %.3f", r2),
         pass = r2 > r2_thresh)

cat("\n=== EXPANDED REFERENCE, ALL CELL TYPES ===\n")
print(as.data.frame(stats_all %>% arrange(desc(r2)) %>%
        transmute(cell_type = ct, subtype, n, r2 = round(r2, 3),
                  rho = round(rho, 3), p_adj = signif(p_adj, 3))),
      row.names = FALSE)
fwrite(stats_all, paste0(out_prefix, "_stats.tsv"), sep = "\t")

# ------------------------------------------------------------
# The grid, built panel by panel
# ------------------------------------------------------------
round_up <- function(x, step) ceiling(x / step) * step
three_ticks <- function(xmax_raw) {
  if (!is.finite(xmax_raw) || xmax_raw <= 0) { xmax <- 1
  } else if (xmax_raw <= 0.1) { xmax <- round_up(xmax_raw, 0.02)
  } else { xmax <- round_up(xmax_raw, 0.05) }
  c(xmax / 2, xmax)
}

one_panel <- function(cc, st, show_y, long, stats) {
  d <- long %>% filter(ct == cc, subtype == st)
  srow <- stats %>% filter(ct == cc, subtype == st)

  x_breaks <- three_ticks(suppressWarnings(max(d$proportion, na.rm = TRUE)))
  xmax <- max(x_breaks)

  is_pop  <- isTRUE(srow$pass[1])
  outline <- if (is_pop) "black" else "grey60"
  line_col <- if (is_pop) "black" else "grey60"
  alpha_pt <- if (is_pop) 0.75 else 0.35

  fill_col <- celltype_colors[[as.character(cc)]]
  if (is.null(fill_col) || is.na(fill_col)) fill_col <- "grey60"
  darken <- function(hex, f = 0.78) {
    v <- col2rgb(hex)[, 1] * f
    rgb(v[1], v[2], v[3], maxColorValue = 255)
  }
  if (is_pop) fill_col <- darken(fill_col)
  pt_size <- if (is_pop) 7.6 else 5.8

  ggplot(d, aes(proportion, prob)) +
    geom_point(fill = fill_col, shape = 21, colour = outline,
               stroke = 0.7, alpha = alpha_pt, size = pt_size) +
    geom_smooth(method = "lm", se = FALSE, colour = line_col,
                linetype = "dashed", linewidth = 1.6) +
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
    # cell type titles are added by hand on the assembled figure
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
          plot.margin = margin(16, 34, 16, 26))
}

build_block <- function(cts, long, stats) {
  cts <- cts[cts %in% unique(as.character(long$ct))]
  panels <- list()
  for (i in seq_along(subtype_levels)) {
    st <- subtype_levels[i]
    for (j in seq_along(cts)) {
      panels[[length(panels) + 1]] <-
        one_panel(cts[j], st, show_y = (j == 1), long, stats)
    }
  }
  list(plot = wrap_plots(panels, nrow = length(subtype_levels),
                         ncol = length(cts)),
       n = length(cts))
}

shared <- build_block(SHARED, long_all, stats_all)
added  <- build_block(ADDED,  long_all, stats_all)

cat("\n=== PANEL ORDER ===\n")
cat("  A, shared with the primary reference: ",
    paste(SHARED[SHARED %in% unique(as.character(long_all$ct))],
          collapse = ", "), "\n", sep = "")
cat("  B, added by the expanded reference:   ",
    paste(ADDED[ADDED %in% unique(as.character(long_all$ct))],
          collapse = ", "), "\n\n", sep = "")

save_all(shared$plot, paste0(out_prefix, "A_shared"),
         4.45 * shared$n, 19.0)
save_all(added$plot,  paste0(out_prefix, "B_added"),
         4.45 * added$n, 19.0)

# One object, the five added cell types below the nine shared ones, with a
# gap between the blocks so they read as two grids rather than one
# fourteen-column row.
g <- shared$plot / plot_spacer() / added$plot +
  plot_layout(heights = c(1, 0.10, 1))
save_all(g, paste0(out_prefix, "_assembled"), 4.45 * shared$n, 40.0)