# ============================================================
# Supplementary figures: shared helpers
#
# Sourced by every R script in scripts/supp_fig; not run on its own. Holds
# what the scripts share: where inputs live, how compartment names become
# the paper's names, how a subtype table is read, how a panel is saved, and
# the compartment-by-subtype grid used in Figs. S2, S7, S9 and S10.
#
# Also sources scripts/plot_helpers.R (beside this file or one level up)
# for the subtype and compartment palettes.
#
# All paths are relative to the repository root, which is where the
# scripts are run from. SEED = 302 is used wherever anything is random.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(patchwork)
})

.sd <- local({
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
.helpers <- c(file.path(.sd, "plot_helpers.R"), file.path(dirname(.sd), "plot_helpers.R"))
.hit <- .helpers[file.exists(.helpers)]
if (!length(.hit))
  stop("plot_helpers.R not found in ", paste(unique(dirname(.helpers)), collapse = " or "))
source(.hit[1])

SEED <- 302
INK  <- "gray20"

PATHS <- list(
  sim_data    = "data_local/simulation",
  sim_results = "results/simulation",
  merged_all  = "data_local/deconvolution/merged/merged_ALL.csv",
  out_dir     = "results/supp_fig"
)
subtypes_path <- function(design)
  file.path(PATHS$sim_results, paste0("subtypes_", design, ".csv"))

# ------------------------------------------------------------
# Arguments: --name value
# ------------------------------------------------------------
opt <- function(n, d = NULL) {
  args <- commandArgs(trailingOnly = TRUE)
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}

need_file <- function(f, built_by) {
  if (!file.exists(f)) stop("Not found: ", f, "\n  It is built by ", built_by, ".",
                            call. = FALSE)
  invisible(f)
}

# ------------------------------------------------------------
# Compartment names
#
# Three vocabularies meet in these figures: the simulation's labels
# (Ovarian.cancer.cell, Myeloid.cell), the deconvolution reference's
# (Malignant cell, Monocyte), and the primary merged file's columns
# (malignant, monocyte). to_display() maps any of them to the paper's
# names; anything outside the nine compartments becomes NA.
# ------------------------------------------------------------
.CT_KEY <- c(
  "ovarian cancer cell" = "Epithelial cell", "malignant cell" = "Epithelial cell",
  "malignant"           = "Epithelial cell", "epithelial cell" = "Epithelial cell",
  "epithelial"          = "Epithelial cell",
  "fibroblast"          = "Fibroblast",
  "myeloid cell"        = "Monocyte",        "monocyte" = "Monocyte",
  "t cell"              = "T cell",
  "b cell"              = "B cell",
  "endothelial cell"    = "Endothelial cell", "endothelial" = "Endothelial cell",
  "plasma cell"         = "Plasma cell",
  "dendritic cell"      = "Dendritic cell",
  "mast cell"           = "Mast cell"
)
to_display <- function(x) {
  k <- tolower(trimws(gsub("[._]+", " ", as.character(x))))
  k <- sub("s$", "", k)                      # plurals
  unname(.CT_KEY[k])
}

# display name -> column in merged_ALL.csv
BULK_COL <- c(
  "Epithelial cell" = "malignant", "Fibroblast" = "fibroblast",
  "Monocyte" = "monocyte", "T cell" = "T cell", "B cell" = "B cell",
  "Endothelial cell" = "endothelial cell", "Plasma cell" = "plasma cell",
  "Dendritic cell" = "dendritic cell", "Mast cell" = "mast cell"
)

# plot_helpers.R keys its palette on "Malignant cell"; the paper calls the
# same compartment "Epithelial cell". Copy the color across rather than
# editing the shared helper, which the main figures also use.
if (exists("celltype_colors") && !is.null(celltype_colors) &&
    "Malignant cell" %in% names(celltype_colors))
  celltype_colors[["Epithelial cell"]] <- celltype_colors[["Malignant cell"]]

# ------------------------------------------------------------
# Subtype tables
#
# Each results/simulation/subtypes_<design>.csv is self-contained: one row
# per mixture per compartment per subtype, with the design metadata, the
# call and its margin alongside. No metadata file is joined.
#
# `ct` is the paper's compartment name and `cell_type_raw` the label as
# written, both taken before apply_hgsc_factors touches cell_type, so
# neither depends on how that helper recodes compartments. Group and
# deduplicate on these, not on cell_type.
# ------------------------------------------------------------
load_subtypes <- function(path, label,
                          need = c("id", "cell_type", "subtype", "values_ov")) {
  need_file(path, "the simulation pipeline (simulation/snakemake)")
  m <- as.data.frame(fread(path))
  miss <- setdiff(need, names(m))
  if (length(miss))
    stop(label, " (", path, ") is missing: ", paste(miss, collapse = ", "),
         ". Rebuild it with the current run_consensusov.R, which carries the ",
         "design metadata into the output.", call. = FALSE)

  m$values_ov <- suppressWarnings(as.numeric(m$values_ov))
  if ("cell_type_proportion" %in% names(m))
    m$cell_type_proportion <- suppressWarnings(as.numeric(m$cell_type_proportion))
  m$ct <- to_display(m$cell_type)
  m$cell_type_raw <- as.character(m$cell_type)
  m <- m[is.finite(m$values_ov), , drop = FALSE]
  m <- apply_hgsc_factors(m, subtype_col = "subtype", celltype_col = "cell_type")
  m <- m[!is.na(m$subtype), , drop = FALSE]
  message("[LOAD] ", label, ": ", length(unique(m$id)), " mixtures")
  m
}

# ------------------------------------------------------------
# Output: PNG at 300 dpi, named by figure and panel
# ------------------------------------------------------------
save_png <- function(p, name, w, h, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(out_dir, paste0(name, ".png"))
  ggsave(f, p, width = w, height = h, units = "in", dpi = 300)
  message("[SAVE] ", f)
}

save_tsv <- function(x, name, out_dir) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(out_dir, paste0(name, ".tsv"))
  fwrite(x, f, sep = "\t")
  invisible(f)
}

# ------------------------------------------------------------
# Compartment by subtype grid (Fig. S2, S7, S9, S10)
#
# One plot per panel, assembled with patchwork: facet_grid cannot give
# each panel its own x range and its own emphasis at once. Panels whose
# R2 clears the threshold are drawn in a darker compartment color with a
# black outline, fit line and bold label; the rest are faded.
#
# long:  one row per observation, with columns ct, subtype, proportion, prob
# dense: FALSE for a few dozen points per panel (S2), TRUE for hundreds to
#        thousands (S7, S9, S10), where small translucent points let the
#        density carry the shape
# ------------------------------------------------------------
GRID_ORDER <- c("Epithelial cell", "Fibroblast", "Endothelial cell",
                "Monocyte", "T cell", "B cell", "Plasma cell",
                "Dendritic cell", "Mast cell")

# lm would drop a constant predictor and leave no slope row to index, so
# a panel with no spread in x returns NA instead of failing the figure
.fit1 <- function(x, y) {
  ok <- is.finite(x) & is.finite(y); x <- x[ok]; y <- y[ok]
  if (length(x) < 3 || sd(x) == 0 || sd(y) == 0)
    return(c(r2 = NA_real_, slope = NA_real_, p = NA_real_))
  s <- summary(lm(y ~ x))
  c(r2 = s$r.squared, slope = s$coefficients[2, 1], p = s$coefficients[2, 4])
}

grid_stats <- function(long, r2_thresh, label = NULL) {
  st <- long %>% group_by(ct, subtype) %>%
    summarize(n = n(),
              r2 = .fit1(proportion, prob)[["r2"]],
              slope = .fit1(proportion, prob)[["slope"]],
              rho = suppressWarnings(cor(proportion, prob, method = "spearman")),
              p = .fit1(proportion, prob)[["p"]],
              .groups = "drop") %>%
    mutate(p_adj = p.adjust(p, method = "BH"),
           lab = ifelse(is.na(r2), "R\u00B2 = NA", sprintf("R\u00B2 = %.3f", r2)),
           pass = !is.na(r2) & r2 > r2_thresh)
  if (!is.null(label)) {
    cat("\n=== ", toupper(label), " ===\n", sep = "")
    cat("  BH-adjusted across all pairs tested\n\n")
    print(as.data.frame(st %>% arrange(desc(r2)) %>%
            transmute(compartment = ct, subtype, n, r2 = round(r2, 3),
                      rho = round(rho, 3), p = signif(p, 3),
                      p_adj = signif(p_adj, 3))), row.names = FALSE)
  }
  st
}

.darken <- function(hex, f = 0.78) {
  v <- col2rgb(hex)[, 1] * f
  rgb(v[1], v[2], v[3], maxColorValue = 255)
}

# Two labeled ticks per panel, the midpoint and the top. Zero is dropped:
# with nine columns the 0.00 labels collide with the panel to their left,
# and the panel border already marks the origin.
.two_ticks <- function(xmax_raw) {
  xmax <- if (!is.finite(xmax_raw) || xmax_raw <= 0) 1
          else if (xmax_raw <= 0.1) ceiling(xmax_raw / 0.02) * 0.02
          else ceiling(xmax_raw / 0.05) * 0.05
  c(xmax / 2, xmax)
}

grid_panel <- function(long, stats, cc, st, show_y, colors, dense) {
  d <- long[long$ct == cc & long$subtype == st, , drop = FALSE]
  srow <- stats[stats$ct == cc & stats$subtype == st, , drop = FALSE]

  x_breaks <- .two_ticks(suppressWarnings(max(d$proportion, na.rm = TRUE)))
  xmax <- max(x_breaks)   # the panel still spans 0 to xmax

  is_pop <- isTRUE(srow$pass[1])
  if (dense) {
    outline <- if (is_pop) "black" else "gray60"
    line_col <- outline
    alpha_pt <- if (is_pop) 0.75 else 0.35
    pt_size  <- if (is_pop) 7.6 else 5.8
    line_w   <- 1.6
  } else {
    # darker than gray60 so faded panels still read on the page, and a
    # heavier fit line, which at this size otherwise vanishes in the fill
    outline <- if (is_pop) "black" else "gray45"
    line_col <- if (is_pop) "black" else "gray20"
    alpha_pt <- if (is_pop) 1.0 else 0.75
    pt_size  <- if (is_pop) 8.5 else 6.5
    line_w   <- 3.2
  }
  fill_col <- unname(colors[as.character(cc)])
  if (is.null(fill_col) || is.na(fill_col)) fill_col <- "gray60"
  if (is_pop) fill_col <- .darken(fill_col)

  p <- ggplot(d, aes(proportion, prob)) +
    geom_point(fill = fill_col, shape = 21, color = outline,
               stroke = 0.7, alpha = alpha_pt, size = pt_size)
  if (nrow(d) >= 3 && isTRUE(stats::sd(d$proportion) > 0))
    p <- p + geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                         color = line_col, linetype = "dashed",
                         linewidth = line_w)
  p +
    geom_label(inherit.aes = FALSE, x = Inf, y = Inf,
               label = if (nrow(srow)) srow$lab[1] else "",
               hjust = 1.05, vjust = 1.15, size = 10.5,
               color = if (is_pop) INK else "gray40",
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
    theme(panel.border = element_rect(fill = NA, color = "black", linewidth = 1),
          axis.line = element_line(linewidth = 1, color = "black"),
          axis.ticks = element_line(linewidth = 1.2, color = "black"),
          axis.text.y = if (show_y) element_text(size = 31, color = INK)
                        else element_blank(),
          axis.ticks.y = if (show_y) element_line(linewidth = 1.2, color = "black")
                         else element_blank(),
          axis.text.x = element_text(size = 31, color = INK),
          # spacing comes from the per-plot margin, since patchwork lays
          # these out as separate plots rather than facets
          plot.margin = margin(16, 34, 16, 26))
}

# four rows, one per subtype; one column per compartment in `cts` that is
# present in the data
compartment_grid <- function(long, stats, cts = GRID_ORDER,
                             colors = unlist(celltype_colors), dense = TRUE) {
  long <- as.data.frame(long); stats <- as.data.frame(stats)
  long$ct <- as.character(long$ct);   stats$ct <- as.character(stats$ct)
  long$subtype <- as.character(long$subtype)
  stats$subtype <- as.character(stats$subtype)
  cts <- cts[cts %in% unique(long$ct)]
  panels <- list()
  for (st in subtype_levels)
    for (j in seq_along(cts))
      panels[[length(panels) + 1]] <-
        grid_panel(long, stats, cts[j], st, show_y = (j == 1),
                   colors = colors, dense = dense)
  wrap_plots(panels, nrow = length(subtype_levels), ncol = length(cts))
}