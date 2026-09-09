#!/usr/bin/env Rscript
# ============================================================
# Fig4 - compartment direction vectors, one panel per PC view
#
# Reproduces the Fig4C arrow panel exactly as 04_pca_plots.R draws it
# (same colours, same theme, same 5.5 x 6.5 dimensions, same arrow
# scaling), and writes a second identical panel for PC2/PC3.
#
# The second view exists because PC3 is a third compositional axis: the
# heatmap says so, but the reader never sees it, and the compartments
# separate differently there than in PC1/PC2.
#
# Each panel is saved as its own file so they can be placed
# independently.
#
# Reads:
#   <out_dir>/pca_scores.tsv
#   <out_dir>/pca_variance_explained.tsv
#   <merged_dir>/merged_ALL.csv
#
# Writes:
#   <out_dir>/Fig4_arrows_PC1_PC2.{pdf,png,tiff}
#   <out_dir>/Fig4_arrows_PC2_PC3.{pdf,png,tiff}
#   <out_dir>/Fig4_arrows_values.tsv
#
# Usage:
#   Rscript 08_pc_arrows.R <merged_dir> <out_dir>
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2)
  stop("Usage: Rscript 08_pc_arrows.R <merged_dir> <out_dir>")

merged_dir <- args[1]
out_dir    <- args[2]

message("[INFO] merged_dir = ", merged_dir)
message("[INFO] out_dir    = ", out_dir)

BUMP    <- 6
BASE_PB <- 24 + BUMP

ARROW_COLS <- c(fibroblast = "#C7A02D", monocyte = "#0073B2",
                malignant  = "#CC79A7")

canon_dataset <- function(x) {
  x <- as.character(x); x <- gsub("\\.", "_", x); x <- gsub("_eset$", "", x); trimws(x)
}

save_plot_3fmt <- function(plot, out_dir, stem, width, height,
                           dpi_png = 400, dpi_tiff = 400) {
  ggsave(file.path(out_dir, paste0(stem, ".png")), plot,
         width = width, height = height, dpi = dpi_png)
}

scores_path <- file.path(out_dir, "pca_scores.tsv")
ve_path     <- file.path(out_dir, "pca_variance_explained.tsv")
merged_path <- file.path(merged_dir, "merged_ALL.csv")
for (p in c(scores_path, ve_path, merged_path))
  if (!file.exists(p)) stop("Missing: ", p)

scores <- fread(scores_path)
ve_dt  <- fread(ve_path)
ve <- setNames(as.numeric(ve_dt$var_explained), as.character(ve_dt$PC))
merged_all <- fread(merged_path)
if (!"subtype" %in% names(merged_all)) stop("merged_ALL.csv missing subtype column.")

key_of <- function(ds, sm) paste(canon_dataset(ds), trimws(as.character(sm)), sep = "::")
scores$.key <- key_of(tstrsplit(scores$sample_key, "::", fixed = TRUE)[[1]],
                      tstrsplit(scores$sample_key, "::", fixed = TRUE)[[2]])
merged_all$.key <- key_of(merged_all$dataset, merged_all$sample)
merged_all <- merged_all[!duplicated(merged_all$.key)]
i <- match(scores$.key, merged_all$.key)
message("[JOIN] ", sum(!is.na(i)), " / ", nrow(scores), " matched")

# Restrict to rows with a subtype call, matching how 04 builds dfA - the
# backdrop and the correlations should be the same sample set as Fig4A.
keep <- !is.na(merged_all$subtype[i])
message("[INFO] tumours plotted: ", sum(keep))

find_col <- function(pats) {
  for (p in pats) {
    hit <- grep(p, names(merged_all), ignore.case = TRUE, value = TRUE)
    hit <- hit[vapply(merged_all[, ..hit], is.numeric, logical(1))]
    if (length(hit)) return(hit[1])
  }
  NA_character_
}
sel_cols <- c(fibroblast = find_col("fibro"),
              monocyte   = find_col("mono"),
              malignant  = find_col(c("malig", "epithel")))
if (any(is.na(sel_cols))) stop("Could not find all three compartment columns.")
message("[INFO] columns: ",
        paste(names(sel_cols), sel_cols, sep = "=", collapse = " ; "))

spearman_stats <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 10) return(list(rho = NA_real_, p = NA_real_))
  ct <- suppressWarnings(cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  list(rho = unname(ct$estimate), p = ct$p.value)
}

fmt_p <- function(p) {
  p <- as.numeric(p)
  ifelse(is.na(p), "NA",
         ifelse(p < 1e-3, "<1e-3", format(signif(p, 2), scientific = TRUE, trim = TRUE)))
}

pc_lab <- function(pc) paste0(pc, " (", round(100 * ve[[pc]], 1), "%)")

all_vals <- list()

make_arrow_panel <- function(px, py) {
  df <- data.frame(x = scores[[px]][keep], y = scores[[py]][keep])

  arrow_dt <- rbindlist(lapply(names(sel_cols), function(nm) {
    v <- suppressWarnings(as.numeric(merged_all[[sel_cols[[nm]]]][i]))[keep]
    s1 <- spearman_stats(df$x, v)
    s2 <- spearman_stats(df$y, v)
    data.table(label = nm, colname = sel_cols[[nm]],
               rho_x = s1$rho, p_x = s1$p, rho_y = s2$rho, p_y = s2$p)
  }))

  # Identical scaling rule to 04_pca_plots.R
  xr <- diff(range(df$x, na.rm = TRUE))
  yr <- diff(range(df$y, na.rm = TRUE))
  arrow_scale <- 0.65 * min(xr, yr)
  arrow_dt[, `:=`(x0 = 0, y0 = 0, x1 = rho_x * arrow_scale, y1 = rho_y * arrow_scale)]

  arrow_dt[, legend_lab := paste0(
    tools::toTitleCase(label), "\n",
    "\u03C1(", px, ")=", sprintf("%.2f", rho_x), ", p=", fmt_p(p_x), "\n",
    "\u03C1(", py, ")=", sprintf("%.2f", rho_y), ", p=", fmt_p(p_y))]

  arrow_dt[, label := factor(label, levels = c("fibroblast", "monocyte", "malignant"))]
  setorder(arrow_dt, label)
  all_vals[[length(all_vals) + 1]] <<- copy(arrow_dt)[, view := paste0(px, "/", py)]

  legend_map <- setNames(arrow_dt$legend_lab, as.character(arrow_dt$label))

  ggplot(df, aes(x, y)) +
    geom_point(color = "grey70", alpha = 0.55, size = 1.8) +
    geom_segment(data = arrow_dt,
                 aes(x = x0, y = y0, xend = x1, yend = y1, color = label),
                 linewidth = 2.4, arrow = arrow(length = unit(18, "pt"))) +
    scale_color_manual(values = ARROW_COLS, breaks = names(legend_map),
                       labels = unname(legend_map), drop = FALSE) +
    theme_classic(base_size = BASE_PB) +
    theme(
      panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.8),
      axis.line = element_line(linewidth = 0.6, colour = "grey10"),
      axis.ticks = element_line(linewidth = 0.6, colour = "grey10"),
      axis.text  = element_text(size = 18 + BUMP, colour = "grey10"),
      axis.title = element_text(size = 18 + BUMP, colour = "grey10"),
      legend.position = "none",
      plot.margin = margin(10, 10, 10, 10)
    ) +
    guides(color = guide_legend(override.aes = list(linewidth = 3.0))) +
    labs(x = pc_lab(px), y = pc_lab(py), color = NULL)
}

p12 <- make_arrow_panel("PC1", "PC2")
save_plot_3fmt(p12, out_dir, "Fig4D_PC1_PC2", width = 5.5, height = 6.5)
message("[SAVE] Fig4_arrows_PC1_PC2.pdf / .png / .tiff")

p23 <- make_arrow_panel("PC2", "PC3")
save_plot_3fmt(p23, out_dir, "Fig4D_PC2_PC3", width = 5.5, height = 6.5)
message("[SAVE] Fig4_arrows_PC2_PC3.pdf / .png / .tiff")

V <- rbindlist(all_vals)
fwrite(V, file.path(out_dir, "Fig4_arrows_values.tsv"), sep = "\t")
cat("\n===== ARROW DIRECTIONS (Spearman rho) =====\n")
print(V[, .(view, label, rho_x = round(rho_x, 3), rho_y = round(rho_y, 3))])
cat("\n")
message("[SAVE] ", file.path(out_dir, "Fig4_arrows_values.tsv"))