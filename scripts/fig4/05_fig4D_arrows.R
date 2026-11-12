#!/usr/bin/env Rscript
# ============================================================
# Figure 4D: directions of increasing compartment proportion in PC space
#
# For fibroblast, monocyte and epithelial cell, an arrow from the origin
# whose coordinates are the Spearman correlations of that proportion with
# the two components shown, scaled to the extent of the tumors so it is
# visible against them.
#
# Panels:
#
#   Fig4D_PC1_PC2  the PC1-PC2 plane
#   Fig4D_PC2_PC3  the PC2-PC3 plane, since PC3 carries a further
#                  fibroblast against epithelial contrast
#
# Gray points are the tumors with a subtype call, the same set as Fig. 4A.
# Arrow colors are near matches to the compartment colors of Fig. 1
# (#C9A000, #0072B2, #CC79A7); the first two differ by a shade.
#
# Outputs, written to <out_dir>:
#
#   Fig4D_PC1_PC2.png, Fig4D_PC2_PC3.png   PNG at 300 dpi
#   Fig4D_values.tsv   per plane and compartment: rho and p with each axis
#
# Usage, from the repository root (normally run through 99_run_Fig4.R):
#
#   Rscript scripts/fig4/05_fig4D_arrows.R <merged_dir> <out_dir>
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite
  library(ggplot2)
  library(grid)         # arrow(), unit()
})

# ------------------------------------------------------------
# 1. Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("Usage: Rscript 05_fig4D_arrows.R <merged_dir> <out_dir>")
merged_dir <- args[1]
out_dir    <- args[2]

# ------------------------------------------------------------
# 2. Constants
# ------------------------------------------------------------
INK <- "gray10"

# merged_ALL.csv column -> arrow color
ARROWS <- c(fibroblast = "#C7A02D", monocyte = "#0073B2", malignant = "#CC79A7")

# Arrow length: correlations are multiplied by this share of the smaller
# axis range of the tumors.
ARROW_SCALE <- 0.65

# ------------------------------------------------------------
# 3. Load and join (the same key as 02_fig4A_pca_subtype.R)
# ------------------------------------------------------------
scores_path <- file.path(out_dir, "pca_scores.tsv")
ve_path     <- file.path(out_dir, "pca_variance_explained.tsv")
merged_path <- file.path(merged_dir, "merged_ALL.csv")
for (p in c(scores_path, ve_path, merged_path)) if (!file.exists(p)) stop("Not found: ", p)

scores <- fread(scores_path)
ve_dt  <- fread(ve_path)
ve     <- setNames(ve_dt$var_explained, ve_dt$PC)
merged <- fread(merged_path)

canon_dataset <- function(x) {
  x <- as.character(x); x <- gsub("\\.", "_", x); x <- gsub("_eset$", "", x); trimws(x)
}
key_of <- function(ds, sm) paste(canon_dataset(ds), trimws(as.character(sm)), sep = "::")
scores$.key <- key_of(sub("::.*$", "", scores$sample_key), sub("^.*::", "", scores$sample_key))
merged$.key <- key_of(merged$dataset, merged$sample)
merged <- merged[!duplicated(merged$.key)]
i <- match(scores$.key, merged$.key)
message("[JOIN] ", sum(!is.na(i)), " of ", nrow(scores), " tumors matched to merged_ALL")

# tumors with a subtype call, as in Fig. 4A
keep <- !is.na(merged$subtype[i])
missing_cols <- setdiff(names(ARROWS), names(merged))
if (length(missing_cols)) stop("merged_ALL.csv lacks: ", paste(missing_cols, collapse = ", "))

pc_lab <- function(pc) paste0(pc, " (", round(100 * ve[[pc]], 1), "%)")

# ============================================================
# Panel D, one plane at a time
# ============================================================
make_arrow_panel <- function(px, py) {
  df <- data.frame(x = scores[[px]][keep], y = scores[[py]][keep])

  arrows <- rbindlist(lapply(names(ARROWS), function(ct) {
    v  <- merged[[ct]][i][keep]
    cx <- suppressWarnings(cor.test(df$x, v, method = "spearman", exact = FALSE))
    cy <- suppressWarnings(cor.test(df$y, v, method = "spearman", exact = FALSE))
    data.table(plane = paste0(px, "/", py), compartment = ct,
               rho_x = unname(cx$estimate), p_x = cx$p.value,
               rho_y = unname(cy$estimate), p_y = cy$p.value)
  }))
  scl <- ARROW_SCALE * min(diff(range(df$x)), diff(range(df$y)))
  arrows[, `:=`(xend = rho_x * scl, yend = rho_y * scl,
                compartment = factor(compartment, levels = names(ARROWS)))]

  p <- ggplot(df, aes(x, y)) +
    geom_point(color = "gray70", alpha = 0.55, size = 1.8) +
    geom_segment(data = arrows, aes(x = 0, y = 0, xend = xend, yend = yend,
                                    color = compartment),
                 linewidth = 2.4, arrow = arrow(length = unit(18, "pt"))) +
    scale_color_manual(values = ARROWS, guide = "none") +
    theme_classic(base_size = 30) +
    theme(
      panel.border = element_rect(color = "gray30", fill = NA, linewidth = 0.8),
      axis.line  = element_line(linewidth = 0.6, color = INK),
      axis.ticks = element_line(linewidth = 0.6, color = INK),
      axis.text  = element_text(size = 24, color = INK),
      axis.title = element_text(size = 24, color = INK),
      plot.margin = margin(10, 10, 10, 10)
    ) +
    labs(x = pc_lab(px), y = pc_lab(py))

  list(plot = p, values = arrows)
}

d12 <- make_arrow_panel("PC1", "PC2")
d23 <- make_arrow_panel("PC2", "PC3")
ggsave(file.path(out_dir, "Fig4D_PC1_PC2.png"), d12$plot, width = 5.5, height = 6.5, dpi = 300)
ggsave(file.path(out_dir, "Fig4D_PC2_PC3.png"), d23$plot, width = 5.5, height = 6.5, dpi = 300)

V <- rbind(d12$values, d23$values)
fwrite(V, file.path(out_dir, "Fig4D_values.tsv"), sep = "\t")
cat("\n===== ARROW COORDINATES (Spearman rho) =====\n")
print(V[, .(plane, compartment, rho_x = round(rho_x, 3), rho_y = round(rho_y, 3))])
message("[SAVE] Fig4D_PC1_PC2.png, Fig4D_PC2_PC3.png, Fig4D_values.tsv in ", out_dir)
