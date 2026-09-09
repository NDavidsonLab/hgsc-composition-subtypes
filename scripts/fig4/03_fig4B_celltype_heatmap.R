#!/usr/bin/env Rscript
# ============================================================
# Fig4 panel D - how composition and subtype distribute across the PCs
#
# One panel that answers the question the scatter panels cannot: not
# "is PC1 compositional" but "where does composition live, and where
# does subtype live". PCs down the side, cell types across, Spearman rho
# in the cells, and a subtype eta^2 column on its own scale.
#
# Reads:
#   <out_dir>/pca_scores.tsv                (01_pca_loadings_ALL.R)
#   <out_dir>/pca_variance_explained.tsv    (01_pca_loadings_ALL.R)
#   <merged_dir>/merged_ALL.csv
#
# Writes:
#   <out_dir>/Fig4D_PC_celltype_subtype_heatmap.{pdf,png,tiff}
#   <out_dir>/Fig4D_PC_celltype_rho.tsv
#   <out_dir>/Fig4D_PC_subtype_eta2.tsv
#
# Usage:
#   Rscript 05_pc_celltype_heatmap.R <merged_dir> <out_dir> [n_pcs]
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2)
  stop("Usage: Rscript 05_pc_celltype_heatmap.R <merged_dir> <out_dir> [n_pcs]")

merged_dir <- args[1]
out_dir    <- args[2]
n_pcs      <- if (length(args) >= 3) as.integer(args[3]) else 5

message("[INFO] merged_dir = ", merged_dir)
message("[INFO] out_dir    = ", out_dir)
message("[INFO] n_pcs      = ", n_pcs)

# ----------------------------
# Style
#
# Font sizes are set as fractions of BASE. The cell-type labels are the
# longest strings and sit vertically under a fixed-width grid, so they
# get the smallest multiplier - anything larger collides with the
# neighbouring column at this canvas size.
# ----------------------------
BUMP <- 6
BASE <- 24 + BUMP

F_XTEXT  <- BASE * 0.44   # cell-type labels (vertical, longest)
F_YTEXT  <- BASE * 0.44   # PC labels
F_LEGT   <- BASE * 0.55   # legend titles
F_LEGX   <- BASE * 0.49   # legend text

save_plot_3fmt <- function(plot, out_dir, stem, width, height,
                           dpi_png = 400, dpi_tiff = 400) {
  ggsave(file.path(out_dir, paste0(stem, ".png")), plot,
         width = width, height = height, dpi = dpi_png)
}

canon_dataset <- function(x) {
  x <- as.character(x); x <- gsub("\\.", "_", x); x <- gsub("_eset$", "", x); trimws(x)
}

# ----------------------------
# Load and join, using the same canonical key as 04
# ----------------------------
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
scores$.key     <- key_of(tstrsplit(scores$sample_key, "::", fixed = TRUE)[[1]],
                          tstrsplit(scores$sample_key, "::", fixed = TRUE)[[2]])
merged_all$.key <- key_of(merged_all$dataset, merged_all$sample)
merged_all <- merged_all[!duplicated(merged_all$.key)]

i <- match(scores$.key, merged_all$.key)
message("[JOIN] ", sum(!is.na(i)), " / ", nrow(scores), " scores matched to merged_ALL")
if (sum(!is.na(i)) < 10) stop("Join failed.")

# ----------------------------
# Cell-type columns, grouped immune -> stromal -> epithelial
# ----------------------------
CT_ORDER <- c("T cell", "B cell", "monocyte", "dendritic cell", "mast cell",
              "plasma cell", "endothelial cell", "fibroblast", "malignant")
CT_LABEL <- c("T cell" = "T cell", "B cell" = "B cell", "monocyte" = "Monocyte",
              "dendritic cell" = "Dendritic cell", "mast cell" = "Mast cell",
              "plasma cell" = "Plasma cell",
              "endothelial cell" = "Endothelial cell",
              "fibroblast" = "Fibroblast", "malignant" = "Epithelial cell")
CT_GROUP <- c("T cell" = "Immune", "B cell" = "Immune", "monocyte" = "Immune",
              "dendritic cell" = "Immune", "mast cell" = "Immune",
              "plasma cell" = "Immune",
              "endothelial cell" = "Stromal", "fibroblast" = "Stromal",
              "malignant" = "Epithelial")

ct_cols <- intersect(CT_ORDER, names(merged_all))
ct_cols <- ct_cols[vapply(merged_all[, ..ct_cols], is.numeric, logical(1))]
if (!length(ct_cols)) stop("No cell-type proportion columns found in merged_ALL.csv")
message("[INFO] cell types: ", paste(ct_cols, collapse = ", "))

pcs <- paste0("PC", seq_len(n_pcs))
pcs <- pcs[pcs %in% names(scores)]

# ----------------------------
# Spearman rho, PC x cell type
# ----------------------------
rho_dt <- rbindlist(lapply(pcs, function(pc) {
  rbindlist(lapply(ct_cols, function(ct) {
    v <- merged_all[[ct]][i]
    ok <- is.finite(scores[[pc]]) & is.finite(v)
    r <- if (sum(ok) >= 10)
      suppressWarnings(cor(scores[[pc]][ok], v[ok], method = "spearman")) else NA_real_
    data.table(pc = pc, cell_type = ct, rho = r, n = sum(ok))
  }))
}))

# ----------------------------
# Subtype eta^2 per PC
# ----------------------------
eta2 <- function(y, g) {
  ok <- is.finite(y) & !is.na(g)
  y <- y[ok]; g <- droplevels(factor(g[ok]))
  if (nlevels(g) < 2) return(NA_real_)
  sum(tapply(y, g, function(z) length(z) * (mean(z) - mean(y))^2)) / sum((y - mean(y))^2)
}
st <- merged_all$subtype[i]
eta_dt <- data.table(pc = pcs,
                     eta2 = vapply(pcs, function(pc) eta2(scores[[pc]], st), numeric(1)))

fwrite(rho_dt, file.path(out_dir, "Fig4D_PC_celltype_rho.tsv"), sep = "\t")
fwrite(eta_dt, file.path(out_dir, "Fig4D_PC_subtype_eta2.tsv"), sep = "\t")

cat("\n===== PC x CELL TYPE (Spearman rho) =====\n")
print(dcast(rho_dt, cell_type ~ pc, value.var = "rho")[match(ct_cols, cell_type)])
cat("\n===== SUBTYPE eta^2 PER PC =====\n")
print(eta_dt)
cat("\n")

# ----------------------------
# Plot
# ----------------------------
pc_lab <- setNames(pcs, pcs)

rho_dt[, pc := factor(pc, levels = pcs)]
eta_dt[, pc := factor(pc, levels = pcs)]

# Group gaps are made with empty spacer columns rather than facets:
# facet_grid(space = "free") cannot be combined with coord_fixed(), and
# square cells matter more here than the facet machinery.
grp_of <- unname(CT_GROUP[ct_cols])
x_levels <- character(0); prev <- NA
for (k in seq_along(ct_cols)) {
  if (!is.na(prev) && grp_of[k] != prev)
    x_levels <- c(x_levels, paste0(".gap", k))
  x_levels <- c(x_levels, ct_cols[k]); prev <- grp_of[k]
}
X_LABEL <- setNames(ifelse(x_levels %in% names(CT_LABEL),
                           CT_LABEL[x_levels], ""), x_levels)
x_levels <- c(x_levels, ".gapS", "Subtype")
X_LABEL <- c(X_LABEL, .gapS = "", Subtype = "Subtype")
rho_dt[, cell_type := factor(as.character(cell_type), levels = x_levels)]

theme_hm <- function(base_size = BASE) {
  theme_classic(base_size = base_size) +
    theme(
      panel.border = element_blank(),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      axis.ticks.length = unit(0, "pt"),
      axis.title = element_blank(),
      legend.title = element_text(size = F_LEGT, colour = "grey10"),
      legend.text = element_text(size = F_LEGX, colour = "grey10"),
      legend.key.width = unit(0.7, "lines"),
      legend.key.height = unit(0.7, "lines"),
      plot.margin = margin(6, 6, 2, 6)
    )
}

RHO_LIM <- 0.7
HL <- 0.35     # |rho| above which a cell is outlined

rho_dt[, highlight := is.finite(rho) & abs(rho) >= HL]

eta_tiles <- copy(eta_dt)
eta_tiles[, cell_type := factor("Subtype", levels = x_levels)]

p <- ggplot() +
  geom_tile(data = rho_dt, aes(cell_type, pc, fill = rho),
            colour = "grey10", linewidth = 0.3) +
  geom_tile(data = rho_dt[highlight == TRUE], aes(cell_type, pc),
            fill = NA, colour = "grey10", linewidth = 1.1) +
  scale_fill_gradient2(low = "#1F5FA0", mid = "white", high = "#B02A55",
                       midpoint = 0, limits = c(-RHO_LIM, RHO_LIM),
                       oob = scales::squish, breaks = c(-0.6, 0, 0.6),
                       name = expression(Spearman~rho))

if (requireNamespace("ggnewscale", quietly = TRUE)) {
  p <- p + ggnewscale::new_scale_fill() +
    geom_tile(data = eta_tiles, aes(cell_type, pc, fill = eta2),
              colour = "grey10", linewidth = 0.3) +
    geom_tile(data = eta_tiles[eta2 >= 0.35], aes(cell_type, pc),
              fill = NA, colour = "grey10", linewidth = 1.1) +
    scale_fill_gradient(low = "white", high = "#0A625C",
                        limits = c(0, 0.6), oob = scales::squish,
                        breaks = c(0, 0.3, 0.6), name = expression(eta^2))
} else {
  message("[NOTE] ggnewscale not installed; subtype column drawn with alpha")
  p <- p +
    geom_tile(data = eta_tiles, aes(cell_type, pc, alpha = eta2),
              fill = "#0A625C", colour = "grey10", linewidth = 0.3) +
    geom_tile(data = eta_tiles[eta2 >= 0.35], aes(cell_type, pc),
              fill = NA, colour = "grey10", linewidth = 1.1) +
    scale_alpha_continuous(range = c(0, 1), limits = c(0, 0.6),
                           breaks = c(0, 0.3, 0.6), name = expression(eta^2))
}

p <- p +
  scale_y_discrete(labels = pc_lab, limits = rev(pcs)) +
  scale_x_discrete(labels = X_LABEL, drop = FALSE) +
  coord_fixed() +
  theme_hm() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                   size = F_XTEXT, colour = "grey10"),
        axis.text.y = element_text(size = F_YTEXT, colour = "grey10"),
        legend.justification = "top")

save_plot_3fmt(p, out_dir, "Fig4B",
               width = 0.44 * length(x_levels) + 3.0,
               height = 0.44 * length(pcs) + 3.0)

message("[SAVE] Fig4D_PC_celltype_subtype_heatmap.pdf / .png / .tiff")
message("[SAVE] Fig4D_PC_celltype_rho.tsv, Fig4D_PC_subtype_eta2.tsv")