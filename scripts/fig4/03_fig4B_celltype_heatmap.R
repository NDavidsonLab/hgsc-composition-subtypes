#!/usr/bin/env Rscript
# ============================================================
# Figure 4B: each leading component against composition and subtype
#
# For each of the first five PCs, the Spearman correlation between its
# scores and each inferred compartment proportion, with subtype eta
# squared in a separate column on its own scale.
#
# Panel:
#
#   Fig4B  PCs in rows, compartments in columns grouped as immune,
#          stromal and epithelial, then a Subtype column. Correlation
#          cells are outlined where |rho| >= OUTLINE_RHO, the subtype
#          column where eta squared >= OUTLINE_ETA.
#
# Outputs, written to <out_dir>:
#
#   Fig4B.png               the panel, PNG at 300 dpi
#   Fig4B_rho.tsv           Spearman rho and n for every PC and compartment
#   Fig4B_subtype_eta2.tsv  subtype eta squared for every PC shown
#
# The console log prints the correlations reported in the Results text.
#
# Usage, from the repository root (normally run through 99_run_Fig4.R):
#
#   Rscript scripts/fig4/03_fig4B_celltype_heatmap.R <merged_dir> <out_dir> [n_pcs]
#
#   n_pcs  rows shown (default 5); later components each explain under 7%
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite, dcast
  library(ggplot2)
})

# ------------------------------------------------------------
# 1. Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2)
  stop("Usage: Rscript 03_fig4B_celltype_heatmap.R <merged_dir> <out_dir> [n_pcs]")
merged_dir <- args[1]
out_dir    <- args[2]
n_pcs      <- if (length(args) >= 3) as.integer(args[3]) else 5

# ------------------------------------------------------------
# 2. Constants
# ------------------------------------------------------------
INK <- "gray10"

# Outline thresholds. The submitted Fig. 4B was drawn at |rho| >= 0.35
# (plasma cell on PC1 and endothelial cell on PC2 are outlined at about
# 0.37), while its legend gives |rho| > 0.44, the equivalent of
# R2 > 0.195. One of the two needs to change; see the Figure 4 notes.
OUTLINE_RHO <- 0.35
OUTLINE_ETA <- 0.35

RHO_LIM <- 0.7   # color scale runs from -RHO_LIM to RHO_LIM
ETA_LIM <- 0.6   # eta squared scale runs from 0 to ETA_LIM

# Compartment columns in merged_ALL.csv, their display names and groups,
# in the order drawn.
CT_ORDER <- c("T cell", "B cell", "monocyte", "dendritic cell", "mast cell",
              "plasma cell", "endothelial cell", "fibroblast", "malignant")
CT_LABEL <- c("T cell" = "T cell", "B cell" = "B cell", "monocyte" = "Monocyte",
              "dendritic cell" = "Dendritic cell", "mast cell" = "Mast cell",
              "plasma cell" = "Plasma cell", "endothelial cell" = "Endothelial cell",
              "fibroblast" = "Fibroblast", "malignant" = "Epithelial cell")
CT_GROUP <- c("T cell" = "Immune", "B cell" = "Immune", "monocyte" = "Immune",
              "dendritic cell" = "Immune", "mast cell" = "Immune",
              "plasma cell" = "Immune", "endothelial cell" = "Stromal",
              "fibroblast" = "Stromal", "malignant" = "Epithelial")

# ------------------------------------------------------------
# 3. Load and join (the same key as 02_fig4A_pca_subtype.R)
# ------------------------------------------------------------
scores_path <- file.path(out_dir, "pca_scores.tsv")
merged_path <- file.path(merged_dir, "merged_ALL.csv")
for (p in c(scores_path, merged_path)) if (!file.exists(p)) stop("Not found: ", p)

scores <- fread(scores_path)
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
if (sum(!is.na(i)) < 10) stop("Join failed.")

ct_cols <- intersect(CT_ORDER, names(merged))
if (!length(ct_cols)) stop("No compartment columns found in merged_ALL.csv")
pcs <- intersect(paste0("PC", seq_len(n_pcs)), names(scores))

# ------------------------------------------------------------
# 4. Spearman rho per PC and compartment; subtype eta squared per PC
# ------------------------------------------------------------
rho_dt <- rbindlist(lapply(pcs, function(pc) rbindlist(lapply(ct_cols, function(ct) {
  v  <- merged[[ct]][i]
  ok <- is.finite(scores[[pc]]) & is.finite(v)
  data.table(pc = pc, cell_type = ct, n = sum(ok),
             rho = suppressWarnings(cor(scores[[pc]][ok], v[ok], method = "spearman")))
}))))

eta2 <- function(y, g) {
  ok <- is.finite(y) & !is.na(g)
  y <- y[ok]; g <- droplevels(factor(g[ok]))
  sum(tapply(y, g, function(z) length(z) * (mean(z) - mean(y))^2)) / sum((y - mean(y))^2)
}
eta_dt <- data.table(pc = pcs,
                     eta2 = vapply(pcs, function(pc) eta2(scores[[pc]], merged$subtype[i]),
                                   numeric(1)))

fwrite(rho_dt, file.path(out_dir, "Fig4B_rho.tsv"), sep = "\t")
fwrite(eta_dt, file.path(out_dir, "Fig4B_subtype_eta2.tsv"), sep = "\t")

cat("\n===== SPEARMAN RHO, COMPARTMENT x PC =====\n")
print(dcast(rho_dt, cell_type ~ pc, value.var = "rho")[match(ct_cols, cell_type)])
cat("\n===== SUBTYPE ETA SQUARED PER PC =====\n")
print(eta_dt)

# ============================================================
# Panel B
#
# Group gaps are empty spacer columns rather than facets, since
# facet_grid(space = "free") cannot be combined with coord_fixed() and
# square cells are wanted.
# ============================================================
grp_of <- unname(CT_GROUP[ct_cols])
x_levels <- character(0)
for (k in seq_along(ct_cols)) {
  if (k > 1 && grp_of[k] != grp_of[k - 1]) x_levels <- c(x_levels, paste0(".gap", k))
  x_levels <- c(x_levels, ct_cols[k])
}
x_levels <- c(x_levels, ".gapS", "Subtype")
x_label  <- setNames(ifelse(x_levels %in% names(CT_LABEL), CT_LABEL[x_levels], ""), x_levels)
x_label["Subtype"] <- "Subtype"

rho_dt[, `:=`(pc = factor(pc, levels = pcs),
              cell_type = factor(cell_type, levels = x_levels))]
eta_tiles <- copy(eta_dt)[, `:=`(pc = factor(pc, levels = pcs),
                                 cell_type = factor("Subtype", levels = x_levels))]

p <- ggplot() +
  geom_tile(data = rho_dt, aes(cell_type, pc, fill = rho), color = INK, linewidth = 0.3) +
  geom_tile(data = rho_dt[is.finite(rho) & abs(rho) >= OUTLINE_RHO], aes(cell_type, pc),
            fill = NA, color = INK, linewidth = 1.1) +
  scale_fill_gradient2(low = "#1F5FA0", mid = "white", high = "#B02A55",
                       midpoint = 0, limits = c(-RHO_LIM, RHO_LIM),
                       oob = scales::squish, breaks = c(-0.6, 0, 0.6),
                       name = expression(Spearman~rho))

# The subtype column needs a second fill scale; ggnewscale provides one.
# Without it the column is drawn by transparency instead.
if (requireNamespace("ggnewscale", quietly = TRUE)) {
  p <- p + ggnewscale::new_scale_fill() +
    geom_tile(data = eta_tiles, aes(cell_type, pc, fill = eta2), color = INK, linewidth = 0.3) +
    scale_fill_gradient(low = "white", high = "#0A625C", limits = c(0, ETA_LIM),
                        oob = scales::squish, breaks = c(0, 0.3, 0.6),
                        name = expression(eta^2))
} else {
  message("[NOTE] ggnewscale not installed; subtype column drawn with transparency")
  p <- p +
    geom_tile(data = eta_tiles, aes(cell_type, pc, alpha = eta2),
              fill = "#0A625C", color = INK, linewidth = 0.3) +
    scale_alpha_continuous(range = c(0, 1), limits = c(0, ETA_LIM),
                           breaks = c(0, 0.3, 0.6), name = expression(eta^2))
}

p <- p +
  geom_tile(data = eta_tiles[eta2 >= OUTLINE_ETA], aes(cell_type, pc),
            fill = NA, color = INK, linewidth = 1.1) +
  scale_y_discrete(limits = rev(pcs)) +
  scale_x_discrete(labels = x_label, drop = FALSE) +
  coord_fixed() +
  theme_classic(base_size = 30) +
  theme(
    panel.border = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 13.2, color = INK),
    axis.text.y = element_text(size = 13.2, color = INK),
    legend.title = element_text(size = 16.5, color = INK),
    legend.text  = element_text(size = 14.7, color = INK),
    legend.key.width  = unit(0.7, "lines"),
    legend.key.height = unit(0.7, "lines"),
    legend.justification = "top",
    plot.margin = margin(6, 6, 2, 6)
  )

ggsave(file.path(out_dir, "Fig4B.png"), p,
       width = 0.44 * length(x_levels) + 3.0, height = 0.44 * length(pcs) + 3.0, dpi = 300)
message("[SAVE] ", file.path(out_dir, "Fig4B.png"))
