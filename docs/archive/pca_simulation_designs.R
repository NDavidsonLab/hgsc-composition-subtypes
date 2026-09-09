#!/usr/bin/env Rscript
# ============================================================
# PCA on the controlled simulation pseudobulks
#
# The question this answers:
#   Panel C showed that malignant donor identity moves subtype probability
#   at fixed composition. Figure 4 showed that real tumours carry a
#   composition-independent expression axis (PC1) that subtype labels do
#   not capture. Are these the same thing?
#
#   Projecting BOTH designs into one PCA answers it directly. If the
#   titration samples spread along one axis and the donor samples along a
#   different one, the simulation reproduces the two-axis model from real
#   tumours — composition on one axis, malignant-intrinsic variation on
#   another — and panel C stops being a problem for the paper and starts
#   being a controlled demonstration of Figure 4's second axis.
#
# Follows the Fig4 PCA conventions: gene-wise z-scoring, top-MAD gene
# selection, and the same point styling (shape 21, black outline,
# stroke 0.35), palettes, and theme.
#
# Usage:
#   Rscript pca_simulation_designs.R \
#     --titration_pseudo 2_outputs/titration_3/pseudobulks_df.csv \
#     --titration_meta   2_outputs/titration_3/metadata_df.csv \
#     --specificity_pseudo 2_outputs/specificity_eq/pseudobulks_df.csv \
#     --specificity_meta   2_outputs/specificity_eq/metadata_df.csv \
#     --out_dir results/Fig2_PCA \
#     [--top_mad 2000]
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
  library(grid)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}

tit_pseudo  <- opt("titration_pseudo")
tit_meta    <- opt("titration_meta")
spec_pseudo <- opt("specificity_pseudo")
spec_meta   <- opt("specificity_meta")
out_dir     <- opt("out_dir", "results/Fig2_PCA")
top_mad     <- as.integer(opt("top_mad", 2000))

if (is.null(tit_pseudo) && is.null(spec_pseudo))
  stop("Give at least one design's pseudobulks.")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Style, matching 04_pca_plots.R
# ------------------------------------------------------------
BUMP <- 6
BASE_P0 <- 24 + BUMP
BASE_PA <- 18 + BUMP

subtype_colors <- c(IMR = "#000000", DIF = "#CC2C7A",
                    PRO = "#00A9A5", MES = "#6E6E6E")

# same hues the Fig4C arrows use for these compartments
focal_colors <- c(
  "Fibroblast"          = "#C7A02D",
  "Myeloid.cell"        = "#0073B2",
  "Ovarian.cancer.cell" = "#CC79A7",
  "T.cell"              = "#0072B2",
  "Endothelial.cell"    = "#D55E00",
  "B.cell"              = "#56B4E9",
  "Plasma.cell"         = "#1B7837",
  "Dendritic.cell"      = "#009E73",
  "Mast.cell"           = "#66A61E"
)

design_colors <- c("Composition (titration)" = "#CC2C7A",
                   "Donor identity (fixed composition)" = "#00A9A5")

# Fig4B gradient
prop_gradient <- c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B")

theme_pca <- function(base_size = BASE_P0) {
  theme_classic(base_size = base_size) +
    theme(
      panel.border = element_rect(color = "grey30", fill = NA, linewidth = 0.8),
      axis.line   = element_line(linewidth = 0.6, colour = "grey10"),
      axis.ticks  = element_line(linewidth = 0.6, colour = "grey10"),
      axis.text   = element_text(size = 18 + BUMP, colour = "grey10"),
      axis.title  = element_text(size = 18 + BUMP, colour = "grey10"),
      legend.position = "right",
      legend.title = element_text(size = 16 + BUMP, colour = "grey10"),
      legend.text  = element_text(size = 14 + BUMP, colour = "grey10"),
      plot.margin = margin(10, 10, 10, 10),
      plot.title = element_text(size = 16 + BUMP, hjust = 0.5, face = "plain",
                                colour = "grey10")
    )
}

save_3fmt <- function(p, prefix, width, height, dpi = 400) {
  ggsave(paste0(prefix, ".pdf"),  p, width = width, height = height,
         useDingbats = FALSE)
  ggsave(paste0(prefix, ".png"),  p, width = width, height = height, dpi = dpi)
  ggsave(paste0(prefix, ".tiff"), p, width = width, height = height,
         dpi = dpi, compression = "lzw")
}

# ------------------------------------------------------------
# Helpers, as in scripts/fig4/00_helpers.R
# ------------------------------------------------------------
should_log1p <- function(mat) {
  v <- as.numeric(mat[seq_len(min(nrow(mat), 200)),
                      seq_len(min(ncol(mat), 50))])
  v <- v[is.finite(v)]
  if (!length(v)) return(FALSE)
  (mean(abs(v - round(v)) < 1e-6) > 0.8 &&
     as.numeric(quantile(v, 0.99, na.rm = TRUE)) > 50)
}

zscore_genes <- function(mat) {
  mu <- rowMeans(mat, na.rm = TRUE)
  sdv <- rowSds(mat, na.rm = TRUE)
  sdv[sdv == 0 | !is.finite(sdv)] <- NA
  z <- (mat - mu) / sdv
  z[!is.finite(z)] <- 0
  z
}

top_by_mad <- function(mat, n) {
  if (n <= 0 || n >= nrow(mat)) return(rownames(mat))
  o <- order(rowMads(mat, na.rm = TRUE), decreasing = TRUE)
  rownames(mat)[o[seq_len(n)]]
}

# ------------------------------------------------------------
# Load: pseudobulks_df.csv is samples x genes; metadata is row-aligned
# ------------------------------------------------------------
load_design <- function(pseudo_path, meta_path, label) {
  if (is.null(pseudo_path)) return(NULL)
  message("[LOAD] ", label, ": ", pseudo_path)
  p <- fread(pseudo_path)
  md <- fread(meta_path)
  if (nrow(p) != nrow(md))
    stop(label, ": ", nrow(p), " pseudobulks but ", nrow(md),
         " metadata rows — the row-aligned join is not safe.")
  md <- as.data.frame(md)
  md$design_src <- label
  md$row_id <- paste0(label, "_", seq_len(nrow(md)))
  list(expr = as.matrix(p), meta = md)
}

tit  <- load_design(tit_pseudo,  tit_meta,  "titration")
spec <- load_design(spec_pseudo, spec_meta, "specificity")

parts <- Filter(Negate(is.null), list(tit, spec))
common_genes <- Reduce(intersect, lapply(parts, function(x) colnames(x$expr)))
message("[GENES] ", length(common_genes), " shared across designs")

expr <- do.call(rbind, lapply(parts, function(x) x$expr[, common_genes, drop = FALSE]))
# designs carry different metadata columns (specificity adds
# n_donor_cells / num_cells), so fill rather than require a match
meta <- as.data.frame(rbindlist(lapply(parts, function(x) x$meta), fill = TRUE))
rownames(expr) <- meta$row_id
message("[DATA] ", nrow(expr), " pseudobulks x ", ncol(expr), " genes")

# ------------------------------------------------------------
# PCA: genes in rows for the helpers, then transpose for prcomp
# ------------------------------------------------------------
m <- t(expr)
if (should_log1p(m)) {
  message("[TRANSFORM] counts detected; applying log1p")
  m <- log1p(m)
}
keep <- top_by_mad(m, top_mad)
message("[FILTER] top ", length(keep), " genes by MAD")
m <- zscore_genes(m[keep, , drop = FALSE])

pca <- prcomp(t(m), center = FALSE, scale. = FALSE)
ve <- (pca$sdev^2) / sum(pca$sdev^2)

sc <- as.data.frame(pca$x[, 1:min(10, ncol(pca$x)), drop = FALSE])
sc$row_id <- rownames(pca$x)
df <- merge(sc, meta, by = "row_id", sort = FALSE)

df$design_lab <- factor(
  ifelse(df$design_src == "titration",
         "Composition (titration)", "Donor identity (fixed composition)"),
  levels = names(design_colors))

xlab1 <- paste0("PC1 (", round(100 * ve[1], 1), "%)")
ylab2 <- paste0("PC2 (", round(100 * ve[2], 1), "%)")
message("[PCA] PC1 ", round(100 * ve[1], 1), "%  PC2 ", round(100 * ve[2], 1),
        "%  PC3 ", round(100 * ve[3], 1), "%")

fwrite(df, file.path(out_dir, "pca_scores_simulation.tsv"), sep = "\t")
fwrite(data.table(PC = paste0("PC", seq_along(ve)), var_explained = ve),
       file.path(out_dir, "pca_variance_explained_simulation.tsv"), sep = "\t")

# ------------------------------------------------------------
# How much of each PC does each design explain?
# ------------------------------------------------------------
eta2 <- function(y, g) {
  d <- data.frame(y = y, g = factor(g))
  d <- d[is.finite(d$y) & !is.na(d$g), ]
  if (nrow(d) < 10 || length(unique(d$g)) < 2) return(NA_real_)
  ss <- summary(stats::aov(y ~ g, data = d))[[1]][["Sum Sq"]]
  if (length(ss) < 2) return(NA_real_)
  ss[1] / sum(ss, na.rm = TRUE)
}

pcs <- paste0("PC", 1:min(5, ncol(pca$x)))
rows <- list()
for (pc in pcs) {
  if (!is.null(tit)) {
    d <- df[df$design_src == "titration", ]
    for (fc in unique(d$focal_cell_type)) {
      dd <- d[d$focal_cell_type == fc, ]
      r <- suppressWarnings(cor(dd[[pc]], dd$step_value,
                                method = "spearman", use = "complete.obs"))
      rows[[length(rows) + 1]] <- data.table(
        pc = pc, driver = paste0("composition: ", fc),
        stat = "spearman rho vs step", value = round(r, 3))
    }
  }
  if (!is.null(spec)) {
    d <- df[df$design_src == "specificity", ]
    rows[[length(rows) + 1]] <- data.table(
      pc = pc, driver = "malignant donor identity",
      stat = "eta2 (variance explained)",
      value = round(eta2(d[[pc]], d$donor), 3))
  }
}
drv <- rbindlist(rows)
cat("\n=== WHAT DRIVES EACH PC ===\n")
print(as.data.frame(drv))
fwrite(drv, file.path(out_dir, "pc_drivers.tsv"), sep = "\t")

# ------------------------------------------------------------
# Panel A — both designs in one space
# ------------------------------------------------------------
set.seed(1)
dfp <- df[sample(nrow(df)), ]

pA <- ggplot(dfp, aes(PC1, PC2)) +
  geom_point(aes(fill = design_lab), shape = 21, colour = "black",
             stroke = 0.35, alpha = 0.85, size = 3.4) +
  scale_fill_manual(values = design_colors, drop = FALSE) +
  theme_pca() +
  guides(fill = guide_legend(override.aes = list(size = 5, alpha = 1),
                             ncol = 1)) +
  labs(x = xlab1, y = ylab2, fill = NULL,
       title = "Both designs, one expression space")

save_3fmt(pA, file.path(out_dir, "Fig2_PCA_A_bothDesigns"), 10.5, 6.5)

# ------------------------------------------------------------
# Panel B — titration, coloured by focal proportion
# ------------------------------------------------------------
pB <- NULL
if (!is.null(tit)) {
  d <- df[df$design_src == "titration", ]
  d$focal_cell_type <- factor(d$focal_cell_type)
  pB <- ggplot(d, aes(PC1, PC2)) +
    geom_point(aes(fill = step_value), shape = 21, colour = "grey70",
               stroke = 0.25, alpha = 0.95, size = 3.0) +
    facet_wrap(~ focal_cell_type, ncol = 3) +
    scale_fill_gradientn(colors = prop_gradient, limits = c(0, 1),
                         oob = squish) +
    theme_pca(BASE_PA) +
    theme(strip.background = element_blank(),
          strip.text = element_text(size = 11 + BUMP, colour = "grey30"),
          panel.spacing.x = unit(0.8, "lines")) +
    labs(x = xlab1, y = ylab2, fill = "Focal\nproportion",
         title = "Titration: position tracks the manipulated compartment")
  save_3fmt(pB, file.path(out_dir, "Fig2_PCA_B_titration"), 13.0, 5.5)
}

# ------------------------------------------------------------
# Panel C — specificity, coloured by donor
# ------------------------------------------------------------
pC <- NULL
if (!is.null(spec)) {
  d <- df[df$design_src == "specificity", ]
  d$donor <- factor(d$donor)
  pC <- ggplot(d, aes(PC1, PC2)) +
    geom_point(aes(fill = donor), shape = 21, colour = "black",
               stroke = 0.35, alpha = 0.9, size = 3.4) +
    scale_fill_viridis_d(option = "turbo") +
    theme_pca() +
    theme(legend.text = element_text(size = 11 + BUMP),
          legend.title = element_text(size = 13 + BUMP)) +
    guides(fill = guide_legend(override.aes = list(size = 4), ncol = 1)) +
    labs(x = xlab1, y = ylab2, fill = "Donor",
         title = "Fixed composition: position tracks malignant donor")
  save_3fmt(pC, file.path(out_dir, "Fig2_PCA_C_specificity"), 10.5, 6.5)
}

# ------------------------------------------------------------
# Combined
# ------------------------------------------------------------
if (!is.null(pB) && !is.null(pC)) {
  g <- (pA | pC) / pB + plot_layout(heights = c(1, 1))
  save_3fmt(g, file.path(out_dir, "Fig2_PCA_COMBINED"), 20.0, 12.0)
}

message("\n[SAVE] ", out_dir)
message("Read pc_drivers.tsv: if composition and donor load on DIFFERENT PCs,")
message("the simulation reproduces the two-axis model from Figure 4.")