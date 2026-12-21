#!/usr/bin/env Rscript
# ============================================================
# Figure 4E and 4F: the Figure 2 manipulations projected into the
# primary-tumor PCA
#
# Simulated tumors from two Figure 2 designs are projected onto the
# global loadings from 01_pca.R, so they sit in the same coordinate system
# as the primary tumors rather than in a PCA of their own:
#
#   titration    one compartment varied, the others at fixed ratios (4E)
#   specificity  epithelial donor varied, composition fixed at the
#                primary-cohort median (4F; 24 donors, 240 mixtures)
#
# Scaling. The global PCA z-scores every gene within each cohort before
# pooling, so the simulated tumors are treated as one more cohort: both
# designs are z-scored together, against one center and scale per gene,
# which puts their spreads on the same scale.
#
# Observed range. Titration steps run from 0 to 1, past what primary
# tumors reach. Only steps at or below the 99th percentile of that
# compartment in the primary tumors (the range shaded in Fig. 2B) enter
# the center and scale and the spread comparison; steps beyond it are
# projected with the same center and scale and drawn faintly.
#
# Spread is the standard deviation along a component of the group means:
# donor means for the specificity design, step means for each titrated
# compartment. The console log prints titration spread over donor spread
# on PC1 and PC2, the ratios reported in the Results text.
#
# Panels:
#
#   Fig4E  one panel per titrated compartment (fibroblast, monocyte,
#          epithelial cell), points filled by the titrated proportion,
#          primary tumors in gray behind
#   Fig4F  the donor design, primary tumors in gray behind
#
# Gene identifiers. The pseudobulks carry Ensembl ids and the loadings
# carry symbols. Direct symbol, direct Ensembl and mapped matches are each
# counted against the loading genes and the route with the most matches is
# used, through --gene_map, or org.Hs.eg.db or EnsDb.Hsapiens.v86 if no
# map file is given.
#
# Metadata. The pseudobulk matrices carry no mixture ids, so each design's
# metadata is joined by row order, which the simulation writes
# identically; the script stops if the row counts differ.
#
# Outputs (prefix from --out_prefix, here results/Fig4_PCA_expression/Fig4):
#
#   Fig4E.png                the titration panels, PNG at 300 dpi
#   Fig4F.png                the donor panel, PNG at 300 dpi
#   Fig4EF_spread.tsv        spread per design and component, and ratios
#   Fig4EF_projected.tsv     projected PC1 and PC2 for every mixture
#
# Usage, from the repository root (normally run through 99_run_Fig4.R):
#
#   Rscript scripts/fig4/06_fig4EF_projection.R \
#     --pca_loadings results/Fig4_PCA_expression/pca_loadings_with_genes.tsv \
#     --pca_genes    results/Fig4_PCA_expression/pca_feature_genes_common.tsv \
#     --pca_scores   results/Fig4_PCA_expression/pca_scores.tsv \
#     --pca_variance results/Fig4_PCA_expression/pca_variance_explained.tsv \
#     --gene_map     data_local/GSE180661/gene_map.tsv \
#     --specificity_pseudo data_local/simulation/specificity_q50/pseudobulks_df.csv \
#     --specificity_meta   data_local/simulation/specificity_q50/metadata_df.csv \
#     --titration_pseudo   data_local/simulation/titration_all/pseudobulks_df.csv \
#     --titration_meta     data_local/simulation/titration_all/metadata_df.csv \
#     --titr_focal   Fibroblast,Myeloid.cell,Ovarian.cancer.cell \
#     --primary      data_local/merged/merged_ALL.csv \
#     --out_prefix   results/Fig4_PCA_expression/Fig4 \
#     [--limit_q 0.99]
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite
  library(ggplot2)
  library(patchwork)    # puts the titration panels in a row
})

# ------------------------------------------------------------
# 1. Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- which(args == paste0("--", name))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else default
}

pca_loadings <- opt("pca_loadings")
pca_genes    <- opt("pca_genes")
pca_scores   <- opt("pca_scores")
pca_var      <- opt("pca_variance")
gene_map     <- opt("gene_map")
spec_pseudo  <- opt("specificity_pseudo")
spec_meta    <- opt("specificity_meta")
titr_pseudo  <- opt("titration_pseudo")
titr_meta    <- opt("titration_meta")
titr_focal   <- opt("titr_focal", "Fibroblast,Myeloid.cell,Ovarian.cancer.cell")
primary_f    <- opt("primary")
limit_q      <- as.numeric(opt("limit_q", 0.99))
out_prefix   <- opt("out_prefix", "Fig4")

PCX <- "PC1"; PCY <- "PC2"

need <- list(pca_loadings = pca_loadings, pca_genes = pca_genes,
             pca_scores = pca_scores, pca_variance = pca_var,
             specificity_pseudo = spec_pseudo, specificity_meta = spec_meta,
             titration_pseudo = titr_pseudo, titration_meta = titr_meta,
             primary = primary_f)
for (n in names(need)) {
  if (is.null(need[[n]])) stop("--", n, " is required.")
  if (!file.exists(need[[n]])) stop("Not found (--", n, "): ", need[[n]])
}
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Constants
# ------------------------------------------------------------
# Reference labels of the titrated compartments -> display names, and
# -> their column in merged_ALL.csv for the observed range.
FOCAL_LABEL <- c(Fibroblast = "Fibroblast", Myeloid.cell = "Monocyte",
                 Ovarian.cancer.cell = "Epithelial cell")
MERGED_COL  <- c(Fibroblast = "fibroblast", Myeloid.cell = "monocyte",
                 Ovarian.cancer.cell = "malignant")
lab_of <- function(f) ifelse(f %in% names(FOCAL_LABEL), FOCAL_LABEL[f], f)

norm_id  <- function(x) toupper(trimws(sub("\\.[0-9]+$", "", as.character(x))))
ens_frac <- function(x) mean(grepl("^ENSG[0-9]", trimws(as.character(x))))

# ------------------------------------------------------------
# 3. Loadings, restricted to the feature genes
#
# The identifier column that covers the most feature genes is taken as
# the symbol column; a column that is mostly Ensembl ids, if any, is kept
# for direct Ensembl matching.
# ------------------------------------------------------------
L <- as.data.frame(fread(pca_loadings))
id_cols <- names(L)[!vapply(L, is.numeric, logical(1))]
feat <- norm_id(fread(pca_genes, header = TRUE)[[1]])
sym_col <- id_cols[which.max(vapply(id_cols, function(cc) mean(feat %in% norm_id(L[[cc]])),
                                    numeric(1)))]
ens_col <- id_cols[vapply(id_cols, function(cc) ens_frac(L[[cc]]) > 0.5, logical(1))][1]
L$.gene <- as.character(L[[sym_col]])
L$.ens  <- if (!is.na(ens_col)) as.character(L[[ens_col]]) else NA_character_
L <- L[norm_id(L$.gene) %in% feat, , drop = FALSE]
message("[LOAD] loadings: ", nrow(L), " feature genes")

# ------------------------------------------------------------
# 4. Ensembl -> symbol map
# ------------------------------------------------------------
GMAP <- NULL
if (!is.null(gene_map)) {
  if (!file.exists(gene_map)) stop("--gene_map not found: ", gene_map)
  M <- as.data.frame(fread(gene_map, header = FALSE, sep = "\t"))
  ecol <- which(vapply(M, ens_frac, numeric(1)) > 0.5)[1]
  cov  <- vapply(seq_along(M), function(j) mean(norm_id(L$.gene) %in% norm_id(M[[j]])), numeric(1))
  cov[ecol] <- -1
  scol <- which.max(cov)
  # Some 10x references write the Ensembl id into the symbol column too, in
  # which case the file has no symbols to offer.
  if (!is.na(ecol) && cov[scol] >= 0.2) {
    GMAP <- data.frame(ens = norm_id(M[[ecol]]), sym = trimws(as.character(M[[scol]])))
    GMAP <- GMAP[nzchar(GMAP$sym) & !duplicated(GMAP$ens), ]
    message("[MAP] ", basename(gene_map), ": ", nrow(GMAP), " pairs, covering ",
            round(100 * cov[scol]), "% of loading genes")
  } else {
    message("[MAP] ", basename(gene_map), " has no usable symbol column")
  }
}
if (is.null(GMAP) && requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
  k <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "ENSEMBL")
  s <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = k, column = "SYMBOL",
                             keytype = "ENSEMBL", multiVals = "first")
  GMAP <- data.frame(ens = norm_id(k), sym = unname(s))
  GMAP <- GMAP[!is.na(GMAP$sym) & !duplicated(GMAP$ens), ]
  message("[MAP] org.Hs.eg.db: ", nrow(GMAP), " pairs")
}
if (is.null(GMAP) && requireNamespace("EnsDb.Hsapiens.v86", quietly = TRUE)) {
  g <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86, columns = c("gene_id", "gene_name"))
  GMAP <- data.frame(ens = norm_id(g$gene_id), sym = as.character(g$gene_name))
  GMAP <- GMAP[nzchar(GMAP$sym) & !duplicated(GMAP$ens), ]
  message("[MAP] EnsDb.Hsapiens.v86: ", nrow(GMAP), " pairs")
}

# ------------------------------------------------------------
# 5. Pseudobulks, keyed by whichever gene route matches the loadings best
# ------------------------------------------------------------
read_pseudo <- function(path) {
  m <- as.data.frame(fread(path))
  ids <- NULL
  if (!is.numeric(m[[1]])) { ids <- as.character(m[[1]]); m <- m[, -1, drop = FALSE] }
  X <- as.matrix(m)
  rownames(X) <- ids
  # mixtures in rows, genes in columns
  gene_like <- function(v) max(mean(norm_id(v) %in% norm_id(L$.gene)), ens_frac(v))
  if (!is.null(rownames(X)) && gene_like(rownames(X)) > gene_like(colnames(X))) X <- t(X)
  X
}

key_genes <- function(X, label) {
  routes  <- list(symbol_direct = norm_id(colnames(X)))
  targets <- list(symbol_direct = norm_id(L$.gene))
  if (!all(is.na(L$.ens))) {
    routes$ensembl_direct  <- norm_id(colnames(X)); targets$ensembl_direct <- norm_id(L$.ens)
  }
  if (!is.null(GMAP)) {
    routes$mapped_symbol <- norm_id(GMAP$sym[match(norm_id(colnames(X)), GMAP$ens)])
    targets$mapped_symbol <- norm_id(L$.gene)
  }
  hits <- vapply(names(routes), function(r) sum(routes[[r]] %in% targets[[r]]), integer(1))
  message("[GENES] ", label, ": ", paste(sprintf("%s %d", names(hits), hits), collapse = ", "))
  best <- names(which.max(hits))
  if (max(hits) < 50) stop(label, ": no route matches 50 loading genes")

  key <- routes[[best]]
  ok  <- !is.na(key) & nzchar(key)
  X <- X[, ok, drop = FALSE]; key <- key[ok]
  # where several ids map to one gene, keep the most variable
  o <- order(key, -apply(X, 2, var))
  X <- X[, o, drop = FALSE]; key <- key[o]
  X <- X[, !duplicated(key), drop = FALSE]; colnames(X) <- key[!duplicated(key)]
  attr(X, "route") <- best; attr(X, "target") <- targets[[best]]
  X
}

Xspec <- key_genes(read_pseudo(spec_pseudo), "specificity")
Xtitr <- key_genes(read_pseudo(titr_pseudo), "titration")
if (!identical(attr(Xspec, "route"), attr(Xtitr, "route")))
  stop("The two designs matched the loadings by different routes; they cannot share a scale.")

read_meta <- function(path, n, cols) {
  M <- as.data.frame(fread(path))
  miss <- setdiff(cols, names(M))
  if (length(miss)) stop(basename(path), " lacks: ", paste(miss, collapse = ", "))
  if (nrow(M) != n) stop(basename(path), ": ", nrow(M), " rows against ", n, " pseudobulks")
  M
}
Mspec <- read_meta(spec_meta, nrow(Xspec), "donor")
Mtitr <- read_meta(titr_meta, nrow(Xtitr), c("focal_cell_type", "step_value"))

want <- trimws(strsplit(titr_focal, ",")[[1]])
miss <- setdiff(want, unique(Mtitr$focal_cell_type))
if (length(miss)) stop("--titr_focal not in this design: ", paste(miss, collapse = ", "))
kt <- Mtitr$focal_cell_type %in% want
Xtitr <- Xtitr[kt, , drop = FALSE]; Mtitr <- Mtitr[kt, , drop = FALSE]

info <- rbind(
  data.frame(design = "specificity", group = as.character(Mspec$donor),
             focal = NA_character_, step = NA_real_),
  data.frame(design = "titration", group = NA_character_,
             focal = as.character(Mtitr$focal_cell_type), step = as.numeric(Mtitr$step_value)))
message("[DESIGNS] ", length(unique(Mspec$donor)), " donors, ", nrow(Mspec),
        " donor mixtures; ", nrow(Mtitr), " titration mixtures")

# ------------------------------------------------------------
# 6. Observed range per titrated compartment
# ------------------------------------------------------------
PM <- as.data.frame(fread(primary_f))
win <- vapply(want, function(f) {
  cc <- MERGED_COL[[f]]
  if (is.null(cc) || !cc %in% names(PM)) stop("No column for ", f, " in ", primary_f)
  unname(quantile(PM[[cc]], limit_q, na.rm = TRUE))
}, numeric(1))
cat("\n===== OBSERVED RANGE (0 to the ", 100 * limit_q, "th percentile) =====\n", sep = "")
print(data.frame(compartment = lab_of(names(win)), upper = round(win, 3)), row.names = FALSE)

info$in_window <- info$design == "specificity" |
  (!is.na(info$step) & info$step <= win[info$focal] + 1e-9)

# ------------------------------------------------------------
# 7. One shared scale, then projection
# ------------------------------------------------------------
common <- Reduce(intersect, list(colnames(Xspec), colnames(Xtitr), attr(Xspec, "target")))
Ls <- L[match(common, attr(Xspec, "target")), , drop = FALSE]
X  <- rbind(Xspec[, common, drop = FALSE], Xtitr[, common, drop = FALSE])

ctr <- colMeans(X[info$in_window, , drop = FALSE])
scl <- apply(X[info$in_window, , drop = FALSE], 2, sd)
ok  <- is.finite(scl) & scl > 0
Z <- sweep(sweep(X[, ok, drop = FALSE], 2, ctr[ok], "-"), 2, scl[ok], "/")
Z[!is.finite(Z)] <- 0
Ls <- Ls[ok, , drop = FALSE]
message("[SCALE] ", sum(ok), " genes; center and scale from ", sum(info$in_window), " mixtures")

proj <- cbind(info, x = as.numeric(Z %*% Ls[[PCX]]), y = as.numeric(Z %*% Ls[[PCY]]))
spec <- proj[proj$design == "specificity", ]
titr <- proj[proj$design == "titration", ]

S  <- as.data.frame(fread(pca_scores))
bg <- data.frame(x = S[[PCX]], y = S[[PCY]])

# ------------------------------------------------------------
# 8. Spread
# ------------------------------------------------------------
group_means <- function(d, key) aggregate(cbind(x, y) ~ k, data = transform(d, k = key), FUN = mean)
spread_row <- function(label, m) data.frame(design = label, n_means = nrow(m),
                                            sd_PC1 = sd(m$x), sd_PC2 = sd(m$y))

tw <- titr[titr$in_window, ]
sp <- rbind(
  spread_row("Donor identity", group_means(spec, spec$group)),
  do.call(rbind, lapply(want, function(f) {
    d <- tw[tw$focal == f, ]
    spread_row(paste0("Titration, ", lab_of(f)), group_means(d, d$step))
  })),
  spread_row("Titration, three compartments", group_means(tw, paste(tw$focal, tw$step))))
sp$ratio_to_donor_PC1 <- sp$sd_PC1 / sp$sd_PC1[1]
sp$ratio_to_donor_PC2 <- sp$sd_PC2 / sp$sd_PC2[1]

cat("\n===== SPREAD ALONG PC1 AND PC2 (SD of group means) =====\n")
print(cbind(sp[1:2], round(sp[-(1:2)], 3)), row.names = FALSE)
pooled <- sp[nrow(sp), ]
cat(sprintf("\n  titration spread / donor spread: %.2f on PC1, %.2f on PC2\n",
            pooled$ratio_to_donor_PC1, pooled$ratio_to_donor_PC2))
cat(sprintf("  donor spread, PC2 / PC1: %.2f\n\n", sp$sd_PC2[1] / sp$sd_PC1[1]))
fwrite(sp, paste0(out_prefix, "EF_spread.tsv"), sep = "\t")

out <- proj[, c("design", "group", "focal", "step", "in_window", "x", "y")]
names(out)[6:7] <- c(PCX, PCY)
fwrite(out, paste0(out_prefix, "EF_projected.tsv"), sep = "\t")

# ============================================================
# Panels E and F
#
# Every panel shares one x and y range, so differences in spread are not
# differences in zoom.
# ============================================================
V <- as.data.frame(fread(pca_var))
pc_lab <- function(pc) paste0(pc, " (", round(100 * V$var_explained[V$PC == pc], 1), "%)")

pad  <- function(r) r + c(-1, 1) * diff(r) * 0.04
xlim <- pad(range(c(bg$x, proj$x))); ylim <- pad(range(c(bg$y, proj$y)))

theme_proj <- function(base_size = 22) {
  theme_classic(base_size = base_size) +
    theme(
      panel.border = element_rect(fill = NA, color = "gray40", linewidth = 0.6),
      axis.line    = element_line(linewidth = 0.6, color = "gray40"),
      axis.ticks   = element_line(linewidth = 0.6, color = "gray40"),
      axis.ticks.length = unit(2.5, "pt"),
      axis.text    = element_text(size = base_size * 0.70, color = "gray20"),
      axis.title   = element_text(size = base_size * 0.80, color = "gray20"),
      plot.title   = element_text(size = base_size * 0.80, face = "plain",
                                  hjust = 0.5, color = "black"),
      legend.title = element_text(size = base_size * 0.75, color = "gray20"),
      legend.text  = element_text(size = base_size * 0.70, color = "gray20"),
      legend.key.width  = unit(0.8, "lines"),
      legend.key.height = unit(0.8, "lines"),
      plot.margin  = margin(6, 6, 6, 6)
    )
}

# Primary tumors in gray behind every panel.
base_panel <- function(title) {
  ggplot() +
    geom_point(data = bg, aes(x, y), color = "gray78", alpha = 0.55, size = 1.1) +
    coord_cartesian(xlim = xlim, ylim = ylim) +
    labs(x = pc_lab(PCX), y = pc_lab(PCY), title = title) +
    theme_proj()
}

# One titration panel: steps beyond the observed range faint, steps
# inside it full, both filled by the titrated proportion.
titr_panel <- function(d, title) {
  base_panel(title) +
    geom_point(data = d[!d$in_window, ], aes(x, y, fill = step), shape = 21,
               color = "gray55", stroke = 0.2, alpha = 0.25, size = 2.4) +
    geom_point(data = d[d$in_window, ], aes(x, y, fill = step), shape = 21,
               color = "black", stroke = 0.3, alpha = 0.9, size = 2.4) +
    scale_fill_gradient(low = "#F0F0F0", high = "#08519C", name = "Proportion",
                        limits = c(0, 1))
}

pE <- wrap_plots(lapply(want, function(f) titr_panel(titr[titr$focal == f, ], lab_of(f))),
                 nrow = 1) +
  plot_layout(guides = "collect") & theme(legend.position = "right")
ggsave(paste0(out_prefix, "E.png"), pE, width = 3.3 * length(want) + 1.2, height = 3.9, dpi = 300)

pF <- base_panel("Epithelial donor varied") +
  geom_point(data = spec, aes(x, y), shape = 21, fill = "gray25", color = "black",
             stroke = 0.3, alpha = 0.9, size = 2.4)
ggsave(paste0(out_prefix, "F.png"), pF, width = 4.5, height = 3.9, dpi = 300)

message("[SAVE] ", out_prefix, "E.png, ", out_prefix, "F.png and the EF tables")
