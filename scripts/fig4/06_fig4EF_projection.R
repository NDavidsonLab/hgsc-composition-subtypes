#!/usr/bin/env Rscript
# ============================================================
# Figure 4: what generates PC1?
#
# Figure 4 establishes two axes in the real-tumour expression PCA:
#   PC2 - the epithelial-stromal composition axis, which consensusOV reads
#   PC1 - larger (35.5% of variance), uncoupled from composition and
#         from subtype. Unnamed.
#
# This names it, by projecting the Fig. 2 simulations into the same
# coordinate system as the real tumours rather than into a PCA of their
# own. Two designs, two predictions:
#
#   titration    varies composition, holds malignant identity fixed
#                -> should spread along PC2
#   specificity  varies malignant identity, holds composition fixed
#                -> should spread along PC1, if PC1 is malignant-intrinsic
#
# If both land on the same axis, or specificity lands on PC2, the link
# does not hold. Read the eta^2 / rho block before deciding.
#
# Gene identifiers: the simulation carries Ensembl, the Fig4 loadings
# carry symbols. Rather than assume which column of a map file holds
# which namespace, this script scores every candidate pairing against
# the actual loading genes and uses whichever matches best. Pass
# --gene_map if the loadings file has no Ensembl column of its own.
#
# Usage (from /work/Fig3_Snakemake_TEST):
#   F4=results/Fig4_PCA_expression
#   SIM=../Fig2_BuDDI_simulation/snakemake
#
#   Rscript scripts/plot_Fig4_projection.R \
#     --pca_loadings $F4/pca_loadings_with_genes.tsv \
#     --pca_genes    $F4/pca_feature_genes_common.tsv \
#     --pca_scores   $F4/pca_scores.tsv \
#     --gene_map     /work/Fig2_BuDDI_simulation/0_data/part_3/features.tsv.gz \
#     --specificity_pseudo $SIM/2_outputs/specificity_q50/pseudobulks_df.csv \
#     --specificity_meta   $SIM/2_outputs/specificity_q50/metadata_df.csv \
#     --titration_pseudo   $SIM/2_outputs/titration_3/pseudobulks_df.csv \
#     --titration_meta     $SIM/titration_all/metadata_df.csv \
#     --titr_focal "Fibroblast,Myeloid.cell,Ovarian.cancer.cell" \
#     --out_prefix results/Fig4_projection
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
has_patchwork <- requireNamespace("patchwork", quietly = TRUE)
if (has_patchwork) suppressPackageStartupMessages(library(patchwork))

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
helpers <- file.path(get_script_dir(), "plot_helpers.R")
if (file.exists(helpers)) try(source(helpers), silent = TRUE)

INK  <- "grey10"
RULE <- "grey15"

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}

pca_loadings <- opt("pca_loadings")
pca_genes    <- opt("pca_genes")
pca_scores   <- opt("pca_scores")
scale_stats  <- opt("scale_stats", NULL)
gene_map     <- opt("gene_map", NULL)

spec_pseudo  <- opt("specificity_pseudo")
spec_meta    <- opt("specificity_meta")
titr_pseudo  <- opt("titration_pseudo", NULL)
titr_meta    <- opt("titration_meta", NULL)
spec_group   <- opt("spec_group", NULL)   # override: donor column name
titr_group   <- opt("titr_group", NULL)   # override: proportion column name
# Which compartments panel E draws. The titration design varies all nine
# in one run; the figure shows the three the rest of Fig 4 focuses on.
# Names are the reference's own, not the display names.
titr_focal   <- opt("titr_focal", NULL)

pcx <- opt("pcx", "PC1")
pcy <- opt("pcy", "PC2")
out_prefix <- opt("out_prefix", "results/Fig4_projection")
pca_var    <- opt("pca_variance", NULL)   # pca_variance_explained.tsv, for axis labels
spec_merged <- opt("specificity_merged", NULL)

stopifnot(!is.null(pca_loadings), !is.null(spec_pseudo))
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

norm_id <- function(x) toupper(trimws(sub("\\.[0-9]+$", "", as.character(x))))
ens_frac <- function(x) mean(grepl("^ENSG[0-9]", trimws(as.character(x))))

# ------------------------------------------------------------
# Loadings. Detect the symbol column and, if present, an Ensembl column.
# pca_loadings_with_genes.tsv often carries both, in which case no
# external map is needed at all.
# ------------------------------------------------------------
L <- as.data.frame(fread(pca_loadings))
if (!all(c(pcx, pcy) %in% names(L))) stop("Loadings lack ", pcx, "/", pcy)

char_cols <- names(L)[!vapply(L, is.numeric, logical(1))]
if (!length(char_cols)) stop("No identifier column in ", pca_loadings)

L_ens_col <- NULL
for (cc in char_cols) if (ens_frac(L[[cc]]) > 0.5) { L_ens_col <- cc; break }

sym_candidates <- setdiff(char_cols, L_ens_col)
L_sym_col <- if (length(sym_candidates)) sym_candidates[1] else char_cols[1]

if (!is.null(pca_genes) && file.exists(pca_genes)) {
  keep <- norm_id(fread(pca_genes, header = TRUE)[[1]])
  best <- 0
  for (cc in char_cols) {
    cov <- mean(keep %in% norm_id(L[[cc]]))
    if (cov > best) { best <- cov; L_sym_col <- cc }
  }
  L$.gene <- as.character(L[[L_sym_col]])
  L <- L[norm_id(L$.gene) %in% keep, , drop = FALSE]
  message("[PROJ] loadings: ", nrow(L), " Fig4 feature genes ",
          "(symbol column '", L_sym_col, "')")
} else {
  L$.gene <- as.character(L[[L_sym_col]])
}
L$.ens <- if (!is.null(L_ens_col)) as.character(L[[L_ens_col]]) else NA_character_
if (!is.null(L_ens_col))
  message("[PROJ] loadings also carry an Ensembl column ('", L_ens_col,
          "') - will try direct Ensembl matching first")

# ------------------------------------------------------------
# Gene map. Every column is a candidate; the one scored best against the
# loading genes wins. This avoids assuming the file's column order.
# ------------------------------------------------------------
GMAP <- NULL
if (!is.null(gene_map)) {
  if (!file.exists(gene_map)) stop("--gene_map not found: ", gene_map)
  M <- as.data.frame(fread(gene_map, header = FALSE, sep = "\t"))
  if (ncol(M) < 2) M <- as.data.frame(fread(gene_map, header = TRUE))
  if (ncol(M) < 2) stop("--gene_map needs >= 2 columns: ", gene_map)
  message("[PROJ] gene map: ", nrow(M), " rows, ", ncol(M), " columns")
  for (j in seq_len(ncol(M)))
    message("        col ", j, " e.g. ", paste(head(as.character(M[[j]]), 3),
                                               collapse = " | "),
            "   [", round(100 * ens_frac(M[[j]])), "% ENSG, ",
            round(100 * mean(norm_id(L$.gene) %in% norm_id(M[[j]]))),
            "% of loading genes]")
  ecols <- which(vapply(M, ens_frac, numeric(1)) > 0.5)
  if (!length(ecols)) stop("No Ensembl column in --gene_map")
  covs <- vapply(seq_len(ncol(M)),
                 function(j) mean(norm_id(L$.gene) %in% norm_id(M[[j]])), numeric(1))
  covs[ecols] <- -1
  scol <- which.max(covs)
  if (covs[scol] < 0.2)
    warning("[PROJ] best map column covers only ",
            round(100 * covs[scol]), "% of loading genes - mapping may be wrong")
  if (covs[scol] < 0.2) {
    message("[PROJ] --gene_map has no usable symbol column; discarding it")
    GMAP <- NULL
  } else {
    GMAP <- data.frame(ens = norm_id(M[[ecols[1]]]),
                       sym = trimws(as.character(M[[scol]])),
                       stringsAsFactors = FALSE)
    GMAP <- GMAP[nzchar(GMAP$sym) & !is.na(GMAP$sym) & !duplicated(GMAP$ens), ]
    message("[PROJ] using map col ", ecols[1], " -> col ", scol,
            " (", nrow(GMAP), " pairs, covers ",
            round(100 * covs[scol]), "% of loading genes)")
  }
}

# Fallback: a local annotation package. Some 10x references write the
# Ensembl ID into the symbol column of features.tsv, in which case the
# file carries no symbol information at all and has to be replaced.
# Both options below work offline.
if (is.null(GMAP)) {
  try_pkg <- function(pkg, fn) {
    if (!requireNamespace(pkg, quietly = TRUE)) return(NULL)
    out <- try(fn(), silent = TRUE)
    if (inherits(out, "try-error") || is.null(out)) return(NULL)
    out <- out[nzchar(out$sym) & !is.na(out$sym) & !duplicated(out$ens), ]
    message("[PROJ] built gene map from ", pkg, " (", nrow(out), " pairs, covers ",
            round(100 * mean(norm_id(L$.gene) %in% norm_id(out$sym))),
            "% of loading genes)")
    out
  }
  GMAP <- try_pkg("org.Hs.eg.db", function() {
    k <- AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "ENSEMBL")
    s <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = k,
                               column = "SYMBOL", keytype = "ENSEMBL",
                               multiVals = "first")
    data.frame(ens = norm_id(k), sym = unname(s), stringsAsFactors = FALSE)
  })
  if (is.null(GMAP)) GMAP <- try_pkg("EnsDb.Hsapiens.v86", function() {
    g <- ensembldb::genes(EnsDb.Hsapiens.v86::EnsDb.Hsapiens.v86,
                          columns = c("gene_id", "gene_name"))
    data.frame(ens = norm_id(g$gene_id), sym = as.character(g$gene_name),
               stringsAsFactors = FALSE)
  })
  if (is.null(GMAP))
    message("[PROJ] no annotation package available - install org.Hs.eg.db, ",
            "or supply a two-column Ensembl/symbol file via --gene_map")
}

# ------------------------------------------------------------
# Pseudobulks
# ------------------------------------------------------------
read_pseudo <- function(path) {
  m <- as.data.frame(fread(path))
  first_is_id <- !is.numeric(m[[1]])
  if (first_is_id) {
    ids <- as.character(m[[1]]); m <- m[, -1, drop = FALSE]
  } else ids <- paste0("sim_", seq_len(nrow(m)))
  X <- as.matrix(m); rownames(X) <- ids
  gene_like <- function(v) max(mean(norm_id(v) %in% norm_id(L$.gene)), ens_frac(v))
  if (gene_like(rownames(X)) > gene_like(colnames(X))) {
    message("[PROJ] ", basename(path), ": transposing (genes x samples)")
    X <- t(X)
  }
  X
}

collapse_dupes <- function(X, key) {
  if (!anyDuplicated(key)) { colnames(X) <- key; return(X) }
  v <- apply(X, 2, var)
  ord <- order(key, -v)
  X <- X[, ord, drop = FALSE]; key <- key[ord]
  first <- !duplicated(key)
  message("[PROJ] collapsed ", sum(!first), " duplicate ids (kept highest-variance)")
  X <- X[, first, drop = FALSE]; colnames(X) <- key[first]
  X
}

# Try every route and keep the best. Returns the matrix re-keyed to
# whatever namespace matched the loadings.
harmonise <- function(X, label) {
  routes <- list()
  routes$symbol_direct <- norm_id(colnames(X))
  if (!all(is.na(L$.ens))) routes$ensembl_direct <- norm_id(colnames(X))
  if (!is.null(GMAP)) {
    mapped <- GMAP$sym[match(norm_id(colnames(X)), GMAP$ens)]
    routes$mapped_symbol <- norm_id(mapped)
  }
  targets <- list(symbol_direct = norm_id(L$.gene),
                  ensembl_direct = norm_id(L$.ens),
                  mapped_symbol = norm_id(L$.gene))

  n_hit <- vapply(names(routes),
                  function(r) sum(!is.na(routes[[r]]) & routes[[r]] %in% targets[[r]]),
                  integer(1))
  message("[PROJ] ", label, " match routes: ",
          paste(sprintf("%s=%d", names(n_hit), n_hit), collapse = "  "))

  best <- names(n_hit)[which.max(n_hit)]
  if (max(n_hit) < 50) {
    message("[PROJ] ", label, " simulated ids e.g. ",
            paste(head(colnames(X), 4), collapse = " | "))
    message("[PROJ] ", label, " loading genes e.g. ",
            paste(head(L$.gene, 4), collapse = " | "))
    if (!is.null(GMAP))
      message("[PROJ] ", label, " mapped e.g. ",
              paste(head(routes$mapped_symbol[!is.na(routes$mapped_symbol)], 4),
                    collapse = " | "))
    warning("[PROJ] ", label, ": best route (", best, ") gives only ",
            max(n_hit), " genes - skipping.")
    return(NULL)
  }
  key <- routes[[best]]
  keep <- !is.na(key) & nzchar(key)
  X <- collapse_dupes(X[, keep, drop = FALSE], key[keep])
  attr(X, "route") <- best
  attr(X, "target") <- targets[[best]]
  X
}

project <- function(X, label) {
  X <- harmonise(X, label)
  if (is.null(X)) return(NULL)
  tgt <- attr(X, "target")
  common <- intersect(colnames(X), tgt)
  message("[PROJ] ", label, ": projecting on ", length(common), " genes (route: ",
          attr(X, "route"), ")")

  Xs <- X[, match(common, colnames(X)), drop = FALSE]
  Ls <- L[match(common, tgt), , drop = FALSE]

  # Fig4 z-scored genes within cohort before pooling. Unless the pipeline
  # wrote its centre/scale vectors, z-score the simulated set against its
  # own mean and SD: directionally interpretable, not identically scaled.
  if (!is.null(scale_stats) && file.exists(scale_stats)) {
    S <- as.data.frame(fread(scale_stats))
    S$.g <- norm_id(S[[1]])
    idx <- match(common, S$.g)
    ctr <- S$center[idx]; scl <- S$scale[idx]
    ok <- !is.na(ctr) & !is.na(scl) & scl > 0
    Xs <- Xs[, ok, drop = FALSE]; Ls <- Ls[ok, , drop = FALSE]
    Z <- sweep(sweep(Xs, 2, ctr[ok], "-"), 2, scl[ok], "/")
    message("[PROJ] ", label, ": used real-tumour centre/scale")
  } else {
    ok <- apply(Xs, 2, sd) > 0
    Xs <- Xs[, ok, drop = FALSE]; Ls <- Ls[ok, , drop = FALSE]
    Z <- scale(Xs)
    message("[PROJ] ", label, ": z-scored within the simulated set (legend caveat)")
  }
  Z[!is.finite(Z)] <- 0

  data.frame(sample = rownames(Xs),
             x = as.numeric(Z %*% Ls[[pcx]]),
             y = as.numeric(Z %*% Ls[[pcy]]),
             design = label, stringsAsFactors = FALSE)
}

attach_meta <- function(proj, meta_path, want, override = NULL) {
  if (is.null(proj) || is.null(meta_path) || !file.exists(meta_path)) return(proj)
  M <- as.data.frame(fread(meta_path))
  message("[PROJ] ", basename(meta_path), " columns: ",
          paste(head(names(M), 16), collapse = ", "))
  if (!is.null(override)) want <- c(override, want)
  hit <- intersect(want, names(M))
  if (!length(hit)) {
    message("[PROJ] no grouping column matched; pass --spec_group / --titr_group")
    return(proj)
  }
  key <- intersect(names(M), c("sample", "sample_id", "Sample", "V1"))[1]
  if (is.na(key)) key <- names(M)[1]
  g <- M[[hit[1]]][match(proj$sample, as.character(M[[key]]))]
  # The pseudobulk CSV has no index column, so sample names are synthetic
  # and will not match the metadata. Rows are written in the same order by
  # the simulation, so fall back to a positional join.
  if (all(is.na(g))) {
    if (nrow(M) == nrow(proj)) {
      message("[PROJ] sample names do not match metadata; joining by row order (",
              nrow(M), " rows both sides)")
      g <- M[[hit[1]]]
    } else {
      message("[PROJ] sample names do not match and row counts differ (",
              nrow(proj), " vs ", nrow(M), ") - cannot attach metadata")
      return(proj)
    }
  }
  proj$group <- g
  attr(proj, "group_name") <- hit[1]
  proj
}

eta2 <- function(v, g) {
  ok <- !is.na(v) & !is.na(g); v <- v[ok]; g <- as.factor(g[ok])
  if (nlevels(g) < 2) return(NA_real_)
  sum(tapply(v, g, function(z) length(z) * (mean(z) - mean(v))^2)) / sum((v - mean(v))^2)
}

# eta^2 answers "do groups separate at all", which in these designs is
# always yes on every axis - each donor contributes many near-identical
# pseudobulks, so between-group variance dominates by construction and
# eta^2 pins to ~1 regardless of direction. It cannot tell you WHICH axis
# carries the movement.
#
# This does. It reports the spread of the simulated samples along each PC
# as a fraction of the real-tumour spread on that same PC. Both panels are
# z-scored within their own set, so the absolute values are not on the
# real-tumour scale - but the per-gene scaling hits both PCs alike, so the
# PC1-vs-PC2 ratio is interpretable even though the raw numbers are not.
# For grouped designs the spread is measured on group means, which strips
# within-donor replicate noise.
spread_stats <- function(proj, bg, label) {
  if (is.null(proj) || is.null(bg)) return(invisible(NULL))
  vx <- proj$x; vy <- proj$y
  note <- "all samples"
  if ("group" %in% names(proj) && !all(is.na(proj$group))) {
    g <- as.factor(proj$group)
    if (nlevels(g) > 1) {
      vx <- tapply(proj$x, g, mean); vy <- tapply(proj$y, g, mean)
      note <- paste0(nlevels(g), " group means")
    }
  }
  rx <- sd(vx) / sd(bg$x); ry <- sd(vy) / sd(bg$y)
  cat(sprintf("\n%s  [%s]\n", label, note))
  cat(sprintf("  spread on %s, as a fraction of real-tumour spread : %.3f\n", pcx, rx))
  cat(sprintf("  spread on %s, as a fraction of real-tumour spread : %.3f\n", pcy, ry))
  cat(sprintf("  %s : %s spread is %.1fx the %s spread\n",
              if (rx > ry) toupper(pcx) else toupper(pcy),
              if (rx > ry) pcx else pcy,
              if (ry > 0 && rx > 0) max(rx, ry) / min(rx, ry) else NA_real_,
              if (rx > ry) pcy else pcx))
  invisible(list(x = rx, y = ry))
}

spec <- project(read_pseudo(spec_pseudo), "specificity")
spec <- attach_meta(spec, spec_meta,
                    c("donor", "patient", "malignant_donor", "sample_donor",
                      "patient_id", "malignant_source", "cell_line"),
                    override = spec_group)
titr <- NULL
if (!is.null(titr_pseudo) && file.exists(titr_pseudo)) {
  titr <- project(read_pseudo(titr_pseudo), "titration")
  titr <- attach_meta(titr, titr_meta,
                      c("varied_prop", "prop_fibroblast", "fibroblast",
                        "epithelial cell", "epithelial", "monocyte", "prop"),
                      override = titr_group)

  # focal_cell_type names which compartment each titration series varied.
  # Joined by row order, as with step_value - the pseudobulk matrix has no
  # sample ids to match on.
  if (!is.null(titr) && !is.null(titr_meta) && file.exists(titr_meta)) {
    MM <- as.data.frame(fread(titr_meta))
    fc <- intersect(c("focal_cell_type", "focal", "cell_type"), names(MM))
    if (!length(fc)) {
      message("[PROJ] no focal_cell_type column in ", basename(titr_meta),
              "; compartment panels will be skipped")
    } else if (nrow(MM) != nrow(titr)) {
      message("[PROJ] focal_cell_type present but row counts differ (",
              nrow(titr), " vs ", nrow(MM), "); compartment panels skipped")
    } else {
      titr$focal <- as.character(MM[[fc[1]]])
      message("[PROJ] focal compartments present: ",
              paste(sort(unique(titr$focal)), collapse = ", "))

      if (!is.null(titr_focal)) {
        want <- trimws(strsplit(titr_focal, ",")[[1]])
        miss <- setdiff(want, unique(titr$focal))
        if (length(miss))
          stop("--titr_focal not in this design: ",
               paste(miss, collapse = ", "),
               "\nAvailable: ",
               paste(sort(unique(titr$focal)), collapse = ", "))
        titr <- titr[titr$focal %in% want, , drop = FALSE]
        # the panel order follows the order given, not alphabetical, so
        # it can be set to match the rest of the figure
        titr$focal <- factor(titr$focal, levels = want)
        message("[PROJ] restricted to ", length(want), " compartment(s): ",
                paste(want, collapse = ", "))
      }
    }
  }
}


# ============================================================
# Plotting
#
# Four equal panels in one row, matched to the Fig3 scatter convention:
# panel border on every plot, plain centred titles with no strip box,
# shared legend. The titration design is three separate series (one per
# compartment), so each gets its own panel rather than being faceted
# inside a single wider plot - that keeps all four panels the same width.
# ============================================================

BUMP  <- 0
BASE  <- 22
INK   <- "grey10"

subtype_colors <- c(IMR = "#000000", DIF = "#CC2C7A",
                    PRO = "#00A9A5", MES = "#6E6E6E")

theme_proj <- function(base_size = BASE) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      panel.border = element_rect(fill = NA, colour = "grey40", linewidth = 0.6),
      axis.line    = element_line(linewidth = 0.6, colour = "grey40"),
      axis.ticks   = element_line(linewidth = 0.6, colour = "grey40"),
      axis.ticks.length = unit(2.5, "pt"),
      axis.text    = element_text(size = base_size * 0.70, colour = "grey20"),
      axis.title   = element_text(size = base_size * 0.80, colour = "grey20"),
      plot.title   = element_text(size = base_size * 0.80, face = "plain",
                                  hjust = 0.5, colour = "black"),
      legend.title = element_text(size = base_size * 0.75, colour = "grey20"),
      legend.text  = element_text(size = base_size * 0.70, colour = "grey20"),
      legend.key.width  = unit(0.8, "lines"),
      legend.key.height = unit(0.8, "lines"),
      plot.margin  = margin(6, 6, 6, 6)
    )
}

save_plot_3fmt <- function(plot, stem, width, height,
                           dpi_png = 400, dpi_tiff = 400) {
  ggsave(paste0(stem, ".png"),  plot, width = width, height = height,
         dpi = dpi_png)
}

pc_lab <- function(pc) {
  if (!is.null(pca_var) && file.exists(pca_var)) {
    V <- as.data.frame(fread(pca_var))
    v <- V$var_explained[match(pc, V$PC)]
    if (!is.na(v)) return(paste0(pc, " (", round(100 * v, 1), "%)"))
  }
  pc
}
xlab_pc <- pc_lab(pcx); ylab_pc <- pc_lab(pcy)

bg <- NULL
if (!is.null(pca_scores) && file.exists(pca_scores)) {
  S <- as.data.frame(fread(pca_scores))
  if (all(c(pcx, pcy) %in% names(S))) {
    bg <- data.frame(x = S[[pcx]], y = S[[pcy]])
    message("[PROJ] backdrop: ", nrow(bg), " real tumours")
  }
}

cat("\n================ PROJECTION SUMMARY ================\n")
if (!is.null(spec) && "group" %in% names(spec)) {
  e1 <- eta2(spec$x, spec$group); e2 <- eta2(spec$y, spec$group)
  cat("specificity (malignant identity varied, composition fixed)\n")
  cat(sprintf("  eta^2 on %s : %.3f\n", pcx, e1))
  cat(sprintf("  eta^2 on %s : %.3f\n", pcy, e2))
}
spread_stats(spec, bg, "specificity (malignant identity varied, composition fixed)")
spread_stats(titr, bg, "titration (composition varied, malignant identity fixed)")
cat("\nRead the spread ratios, not eta^2: eta^2 saturates in these designs.\n")
cat("====================================================\n\n")

# Shared axis ranges so the four panels are directly comparable - without
# this each panel scales to its own data and the eye reads differences in
# spread that are only differences in zoom.
all_x <- c(bg$x, spec$x, titr$x); all_y <- c(bg$y, spec$y, titr$y)
xlim <- range(all_x, na.rm = TRUE); ylim <- range(all_y, na.rm = TRUE)
pad <- function(r) r + c(-1, 1) * diff(r) * 0.04
xlim <- pad(xlim); ylim <- pad(ylim)

PT   <- 2.4
BGPT <- 1.1

base_panel <- function(d, ttl) {
  p <- ggplot(d, aes(x, y))
  if (!is.null(bg))
    p <- p + geom_point(data = bg, aes(x, y), colour = "grey78",
                        alpha = 0.55, size = BGPT, inherit.aes = FALSE)
  p + coord_cartesian(xlim = xlim, ylim = ylim) +
    labs(x = xlab_pc, y = ylab_pc, title = ttl) +
    theme_proj()
}

if (!is.null(spec) && !is.null(spec_merged) && file.exists(spec_merged)) {
  MM <- as.data.frame(fread(spec_merged))
  sc <- intersect(c("IMR", "DIF", "PRO", "MES"), names(MM))
  call <- if ("subtype" %in% names(MM)) as.character(MM$subtype)
          else if (length(sc) == 4) sc[max.col(as.matrix(MM[, sc]), ties.method = "first")]
          else NULL
  if (!is.null(call) && length(call) == nrow(spec))
    spec$subtype <- factor(call, levels = c("IMR", "DIF", "PRO", "MES"))
}

# ------------------------------------------------------------
# Two figures, written every run so the pair stays in step:
#   _row_            identity varied vs composition varied (pooled)
#   _bycompartment_  composition varied, one panel per compartment
# Same styling and the same shared axes across both, so panels are
# directly comparable between figures as well as within them.
# ------------------------------------------------------------
titr_panel <- function(d, ttl) {
  p <- base_panel(d, ttl)
  if ("group" %in% names(d) && is.numeric(d$group))
    p + geom_point(aes(fill = group), shape = 21, colour = "black",
                   stroke = 0.3, alpha = 0.9, size = PT) +
      scale_fill_gradient(low = "#F0F0F0", high = "#08519C",
                          name = "Proportion",
                          limits = range(titr$group, na.rm = TRUE))
  else
    p + geom_point(shape = 21, fill = "#08519C", colour = "black",
                   stroke = 0.3, alpha = 0.9, size = PT)
}

spec_panel <- NULL
if (!is.null(spec)) {
  p <- base_panel(spec, "Malignant identity varied")
  spec_panel <- if ("subtype" %in% names(spec) && !all(is.na(spec$subtype)))
    p + geom_point(aes(fill = subtype), shape = 21, colour = "black",
                   stroke = 0.3, alpha = 0.9, size = PT) +
      scale_fill_manual(values = subtype_colors, drop = FALSE, name = "Subtype")
  else
    p + geom_point(shape = 21, fill = "grey25", colour = "black",
                   stroke = 0.3, alpha = 0.9, size = PT)
}

save_row <- function(plist, stem) {
  n <- length(plist)
  if (!n) return(invisible(NULL))
  for (nm in names(plist))
  if (n > 1 && has_patchwork) {
    combo <- wrap_plots(plist, nrow = 1) + plot_layout(guides = "collect") &
      theme(legend.position = "right")
    save_plot_3fmt(combo, paste0(out_prefix, "_", stem, "_", pcx, "_", pcy),
                   width = 3.3 * n + 1.2, height = 3.9)
    message("[PROJ] wrote ", out_prefix, "_", stem, "_", pcx, "_", pcy, ".pdf")
  }
}

overview <- list()
if (!is.null(spec_panel)) overview[["spec"]] <- spec_panel
if (!is.null(titr)) overview[["titr"]] <- titr_panel(titr, "Composition varied")
save_row(overview, "row")

# The simulation's internal compartment names differ from the manuscript's
# ("Ovarian.cancer.cell", "Myeloid.cell"). Relabelled here, and ordered to
# match Fig3B/3C so the reader meets the compartments in the same order
# throughout.
FOCAL_LABEL <- c(
  "Fibroblast"          = "Fibroblast",
  "Fibroblasts"         = "Fibroblast",
  "Myeloid.cell"        = "Monocyte",
  "Myeloid cell"        = "Monocyte",
  "Monocyte"            = "Monocyte",
  "Ovarian.cancer.cell" = "Epithelial cell",
  "Ovarian cancer cell" = "Epithelial cell",
  "Malignant cell"      = "Epithelial cell",
  "Epithelial.cell"     = "Epithelial cell",
  "Epithelial cell"     = "Epithelial cell"
)
FOCAL_ORDER <- c("Fibroblast", "Monocyte", "Epithelial cell")

if (!is.null(titr) && "focal" %in% names(titr) && !all(is.na(titr$focal))) {
  raw <- as.character(titr$focal)
  lab <- unname(FOCAL_LABEL[raw])
  unmapped <- unique(raw[is.na(lab)])
  if (length(unmapped))
    message("[PROJ] unmapped compartment name(s), kept as-is: ",
            paste(unmapped, collapse = ", "))
  lab[is.na(lab)] <- raw[is.na(lab)]
  titr$focal_label <- lab

  ordered <- c(intersect(FOCAL_ORDER, unique(lab)),
               setdiff(unique(lab), FOCAL_ORDER))
  comp <- list()
  for (g in ordered)
    comp[[paste0("comp_", gsub("[^A-Za-z0-9]+", "_", g))]] <-
      titr_panel(titr[titr$focal_label == g, , drop = FALSE], g)
  message("[PROJ] compartment panels: ", paste(ordered, collapse = ", "))
  save_row(comp, "bycompartment")
} else {
  message("[PROJ] no focal compartments available; compartment row skipped")
}

out <- rbind(if (!is.null(spec)) spec[, c("sample","x","y","design")],
             if (!is.null(titr)) titr[, c("sample","x","y","design")])
if (!is.null(out)) {
  names(out)[2:3] <- c(pcx, pcy)
  fwrite(out, paste0(out_prefix, "_scores_", pcx, "_", pcy, ".csv"))
}