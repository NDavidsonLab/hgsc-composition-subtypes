#!/usr/bin/env Rscript
# ============================================================
# Figure 4E, 4F: the two manipulations of Figure 2, projected into the
# primary-tumour PCA
#
# The Fig. 2 simulations are projected onto the global loadings, so they
# sit in the same coordinate system as the primary tumours rather than in
# a PCA of their own. Two designs:
#
#   titration    composition varied, epithelial donor fixed       (4E)
#   specificity  epithelial donor varied, composition fixed       (4F)
#
# Scaling. The global PCA z-scores every gene within each cohort before
# pooling (01_pca.R), so no two cohorts share a raw scale. The simulated
# tumours are treated the same way, as one more cohort: the titration and
# specificity pseudobulks are z-scored TOGETHER, against one centre and
# scale per gene. Both designs are built from the same single-cell
# reference by the same pipeline, so on this shared scale their spreads
# can be compared directly. (Earlier versions z-scored each design within
# itself, which made the two spreads incomparable.)
#
# Observed window. A titration runs each compartment from 0 to 1, well
# past what primary tumours reach, which would inflate its spread. The
# comparison therefore uses only titration steps at or below the 99th
# percentile of that compartment in the primary tumours, the same window
# Fig. 2C and Fig. S5 shade. The centre and scale are computed on that
# comparison set (all specificity mixtures, plus titration steps inside
# the window) and then applied to every mixture, so the full titration
# path can still be drawn, faintly, on the same scale.
#
# Spread is the standard deviation along a component of the group means:
# donor means for the specificity design, step means for each titrated
# compartment. Means strip replicate noise from both designs alike. The
# headline number is titration spread / donor spread on each component.
# Spread against the primary tumours is also printed, as a description
# only: the simulated set is scaled like a cohort, not on the primary
# tumours' own scale.
#
# Gene identifiers: the simulation carries Ensembl, the Fig4 loadings
# carry symbols. Every candidate pairing is scored against the loading
# genes and the best one used. Pass --gene_map if the loadings file has
# no Ensembl column of its own.
#
# Outputs (prefix from --out_prefix):
#   <prefix>_row_PC1_PC2.png             donor design and pooled titration
#   <prefix>_bycompartment_PC1_PC2.png   one titration panel per compartment
#   <prefix>_scores_PC1_PC2.csv          projected coordinates, every mixture
#   <prefix>_spread.tsv                  spreads and ratios
#
# Usage (from the repo root):
#   Rscript scripts/fig4/06_fig4EF_projection.R \
#     --pca_loadings results/Fig4_PCA_expression/pca_loadings_with_genes.tsv \
#     --pca_genes    results/Fig4_PCA_expression/pca_feature_genes_common.tsv \
#     --pca_scores   results/Fig4_PCA_expression/pca_scores.tsv \
#     --gene_map     data_local/GSE180661/gene_map.tsv \
#     --specificity_pseudo data_local/simulation/specificity_q50/pseudobulks_df.csv \
#     --specificity_meta   data_local/simulation/specificity_q50/metadata_df.csv \
#     --titration_pseudo   data_local/simulation/titration_all/pseudobulks_df.csv \
#     --titration_meta     data_local/simulation/titration_all/metadata_df.csv \
#     --titr_focal Fibroblast,Myeloid.cell,Ovarian.cancer.cell \
#     --out_prefix results/Fig4_PCA_expression/Fig4EF \
#     [--primary data_local/deconvolution/merged/merged_ALL.csv] [--limit_q 0.99] \
#     [--windows "Fibroblast=0.358,Myeloid.cell=0.177,Ovarian.cancer.cell=0.913"]
#
# --windows overrides the window computed from --primary. With neither
# available, the values above (from the Sept 2026 run) are used.
#
# Reads the pseudobulks and PCA outputs; writes only the files above.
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
gene_map     <- opt("gene_map", NULL)

spec_pseudo  <- opt("specificity_pseudo")
spec_meta    <- opt("specificity_meta")
titr_pseudo  <- opt("titration_pseudo")
titr_meta    <- opt("titration_meta")
spec_group   <- opt("spec_group", "donor")
titr_step    <- opt("titr_step", "step_value")
titr_focal   <- opt("titr_focal", "Fibroblast,Myeloid.cell,Ovarian.cancer.cell")

primary_f    <- opt("primary", "data_local/deconvolution/merged/merged_ALL.csv")
limit_q      <- as.numeric(opt("limit_q", 0.99))
windows_arg  <- opt("windows", NULL)

pcx <- opt("pcx", "PC1")
pcy <- opt("pcy", "PC2")
out_prefix  <- opt("out_prefix", "results/Fig4_PCA_expression/Fig4EF")
pca_var     <- opt("pca_variance", NULL)
spec_merged <- opt("specificity_merged", NULL)

stopifnot(!is.null(pca_loadings), !is.null(spec_pseudo), !is.null(spec_meta),
          !is.null(titr_pseudo), !is.null(titr_meta))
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

# ------------------------------------------------------------
# Read both designs and their metadata. The pseudobulk CSVs carry no
# sample ids, so metadata is joined by row order, which the simulation
# writes identically.
# ------------------------------------------------------------
read_meta <- function(path, n, need) {
  M <- as.data.frame(fread(path))
  miss <- setdiff(need, names(M))
  if (length(miss)) stop(basename(path), " lacks column(s): ",
                         paste(miss, collapse = ", "),
                         "\nAvailable: ", paste(names(M), collapse = ", "))
  if (nrow(M) != n) stop(basename(path), ": ", nrow(M),
                         " metadata rows against ", n, " pseudobulks")
  M
}

Xspec <- harmonise(read_pseudo(spec_pseudo), "specificity")
Xtitr <- harmonise(read_pseudo(titr_pseudo), "titration")
if (is.null(Xspec) || is.null(Xtitr)) stop("gene matching failed; see above")
if (!identical(attr(Xspec, "route"), attr(Xtitr, "route")))
  stop("the two designs matched the loadings by different routes (",
       attr(Xspec, "route"), " vs ", attr(Xtitr, "route"),
       "); they cannot share one scale")

Mspec <- read_meta(spec_meta, nrow(Xspec), spec_group)
Mtitr <- read_meta(titr_meta, nrow(Xtitr), c("focal_cell_type", titr_step))

spec_info <- data.frame(design = "specificity",
                        group  = as.character(Mspec[[spec_group]]),
                        focal  = NA_character_, step = NA_real_,
                        stringsAsFactors = FALSE)
titr_info <- data.frame(design = "titration", group = NA_character_,
                        focal  = as.character(Mtitr$focal_cell_type),
                        step   = as.numeric(Mtitr[[titr_step]]),
                        stringsAsFactors = FALSE)
message("[META] specificity: ", length(unique(spec_info$group)), " donors, ",
        nrow(spec_info), " mixtures")

want <- trimws(strsplit(titr_focal, ",")[[1]])
miss <- setdiff(want, unique(titr_info$focal))
if (length(miss))
  stop("--titr_focal not in this design: ", paste(miss, collapse = ", "),
       "\nAvailable: ", paste(sort(unique(titr_info$focal)), collapse = ", "))
keep_t <- titr_info$focal %in% want
Xtitr <- Xtitr[keep_t, , drop = FALSE]
titr_info <- titr_info[keep_t, , drop = FALSE]
message("[META] titration restricted to ", paste(want, collapse = ", "),
        ": ", nrow(titr_info), " mixtures")

# ------------------------------------------------------------
# Observed window per titrated compartment
# ------------------------------------------------------------
WIN_DEFAULT <- c(Fibroblast = 0.358, Myeloid.cell = 0.177,
                 Ovarian.cancer.cell = 0.913)
MERGED_COL  <- c(Fibroblast = "fibroblast", Myeloid.cell = "monocyte",
                 Ovarian.cancer.cell = "malignant")

win <- WIN_DEFAULT[want]
win_src <- "defaults (Sept 2026 run)"
if (!is.null(windows_arg)) {
  kv <- strsplit(trimws(strsplit(windows_arg, ",")[[1]]), "=")
  w  <- setNames(as.numeric(vapply(kv, `[`, "", 2)),
                 trimws(vapply(kv, `[`, "", 1)))
  win[names(w)[names(w) %in% want]] <- w[names(w) %in% want]
  win_src <- "--windows"
} else if (!is.null(primary_f) && file.exists(primary_f)) {
  PM <- as.data.frame(fread(primary_f))
  cols <- MERGED_COL[want]
  if (all(!is.na(cols)) && all(cols %in% names(PM))) {
    win <- setNames(vapply(cols, function(cc)
      unname(quantile(PM[[cc]], limit_q, na.rm = TRUE)), numeric(1)), want)
    win_src <- paste0(basename(primary_f), ", q = ", limit_q)
  } else {
    message("[WINDOW] ", basename(primary_f),
            " lacks the expected columns; using defaults")
  }
}
if (any(is.na(win))) stop("no window for: ", paste(want[is.na(win)], collapse = ", "))
cat("\n=== OBSERVED WINDOW (", win_src, ") ===\n", sep = "")
print(data.frame(compartment = names(win), upper = round(unname(win), 3)),
      row.names = FALSE)

titr_info$in_window <- titr_info$step <= win[titr_info$focal] + 1e-9

# ------------------------------------------------------------
# One shared scale, then projection
# ------------------------------------------------------------
tgt    <- attr(Xspec, "target")
common <- Reduce(intersect, list(colnames(Xspec), colnames(Xtitr), tgt))
Ls <- L[match(common, tgt), , drop = FALSE]
X  <- rbind(Xspec[, common, drop = FALSE], Xtitr[, common, drop = FALSE])
info <- rbind(spec_info, titr_info[, names(spec_info)])
info$in_window <- c(rep(TRUE, nrow(spec_info)), titr_info$in_window)

ref <- info$design == "specificity" | info$in_window
ctr <- colMeans(X[ref, , drop = FALSE])
scl <- apply(X[ref, , drop = FALSE], 2, sd)
ok  <- is.finite(scl) & scl > 0
X <- X[, ok, drop = FALSE]; Ls <- Ls[ok, , drop = FALSE]
Z <- sweep(sweep(X, 2, ctr[ok], "-"), 2, scl[ok], "/")
Z[!is.finite(Z)] <- 0
message("[SCALE] ", sum(ok), " genes; centre and scale from ", sum(ref),
        " mixtures (", sum(info$design == "specificity"), " specificity, ",
        sum(ref & info$design == "titration"), " titration steps in window)")

proj <- cbind(info, x = as.numeric(Z %*% Ls[[pcx]]),
                    y = as.numeric(Z %*% Ls[[pcy]]))
spec <- proj[proj$design == "specificity", , drop = FALSE]
titr <- proj[proj$design == "titration",   , drop = FALSE]

# ------------------------------------------------------------
# Primary tumours, for the backdrop and the descriptive ratio
# ------------------------------------------------------------
bg <- NULL
if (!is.null(pca_scores) && file.exists(pca_scores)) {
  S <- as.data.frame(fread(pca_scores))
  if (all(c(pcx, pcy) %in% names(S))) {
    bg <- data.frame(x = S[[pcx]], y = S[[pcy]])
    message("[PROJ] backdrop: ", nrow(bg), " primary tumours")
  }
}

# ------------------------------------------------------------
# Spread
# ------------------------------------------------------------
FOCAL_LABEL <- c(Fibroblast = "Fibroblast", Myeloid.cell = "Monocyte",
                 Ovarian.cancer.cell = "Epithelial cell")
lab_of <- function(f) ifelse(is.na(FOCAL_LABEL[f]), f, FOCAL_LABEL[f])

means_of <- function(d, key) {
  a <- aggregate(cbind(x, y) ~ k, data = transform(d, k = key), FUN = mean)
  a[, c("x", "y")]
}
sd_row <- function(label, m) {
  data.frame(design = label, n_means = nrow(m),
             sd_PCx = sd(m$x), sd_PCy = sd(m$y),
             vs_primary_PCx = if (!is.null(bg)) sd(m$x) / sd(bg$x) else NA_real_,
             vs_primary_PCy = if (!is.null(bg)) sd(m$y) / sd(bg$y) else NA_real_,
             stringsAsFactors = FALSE)
}

tw <- titr[titr$in_window, , drop = FALSE]
rows <- list(sd_row("Donor identity", means_of(spec, spec$group)))
for (f in want) {
  d <- tw[tw$focal == f, , drop = FALSE]
  rows[[f]] <- sd_row(paste0("Titration, ", lab_of(f)), means_of(d, d$step))
}
rows[["pooled"]] <- sd_row("Titration, three compartments",
                           means_of(tw, paste(tw$focal, tw$step)))
sp <- do.call(rbind, rows)

donor <- sp[1, ]
sp$ratio_to_donor_PCx <- sp$sd_PCx / donor$sd_PCx
sp$ratio_to_donor_PCy <- sp$sd_PCy / donor$sd_PCy
names(sp) <- sub("PCx", pcx, sub("PCy", pcy, names(sp)))
donor <- sp[1, ]

cat("\n================ PROJECTION SUMMARY ================\n")
cat("  one shared scale for both designs; titration inside the window only\n")
cat("  spread = SD of group means along each component\n\n")
pr <- sp; pr[, -(1:2)] <- round(pr[, -(1:2)], 3)
print(pr, row.names = FALSE)
pooled <- sp[nrow(sp), ]
cat(sprintf("\n  composition vs donor identity: titration spread is %.2fx the donor spread on %s, %.2fx on %s\n",
            pooled[[paste0("ratio_to_donor_", pcx)]], pcx,
            pooled[[paste0("ratio_to_donor_", pcy)]], pcy))
cat(sprintf("  within donor identity, %s spread is %.2fx the %s spread\n",
            pcy, donor[[paste0("sd_", pcy)]] / donor[[paste0("sd_", pcx)]], pcx))
cat("  vs_primary columns are descriptive: the simulated set is scaled\n")
cat("  as its own cohort, not on the primary tumours' scale\n")
cat("====================================================\n\n")
fwrite(sp, paste0(out_prefix, "_spread.tsv"), sep = "\t")
message("[SAVE] ", out_prefix, "_spread.tsv")

# ============================================================
# Plotting
#
# Panels in one row with shared axes, so differences in spread are not
# differences in zoom. Titration steps inside the observed window are
# drawn in full; steps beyond it are drawn faintly on the same scale.
# ============================================================
BASE <- 22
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

pc_lab <- function(pc) {
  if (!is.null(pca_var) && file.exists(pca_var)) {
    V <- as.data.frame(fread(pca_var))
    v <- V$var_explained[match(pc, V$PC)]
    if (!is.na(v)) return(paste0(pc, " (", round(100 * v, 1), "%)"))
  }
  pc
}
xlab_pc <- pc_lab(pcx); ylab_pc <- pc_lab(pcy)

all_x <- c(bg$x, proj$x); all_y <- c(bg$y, proj$y)
pad <- function(r) r + c(-1, 1) * diff(r) * 0.04
xlim <- pad(range(all_x, na.rm = TRUE)); ylim <- pad(range(all_y, na.rm = TRUE))

PT <- 2.4; BGPT <- 1.1

base_panel <- function(ttl) {
  p <- ggplot()
  if (!is.null(bg))
    p <- p + geom_point(data = bg, aes(x, y), colour = "grey78",
                        alpha = 0.55, size = BGPT)
  p + coord_cartesian(xlim = xlim, ylim = ylim) +
    labs(x = xlab_pc, y = ylab_pc, title = ttl) +
    theme_proj()
}

titr_panel <- function(d, ttl) {
  base_panel(ttl) +
    geom_point(data = d[!d$in_window, , drop = FALSE], aes(x, y, fill = step),
               shape = 21, colour = "grey55", stroke = 0.2, alpha = 0.25,
               size = PT) +
    geom_point(data = d[d$in_window, , drop = FALSE], aes(x, y, fill = step),
               shape = 21, colour = "black", stroke = 0.3, alpha = 0.9,
               size = PT) +
    scale_fill_gradient(low = "#F0F0F0", high = "#08519C",
                        name = "Proportion", limits = c(0, 1))
}

if (!is.null(spec_merged) && file.exists(spec_merged)) {
  MM <- as.data.frame(fread(spec_merged))
  sc <- intersect(c("IMR", "DIF", "PRO", "MES"), names(MM))
  call <- if ("subtype" %in% names(MM)) as.character(MM$subtype)
          else if (length(sc) == 4) sc[max.col(as.matrix(MM[, sc]), ties.method = "first")]
          else NULL
  if (!is.null(call) && length(call) == nrow(spec))
    spec$subtype <- factor(call, levels = c("IMR", "DIF", "PRO", "MES"))
}

spec_panel <- base_panel("Epithelial donor varied") +
  if ("subtype" %in% names(spec) && !all(is.na(spec$subtype)))
    list(geom_point(data = spec, aes(x, y, fill = subtype), shape = 21,
                    colour = "black", stroke = 0.3, alpha = 0.9, size = PT),
         scale_fill_manual(values = subtype_colors, drop = FALSE, name = "Subtype"))
  else
    geom_point(data = spec, aes(x, y), shape = 21, fill = "grey25",
               colour = "black", stroke = 0.3, alpha = 0.9, size = PT)

save_row <- function(plist, stem) {
  n <- length(plist)
  if (!n) return(invisible(NULL))
  f <- paste0(out_prefix, "_", stem, "_", pcx, "_", pcy, ".png")
  combo <- if (n > 1 && has_patchwork)
    patchwork::wrap_plots(plist, nrow = 1) +
      patchwork::plot_layout(guides = "collect") &
      theme(legend.position = "right")
  else plist[[1]]
  ggsave(f, combo, width = 3.3 * n + 1.2, height = 3.9, dpi = 400)
  message("[SAVE] ", f)
}

save_row(list(spec = spec_panel,
              titr = titr_panel(titr, "Composition varied")), "row")

comp <- lapply(want, function(f)
  titr_panel(titr[titr$focal == f, , drop = FALSE], lab_of(f)))
save_row(comp, "bycompartment")

out <- proj[, c("design", "group", "focal", "step", "in_window", "x", "y")]
names(out)[6:7] <- c(pcx, pcy)
fwrite(out, paste0(out_prefix, "_scores_", pcx, "_", pcy, ".csv"))
message("[SAVE] ", out_prefix, "_scores_", pcx, "_", pcy, ".csv")