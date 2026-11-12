#!/usr/bin/env Rscript
# ============================================================
# Figure 4C: are the leading components found within each cohort?
#
# The PCA is refitted separately within each cohort, on the same genes
# and the same tumors as the global PCA and with the same per-cohort
# processing as 01_pca.R (log scale, gene filter, quantile normalization,
# z-score). Each global component's loadings are then correlated against
# every within-cohort component's loadings, and the strongest absolute
# match is kept, since an axis can be found at a different rank within a
# cohort than in the pooled data.
#
# Panel:
#
#   Fig4C  one strip per component (PC1 to PC3), one row per cohort,
#          largest cohort at the top. Points are |Pearson r| between the
#          cohort's best-matching loadings and the global loadings, sized
#          by cohort, with bars spanning a 95% bootstrap percentile
#          interval over genes. The dashed line marks perfect agreement.
#
# Within-cohort eigenvector signs are arbitrary, so agreement is drawn as
# |r|; the signed value is kept in the table.
#
# Outputs, written to <out_dir>:
#
#   Fig4C.png          the panel, PNG at 300 dpi
#   Fig4C_values.tsv   per cohort and component: n, genes, signed r, the
#                      matched within-cohort component, r against the
#                      same-index component, and the bootstrap interval
#                      (Fig. S11D reads this)
#
# The console log prints the per-component ranges reported in the
# Results text.
#
# Usage, from the repository root (normally run through 99_run_Fig4.R):
#
#   Rscript scripts/fig4/04_fig4C_reproducibility.R <expr_dir> <out_dir> [n_pcs_shown] \
#     [--exclude GSE32062,GSE49997] [--n_search 6] [--n_boot 2000]
#
#   n_pcs_shown  global components drawn (default 3)
#   --exclude    cohorts on disk to leave out, as in 01_pca.R
#   --n_search   within-cohort components each global PC is matched against
#   --n_boot     bootstrap resamples per interval
# ============================================================

suppressPackageStartupMessages({
  library(data.table)    # fread, fwrite, dcast
  library(matrixStats)   # rowSds
  library(irlba)         # prcomp_irlba
  library(ggplot2)
  library(patchwork)     # puts the strips in a row
  library(scales)        # label_number
  library(grid)          # unit()
})

# ------------------------------------------------------------
# 1. Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
flag <- function(name, default = NULL) {
  i <- which(args == paste0("--", name))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else default
}
pos <- args[!grepl("^--", args)]
for (fn in c("exclude", "n_search", "n_boot")) {
  i <- which(args == paste0("--", fn))
  if (length(i)) pos <- setdiff(pos, args[i[1] + 1])
}
if (length(pos) < 2)
  stop("Usage: Rscript 04_fig4C_reproducibility.R <expr_dir> <out_dir> [n_pcs_shown] ...")

in_dir   <- pos[1]
out_dir  <- pos[2]
n_shown  <- if (length(pos) >= 3) as.integer(pos[3]) else 3
ex       <- flag("exclude", "GSE32062,GSE49997")
exclude_ds <- if (identical(tolower(ex), "none")) NULL else trimws(strsplit(ex, ",")[[1]])
n_search <- as.integer(flag("n_search", 6))
n_boot   <- as.integer(flag("n_boot", 2000))

# ------------------------------------------------------------
# 2. Constants
# ------------------------------------------------------------
INK  <- "black"
RULE <- "gray15"

# Cohort labels as in Fig. 3A, keyed by the canonical dataset names
# 01_pca.R uses; any other cohort keeps its accession.
COHORT_LABELS <- c(
  "SCHILDKRAUT"     = "Schildkraut",
  "TCGA_microarray" = "TCGA (array)",
  "TCGA_RNASeqV2"   = "TCGA (RNA-seq)",
  "E_MTAB_386"      = "E.MTAB.386"
)
label_of <- function(d) ifelse(d %in% names(COHORT_LABELS), COHORT_LABELS[d], d)

# ------------------------------------------------------------
# 3. Per-cohort processing, identical to 01_pca.R
# ------------------------------------------------------------
canon_dataset <- function(x) {
  x <- as.character(x); x <- gsub("\\.", "_", x); x <- gsub("_eset$", "", x); trimws(x)
}
clean_gene_ids <- function(g) gsub("\\.\\d+$", "", gsub("^X", "", g))
should_log1p <- function(mat) {
  vals <- as.numeric(mat[seq_len(min(nrow(mat), 500)), seq_len(min(ncol(mat), 100))])
  vals <- vals[is.finite(vals)]
  if (!length(vals)) return(FALSE)
  quantile(vals, 0.99, na.rm = TRUE) > 50 || max(vals, na.rm = TRUE) > 1000
}
quantile_normalize <- function(mat) {
  ranks <- apply(mat, 2, function(v) rank(v, na.last = "keep", ties.method = "average"))
  ref <- rowMeans(apply(mat, 2, function(v) sort(v, na.last = TRUE)), na.rm = TRUE)
  out <- apply(ranks, 2, function(r) {
    ok <- !is.na(r); v <- rep(NA_real_, length(r))
    v[ok] <- approx(seq_along(ref), ref, xout = r[ok], rule = 2)$y
    v
  })
  dimnames(out) <- dimnames(mat)
  out
}
zscore_genes <- function(mat) {
  mu <- rowMeans(mat, na.rm = TRUE); sdv <- rowSds(mat, na.rm = TRUE)
  sdv[sdv == 0 | !is.finite(sdv)] <- NA
  z <- (mat - mu) / sdv; z[!is.finite(z)] <- 0; z
}
read_expr_any <- function(path) {
  sep <- if (grepl("\\.csv(\\.(gz|bgz))?$", basename(path), ignore.case = TRUE)) "," else "\t"
  df <- fread(path, sep = sep, header = TRUE)
  mat <- as.matrix(df[, -1, with = FALSE]); rownames(mat) <- df[[1]]
  storage.mode(mat) <- "numeric"; mat
}

# ------------------------------------------------------------
# 4. Global loadings, feature genes and the tumors in the global PCA
# ------------------------------------------------------------
load_path <- file.path(out_dir, "pca_loadings_with_genes.tsv")
gene_path <- file.path(out_dir, "pca_feature_genes_common.tsv")
sc_path   <- file.path(out_dir, "pca_scores.tsv")
for (p in c(load_path, gene_path, sc_path))
  if (!file.exists(p)) stop("Not found: ", p, "  (run 01_pca.R first)")

L <- as.data.frame(fread(load_path))
L <- L[L$gene %in% fread(gene_path)[[1]], , drop = FALSE]
pcs <- paste0("PC", seq_len(n_shown))
if (!all(pcs %in% names(L))) stop("Loadings lack ", paste(pcs, collapse = "/"))
keep_keys <- fread(sc_path)$sample_key
message("[LOAD] ", nrow(L), " feature genes; ", length(keep_keys), " tumors in the global PCA")

# ------------------------------------------------------------
# 5. Within-cohort PCA and matching
# ------------------------------------------------------------
is_expr <- function(bn) {
  grepl("^(bulk_data|expression)_", bn) && !grepl("^(bulk_meta|expression_meta)_", bn) &&
    grepl("\\.(tsv|csv|txt)(\\.(gz|bgz))?$", bn, ignore.case = TRUE)
}
files <- list.files(in_dir, full.names = TRUE)
files <- files[vapply(basename(files), is_expr, logical(1))]
ds <- canon_dataset(sub("\\.(tsv|csv|txt)(\\.(gz|bgz))?$", "",
                        sub("^(bulk_data|expression)_", "", basename(files))))
files <- files[!duplicated(ds)]; ds <- ds[!duplicated(ds)]
if (!is.null(exclude_ds)) {
  k <- !(ds %in% canon_dataset(exclude_ds)); files <- files[k]; ds <- ds[k]
}
names(files) <- ds

set.seed(1)   # bootstrap intervals are the same on every run
res <- list()
for (d in sort(ds)) {
  mat <- read_expr_any(files[[d]])
  if (nrow(mat) < ncol(mat)) mat <- t(mat)
  rownames(mat) <- clean_gene_ids(rownames(mat))
  colnames(mat) <- trimws(colnames(mat))
  mat[!is.finite(mat)] <- NA
  if (should_log1p(mat)) mat <- log1p(mat)
  mat <- mat[rowMeans(is.na(mat)) < 0.2, , drop = FALSE]
  mat <- quantile_normalize(mat)

  # the same tumors the global PCA used
  mat <- mat[, paste(d, colnames(mat), sep = "::") %in% keep_keys, drop = FALSE]
  g <- intersect(rownames(mat), L$gene)
  if (ncol(mat) < 10 || length(g) < 100) {
    message("[SKIP] ", d, ": ", ncol(mat), " tumors, ", length(g), " genes")
    next
  }

  X  <- t(zscore_genes(mat[g, , drop = FALSE]))
  np <- min(n_search, ncol(X) - 1, nrow(X) - 1)
  rl <- prcomp_irlba(X, n = np, center = FALSE, scale. = FALSE)$rotation
  colnames(rl) <- paste0("PC", seq_len(ncol(rl)))
  Lg <- L[match(colnames(X), L$gene), , drop = FALSE]

  for (pk in pcs) {
    # best absolute match among the cohort's components
    rs <- apply(rl, 2, function(v) suppressWarnings(cor(v, Lg[[pk]])))
    rs[!is.finite(rs)] <- 0
    best <- names(rs)[which.max(abs(rs))]
    r_same <- if (pk %in% colnames(rl)) cor(rl[, pk], Lg[[pk]]) else NA_real_

    # bootstrap over genes, the unit the correlation is computed across
    bs <- vapply(seq_len(n_boot), function(b) {
      idx <- sample.int(nrow(rl), nrow(rl), replace = TRUE)
      suppressWarnings(cor(rl[idx, best], Lg[[pk]][idx]))
    }, numeric(1))
    ci <- quantile(abs(bs[is.finite(bs)]), c(0.025, 0.975), names = FALSE)

    res[[length(res) + 1]] <- data.table(
      dataset = d, pc = pk, n = ncol(mat), n_genes = nrow(rl),
      r = rs[[best]], r_abs = abs(rs[[best]]), matched_component = best,
      r_same_index = r_same, lo = ci[1], hi = ci[2])
  }
  message("[PCA] ", d, ": ", ncol(mat), " tumors, ", nrow(rl), " genes")
}

R <- rbindlist(res)
if (!nrow(R)) stop("No cohort produced a within-cohort PCA.")
fwrite(R, file.path(out_dir, "Fig4C_values.tsv"), sep = "\t")

cat("\n===== |r| WITH THE GLOBAL LOADINGS, BEST-MATCHING COMPONENT =====\n")
print(dcast(R, dataset + n ~ pc, value.var = "r_abs")[order(-n)])
cat("\n----- matched within-cohort component -----\n")
print(dcast(R, dataset + n ~ pc, value.var = "matched_component")[order(-n)])
cat("\n----- range across cohorts -----\n")
print(R[, .(min = round(min(r_abs), 3), max = round(max(r_abs), 3)), by = pc])

# ============================================================
# Panel C
# ============================================================
cohort_order <- label_of(unique(R[order(n), dataset]))   # smallest at the bottom

one_strip <- function(pk, show_labels) {
  d <- R[pc == pk]
  d[, label := factor(label_of(dataset), levels = cohort_order)]
  ggplot(d, aes(x = r_abs, y = label)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = RULE, linewidth = 1.0) +
    geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y",
                  width = 0.24, color = INK, linewidth = 0.9) +
    geom_point(aes(size = n), shape = 21, fill = "gray25", color = INK, stroke = 0.8) +
    scale_size_continuous(range = c(3.6, 9), guide = "none", limits = c(0, max(R$n))) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                       labels = label_number(accuracy = 0.1),
                       expand = expansion(mult = c(0.03, 0.03))) +
    theme_classic(base_size = 26) +
    theme(
      panel.border = element_rect(fill = NA, color = RULE, linewidth = 1.0),
      axis.line  = element_line(linewidth = 1.0, color = RULE),
      axis.ticks = element_line(linewidth = 1.0, color = RULE),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(size = 23, color = INK),
      # cohort names only on the first strip
      axis.text.y = if (show_labels) element_text(size = 23, color = INK) else element_blank(),
      axis.title = element_blank(),
      legend.position = "none",
      plot.title = element_text(size = 22, hjust = 0.5, color = INK, face = "plain"),
      plot.margin = margin(10, 22, 10, if (show_labels) 4 else 22)
    ) +
    labs(title = pk)
}

pcs_have <- intersect(pcs, unique(R$pc))
g <- wrap_plots(lapply(seq_along(pcs_have), function(k) one_strip(pcs_have[k], k == 1)),
                nrow = 1) + plot_layout(widths = rep(1, length(pcs_have)))

h <- max(6.0, 0.56 * length(unique(R$dataset)) + 2.0)
w <- 3.4 * length(pcs_have) + 2.0
ggsave(file.path(out_dir, "Fig4C.png"), g, width = w, height = h, dpi = 300)
message("[SAVE] ", file.path(out_dir, "Fig4C.png"))
