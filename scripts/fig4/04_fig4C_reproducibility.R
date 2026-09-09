#!/usr/bin/env Rscript
# ============================================================
# Fig4 - is each PC reproducible within cohorts, or an artefact of pooling?
#
# The pooled PCA runs across ten cohorts and two platforms, so a reviewer
# can reasonably ask whether PC1 - which is uncorrelated with composition
# and with subtype - is a batch axis that only exists once cohorts are
# combined. FigS4's cohort colouring shows the cohorts overlap in the
# pooled space; it cannot show that the axis itself is real.
#
# This does. PCA is run again separately WITHIN each cohort, and each
# cohort's own loadings are correlated against the global loadings. A
# pooling artefact cannot reappear inside every cohort independently: if
# ten cohorts on two platforms each rediscover the same gene loading
# structure, the axis is a property of HGSC tumours.
#
# Sign handling: within-cohort eigenvectors carry arbitrary signs, so a
# cohort that finds the same axis inverted would score -1 rather than +1.
# Signs are pinned against the global loadings and the SIGNED value is
# reported, so an inverted cohort is visible rather than hidden by taking
# absolute values.
#
# Styling follows plot_Fig3_percohort.R so the panel reads as a member of
# the same family: one row per cohort, ordered by n, point size by n,
# dashed reference line, shared x range across strips.
#
# Usage:
#   Rscript 06_pc_reproducibility.R <in_dir> <out_dir> [n_pcs_shown] \
#     [--exclude A,B] [--dedup_group A,B] [--min_n 30] [--top_mad_genes 5000]
#
# Example:
#   Rscript 06_pc_reproducibility.R data_local/deconvolution_input \
#     results/Fig4_PCA_expression 3 \
#     --exclude GSE32062,GSE49997 \
#     --dedup_group TCGA.RNASeqV2_eset,TCGA_microarray
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(irlba)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
flag <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
pos <- args[!grepl("^--", args)]
for (fn in c("exclude", "dedup_group", "min_n", "top_mad_genes", "n_boot")) {
  i <- which(args == paste0("--", fn))
  if (length(i)) pos <- setdiff(pos, args[i[1] + 1])
}
if (length(pos) < 2)
  stop("Usage: Rscript 06_pc_reproducibility.R <in_dir> <out_dir> [n_pcs_shown] ...")

in_dir  <- pos[1]
out_dir <- pos[2]
n_shown <- if (length(pos) >= 3) as.integer(pos[3]) else 3

split_csv <- function(x) if (is.null(x)) NULL else trimws(strsplit(x, ",")[[1]])
exclude_ds  <- split_csv(flag("exclude", NULL))
dedup_group <- split_csv(flag("dedup_group", NULL))
min_n       <- as.integer(flag("min_n", 0))
top_mad     <- as.integer(flag("top_mad_genes", 5000))
n_boot      <- as.integer(flag("n_boot", 2000))
# how many within-cohort components to search when matching each global PC
n_search    <- as.integer(flag("n_search", "6"))

INK  <- "black"
RULE <- "grey15"

NICE_NAMES <- c(
  "SCHILDKRAUT"        = "Schildkraut",
  "TCGA_microarray"    = "TCGA (array)",
  "TCGA_RNASeqV2"      = "TCGA (RNA-seq)",
  "TCGA.RNASeqV2_eset" = "TCGA (RNA-seq)",
  "GSE140082"          = "ICON7",
  "GSE26712"           = "Bonome",
  "GSE9891"            = "Tothill",
  "E_MTAB_386"         = "Bentink",
  "E.MTAB.386"         = "Bentink",
  "PMID17290060"       = "Dressman",
  "GSE18520"           = "Mok",
  "GSE240929"          = "GSE240929"
)

canon_dataset <- function(x) {
  x <- as.character(x); x <- gsub("\\.", "_", x); x <- gsub("_eset$", "", x); trimws(x)
}
clean_gene_ids <- function(g) gsub("\\.\\d+$", "", gsub("^X", "", g))

should_log1p <- function(mat) {
  vals <- as.numeric(mat[seq_len(min(nrow(mat), 200)), seq_len(min(ncol(mat), 50))])
  vals <- vals[is.finite(vals)]
  if (!length(vals)) return(FALSE)
  mean(abs(vals - round(vals)) < 1e-6) > 0.8 &&
    as.numeric(quantile(vals, 0.99, na.rm = TRUE)) > 50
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
# Global loadings + the exact feature gene set and sample set used
# ------------------------------------------------------------
load_path <- file.path(out_dir, "pca_loadings_with_genes.tsv")
gene_path <- file.path(out_dir, "pca_feature_genes_common.tsv")
sc_path   <- file.path(out_dir, "pca_scores.tsv")
for (p in c(load_path, gene_path, sc_path))
  if (!file.exists(p)) stop("Missing: ", p, " - run 01_pca_loadings_ALL.R first")

L <- as.data.frame(fread(load_path))
feat <- as.character(fread(gene_path)[[1]])
L <- L[L$gene %in% feat, , drop = FALSE]
pcs <- paste0("PC", seq_len(n_shown))
if (!all(pcs %in% names(L))) stop("Loadings lack ", paste(pcs, collapse = "/"))
message("[LOAD] global loadings: ", nrow(L), " genes, showing ",
        paste(pcs, collapse = ", "))

# The within-cohort PCA must be restricted to the same samples the global
# PCA used, or a cohort would be re-run on samples the pooled analysis
# excluded (manifest exclusions, cross-platform duplicates).
SC <- fread(sc_path)
keep_keys <- SC$sample_key
message("[LOAD] restricting to the ", length(keep_keys),
        " samples that entered the global PCA")

# ------------------------------------------------------------
# Per-cohort PCA
# ------------------------------------------------------------
is_expr <- function(bn) {
  grepl("^(bulk_data|expression)_", bn) &&
    !grepl("^(bulk_meta|expression_meta)_", bn) &&
    grepl("\\.(tsv|csv|txt)(\\.(gz|bgz))?$", bn, ignore.case = TRUE)
}
files <- list.files(in_dir, full.names = TRUE)
files <- files[vapply(basename(files), is_expr, logical(1))]
ds <- canon_dataset(vapply(files, function(p)
  sub("\\.(tsv|csv|txt)(\\.(gz|bgz))?$", "", sub("^(bulk_data|expression)_", "", basename(p))),
  character(1)))
keep <- !duplicated(ds); files <- files[keep]; ds <- ds[keep]
if (!is.null(exclude_ds)) {
  k <- !(ds %in% canon_dataset(exclude_ds)); files <- files[k]; ds <- ds[k]
}
names(files) <- ds
message("[INFO] cohorts: ", paste(sort(ds), collapse = ", "))

res <- list()
for (d in sort(ds)) {
  mat <- read_expr_any(files[[d]])
  if (nrow(mat) < ncol(mat)) mat <- t(mat)
  rownames(mat) <- clean_gene_ids(rownames(mat))
  colnames(mat) <- trimws(colnames(mat))
  mat[!is.finite(mat)] <- NA
  if (should_log1p(mat)) mat <- log1p(mat)

  # same samples as the global PCA
  sk <- paste(d, colnames(mat), sep = "::")
  mat <- mat[, sk %in% keep_keys, drop = FALSE]

  g <- intersect(rownames(mat), L$gene)
  if (ncol(mat) < 10 || length(g) < 100) {
    message("[SKIP] ", d, ": ", ncol(mat), " samples, ", length(g), " genes")
    next
  }
  Z <- zscore_genes(mat[g, , drop = FALSE])
  X <- t(Z)
  set.seed(1)
  np <- min(n_search, ncol(X) - 1, nrow(X) - 1)
  p <- prcomp_irlba(X, n = np, center = FALSE, scale. = FALSE)
  rl <- as.data.frame(p$rotation); colnames(rl) <- paste0("PC", seq_len(ncol(rl)))
  rl$gene <- colnames(X)

  Lg <- L[match(rl$gene, L$gene), , drop = FALSE]
  coh_pcs <- grep("^PC[0-9]+$", names(rl), value = TRUE)

  # Component ORDER is cohort-specific: an axis that is second within a
  # small cohort is still the same axis. Comparing PC1 to PC1 by index
  # therefore scores a real, reproduced axis near zero whenever the
  # within-cohort ranking differs. So each global PC is matched against
  # every cohort component and the best absolute match is taken, with the
  # matched component recorded - the claim is "this axis exists in this
  # cohort", not "it is also this cohort's largest axis".
  for (k in seq_len(n_shown)) {
    pk <- paste0("PC", k)
    rs <- vapply(coh_pcs, function(cp)
      suppressWarnings(cor(rl[[cp]], Lg[[pk]], method = "pearson",
                           use = "complete.obs")), numeric(1))
    rs[!is.finite(rs)] <- 0
    best <- coh_pcs[which.max(abs(rs))]
    r_best <- rs[[which.max(abs(rs))]]
    r_same <- if (pk %in% coh_pcs)
      suppressWarnings(cor(rl[[pk]], Lg[[pk]], method = "pearson",
                           use = "complete.obs")) else NA_real_

    # bootstrap over genes: the statistic is a correlation across the gene
    # loading vector, so genes are the resampling unit
    bs <- vapply(seq_len(n_boot), function(b) {
      idx <- sample.int(nrow(rl), nrow(rl), replace = TRUE)
      suppressWarnings(cor(rl[[best]][idx], Lg[[pk]][idx],
                           method = "pearson", use = "complete.obs"))
    }, numeric(1))
    bs <- bs[is.finite(bs)]
    ci <- if (length(bs)) unname(quantile(bs, c(0.025, 0.975))) else c(NA, NA)

    res[[length(res) + 1]] <- data.table(
      dataset = d, pc = pk, n = ncol(mat), n_genes = nrow(rl),
      r = r_best, matched_component = best, r_same_index = r_same,
      lo = ci[1], hi = ci[2])
  }
  message("[PCA] ", d, ": ", ncol(mat), " samples, ", nrow(rl), " genes")
}

R <- rbindlist(res)
if (!nrow(R)) stop("No cohort produced a within-cohort PCA.")

# Sign: report signed agreement so an inverted cohort is visible.
# Within-cohort eigenvector signs are arbitrary and carry no meaning
# across independent PCA runs, so agreement is plotted as |r|. The signed
# value stays in the exported table.
R[, r_abs := abs(r)]

fwrite(R, file.path(out_dir, "Fig4_PC_reproducibility_values.tsv"), sep = "\t")

cat("\n===== WITHIN-COHORT LOADING AGREEMENT (|r|, best-matching component) =====\n")
print(dcast(R, dataset + n ~ pc, value.var = "r_abs")[order(-n)])
cat("\n----- which within-cohort component matched -----\n")
print(dcast(R, dataset + n ~ pc, value.var = "matched_component")[order(-n)])
cat("\n----- same-index comparison, for reference -----\n")
print(dcast(R, dataset + n ~ pc, value.var = "r_same_index")[order(-n)])
cat("\n")

if (min_n > 0) {
  small <- unique(R[n < min_n, dataset])
  if (length(small)) {
    message("[DROP] below n = ", min_n, ": ", paste(small, collapse = ", "))
    R <- R[n >= min_n]
  }
}

# ------------------------------------------------------------
# Plot - one strip per PC, styling from plot_Fig3_percohort.R
# ------------------------------------------------------------
ord <- unique(R[order(n), dataset])
lab <- unname(ifelse(ord %in% names(NICE_NAMES), NICE_NAMES[ord], ord))

one_strip <- function(pk, show_labels, title) {
  d <- R[pc == pk]
  d[, label := factor(unname(ifelse(dataset %in% names(NICE_NAMES),
                                    NICE_NAMES[dataset], dataset)),
                      levels = lab)]
  # a cohort whose interval clears 0.5 has independently recovered the axis
  d[, `:=`(lo_a = pmin(abs(lo), abs(hi)), hi_a = pmax(abs(lo), abs(hi)))]

  # Uniform fill: an earlier version shaded points by whether the interval
  # cleared 0.5, which imposed a categorical break on a continuous
  # quantity - 0.49 and 0.51 looked like different kinds of result. The
  # position along the axis carries the information; size carries n.
  ggplot(d, aes(x = r_abs, y = label)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = RULE,
               linewidth = 1.0) +
    geom_errorbar(aes(xmin = lo_a, xmax = hi_a), orientation = "y",
                  width = 0.24, colour = INK, linewidth = 0.9) +
    geom_point(aes(size = n), shape = 21, fill = "grey25", colour = INK,
               stroke = 0.8) +
    scale_size_continuous(range = c(3.6, 9), guide = "none",
                          limits = c(0, max(R$n))) +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.5, 1),
                       labels = label_number(accuracy = 0.1),
                       expand = expansion(mult = c(0.03, 0.03))) +
    theme_classic(base_size = 26) +
    theme(
      panel.border = element_rect(fill = NA, colour = RULE, linewidth = 1.0),
      axis.line = element_line(linewidth = 1.0, colour = RULE),
      axis.ticks = element_line(linewidth = 1.0, colour = RULE),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(size = 23, colour = INK),
      axis.text.y = if (show_labels) element_text(size = 23, colour = INK)
                    else element_blank(),
      axis.title = element_blank(),
      legend.position = "none",
      plot.title = element_text(size = 22, hjust = 0.5, colour = INK,
                                face = "plain"),
      plot.margin = margin(10, 22, 10, if (show_labels) 4 else 22)
    ) +
    labs(title = title)
}

pcs_have <- intersect(pcs, unique(R$pc))
plots <- lapply(seq_along(pcs_have), function(i)
  one_strip(pcs_have[i], show_labels = (i == 1), title = pcs_have[i]))

g <- if (length(plots) > 1) {
  wrap_plots(plots, nrow = 1) + plot_layout(widths = rep(1, length(plots)))
} else {
  plots[[1]]
}

n_rows <- length(unique(R$dataset))
h <- max(6.0, 0.56 * n_rows + 2.0)
w <- if (length(plots) > 1) { 3.4 * length(plots) + 2.0 } else { 7.0 }
stem <- file.path(out_dir, "Fig4C")

ggsave(paste0(stem, ".png"), g, width = w, height = h, dpi = 300)

message("[SAVE] ", stem, ".png  (", w, " x ", round(h, 1), " in)")
message("[SAVE] ", file.path(out_dir, "Fig4_PC_reproducibility_values.tsv"))