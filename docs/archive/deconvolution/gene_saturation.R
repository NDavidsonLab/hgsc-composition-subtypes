#!/usr/bin/env Rscript
# ============================================================
# Gene-universe saturation (rarefaction) analysis
#
# Question this answers:
#   The master gene list is derived from the cells in part_1. A reviewer
#   can reasonably ask whether a larger cell sample would have yielded a
#   larger gene universe — i.e. whether the 23,422-gene feature space is
#   an artefact of how many cells were used.
#
#   This builds a rarefaction curve: subsample n cells, count how many
#   genes are detected in at least `min_cells` of them, repeat across a
#   ladder of n. If the curve plateaus well before the full cell count,
#   gene discovery has saturated and the gene universe is a property of
#   the tissue rather than of the sampling depth.
#
# Usage:
#   Rscript gene_saturation.R <sce.rds> [out_prefix] [n_replicates]
#
#   e.g. Rscript scripts/gene_saturation.R \
#          data_local/deconvolution_input/single_cell_GSE180661.rds \
#          results/gene_saturation 5
#
# Outputs:
#   <out_prefix>.tsv  - the curve (n_cells, replicate, n_genes)
#   <out_prefix>.pdf  - plot with a saturation annotation
#   <out_prefix>.png
#
# Notes:
#   - Two detection thresholds are reported. min_cells = 1 is the
#     permissive definition (a gene counts if any cell expresses it) and
#     saturates slowly because rare genes keep appearing. min_cells = 3
#     is the one worth quoting: it excludes single-droplet artefacts and
#     is what "reliably detected" means in practice.
#   - Reports the cell count at which each curve reaches 95% and 99% of
#     its full-data value. That number is the answer to the reviewer's
#     question.
# ============================================================

suppressPackageStartupMessages({
  library(SingleCellExperiment)
  library(Matrix)
  library(ggplot2)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript gene_saturation.R <sce.rds> [out_prefix] [n_replicates]")
}

sce_file   <- args[1]
out_prefix <- if (length(args) >= 2) args[2] else "gene_saturation"
n_reps     <- if (length(args) >= 3) as.integer(args[3]) else 5L

set.seed(302)  # matches the pipeline's sampling seed

dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
message("[LOAD] ", sce_file)
sce <- readRDS(sce_file)
cnt <- counts(sce)
n_cells_total <- ncol(cnt)
n_genes_total <- nrow(cnt)
message("[INFO] ", n_genes_total, " genes x ", n_cells_total, " cells")

# Ladder of subsample sizes: dense at the low end where the curve moves,
# sparse at the top where it should be flat.
ladder <- unique(round(c(
  seq(500, 5000, by = 500),
  seq(7500, 25000, by = 2500),
  seq(30000, n_cells_total, by = 10000),
  n_cells_total
)))
ladder <- ladder[ladder <= n_cells_total]

thresholds <- c(1L, 3L)

# ------------------------------------------------------------
# Rarefaction
# ------------------------------------------------------------
# rowSums on a logical sparse matrix gives, per gene, the number of
# cells with non-zero counts. Cheaper than tabulating per gene.
rows <- list()

for (thr in thresholds) {
  message("[RUN] detection threshold: gene present in >= ", thr, " cell(s)")
  for (n in ladder) {
    reps <- if (n == n_cells_total) 1L else n_reps  # full set has no variance
    for (r in seq_len(reps)) {
      idx <- sample.int(n_cells_total, n)
      sub <- cnt[, idx, drop = FALSE]
      n_det <- sum(Matrix::rowSums(sub > 0) >= thr)
      rows[[length(rows) + 1L]] <- data.table(
        min_cells  = thr,
        n_cells    = n,
        replicate  = r,
        n_genes    = n_det
      )
    }
    message("   n=", format(n, big.mark = ","), "  genes=", n_det)
  }
}

curve <- rbindlist(rows)
fwrite(curve, paste0(out_prefix, ".tsv"), sep = "\t")

# ------------------------------------------------------------
# Where does it saturate?
# ------------------------------------------------------------
summ <- curve[, .(mean_genes = mean(n_genes),
                  sd_genes   = sd(n_genes)), by = .(min_cells, n_cells)]

sat_report <- summ[, {
  full <- mean_genes[which.max(n_cells)]
  f95  <- min(n_cells[mean_genes >= 0.95 * full])
  f99  <- min(n_cells[mean_genes >= 0.99 * full])
  .(full_genes = round(full),
    cells_95pct = f95,
    cells_99pct = f99)
}, by = min_cells]

message("\n=== SATURATION SUMMARY ===")
print(sat_report)
message("\nInterpretation: 'cells_95pct' is the number of cells needed to")
message("recover 95% of the genes found using all ", format(n_cells_total, big.mark = ","), " cells.")
message("If that is well below the full count, gene discovery has saturated.")

fwrite(sat_report, paste0(out_prefix, "_summary.tsv"), sep = "\t")

# ------------------------------------------------------------
# Plot
# ------------------------------------------------------------
summ[, threshold := factor(paste0("detected in \u2265 ", min_cells, " cell(s)"))]

p <- ggplot(summ, aes(x = n_cells, y = mean_genes, colour = threshold)) +
  geom_ribbon(aes(ymin = mean_genes - sd_genes,
                  ymax = mean_genes + sd_genes,
                  fill = threshold),
              alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.4) +
  scale_x_continuous(labels = scales::comma) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    x = "Cells sampled",
    y = "Genes detected",
    colour = NULL, fill = NULL,
    title = "Gene discovery saturates below the cell count used for the gene universe",
    subtitle = paste0("GSE180661 reference; ", n_reps,
                      " random subsamples per point (seed 302)")
  ) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank())

# annotate the 95% point for the stricter threshold
ann <- sat_report[min_cells == 3L]
if (nrow(ann)) {
  p <- p +
    geom_vline(xintercept = ann$cells_95pct, linetype = "dashed",
               colour = "grey40", linewidth = 0.4) +
    annotate("text", x = ann$cells_95pct, y = min(summ$mean_genes),
             label = paste0("  95% of genes by ",
                            format(ann$cells_95pct, big.mark = ","), " cells"),
             hjust = 0, vjust = 0, size = 3.2, colour = "grey30")
}

ggsave(paste0(out_prefix, ".pdf"), p, width = 7, height = 5)
ggsave(paste0(out_prefix, ".png"), p, width = 7, height = 5, dpi = 300)

message("\n[SAVE] ", out_prefix, ".tsv / _summary.tsv / .pdf / .png")
message("[DONE]")