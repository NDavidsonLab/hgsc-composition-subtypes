#!/usr/bin/env Rscript
# ============================================================
# Fig4 — Gene loadings lollipop plots ONLY
#   - reads: pca_loadings_with_genes.tsv
#   - makes lollipop plots (top + bottom loadings) for:
#       * Fig4D: PC1 gene loadings
#       * Fig4F: PC2 gene loadings
#   - writes the plotted tables for reproducibility
#
# Usage:
#   Rscript 02_lollipop_loadings.R <out_dir> [k]
#
# Required in out_dir:
#   pca_loadings_with_genes.tsv
#
# Outputs in out_dir:
#   - Fig4D_PC1_loadings_top_bottom.tsv
#   - Fig4D_PC1_loadings.pdf/png/tiff
#   - Fig4F_PC2_loadings_top_bottom.tsv
#   - Fig4F_PC2_loadings.pdf/png/tiff
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)   # unit()
})

args <- commandArgs(trailingOnly = TRUE)

usage_and_quit <- function(exit_code = 1L) {
  cat(
    "\n",
    "Usage:\n",
    "  Rscript 02_lollipop_loadings.R <out_dir> [k]\n\n",
    "Example:\n",
    "  Rscript 02_lollipop_loadings.R results/Fig4_PCA_expression 10\n\n",
    sep = ""
  )
  quit(status = exit_code, save = "no")
}

if (length(args) < 1) {
  message("[ERROR] Missing required argument: <out_dir>")
  usage_and_quit(2L)
}

out_dir <- args[1]
k <- ifelse(length(args) >= 2, as.integer(args[2]), 10)

if (!dir.exists(out_dir)) stop("out_dir does not exist: ", out_dir)

message("[INFO] Output dir: ", out_dir)
message("[INFO] k:          ", k)

save_3fmt <- function(p, prefix, width, height, dpi = 600) {
  ggsave(paste0(prefix, ".pdf"),  p, width = width, height = height, useDingbats = FALSE)
  ggsave(paste0(prefix, ".png"),  p, width = width, height = height, dpi = dpi)
  ggsave(paste0(prefix, ".tiff"), p, width = width, height = height,
         dpi = dpi, device = "tiff", compression = "lzw")
}

loadings_path <- file.path(out_dir, "pca_loadings_with_genes.tsv")
if (!file.exists(loadings_path)) stop("Missing: ", loadings_path)

df <- fread(loadings_path)
if (!("gene" %in% names(df))) stop("Loadings file must contain column 'gene'.")
df$gene <- as.character(df$gene)

make_loading_lollipop <- function(df, pc_col, k = 10, out_prefix,
                                  pos_color = "#000000", neg_color = "#000000") {
  if (!(pc_col %in% colnames(df))) stop("Missing PC column: ", pc_col)

  tmp <- df[, .(gene, loading = as.numeric(get(pc_col)))]
  tmp <- tmp[is.finite(loading)]
  if (nrow(tmp) == 0) stop("No finite loadings for ", pc_col)

  tmp <- tmp[order(loading, decreasing = TRUE)]
  pos <- head(tmp, k)
  neg <- tail(tmp, k)

  out_tbl <- rbind(
    data.table(direction = "positive", pos),
    data.table(direction = "negative", neg)
  )
  out_tbl <- out_tbl[order(loading)]
  out_tbl[, gene := factor(gene, levels = gene)]

  fwrite(out_tbl, paste0(out_prefix, "_loadings_top_bottom.tsv"), sep = "\t")
  message("[SAVE] ", paste0(out_prefix, "_loadings_top_bottom.tsv"))

  p <- ggplot(out_tbl, aes(x = loading, y = gene)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.85, color = "grey60") +
    geom_segment(aes(x = 0, xend = loading, yend = gene),
                 linewidth = 0.8, color = "grey70") +
    geom_point(aes(color = direction), size = 5) +
    scale_color_manual(values = c(positive = pos_color, negative = neg_color), guide = "none") +
    theme_bw() +
    theme(
      axis.title.x = element_text(size = 24),
      axis.title.y = element_blank(),
      axis.text.x  = element_text(size = 20),
      axis.text.y  = element_text(size = 18),
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1.0),
      axis.line    = element_blank(),
      axis.ticks.y = element_blank(),
      plot.margin  = margin(8, 8, 8, 8)
    ) +
    labs(x = paste0(pc_col, " loading"))

  save_3fmt(p, paste0(out_prefix, "_loadings"), width = 4.5, height = 5.5, dpi = 600)
  message("[SAVE] ", paste0(out_prefix, "_loadings.[pdf/png/tiff]"))

  invisible(out_tbl)
}

# Fig4D: PC1
make_loading_lollipop(df, pc_col = "PC1", k = k, out_prefix = file.path(out_dir, "Fig4D_PC1"))

# Fig4F: PC2
make_loading_lollipop(df, pc_col = "PC2", k = k, out_prefix = file.path(out_dir, "Fig4F_PC2"))

message("\n✅ Fig4 lollipop plots complete. Outputs in: ", out_dir)
