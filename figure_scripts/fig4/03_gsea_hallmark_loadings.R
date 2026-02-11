#!/usr/bin/env Rscript
# ============================================================
# Fig4 — GSEA on PC loadings (Hallmark ONLY)
#   - reads: pca_loadings_with_genes.tsv
#   - ranks genes by PC loading
#   - runs fgseaMultilevel on Hallmark gene sets only
#   - outputs TSVs + dotplots for:
#       * Fig4E: PC1 Hallmark GSEA
#       * Fig4G: PC2 Hallmark GSEA
#   - writes compact top tables (top +/- by FDR) for each PC
#
# Usage:
#   Rscript 03_gsea_hallmark_loadings.R <out_dir> [top_n_dot] [top_n_table]
#
# Required in out_dir:
#   pca_loadings_with_genes.tsv
#
# Outputs in out_dir:
#   - Fig4E_GSEA_Hallmark_PC1.tsv
#   - Fig4G_GSEA_Hallmark_PC2.tsv
#   - Fig4E_GSEA_TOP<top_n_table>_Hallmark_PC1.tsv
#   - Fig4G_GSEA_TOP<top_n_table>_Hallmark_PC2.tsv
#   - Fig4E_GSEA_Hallmark_PC1.pdf/png/tiff
#   - Fig4G_GSEA_Hallmark_PC2.pdf/png/tiff
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(fgsea)
  library(msigdbr)
  library(grid)   # unit()
})

args <- commandArgs(trailingOnly = TRUE)

usage_and_quit <- function(exit_code = 1L) {
  cat(
    "\n",
    "Usage:\n",
    "  Rscript 03_gsea_hallmark_loadings.R <out_dir> [top_n_dot] [top_n_table]\n\n",
    "Example:\n",
    "  Rscript 03_gsea_hallmark_loadings.R results/Fig4_PCA_expression 6 25\n\n",
    sep = ""
  )
  quit(status = exit_code, save = "no")
}

if (length(args) < 1) {
  message("[ERROR] Missing required argument: <out_dir>")
  usage_and_quit(2L)
}

out_dir <- args[1]
top_n_dot <- ifelse(length(args) >= 2, as.integer(args[2]), 6)
top_n_table <- ifelse(length(args) >= 3, as.integer(args[3]), 25)

if (!dir.exists(out_dir)) stop("out_dir does not exist: ", out_dir)

message("[INFO] Output dir:   ", out_dir)
message("[INFO] top_n_dot:    ", top_n_dot)
message("[INFO] top_n_table:  ", top_n_table)

save_3fmt <- function(p, prefix, width, height, dpi = 600) {
  ggsave(paste0(prefix, ".pdf"),  p, width = width, height = height, useDingbats = FALSE)
  ggsave(paste0(prefix, ".png"),  p, width = width, height = height, dpi = dpi)
  ggsave(paste0(prefix, ".tiff"), p, width = width, height = height,
         dpi = dpi, device = "tiff", compression = "lzw")
}

loadings_path <- file.path(out_dir, "pca_loadings_with_genes.tsv")
if (!file.exists(loadings_path)) stop("Missing: ", loadings_path)
load_df <- fread(loadings_path)
if (!("gene" %in% names(load_df))) stop("Loadings file must contain column 'gene'.")
load_df$gene <- as.character(load_df$gene)

make_ranks <- function(load_df, pc_col) {
  r <- load_df[[pc_col]]
  names(r) <- load_df$gene
  r <- r[is.finite(r)]
  r <- tapply(r, names(r), function(v) v[which.max(abs(v))])
  r <- sort(r, decreasing = TRUE)
  r
}

hallmark <- msigdbr(species = "Homo sapiens", category = "H") |>
  dplyr::select(gs_name, gene_symbol)
pathways_H <- split(hallmark$gene_symbol, hallmark$gs_name)

run_fgsea <- function(ranks, pathways, out_tsv) {
  fg <- fgsea::fgseaMultilevel(
    pathways = pathways,
    stats    = ranks,
    minSize  = 10,
    maxSize  = 500
  )
  fg <- as.data.table(fg)[order(padj, -abs(NES))]
  fwrite(fg, out_tsv, sep = "\t")
  message("[SAVE] ", out_tsv)
  fg
}

export_top_pathways <- function(fg, pc_label, top_n = 25, out_file) {
  fg <- as.data.table(fg)
  if (!nrow(fg)) return(invisible(NULL))

  fg[, pathway_clean := gsub("^HALLMARK_", "", pathway)]

  fg_pos <- fg[NES > 0][order(padj, -NES)][1:min(top_n, .N)]
  fg_neg <- fg[NES < 0][order(padj,  NES)][1:min(top_n, .N)]

  out <- rbind(
    fg_pos[, .(label = "Hallmark", pc = pc_label, direction = "positive",
               pathway = pathway_clean, NES, padj, pval, size, leadingEdge)],
    fg_neg[, .(label = "Hallmark", pc = pc_label, direction = "negative",
               pathway = pathway_clean, NES, padj, pval, size, leadingEdge)],
    fill = TRUE
  )

  fwrite(out, out_file, sep = "\t")
  message("[SAVE] ", out_file)
  invisible(out)
}

plot_fgsea_dot <- function(fg, pc_label, top_n = 6, out_prefix) {
  if (!nrow(fg)) return(NULL)

  fg <- as.data.table(fg)
  fg_pos <- fg[NES > 0][order(padj, -NES)][1:min(top_n, .N)]
  fg_neg <- fg[NES < 0][order(padj,  NES)][1:min(top_n, .N)]
  sub <- rbind(fg_pos, fg_neg)
  if (!nrow(sub)) return(NULL)

  sub[, pathway := gsub("^HALLMARK_", "", pathway)]
  sub[, pathway := factor(pathway, levels = pathway[order(NES)])]

  p <- ggplot(sub, aes(x = NES, y = pathway, size = -log10(padj))) +
    geom_point() +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.8, color = "grey60") +
    scale_size_continuous(range = c(2, 8)) +
    theme_bw() +
    theme(
      axis.title.y = element_blank(),
      axis.title.x = element_text(size = 26),
      axis.text.y  = element_text(size = 22),
      axis.text.x  = element_text(size = 22),
      legend.title = element_text(size = 22),
      legend.text  = element_text(size = 20),
      legend.key.size = unit(0.6, "cm"),
      panel.grid.major.y = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 1.0),
      panel.grid.minor   = element_blank(),
      plot.margin  = margin(8, 8, 8, 8)
    ) +
    labs(
      x = "NES",
      title = paste0(pc_label, " Hallmark GSEA"),
      size  = expression(-log[10]("FDR"))
    )

  save_3fmt(p, out_prefix, width = 12.0, height = 5.5, dpi = 600)
  message("[SAVE] ", out_prefix, ".[pdf/png/tiff]")
  invisible(p)
}

# ----------------------------
# Run PC1 (Fig4E)
# ----------------------------
r_PC1 <- make_ranks(load_df, "PC1")
fg_PC1 <- run_fgsea(r_PC1, pathways_H, file.path(out_dir, "Fig4E_GSEA_Hallmark_PC1.tsv"))
export_top_pathways(
  fg_PC1, "PC1", top_n = top_n_table,
  out_file = file.path(out_dir, paste0("Fig4E_GSEA_TOP", top_n_table, "_Hallmark_PC1.tsv"))
)
plot_fgsea_dot(fg_PC1, "PC1", top_n = top_n_dot, out_prefix = file.path(out_dir, "Fig4E_GSEA_Hallmark_PC1"))

# ----------------------------
# Run PC2 (Fig4G)
# ----------------------------
r_PC2 <- make_ranks(load_df, "PC2")
fg_PC2 <- run_fgsea(r_PC2, pathways_H, file.path(out_dir, "Fig4G_GSEA_Hallmark_PC2.tsv"))
export_top_pathways(
  fg_PC2, "PC2", top_n = top_n_table,
  out_file = file.path(out_dir, paste0("Fig4G_GSEA_TOP", top_n_table, "_Hallmark_PC2.tsv"))
)
plot_fgsea_dot(fg_PC2, "PC2", top_n = top_n_dot, out_prefix = file.path(out_dir, "Fig4G_GSEA_Hallmark_PC2"))

message("\n✅ Fig4 Hallmark GSEA complete. Outputs in: ", out_dir)
