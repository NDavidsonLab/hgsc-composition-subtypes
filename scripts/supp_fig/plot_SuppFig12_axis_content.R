#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 12: what the leading axes contain
#
# One idea: the genes and gene sets that define PC1, PC2 and PC3. These
# panels were built for an earlier Figure 4 layout and are no longer in
# the main figure.
#
# Panels, four components each:
#   A-D  gene loadings, the k largest in each direction
#   E-H  Hallmark GSEA of the signed loadings
#
# PC4 is included even though Fig. 4 reads only the first three, so the
# panels tile evenly and a reader can see where the compositional
# structure stops.
#
# The loadings are what generate each component, so the enrichment
# restates the compositional interpretation rather than testing it
# independently. That belongs in the legend.
#
# Reads pca_loadings_with_genes.tsv from the Figure 4 PCA directory and
# writes alongside the other supplementary figures.
#
# Usage:
#   Rscript plot_SuppFig12_axis_content.R <pca_dir> <out_dir> \
#     [k] [top_n_dot] [top_n_table]
#
# Example:
#   Rscript plot_SuppFig12_axis_content.R \
#     results/Fig4_PCA_expression results 10 6 25
#
# Outputs:
#   - SuppFig12_PC<k>_loadings_top_bottom.tsv    for k = 1..4
#   - SuppFig12_PC<k>_loadings.pdf/png/tiff
#   - SuppFig12_GSEA_Hallmark_PC<k>.tsv
#   - SuppFig12_GSEA_TOP<top_n_table>_Hallmark_PC<k>.tsv
#   - SuppFig12_GSEA_Hallmark_PC<k>.pdf/png/tiff
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(dplyr)
  library(fgsea)
  library(msigdbr)
  library(grid)
})

args <- commandArgs(trailingOnly = TRUE)

usage_and_quit <- function(exit_code = 1L) {
  cat("\n",
      "Usage:\n",
      "  Rscript plot_SuppFig12_axis_content.R <pca_dir> <out_dir> [k] [top_n_dot] [top_n_table]\n\n",
      "Example:\n",
      "  Rscript plot_SuppFig12_axis_content.R results/Fig4_PCA_expression results 10 6 25\n\n",
      sep = "")
  quit(status = exit_code, save = "no")
}

if (length(args) < 2) {
  message("[ERROR] Missing required arguments: <pca_dir> <out_dir>")
  usage_and_quit(2L)
}

# the loadings live with the Figure 4 PCA; the panels go where the other
# supplementary figures are written
pca_dir     <- args[1]
out_dir     <- args[2]
k           <- ifelse(length(args) >= 3, as.integer(args[3]), 10)
top_n_dot   <- ifelse(length(args) >= 4, as.integer(args[4]), 6)
top_n_table <- ifelse(length(args) >= 5, as.integer(args[5]), 25)

if (!dir.exists(pca_dir)) stop("pca_dir does not exist: ", pca_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] PCA dir:     ", pca_dir)
message("[INFO] Output dir:  ", out_dir)
message("[INFO] k:           ", k)
message("[INFO] top_n_dot:   ", top_n_dot)
message("[INFO] top_n_table: ", top_n_table)

# four components, so the panels tile evenly as two rows of two
PCS <- c("PC1", "PC2", "PC3", "PC4")

save_3fmt <- function(p, prefix, width, height, dpi = 600) {
  ggsave(paste0(prefix, ".pdf"),  p, width = width, height = height, useDingbats = FALSE)
  ggsave(paste0(prefix, ".png"),  p, width = width, height = height, dpi = dpi)
  ggsave(paste0(prefix, ".tiff"), p, width = width, height = height,
         dpi = dpi, device = "tiff", compression = "lzw")
}

loadings_path <- file.path(pca_dir, "pca_loadings_with_genes.tsv")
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

# ------------------------------------------------------------
# A-D: gene loadings
# ------------------------------------------------------------
for (pc in PCS) {
  make_loading_lollipop(df, pc_col = pc, k = k,
                        out_prefix = file.path(out_dir,
                                               paste0("SuppFig12_", pc)))
}

make_ranks <- function(load_df, pc_col) {
  r <- load_df[[pc_col]]
  names(r) <- load_df$gene
  r <- r[is.finite(r)]
  r <- tapply(r, names(r), function(v) v[which.max(abs(v))])
  r <- sort(r, decreasing = TRUE)
  r
}

# the GSEA half was written against a frame called load_df; the loadings
# were already read above, so the same object is reused rather than the
# file being opened twice
load_df <- df

hallmark <- if ("collection" %in% names(formals(msigdbr::msigdbr))) {
  msigdbr(species = "Homo sapiens", collection = "H")
} else {
  msigdbr(species = "Homo sapiens", category = "H")
} |>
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
      plot.title   = element_text(size = 34, hjust = 0.5, face = "plain",
                                  colour = "grey10",
                                  margin = margin(0, 0, 10, 0)),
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

# ------------------------------------------------------------
# E-H: Hallmark GSEA of the signed loadings
# ------------------------------------------------------------
for (pc in PCS) {
  ranks <- make_ranks(load_df, pc)
  fg <- run_fgsea(ranks, pathways_H,
                  file.path(out_dir,
                            paste0("SuppFig12_GSEA_Hallmark_", pc, ".tsv")))
  export_top_pathways(
    fg, pc, top_n = top_n_table,
    out_file = file.path(out_dir,
                         paste0("SuppFig12_GSEA_TOP", top_n_table,
                                "_Hallmark_", pc, ".tsv"))
  )
  plot_fgsea_dot(fg, pc, top_n = top_n_dot,
                 out_prefix = file.path(out_dir,
                                        paste0("SuppFig12_GSEA_Hallmark_", pc)))
}

message("\nFig. S12 complete. Outputs in: ", out_dir)