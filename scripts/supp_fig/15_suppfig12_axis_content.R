#!/usr/bin/env Rscript
# ============================================================
# 15  Supplementary Figure 12: what the leading axes contain
#
# The genes and gene sets that define PC1 to PC4. These panels were built
# for an earlier Figure 4 layout and are no longer in the main figure.
#
# Panels:
#   A-D  gene loadings for PC1 to PC4, the k largest in each direction
#   E-H  Hallmark GSEA of the signed loadings for PC1 to PC4
#
# PC4 is included even though Fig. 4 reads only the first three, so the
# panels tile evenly and a reader can see where the compositional
# structure stops.
#
# The loadings are what generate each component, so the enrichment
# restates the compositional interpretation rather than testing it
# independently. That belongs in the legend.
#
# Input:
#   results/Fig4_PCA_expression/pca_loadings_with_genes.tsv
#
# Outputs (results/supp_fig):
#   SuppFig12A.png ... SuppFig12D.png   loadings, PC1 to PC4
#   SuppFig12E.png ... SuppFig12H.png   GSEA, PC1 to PC4
#   SuppFig12<panel>_loadings_top_bottom.tsv
#   SuppFig12<panel>_GSEA_Hallmark.tsv  SuppFig12<panel>_GSEA_TOP<n>.tsv
#
# Usage (from the repo root):
#   Rscript scripts/supp_fig/15_suppfig12_axis_content.R \
#     [--fig4_dir results/Fig4_PCA_expression] [--k 10] \
#     [--top_n_dot 6] [--top_n_table 25] [--out_dir results/supp_fig]
#
# fgseaMultilevel estimates small p-values by sampling, so the seed (302)
# is set before each component and the enrichment tables reproduce.
# ============================================================

suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
  library(grid)
})
.here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
source(file.path(.here, "00_helpers.R"))

fig4_dir    <- opt("fig4_dir", "results/Fig4_PCA_expression")
k           <- as.integer(opt("k", 10))
top_n_dot   <- as.integer(opt("top_n_dot", 6))
top_n_table <- as.integer(opt("top_n_table", 25))
out_dir     <- opt("out_dir", PATHS$out_dir)

loadings_path <- file.path(fig4_dir, "pca_loadings_with_genes.tsv")
need_file(loadings_path, "scripts/fig4/01_pca.R")

PCS <- c("PC1", "PC2", "PC3", "PC4")
LOADING_PANEL <- setNames(paste0("SuppFig12", c("A", "B", "C", "D")), PCS)
GSEA_PANEL    <- setNames(paste0("SuppFig12", c("E", "F", "G", "H")), PCS)

df <- fread(loadings_path)
if (!("gene" %in% names(df))) stop("Loadings file must contain column 'gene'.")
df$gene <- as.character(df$gene)
PCS <- PCS[PCS %in% names(df)]
message("[LOAD] ", nrow(df), " genes; components ", paste(PCS, collapse = ", "))

make_loading_lollipop <- function(df, pc_col, k = 10, panel_name,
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

  save_tsv(out_tbl, paste0(panel_name, "_loadings_top_bottom"), out_dir)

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

  save_png(p, panel_name, 4.5, 5.5, out_dir)

  invisible(out_tbl)
}

# ------------------------------------------------------------
# A-D: gene loadings
# ------------------------------------------------------------
for (pc in PCS)
  make_loading_lollipop(df, pc_col = pc, k = k, panel_name = LOADING_PANEL[[pc]])

make_ranks <- function(load_df, pc_col) {
  r <- load_df[[pc_col]]
  names(r) <- load_df$gene
  r <- r[is.finite(r)]
  r <- tapply(r, names(r), function(v) v[which.max(abs(v))])
  r <- sort(r, decreasing = TRUE)
  r
}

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

plot_fgsea_dot <- function(fg, pc_label, top_n = 6, panel_name) {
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

  save_png(p, panel_name, 12.0, 5.5, out_dir)
  invisible(p)
}

# ------------------------------------------------------------
# E-H: Hallmark GSEA of the signed loadings
# ------------------------------------------------------------
for (pc in PCS) {
  set.seed(SEED)
  panel <- GSEA_PANEL[[pc]]
  fg <- run_fgsea(make_ranks(df, pc), pathways_H,
                  file.path(out_dir, paste0(panel, "_GSEA_Hallmark.tsv")))
  export_top_pathways(fg, pc, top_n = top_n_table,
                      out_file = file.path(out_dir, paste0(panel, "_GSEA_TOP",
                                                           top_n_table, ".tsv")))
  plot_fgsea_dot(fg, pc, top_n = top_n_dot, panel_name = panel)
}
