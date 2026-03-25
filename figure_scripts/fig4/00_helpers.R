# Helper functions for Figure 4 scripts.

suppressPackageStartupMessages({
  library(data.table)
  library(matrixStats)
  library(irlba)
  library(ggplot2)
  library(dplyr)
  library(fgsea)
  library(msigdbr)
})

save_3fmt <- function(p, prefix, width, height, dpi = 600) {
  ggsave(paste0(prefix, ".pdf"),  p, width = width, height = height, useDingbats = FALSE)
  ggsave(paste0(prefix, ".png"),  p, width = width, height = height, dpi = dpi)
  ggsave(paste0(prefix, ".tiff"), p, width = width, height = height,
         dpi = dpi, device = "tiff", compression = "lzw")
}

canon_dataset <- function(x) {
  x <- as.character(x)
  x <- gsub("\\.", "_", x)
  x <- gsub("_eset$", "", x)
  trimws(x)
}
canon_sample <- function(x) trimws(as.character(x))

strip_dataset_prefix <- function(sample, dataset) {
  sample <- as.character(sample)
  dataset <- as.character(dataset)
  s <- trimws(sample)
  s <- sub(paste0("^", dataset, "[_.]"), "", s)
  ds_us <- canon_dataset(dataset)
  s <- sub(paste0("^", ds_us, "[_.]"), "", s)
  trimws(s)
}

clean_gene_ids <- function(g) {
  g <- gsub("^X", "", g)
  g <- gsub("\\.\\d+$", "", g)
  g
}

should_log1p <- function(mat) {
  vals <- as.numeric(mat[seq_len(min(nrow(mat), 200)),
                        seq_len(min(ncol(mat), 50))])
  vals <- vals[is.finite(vals)]
  if (!length(vals)) return(FALSE)
  frac_int <- mean(abs(vals - round(vals)) < 1e-6)
  q99 <- as.numeric(quantile(vals, 0.99, na.rm = TRUE))
  (frac_int > 0.8 && q99 > 50)
}

zscore_genes <- function(mat) {
  mu <- rowMeans(mat, na.rm = TRUE)
  sdv <- rowSds(mat, na.rm = TRUE)
  sdv[sdv == 0 | !is.finite(sdv)] <- NA
  z <- (mat - mu) / sdv
  z[!is.finite(z)] <- 0
  z
}

top_by_mad <- function(mat, top_n = 5000) {
  if (top_n <= 0) return(rownames(mat))
  mads <- rowMads(mat, na.rm = TRUE)
  o <- order(mads, decreasing = TRUE)
  rownames(mat)[o[seq_len(min(top_n, length(o)))]]
}

read_expr_any <- function(path) {
  bn <- basename(path)
  sep <- "\t"
  if (grepl("\\.csv(\\.(gz|bgz))?$", bn, ignore.case = TRUE)) sep <- ","
  df <- fread(path, sep = sep, header = TRUE)
  rn <- df[[1]]
  mat <- as.matrix(df[, -1, with = FALSE])
  rownames(mat) <- rn
  storage.mode(mat) <- "numeric"
  mat
}

export_top_loadings_per_pc <- function(load_df, pcs, top_n = 50, out_file) {
  stopifnot("gene" %in% names(load_df))
  out_list <- list()

  for (pc in pcs) {
    if (!(pc %in% names(load_df))) next
    tmp <- data.table(
      pc      = pc,
      gene    = as.character(load_df$gene),
      loading = as.numeric(load_df[[pc]])
    )
    tmp <- tmp[is.finite(loading)]

    pos <- tmp[order(-loading)][1:min(top_n, .N)]
    pos[, direction := "positive"]

    neg <- tmp[order(loading)][1:min(top_n, .N)]
    neg[, direction := "negative"]

    out_list[[pc]] <- rbind(pos, neg, fill = TRUE)
  }

  out_dt <- rbindlist(out_list, fill = TRUE)
  out_dt <- out_dt[order(pc, direction, ifelse(direction == "positive", -loading, loading))]
  fwrite(out_dt, out_file, sep = "\t")
  invisible(out_dt)
}

make_ranks <- function(load_df, pc_col) {
  r <- load_df[[pc_col]]
  names(r) <- load_df$gene
  r <- r[is.finite(r)]
  # if duplicate gene symbols exist, keep max |loading|
  r <- tapply(r, names(r), function(v) v[which.max(abs(v))])
  r <- sort(r, decreasing = TRUE)
  r
}
