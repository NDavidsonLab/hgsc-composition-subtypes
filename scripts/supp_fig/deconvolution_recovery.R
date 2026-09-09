#!/usr/bin/env Rscript
# ============================================================
# Deconvolution recovery: inferred vs known composition
#
# Every other analysis in this paper takes InstaPrism proportions at face
# value. In the simulation the true composition is known by construction,
# so the same deconvolution can be run on the pseudobulks and scored
# against the truth.
#
# Why it matters for the argument:
#
#   Figure 3 reports how much composition explains subtype probability in
#   real tumours. That number is bounded by how well composition can be
#   recovered from bulk expression at all. If fibroblast is recovered with
#   rho = 0.95 and dendritic cells with rho = 0.3, then a weak
#   dendritic-subtype association in real tumours is uninformative - it
#   could be a real absence or a measurement failure, and nothing in the
#   real data distinguishes them.
#
#   It also gives an upper bound. Whatever composition explains in the
#   simulation, where it is known exactly, is more than it can explain in
#   real tumours where it is estimated.
#
# Usage:
#   Rscript deconvolution_recovery.R \
#     2_outputs/titration_3/pseudobulks_df.csv \
#     2_outputs/titration_3/prop_df.csv \
#     results/Fig2_recovery \
#     [2_outputs/titration_3/metadata_df.csv]
#
# Outputs:
#   <prefix>_scatter.pdf   inferred vs true, one panel per cell type
#   <prefix>_metrics.tsv   rho, RMSE, bias and slope per cell type
#   <prefix>_proportions.tsv  the per-sample values behind them
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(InstaPrism)
})

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
source(file.path(get_script_dir(), "plot_helpers.R"))

INK <- "grey30"

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3)
  stop("Usage: Rscript deconvolution_recovery.R <pseudobulks.csv> <prop_df.csv> ",
       "<out_prefix> [metadata.csv]")

pseudo_file <- args[1]
prop_file   <- args[2]
out_prefix  <- args[3]
meta_file   <- if (length(args) >= 4) args[4] else NULL

for (f in c(pseudo_file, prop_file)) if (!file.exists(f)) stop("Not found: ", f)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Load. pseudobulks_df is samples x genes; prop_df is samples x cell types,
# both in the same row order.
# ------------------------------------------------------------
message("[LOAD] ", pseudo_file)
P <- fread(pseudo_file)
truth <- fread(prop_file)
if (nrow(P) != nrow(truth))
  stop(nrow(P), " pseudobulks but ", nrow(truth), " rows of true proportions")

bulk <- t(as.matrix(P))          # genes x samples, as InstaPrism expects
colnames(bulk) <- paste0("sim_", seq_len(ncol(bulk)))
rm(P)
message("[DATA] ", nrow(bulk), " genes x ", ncol(bulk), " pseudobulks")

# The simulated counts are summed raw counts, which is the linear,
# count-like scale InstaPrism's multinomial model expects. No transform.
if (max(bulk, na.rm = TRUE) < 30) {
  message("[WARN] values look log-scaled; InstaPrism expects linear counts")
}

# Gene identifiers: the reference uses Ensembl, OV_refPhi uses symbols
if (any(grepl("^ENSG", rownames(bulk)))) {
  message("[MAP] Ensembl -> symbol")
  suppressPackageStartupMessages({
    library(org.Hs.eg.db); library(AnnotationDbi)
  })
  ens <- sub("\\..*$", "", rownames(bulk))
  m <- suppressMessages(AnnotationDbi::select(
    org.Hs.eg.db, keys = unique(ens), keytype = "ENSEMBL", columns = "SYMBOL"))
  m <- m[!is.na(m$SYMBOL), ]
  lut <- setNames(toupper(m$SYMBOL), m$ENSEMBL)
  sym <- unname(lut[ens])
  keep <- !is.na(sym) & !duplicated(sym)
  bulk <- bulk[keep, , drop = FALSE]
  rownames(bulk) <- sym[keep]
  message("[MAP] ", nrow(bulk), " genes with symbols")
}

# ------------------------------------------------------------
# Deconvolve with the same reference used on the real tumours
# ------------------------------------------------------------
message("[INSTAPRISM] deconvolving with the inbuilt ovarian reference")
# OV_refPhi is not exported by the package; the pipeline downloads it
# from the InstaPrismSourceCode repo, same as instamake_inbuilt.R does.
ref_path <- file.path(Sys.getenv("HOME"), "OV_refPhi.RDS")
if (!file.exists(ref_path)) {
  message("[REF] downloading OV_refPhi.RDS")
  download.file(
    "https://github.com/humengying0907/InstaPrismSourceCode/raw/main/refPhi/OV_refPhi.RDS",
    ref_path, mode = "wb")
}
OV_refPhi <- readRDS(ref_path)
message("[REF] loaded reference with ", length(OV_refPhi@phi.cs[, 1]), " genes")

res <- InstaPrism(bulk_Expr = bulk, refPhi_cs = OV_refPhi,
                  n.iter = 100, verbose = FALSE)
inferred <- t(res@Post.ini.ct@theta)   # samples x cell types
message("[INSTAPRISM] recovered ", ncol(inferred), " cell types")

# ------------------------------------------------------------
# Harmonise names and align
# ------------------------------------------------------------
# BuDDI's labels are not the reference's; map before normalising
fix_names <- function(x) {
  x <- gsub("\\.", " ", as.character(x))
  x <- sub("^Ovarian cancer cell$", "Malignant cell", x)
  x <- sub("^Myeloid cell$", "Monocyte", x)
  x
}
colnames(truth)    <- normalize_celltype(fix_names(colnames(truth)))
colnames(inferred) <- normalize_celltype(fix_names(colnames(inferred)))

common <- intersect(colnames(truth), colnames(inferred))
message("[MATCH] ", length(common), " cell types in both: ",
        paste(common, collapse = ", "))
miss_t <- setdiff(colnames(truth), common)
miss_i <- setdiff(colnames(inferred), common)
if (length(miss_t)) message("[MATCH] simulated only: ", paste(miss_t, collapse = ", "))
if (length(miss_i)) message("[MATCH] reference only: ", paste(miss_i, collapse = ", "))
if (!length(common)) stop("No shared cell types after harmonising names")

tru <- as.data.frame(truth)[, common, drop = FALSE]
inf <- as.data.frame(inferred)[, common, drop = FALSE]
tru <- tru / rowSums(tru)

long <- bind_rows(lapply(common, function(ct) {
  data.frame(cell_type = ct, sample = seq_len(nrow(tru)),
             true = tru[[ct]], inferred = inf[[ct]])
}))

if (!is.null(meta_file) && file.exists(meta_file)) {
  md <- as.data.frame(fread(meta_file)); md$sample <- seq_len(nrow(md))
  extra <- intersect(c("design", "focal_cell_type", "step_value"), names(md))
  if (length(extra)) long <- left_join(long, md[, c("sample", extra)], by = "sample")
}

fwrite(long, paste0(out_prefix, "_proportions.tsv"), sep = "\t")

# ------------------------------------------------------------
# Metrics
# ------------------------------------------------------------
met <- long %>%
  group_by(cell_type) %>%
  summarise(
    n = n(),
    rho = suppressWarnings(cor(true, inferred, method = "spearman")),
    pearson = suppressWarnings(cor(true, inferred)),
    rmse = sqrt(mean((inferred - true)^2)),
    bias = mean(inferred - true),
    slope = tryCatch(unname(coef(lm(inferred ~ true))[2]), error = function(e) NA),
    true_range = diff(range(true)),
    .groups = "drop") %>%
  arrange(desc(rho))

met$cell_type <- factor(met$cell_type, levels = met$cell_type)

cat("\n=== DECONVOLUTION RECOVERY ===\n")
print(as.data.frame(met), row.names = FALSE, digits = 3)
cat("\n  rho    rank correlation between inferred and true proportion\n")
cat("  bias   mean over- (+) or under- (-) estimation\n")
cat("  slope  1.0 = proportional; < 1 = compressed toward the mean\n")
cat("\n  A compartment with low rho cannot support a claim about its\n")
cat("  association with subtype in REAL tumours - a null there could be\n")
cat("  measurement failure rather than absence of a relationship.\n\n")

fwrite(met, paste0(out_prefix, "_metrics.tsv"), sep = "\t")

# ------------------------------------------------------------
# Scatter: inferred vs true, one panel per cell type
# ------------------------------------------------------------
long$cell_type <- factor(long$cell_type, levels = levels(met$cell_type))
lab <- met %>% transmute(cell_type,
                         label = sprintf("rho = %.2f", rho))

p <- ggplot(long, aes(true, inferred)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = INK, linewidth = 0.5) +
  geom_point(aes(colour = cell_type), size = 1.1, alpha = 0.35, shape = 16) +
  geom_smooth(method = "lm", se = FALSE, colour = INK, linewidth = 0.7) +
  geom_text(data = lab, aes(x = 0.02, y = 0.97, label = label),
            hjust = 0, vjust = 1, size = 5.5, colour = INK, inherit.aes = FALSE) +
  scale_color_celltype() +
  facet_wrap(~ cell_type, ncol = 3) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) +
  scale_y_continuous(breaks = c(0, 0.5, 1)) +
  theme_scatter_facets(base_size = 22) +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(size = 18, colour = INK),
        axis.text = element_text(size = 16, colour = INK),
        axis.title = element_text(size = 18, colour = INK),
        panel.spacing = unit(1.4, "lines")) +
  labs(x = "True proportion (set by design)",
       y = "Inferred proportion (InstaPrism)")

ggsave(paste0(out_prefix, "_scatter.pdf"), p, width = 11, height = 11,
       units = "in", useDingbats = FALSE)
ggsave(paste0(out_prefix, "_scatter.png"), p, width = 11, height = 11,
       units = "in", dpi = 300)

# ------------------------------------------------------------
# Compact summary bar, for use as a figure panel
# ------------------------------------------------------------
pb <- ggplot(met, aes(x = rho, y = cell_type, fill = cell_type)) +
  geom_col(width = 0.72, colour = INK, linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", rho)), hjust = -0.18,
            size = 5.5, colour = INK) +
  scale_fill_celltype() +
  scale_x_continuous(limits = c(0, 1.16), breaks = c(0, 0.5, 1),
                     expand = c(0, 0)) +
  scale_y_discrete(limits = rev(levels(met$cell_type))) +
  theme_classic(base_size = 22) +
  theme(legend.position = "none",
        axis.title.y = element_blank(),
        axis.text = element_text(size = 18, colour = INK),
        axis.title.x = element_text(size = 18, colour = INK),
        axis.line = element_line(linewidth = 0.6, colour = INK),
        axis.ticks.y = element_blank()) +
  labs(x = expression(paste("Recovery (Spearman ", rho, ")")))

ggsave(paste0(out_prefix, "_bar.pdf"), pb, width = 6.5, height = 5.5,
       units = "in", useDingbats = FALSE)
ggsave(paste0(out_prefix, "_bar.png"), pb, width = 6.5, height = 5.5,
       units = "in", dpi = 300)

message("[SAVE] ", out_prefix, "_scatter.pdf / _bar.pdf")
message("[SAVE] ", out_prefix, "_metrics.tsv / _proportions.tsv")