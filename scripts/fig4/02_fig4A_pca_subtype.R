#!/usr/bin/env Rscript
# ============================================================
# Figure 4A: primary tumors in the PC1-PC2 plane, colored by subtype
#
# Reads the PCA written by 01_pca.R and the consensusOV calls in
# merged_ALL.csv.
#
# Panel:
#
#   Fig4A  the 1,935 unique tumors on PC1 and PC2, filled by consensusOV
#          call. Each axis title gives the variance that component
#          explains and, below it, the share of its variance explained by
#          subtype (eta squared).
#
# Eta squared is the between-subtype sum of squares over the total sum of
# squares for a component's scores, so it reads like an R2 for subtype as
# a four-level factor.
#
# Outputs, written to <out_dir>:
#
#   Fig4A.png                the panel, PNG at 300 dpi
#   Fig4A_subtype_eta2.tsv   subtype eta squared for every computed PC
#
# The console log prints the eta squared values reported in the Results
# text (PC1, PC2 and PC3).
#
# Usage, from the repository root (normally run through 99_run_Fig4.R):
#
#   Rscript scripts/fig4/02_fig4A_pca_subtype.R <merged_dir> <out_dir>
#
#   merged_dir  the folder holding merged_ALL.csv
#   out_dir     where 01_pca.R wrote its tables; the panel is written here
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite
  library(ggplot2)
})

# ------------------------------------------------------------
# 0. Shared helpers
#
# plot_helpers.R holds the subtype palette (subtype_colors,
# subtype_levels). It may sit beside this script or one level up in
# scripts/.
# ------------------------------------------------------------
get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
.helpers <- c(file.path(get_script_dir(), "plot_helpers.R"),
              file.path(dirname(get_script_dir()), "plot_helpers.R"))
.hit <- .helpers[file.exists(.helpers)]
if (!length(.hit))
  stop("plot_helpers.R not found in ",
       paste(unique(dirname(.helpers)), collapse = " or "))
source(.hit[1])

# ------------------------------------------------------------
# 1. Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2)
  stop("Usage: Rscript 02_fig4A_pca_subtype.R <merged_dir> <out_dir>")
merged_dir <- args[1]
out_dir    <- args[2]

# ------------------------------------------------------------
# 2. Load and join
#
# Scores are keyed <dataset>::<sample>. Dataset names are put in the same
# canonical form on both sides ("TCGA.RNASeqV2_eset" and "TCGA_RNASeqV2"
# both become "TCGA_RNASeqV2"), as in 01_pca.R.
# ------------------------------------------------------------
scores_path <- file.path(out_dir, "pca_scores.tsv")
ve_path     <- file.path(out_dir, "pca_variance_explained.tsv")
merged_path <- file.path(merged_dir, "merged_ALL.csv")
for (p in c(scores_path, ve_path, merged_path))
  if (!file.exists(p)) stop("Not found: ", p, if (p != merged_path) "  (run 01_pca.R first)")

scores <- fread(scores_path)
ve_dt  <- fread(ve_path)
ve     <- setNames(ve_dt$var_explained, ve_dt$PC)
merged <- fread(merged_path)

canon_dataset <- function(x) {
  x <- as.character(x); x <- gsub("\\.", "_", x); x <- gsub("_eset$", "", x); trimws(x)
}
key_of <- function(ds, sm) paste(canon_dataset(ds), trimws(as.character(sm)), sep = "::")

scores$.key <- key_of(sub("::.*$", "", scores$sample_key), sub("^.*::", "", scores$sample_key))
merged$.key <- key_of(merged$dataset, merged$sample)
merged <- merged[!duplicated(merged$.key)]

i <- match(scores$.key, merged$.key)
message("[JOIN] ", sum(!is.na(i)), " of ", nrow(scores), " tumors matched to merged_ALL")
if (sum(!is.na(i)) < 10) stop("Join failed.")

scores$subtype <- factor(merged$subtype[i], levels = subtype_levels)
dfA <- scores[!is.na(scores$subtype)]
message("[DATA] ", nrow(dfA), " tumors with a subtype call")

# ------------------------------------------------------------
# 3. Subtype eta squared per PC
# ------------------------------------------------------------
eta2 <- function(y, g) {
  ok <- is.finite(y) & !is.na(g)
  y <- y[ok]; g <- droplevels(factor(g[ok]))
  sum(tapply(y, g, function(z) length(z) * (mean(z) - mean(y))^2)) / sum((y - mean(y))^2)
}
pcs <- grep("^PC[0-9]+$", names(scores), value = TRUE)
eta_dt <- data.table(PC = pcs,
                     eta2 = vapply(pcs, function(pc) eta2(dfA[[pc]], dfA$subtype), numeric(1)))

cat("\n===== SUBTYPE ETA SQUARED PER PC =====\n")
print(eta_dt[, .(PC, eta2 = round(eta2, 3))])
fwrite(eta_dt, file.path(out_dir, "Fig4A_subtype_eta2.tsv"), sep = "\t")

# ============================================================
# Panel A
# ============================================================
axis_title <- function(pc) {
  e <- eta_dt$eta2[eta_dt$PC == pc]
  paste0(pc, " (", round(100 * ve[[pc]], 1), "%)\n",
         "subtype η² = ", sprintf("%.3f", e))
}
# y axis titles read bottom to top, so the eta squared line, which sits
# farther from the axis, comes first
y_title <- function(pc) {
  e <- eta_dt$eta2[eta_dt$PC == pc]
  paste0("subtype η² = ", sprintf("%.3f", e), "\n",
         pc, " (", round(100 * ve[[pc]], 1), "%)")
}

INK <- "gray10"

p <- ggplot(dfA, aes(PC1, PC2)) +
  geom_point(aes(fill = subtype), shape = 21, color = "black",
             stroke = 0.35, alpha = 0.9, size = 4.2) +
  scale_fill_manual(values = subtype_colors, breaks = subtype_levels, drop = FALSE) +
  theme_classic(base_size = 30) +
  theme(
    panel.border = element_rect(color = "gray30", fill = NA, linewidth = 0.8),
    axis.line  = element_line(linewidth = 0.6, color = INK),
    axis.ticks = element_line(linewidth = 0.6, color = INK),
    axis.text  = element_text(size = 24, color = INK),
    axis.title = element_text(size = 24, color = INK, lineheight = 1.1),
    legend.position = "right",
    legend.title = element_text(size = 24, color = INK),
    legend.text  = element_text(size = 24, color = INK),
    legend.margin = margin(l = 8),
    legend.key.width  = unit(0.9, "lines"),
    legend.key.height = unit(0.9, "lines"),
    plot.title = element_text(size = 24, face = "plain", color = INK),
    plot.margin = margin(10, 10, 10, 10)
  ) +
  guides(fill = guide_legend(override.aes = list(size = 5, alpha = 1))) +
  labs(x = axis_title("PC1"), y = y_title("PC2"), fill = "Subtype",
       title = paste0("All cohorts, n = ", format(nrow(dfA), big.mark = ","),
                      " unique tumors"))

ggsave(file.path(out_dir, "Fig4A.png"), p, width = 7.5, height = 7.0, dpi = 300)
message("[SAVE] ", file.path(out_dir, "Fig4A.png"))
