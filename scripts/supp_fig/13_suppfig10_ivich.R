#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 10: the Schildkraut cohort against the expanded
# deconvolution reference
#
# The Schildkraut tumors deconvolved against the 14-population reference
# of Ivich et al., which splits NK cell and ILC out of T cell, macrophage
# out of monocyte and pDC out of dendritic cell, and adds adipocyte. Each
# cell type's proportion against the four consensusOV probabilities.
#
# Panels, each four subtype rows in the grid of Fig. S2:
#
#   S10A  the nine cell types shared with the primary reference, in the
#         order of Figs. S2, S7 and S9, so the grid reads against S9B
#   S10B  the five the expanded reference adds
#
# Cell type colors are those of the Ivich reference.
#
# Outputs, written to [--out_dir] (default results/supp_fig):
#
#   SuppFig10A.png, SuppFig10B.png   PNG at 300 dpi
#   SuppFig10_stats.tsv              per pair: n, R2, slope, Spearman rho,
#                                    p, BH p
#
# Usage, from the repository root (normally run through 99_run_SuppFigs.R):
#
#   Rscript scripts/supp_fig/13_suppfig10_ivich.R \
#     [--merged data_local/deconvolution/merged/merged_ALL.csv] \
#     [--ivich data_local/deconvolution/instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx] \
#     [--cohort SCHILDKRAUT] [--cohort_col dataset] [--sheet 1] \
#     [--out_dir results/supp_fig] [--r2_threshold 0.195]
#
# Inputs: merged_ALL.csv for the subtype probabilities, and the Ivich
# InstaPrism output (xlsx, or csv/tsv), first column the sample id and one
# column per cell type. The xlsx is provided rather than built by either
# pipeline and has to be copied into data_local/deconvolution. Sample ids
# are joined after stripping a leading "Sample_".
# ============================================================

suppressPackageStartupMessages({
  library(tidyr)
  library(grid)
  library(readxl)
  library(stringr)
})
.here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
source(file.path(.here, "00_helpers.R"))

merged_in   <- opt("merged", PATHS$merged_all)
ivich_in    <- opt("ivich", "data_local/deconvolution/instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx")
cohort_pick <- opt("cohort", "SCHILDKRAUT")
cohort_col  <- opt("cohort_col", "dataset")
sheet_in    <- opt("sheet", NULL)
out_dir     <- opt("out_dir", PATHS$out_dir)
r2_thresh   <- as.numeric(opt("r2_threshold", 0.195))

need_file(merged_in, "the deconvolution pipeline (deconvolution/)")
need_file(ivich_in, paste0("neither pipeline; it is provided, and has to be ",
                           "copied into data_local/deconvolution"))

# the Ivich reference's own order and colors
IVICH_LEVELS <- c(
  "T cell", "B cell", "Plasma cell", "NK cell", "ILC", "Monocyte",
  "Macrophage", "Dendritic cell", "pDC", "Mast cell", "Endothelial cell",
  "Fibroblast", "Adipocyte", "Malignant cell"
)
IVICH_COLORS <- c(
  "T cell"           = "#08306B",
  "B cell"           = "#08519C",
  "Plasma cell"      = "#2171B5",
  "NK cell"          = "#4292C6",
  "ILC"              = "#6BAED6",
  "Monocyte"         = "#9ECAE1",
  "Macrophage"       = "#006D2C",
  "Dendritic cell"   = "#31A354",
  "pDC"              = "#74C476",
  "Mast cell"        = "#A1D99B",
  "Endothelial cell" = "#D55E00",
  "Fibroblast"       = "#C9A000",
  "Adipocyte"        = "#BDBDBD",
  "Malignant cell"   = "#CC79A7"
)
# the nine shared with the primary reference, in the order used in Fig.
# S2, S7 and S9, then the five the expanded reference adds
SHARED <- c("Malignant cell", "Fibroblast", "Endothelial cell", "Monocyte",
            "T cell", "B cell", "Plasma cell", "Dendritic cell", "Mast cell")
ADDED  <- c("Macrophage", "NK cell", "ILC", "pDC", "Adipocyte")
SUB_COLS <- c("IMR", "DIF", "PRO", "MES")

# column headers in the Ivich sheet -> the reference's own names. Kept
# separate from to_display(), which maps onto nine compartments and would
# fold macrophage into monocyte.
ivich_name <- function(x) {
  x <- str_squish(str_replace_all(str_replace_all(x, "_", " "), "\\.", " "))
  x <- str_replace(x, regex("^t\\s*cells?$", ignore_case = TRUE), "T cell")
  x <- str_replace(x, regex("^b\\s*cells?$", ignore_case = TRUE), "B cell")
  x <- str_replace(x, regex("^plasma\\s*cells?$", ignore_case = TRUE), "Plasma cell")
  x <- str_replace(x, regex("^nk\\s*cells?$", ignore_case = TRUE), "NK cell")
  x <- str_replace(x, regex("^ilc(s)?$", ignore_case = TRUE), "ILC")
  x <- str_replace(x, regex("^monocytes?$", ignore_case = TRUE), "Monocyte")
  x <- str_replace(x, regex("^macrophages?$", ignore_case = TRUE), "Macrophage")
  x <- str_replace(x, regex("^dendritic\\s*cells?$|^dc$", ignore_case = TRUE), "Dendritic cell")
  x <- str_replace(x, regex("^pdc$", ignore_case = TRUE), "pDC")
  x <- str_replace(x, regex("^mast\\s*cells?$", ignore_case = TRUE), "Mast cell")
  x <- str_replace(x, regex("^endothelial\\s*cells?$", ignore_case = TRUE), "Endothelial cell")
  x <- str_replace(x, regex("^fibroblasts?$", ignore_case = TRUE), "Fibroblast")
  x <- str_replace(x, regex("^adipocytes?$", ignore_case = TRUE), "Adipocyte")
  str_replace(x, regex("^epithelial\\s*cells?$|^malignant\\s*cells?$", ignore_case = TRUE),
              "Malignant cell")
}

# ------------------------------------------------------------
# Subtype probabilities, from the merged file
# ------------------------------------------------------------
m <- as.data.frame(fread(merged_in))
if (!all(SUB_COLS %in% names(m)))
  stop(merged_in, ": needs columns ", paste(SUB_COLS, collapse = ", "))
id_col <- intersect(c("sample", "sample_global", "id"), names(m))[1]
if (is.na(id_col)) stop(merged_in, ": no sample id column found")

sub <- m
if (cohort_col %in% names(m))
  sub <- sub[toupper(as.character(sub[[cohort_col]])) == toupper(cohort_pick), ]
sub <- sub %>% transmute(id = as.character(.data[[id_col]]), across(all_of(SUB_COLS)))
message("[SUBTYPE] ", nrow(sub), " tumors from ", cohort_pick, " (id column: ", id_col, ")")

# ------------------------------------------------------------
# Ivich proportions
# ------------------------------------------------------------
ext <- tolower(tools::file_ext(ivich_in))
iv <- if (ext %in% c("xlsx", "xls")) {
  if (is.null(sheet_in)) as.data.frame(read_excel(ivich_in))
  else as.data.frame(read_excel(ivich_in, sheet = sheet_in))
} else {
  as.data.frame(fread(ivich_in))
}
iv <- iv[, colSums(!is.na(iv)) > 0, drop = FALSE]
names(iv)[1] <- "id"
iv$id <- as.character(iv$id)
names(iv)[-1] <- ivich_name(names(iv)[-1])

have <- intersect(IVICH_LEVELS, names(iv))
missing <- setdiff(IVICH_LEVELS, have)
if (length(missing)) message("[IVICH] not in the table: ", paste(missing, collapse = ", "))
message("[IVICH] ", nrow(iv), " tumors, ", length(have), " cell types")

# merged_ALL carries "Sample_18341X11" where the InstaPrism sheet carries
# "18341X11", so both sides are stripped to the bare identifier
bare_id <- function(x) sub("^Sample[_-]?", "", as.character(x))
sub$id_join <- bare_id(sub$id)
iv$id_join  <- bare_id(iv$id)

d <- inner_join(sub, iv[, c("id_join", have)], by = "id_join")
if (!nrow(d))
  stop("No samples shared between the two tables after stripping the 'Sample_' ",
       "prefix. merged uses e.g. '", sub$id[1], "', the sheet uses e.g. '", iv$id[1], "'.")
message("[JOIN] ", nrow(d), " tumors matched; ",
        length(setdiff(sub$id_join, iv$id_join)), " only in merged, ",
        length(setdiff(iv$id_join, sub$id_join)), " only in the sheet")

long <- d %>%
  pivot_longer(all_of(have), names_to = "ct", values_to = "proportion") %>%
  pivot_longer(all_of(SUB_COLS), names_to = "subtype", values_to = "prob") %>%
  mutate(subtype = factor(subtype, levels = subtype_levels)) %>%
  filter(is.finite(proportion), is.finite(prob))

stats <- grid_stats(long, r2_thresh, "expanded reference, all cell types")
save_tsv(stats, "SuppFig10_stats", out_dir)

cat("\n=== PANEL ORDER ===\n")
cat("  A, shared with the primary reference: ",
    paste(SHARED[SHARED %in% have], collapse = ", "), "\n", sep = "")
cat("  B, added by the expanded reference:   ",
    paste(ADDED[ADDED %in% have], collapse = ", "), "\n\n", sep = "")

gA <- compartment_grid(long, stats, cts = SHARED, colors = IVICH_COLORS, dense = TRUE)
gB <- compartment_grid(long, stats, cts = ADDED,  colors = IVICH_COLORS, dense = TRUE)
save_png(gA, "SuppFig10A", 4.45 * sum(SHARED %in% have), 19.0, out_dir)
save_png(gB, "SuppFig10B", 4.45 * sum(ADDED %in% have),  19.0, out_dir)
