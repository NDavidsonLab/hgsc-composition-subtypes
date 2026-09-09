#!/usr/bin/env Rscript
# ============================================================
# consensusOV on one simulation design, written to a named output
#
# This is the CSV-producing half of consensous_snake.Rmd, extracted so it
# can be run once per design without overwriting anything.
#
# Two reasons not to reuse the Rmd directly:
#
#   1. It hardcodes ./2_outputs/buddiprop.csv and
#      results/BuDDI_ConsensusOV_merged.csv. Running it for `native` and
#      then for `epithelial` overwrites the first with the second, and
#      the overwrite is silent.
#
#   2. Its later chunks fail on these designs and take the render down
#      with them, after the CSV has been written. Survivable, but it
#      makes the exit code meaningless.
#
# Everything up to and including the merged CSV is identical to the Rmd:
# same SingleCellExperiment construction, same non-zero gene filter, same
# logNormCounts, same ENSEMBL to ENTREZID map, same
# get.consensus.subtypes call, same long-form reshape, same cell type
# renaming and factor order. runPCA and runTSNE are dropped because they
# only fed the Rmd's plots and do not touch the subtype calls.
#
# One thing is added. The design metadata is carried into the output
# alongside the composition, so a figure reads one file rather than
# joining two on a positional id. Every join of that kind is a place the
# wrong step value can be attached to the wrong mixture without anything
# failing, and there were five of them across the plotting scripts.
#
# Usage:
#   Rscript run_consensusov.R \
#     --meta   <design>/metadata_df.csv \
#     --pseudo <design>/pseudobulks_df.csv \
#     --prop   <design>/prop_df.csv \
#     --out    results/subtypes_<design>.csv
# ============================================================

suppressPackageStartupMessages({
  library(consensusOV)
  library(SingleCellExperiment)
  library(EnrichmentBrowser)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(scater)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
})

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}

meta_f   <- opt("meta")
pseudo_f <- opt("pseudo")
prop_f   <- opt("prop")
out_f    <- opt("out")

for (x in c(meta_f, pseudo_f, prop_f, out_f))
  if (is.null(x)) stop("--meta, --pseudo, --prop and --out are all required")
for (f in c(meta_f, pseudo_f, prop_f))
  if (!file.exists(f)) stop("Not found: ", f)

dir.create(dirname(out_f), recursive = TRUE, showWarnings = FALSE)

meta   <- read.csv(meta_f)
pseudo <- read.csv(pseudo_f)
prop   <- read.csv(prop_f)

# id is assigned positionally in all three files, so a length mismatch
# would silently pair the wrong rows.
if (!(nrow(meta) == nrow(pseudo) && nrow(pseudo) == nrow(prop)))
  stop("Row counts differ: metadata ", nrow(meta), ", pseudobulks ",
       nrow(pseudo), ", proportions ", nrow(prop),
       ". id is assigned positionally, so these must agree.")

message("[LOAD] ", nrow(pseudo), " pseudobulks x ", ncol(pseudo), " genes")

# ------------------------------------------------------------
# SingleCellExperiment, as in the Rmd
# ------------------------------------------------------------
sce <- SingleCellExperiment(
  assays  = list(counts = as.matrix(t(pseudo))),
  colData = DataFrame(meta)
)

counts.mat <- assay(sce, "counts")
nonzero.genes <- rowSums(counts.mat) > 0
message("[FILTER] ", sum(!nonzero.genes), " all-zero genes dropped; ",
        sum(nonzero.genes), " retained")
sce <- sce[nonzero.genes, ]

sce <- scater::logNormCounts(sce)

sce.entrez <- EnrichmentBrowser::idMap(sce, org = "hsa",
                                       from = "ENSEMBL", to = "ENTREZID")
message("[MAP] ", nrow(sce.entrez), " genes mapped to ENTREZID")

am  <- as.matrix(assay(sce.entrez, "logcounts"))
cst <- consensusOV::get.consensus.subtypes(am, names(sce.entrez))

sts <- sub("_consensus$", "", as.vector(cst$consensusOV.subtypes))
message("[CALL] subtype distribution:")
print(table(sts))
message("[CALL] median margin: ",
        signif(median(consensusOV::margin(cst$rf.probs)), 3))

probs <- data.frame(cst$rf.probs)

# ------------------------------------------------------------
# Long-form merge, as in the Rmd's "data wrangling 2" chunk
#
# The design metadata joins here too. It is added before the pivots so
# its columns are carried through as identifiers rather than being
# pivoted into the cell type or subtype columns.
# ------------------------------------------------------------
props <- prop |>
  mutate(id = seq_len(n())) |>
  dplyr::select(-any_of("X"))

ov <- probs |>
  mutate(id = seq_len(n())) |>
  dplyr::select(-any_of("X"))

# The call and its margin are properties of the mixture, not of any one
# subtype, so they belong beside the metadata rather than in the long
# probability column.
md <- meta |>
  mutate(id = seq_len(n()),
         call = sts,
         margin = as.numeric(consensusOV::margin(cst$rf.probs))) |>
  dplyr::select(-any_of("X"))

# a metadata column named like a compartment or a subtype would be
# swept into the pivots below and silently change the output shape
clash <- intersect(names(md), c(names(props), names(ov)))
clash <- setdiff(clash, "id")
if (length(clash))
  stop("Metadata column(s) collide with the proportion or probability ",
       "tables: ", paste(clash, collapse = ", "),
       ". Rename them in simulate_designs.py.")

md_cols <- setdiff(names(md), "id")

merged <- props |>
  full_join(ov, by = "id") |>
  full_join(md, by = "id") |>
  pivot_longer(cols = !matches(c("^id$", "_consensus",
                                 paste0("^(", paste(md_cols, collapse = "|"),
                                        ")$"))),
               names_to = "cell_type", values_to = "cell_type_proportion") |>
  pivot_longer(cols = contains("_consensus"),
               names_to = "subtype", values_to = "values_ov") |>
  mutate(subtype = str_remove(subtype, "_consensus")) |>
  mutate(subtype = as.factor(subtype)) |>
  mutate(cell_type = case_when(
    cell_type == "B.cell"              ~ "B cell",
    cell_type == "Dendritic.cell"      ~ "Dendritic cell",
    cell_type == "Endothelial.cell"    ~ "Endothelial cell",
    cell_type == "Fibroblast"          ~ "Fibroblast",
    cell_type == "Mast.cell"           ~ "Mast cell",
    cell_type == "Myeloid.cell"        ~ "Monocytes",
    cell_type == "Ovarian.cancer.cell" ~ "Malignant cell",
    cell_type == "Plasma.cell"         ~ "Plasma cell",
    cell_type == "T.cell"              ~ "T cell"
  ))

merged <- merged |>
  mutate(cell_type = factor(cell_type,
    levels = c("T cell", "B cell", "Monocytes", "Dendritic cell",
               "Mast cell", "Plasma cell", "Endothelial cell",
               "Fibroblast", "Malignant cell")))

if (any(is.na(merged$cell_type)))
  warning(sum(is.na(merged$cell_type)),
          " rows have an unmapped cell_type. A compartment name changed ",
          "upstream and the case_when above did not catch it.")

# identifiers first, then what was varied, then the measurements
front <- intersect(c("id", "call", "margin", md_cols), names(merged))
merged <- merged |>
  dplyr::select(all_of(front), everything())

write_csv(merged, out_f)
message("[SAVE] ", out_f, "  (", length(unique(merged$id)),
        " pseudobulks, ", nrow(merged), " rows)")
message("[COLS] ", paste(names(merged), collapse = ", "))