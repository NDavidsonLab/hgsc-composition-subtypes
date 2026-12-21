#!/usr/bin/env Rscript
# ============================================================
# What the GSE180661 chunks contain
#
# The split is seeded and the chunks are large, so it is easy to assume
# they are a cross-section of the atlas without checking. This reads the
# barcodes the split wrote, joins them to the published cell
# annotations, and reports what came out.
#
# Three numbers matter downstream:
#
#   annotation rate    the published table lists only the cells the
#                      original authors kept, so matching against it is
#                      the quality filter. A low rate means the barcode
#                      formats disagree, not that the cells are poor.
#
#   patients           an unshuffled split of a GEO deposit ordered by
#                      sample yields a handful of patients rather than a
#                      cross-section. Anything under about 30 here means
#                      the shuffle did not take effect.
#
#   epithelial cells   per patient, this decides how many donors can
#   per patient        support the specificity and site designs, which
#                      need enough cells from one patient to fill the
#                      epithelial compartment on their own.
#
# Reads only barcodes.tsv, not the matrices, so it takes seconds.
#
# --n_parts is how many chunks to check. The pipelines use the first five
# (500,000 droplets), so the default is 5 and the check describes the
# cells they analyze. If that number changes, change it here to match.
#
# Usage:
#   Rscript scripts/check_reference.R \
#     --parts_dir ../data_local/GSE180661 \
#     --n_parts 5 \
#     --meta ../data_local/GSE180661/GSE180661_GEO_cells.tsv \
#     --out ../data_local/GSE180661/reference_summary.tsv
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
parts_dir <- opt("parts_dir")
n_parts   <- as.integer(opt("n_parts", 5))
meta_file <- opt("meta")
out_file  <- opt("out")

if (is.null(parts_dir) || is.null(meta_file))
  stop("Usage: check_reference.R --parts_dir <dir> --n_parts <n> ",
       "--meta <cells.tsv> [--out <summary.tsv>]")

# ------------------------------------------------------------
# Barcodes, in the order the chunks were written
# ------------------------------------------------------------
all_parts <- Sys.glob(file.path(parts_dir, "part_*"))
if (!length(all_parts))
  stop("No part_* directories in ", parts_dir,
       ". Run the split first: snakemake -j 1")

# numeric sort, so part_10 does not come before part_2
ord <- order(as.integer(sub("^part_", "", basename(all_parts))))
all_parts <- all_parts[ord]

if (length(all_parts) < n_parts)
  stop("Asked about ", n_parts, " chunks but only ", length(all_parts),
       " exist in ", parts_dir)

use_parts <- head(all_parts, n_parts)
message("[PARTS] ", length(all_parts), " present; reading the first ",
        n_parts)

bc <- rbindlist(lapply(use_parts, function(d) {
  f <- file.path(d, "barcodes.tsv")
  if (!file.exists(f)) stop("Missing: ", f)
  x <- fread(f, header = FALSE, col.names = "cell_id")
  x[, part := basename(d)]
  message("   ", basename(d), ": ",
          format(nrow(x), big.mark = ","), " droplets")
  x
}), fill = TRUE)

message("[PARTS] ", format(nrow(bc), big.mark = ","), " droplets total")

# ------------------------------------------------------------
# Join to the published annotations
# ------------------------------------------------------------
if (!file.exists(meta_file)) stop("Not found: ", meta_file)
md <- fread(meta_file)
if (!("cell_id" %in% names(md)))
  stop(meta_file, ": no cell_id column. Columns: ",
       paste(names(md), collapse = ", "))

d <- merge(bc, md, by = "cell_id", all.x = TRUE)
setorder(d, part)

has_ann <- !is.na(d[[intersect(c("cell_type", "cell_type_super"),
                               names(d))[1]]])
message("\n[ANNOTATION] ", format(sum(has_ann), big.mark = ","), " of ",
        format(nrow(d), big.mark = ","), " droplets carry an annotation (",
        round(100 * mean(has_ann), 1), "%)")
message("  The published table lists only the cells the original authors")
message("  kept, so the remainder is their quality filter rather than a")
message("  failure here. A rate near zero means the barcode formats")
message("  disagree between the split and the metadata.")

a <- d[has_ann]

# ------------------------------------------------------------
# Composition
# ------------------------------------------------------------
ct_col <- intersect(c("cell_type", "cell_type_super"), names(a))[1]
cat("\n=== CELL TYPES ===\n")
tab <- sort(table(a[[ct_col]]), decreasing = TRUE)
print(data.frame(cell_type = names(tab), n = as.integer(tab),
                 pct = round(100 * as.numeric(tab) / sum(tab), 1)),
      row.names = FALSE)

# ------------------------------------------------------------
# Patients and sites
# ------------------------------------------------------------
pat_col  <- intersect(c("patient_id", "patient"), names(a))[1]
site_col <- intersect(c("tumor_supersite", "supersite"), names(a))[1]

if (!is.na(pat_col)) {
  n_pat <- uniqueN(a[[pat_col]])
  cat("\n=== PATIENTS AND SITES ===\n")
  cat("  patients:  ", n_pat, "\n", sep = "")
  if (!is.na(site_col)) {
    cat("  supersites: ", uniqueN(a[[site_col]]), "\n", sep = "")
    cat("  patient-site combinations: ",
        nrow(unique(a[, c(pat_col, site_col), with = FALSE])), "\n", sep = "")
  }

  if (n_pat < 30) {
    cat("\n")
    cat("*** WARNING ***************************************************\n")
    cat("* Only ", n_pat, " patients are represented.\n", sep = "")
    cat("* GSE180661 is deposited sample by sample, so an unshuffled\n")
    cat("* split yields a few patients rather than a cross-section of\n")
    cat("* all 41. Check that shuffle_seed is set in config.yml and\n")
    cat("* re-run the split.\n")
    cat("***************************************************************\n")
  }
}

# ------------------------------------------------------------
# Epithelial cells per patient
#
# The specificity and site designs fill the epithelial compartment from
# one patient, so this is the number that decides how many donors they
# can draw on.
# ------------------------------------------------------------
summary_dt <- data.table()
if (!is.na(pat_col) && !is.na(ct_col)) {
  epi <- a[grepl("ovarian.cancer|epithelial|malignant", get(ct_col),
                 ignore.case = TRUE)]
  if (nrow(epi)) {
    per <- epi[, .(epithelial_cells = .N), by = c(pat_col)]
    setorder(per, -epithelial_cells)
    setnames(per, pat_col, "patient")

    cat("\n=== EPITHELIAL CELLS PER PATIENT ===\n")
    print(head(as.data.frame(per), 15), row.names = FALSE)
    cat("\n  patients above each threshold:\n")
    for (thr in c(5000, 2000, 1500, 1000, 500, 200)) {
      cat(sprintf("    >= %5d cells: %2d patients\n",
                  thr, sum(per$epithelial_cells >= thr)))
    }
    cat("\n  1,500 is the specificity design's requirement; 200 with 500\n")
    cat("  total cells is the reconstituted builds' requirement.\n")

    tot <- a[, .(total_cells = .N), by = c(pat_col)]
    setnames(tot, pat_col, "patient")
    summary_dt <- merge(tot, per, by = "patient", all.x = TRUE)
    summary_dt[is.na(epithelial_cells), epithelial_cells := 0L]
    setorder(summary_dt, -total_cells)
  } else {
    cat("\n[WARN] no epithelial cells matched in column '", ct_col,
        "'. Values seen: ", paste(head(unique(a[[ct_col]]), 10),
                                  collapse = ", "), "\n", sep = "")
  }
}

if (!is.null(out_file) && nrow(summary_dt)) {
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  fwrite(summary_dt, out_file, sep = "\t")
  cat("\n[SAVE] ", out_file, "\n", sep = "")
} else if (!is.null(out_file)) {
  # the rule declares this file as its output, so it has to exist
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  fwrite(data.table(note = "no per-patient summary could be built"),
         out_file, sep = "\t")
  cat("\n[SAVE] ", out_file, " (empty)\n", sep = "")
}
cat("\n")