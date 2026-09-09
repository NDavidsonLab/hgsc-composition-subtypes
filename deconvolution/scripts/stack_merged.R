#!/usr/bin/env Rscript
# ============================================================
# Stack the per-cohort merged files into one table
#
# Every figure downstream reads the output of this script. Each input is
# one cohort's inferred proportions joined to its consensusOV call; this
# puts them end to end and adds nothing.
#
# Files are named on the command line rather than globbed from the
# directory, so the Snakefile decides what goes in. Globbing would pick
# up a cohort that was excluded from the run, or a stale file from an
# earlier one, without saying so.
#
# Run:
#   Rscript scripts/stack_merged.R <out.csv> <merged_1.csv> [merged_2.csv ...]
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
})

a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2)
  stop("Usage: stack_merged.R <out.csv> <merged_1.csv> [merged_2.csv ...]")

out_path <- a[1]
in_paths <- a[-1]

missing <- in_paths[!file.exists(in_paths)]
if (length(missing))
  stop("Not found:\n  ", paste(missing, collapse = "\n  "))

dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)

message("[STACK] ", length(in_paths), " cohorts")

parts <- lapply(in_paths, function(f) {
  d <- fread(f)
  # dataset is what every downstream figure groups by, so a cohort
  # arriving without it would be silently pooled with another
  if (!("dataset" %in% names(d))) {
    nm <- sub("^merged_", "", tools::file_path_sans_ext(basename(f)))
    d[, dataset := nm]
    message("   ", basename(f), ": no dataset column; set to ", nm)
  }
  id <- intersect(c("sample", "sample_global", "id"), names(d))[1]
  message(sprintf("   %-34s %7d rows  %5d samples",
                  basename(f), nrow(d),
                  if (is.na(id)) NA_integer_ else uniqueN(d[[id]])))
  d
})

# fill = TRUE because cohorts differ in their optional clinical columns;
# a cohort without stage should contribute NA there rather than failing
m <- rbindlist(parts, fill = TRUE)

id <- intersect(c("sample", "sample_global", "id"), names(m))[1]
if (is.na(id))
  stop("No sample identifier column in the stacked table. Columns: ",
       paste(names(m), collapse = ", "))

# A sample id repeated across cohorts would double-count that tumor in
# every pooled analysis, and the TCGA platforms are the place it would
# happen.
dup <- m[, .(n_cohorts = uniqueN(dataset)), by = c(id)][n_cohorts > 1]
if (nrow(dup))
  message("[NOTE] ", nrow(dup), " sample ids appear in more than one cohort. ",
          "That is expected for TCGA, which is profiled on two platforms; ",
          "the analyses that need one profile per patient deduplicate.")

cat("\n=== STACKED ===\n")
print(m[, .(samples = uniqueN(get(id)), rows = .N), by = dataset][order(-samples)])
cat(sprintf("\n  %d tumors, %d rows, %d columns\n\n",
            uniqueN(m[[id]]), nrow(m), ncol(m)))

fwrite(m, out_path)
message("[SAVE] ", out_path)