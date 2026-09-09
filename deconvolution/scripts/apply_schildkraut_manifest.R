#!/usr/bin/env Rscript
# ============================================================
# Subset an existing merged_ALL.csv to the final Schildkraut set.
#
# InstaPrism and consensusOV are per-sample, so dropping samples is a
# safe subset - no re-estimation needed. This exists so today's figures
# can use the corrected N without re-running the pipeline; the same
# filter belongs in make_merged_ALL.R for the permanent version.
#
# Run:
#   Rscript scripts/apply_schildkraut_manifest.R
#   Rscript scripts/apply_schildkraut_manifest.R <merged.csv> <manifest.tsv> [out.csv]
#
# With no out.csv it rewrites merged_ALL.csv in place after backing up.
# ============================================================

suppressPackageStartupMessages({
  library(data.table); library(stringr)
})

a <- commandArgs(trailingOnly = TRUE)
merged_path   <- if (length(a) >= 1) a[1] else "data_local/merged/merged_ALL.csv"
manifest_path <- if (length(a) >= 2) a[2] else "data_local/schildkraut_samples_final.tsv"
out_path      <- if (length(a) >= 3) a[3] else merged_path

DATASET <- "SCHILDKRAUT"
clean_schild_id <- function(x) str_trim(str_remove(as.character(x), "^Sample_"))

M <- fread(merged_path)
K <- fread(manifest_path)
if (!"id_join" %in% names(K)) stop("Manifest lacks id_join: ", manifest_path)
keep_ids <- unique(clean_schild_id(K$id_join))

ds_col <- intersect(c("dataset", "Dataset", "cohort"), names(M))[1]
sm_col <- intersect(c("sample", "Sample", "sample_id"), names(M))[1]
if (is.na(ds_col) || is.na(sm_col))
  stop("Could not find dataset/sample columns in ", merged_path)

is_sch <- M[[ds_col]] == DATASET
message("merged_ALL: ", nrow(M), " rows, ", sum(is_sch), " Schildkraut")

sch_ids <- clean_schild_id(M[[sm_col]][is_sch])
matched <- sch_ids %in% keep_ids

# Both directions matter: rows dropped from merged, and manifest samples
# with no expression row. The second is the one that silently shrinks N.
missing <- setdiff(keep_ids, sch_ids)
if (length(missing))
  warning(length(missing), " manifest samples absent from merged_ALL (e.g. ",
          paste(head(missing, 5), collapse = ", "), ")")

keep_row <- !is_sch
keep_row[is_sch] <- matched
out <- M[keep_row, ]

message("Schildkraut: ", sum(is_sch), " -> ", sum(matched),
        " (dropped ", sum(is_sch) - sum(matched), ")")
message("Total:       ", nrow(M), " -> ", nrow(out))

if (identical(out_path, merged_path)) {
  bak <- paste0(merged_path, ".bak_", format(Sys.time(), "%m%d_%H%M"))
  file.copy(merged_path, bak)
  message("Backed up to ", bak)
}
fwrite(out, out_path)
message("Wrote ", out_path)

cat("\nPer-dataset counts after filtering:\n")
print(table(out[[ds_col]]))