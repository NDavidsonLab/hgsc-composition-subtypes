#!/usr/bin/env Rscript
# ============================================================
# Emit the definitive Schildkraut sample list.
#
# One file defines the cohort; every figure reads it. The filtering
# logic lives here only - downstream scripts subset against the output
# rather than reimplementing ran_in_way_pipeline.
#
# ran_in_way_pipeline == TRUE captures all QC exclusions (remove_white,
# remove_neoadj, remove_black, remove_low_expression, low_qual) and
# reproduces Natalie's Excel filtering: 262 Black + 309 White = 571.
#
# Run:
#   Rscript scripts/make_schildkraut_manifest.R
#   Rscript scripts/make_schildkraut_manifest.R <black.tsv> <white.tsv> <out.tsv>
# ============================================================

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(stringr)
})

a <- commandArgs(trailingOnly = TRUE)
black_path <- if (length(a) >= 1) a[1] else "data/supp_table_3_main_black_metadata_table.tsv"
white_path <- if (length(a) >= 2) a[2] else "data/supp_table_4_main_white_metadata_table.tsv"
out_path   <- if (length(a) >= 3) a[3] else "data_local/schildkraut_samples_final.tsv"

EXPECT <- c(Black = 262, White = 309)

# Local replacement for janitor::clean_names, which is not installed in
# this container. Only ran_in_way_pipeline has to survive intact, and a
# mismatch errors loudly below rather than filtering silently wrong.
clean_names_local <- function(df) {
  n <- tolower(names(df))
  n <- gsub("[^a-z0-9]+", "_", n)
  n <- gsub("^_+|_+$", "", n)
  setNames(df, make.unique(n))
}

clean_schild_id <- function(x) str_trim(str_remove(as.character(x), "^Sample_"))

read_side <- function(path, label) {
  if (!file.exists(path)) stop(label, ": file not found: ", path)
  M <- read_tsv(path, show_col_types = FALSE, na = c("", "NA", "NaN"))
  M <- clean_names_local(M)
  M$race_group <- label
  if (!"ran_in_way_pipeline" %in% names(M)) {
    stop(label, ": no ran_in_way_pipeline column in ", path,
         "\n  columns present: ", paste(head(names(M), 25), collapse = ", "))
  }
  M
}

black <- read_side(black_path, "Black")
white <- read_side(white_path, "White")

keep_flag <- function(x) x == TRUE | toupper(as.character(x)) == "TRUE"

black_clean <- black %>% filter(keep_flag(ran_in_way_pipeline))
white_clean <- white %>% filter(keep_flag(ran_in_way_pipeline))

message("Black:  ", nrow(black), " -> ", nrow(black_clean))
message("White:  ", nrow(white), " -> ", nrow(white_clean))
message("Total:  ", nrow(black_clean) + nrow(white_clean))

# Fail loudly rather than quietly propagating a different N into four
# figures and the abstract.
got <- c(Black = nrow(black_clean), White = nrow(white_clean))
if (!identical(as.integer(got[c("Black", "White")]),
               as.integer(EXPECT[c("Black", "White")]))) {
  stop("Expected ", EXPECT["Black"], " Black / ", EXPECT["White"], " White; got ",
       got["Black"], " / ", got["White"],
       ". Resolve before regenerating figures, or update EXPECT deliberately.")
}

manifest <- bind_rows(black_clean, white_clean) %>%
  mutate(id_join = clean_schild_id(id)) %>%
  select(any_of(c("id_join", "id", "sample_id", "race_group")), everything())

dup <- manifest$id_join[duplicated(manifest$id_join)]
if (length(dup)) warning("Duplicate ids after cleaning: ",
                         paste(head(dup, 5), collapse = ", "))

dir.create(dirname(out_path), recursive = TRUE, showWarnings = FALSE)
write_tsv(manifest, out_path)
message("Wrote ", out_path, " (", nrow(manifest), " samples)")

# ------------------------------------------------------------
# Deaths, for the Fig3A table and the Fig6 denominators. Column names
# differ between cohorts, so report what is present rather than assume.
# ------------------------------------------------------------
surv_cols <- grep("vital|death|dead|status|surv|os_|censor",
                  names(manifest), value = TRUE, ignore.case = TRUE)
if (length(surv_cols)) {
  message("\nSurvival-like columns found: ", paste(surv_cols, collapse = ", "))
  for (cc in head(surv_cols, 8)) {
    v <- manifest[[cc]]
    if (is.numeric(v) && length(unique(na.omit(v))) > 6) next
    tb <- table(v, useNA = "ifany")
    message("  ", cc, ": ", paste(names(tb), tb, sep = "=", collapse = "  "))
  }
  message("\nPick the event column, then count deaths overall and by race_group.")
} else {
  message("\nNo survival-like column found - deaths must come from another table.")
}