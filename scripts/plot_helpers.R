# scripts/plot_helpers.R
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
})

# --------------------------
# 1) Global theme
# --------------------------
theme_hgsc_fig <- function(base_size = 14) {
  theme_minimal(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold"),
      legend.title = element_text(face = "bold")
    )
}

# --------------------------
# 2) ConsensusOV subtype palette (your existing)
# --------------------------
subtype_levels <- c("IMR", "DIF", "PRO", "MES")

subtype_colors <- c(
  "IMR" = "#2166AC",
  "DIF" = "#92C5DE",
  "PRO" = "#F4A582",
  "MES" = "#B2182B"
)

# --------------------------
# 3) Cell-type ordering + colors
#    Using Okabe–Ito-inspired, colorblind-friendly picks.
# --------------------------
celltype_levels <- c(
  "T cell", "B cell", "Monocyte",
  "Dendritic cell", "Endothelial cell", "Fibroblast",
  "Mast cell", "Plasma cell", "Malignant cell"
)

# Colorblind-friendly palette (Okabe–Ito base + a couple close-by tweaks)
# https://jfly.uni-koeln.de/color/ (reference for Okabe–Ito)
celltype_colors <- c(
  # immune-ish blues (3 distinct)
  "T cell"          = "#0072B2",  # blue
  "B cell"          = "#56B4E9",  # sky blue
  "Monocyte"        = "#1F78B4",  # deeper blue (still distinct)

  # stromal-ish greens (3 distinct)
  "Dendritic cell"  = "#009E73",  # bluish green
  "Endothelial cell"= "#66A61E",  # green
  "Fibroblast"      = "#1B9E77",  # teal-green

  # bottom row: immune-adjacent + malignant highlight
  "Mast cell"       = "#E69F00",  # orange
  "Plasma cell"     = "#F0E442",  # yellow (high contrast; prints ok)
  "Malignant cell"  = "#CC79A7"   # reddish purple
)

# --------------------------
# 4) Utilities
# --------------------------

normalize_celltype <- function(x) {
  x %>%
    str_replace_all("_", " ") %>%
    str_replace_all("\\.", " ") %>%
    str_squish() %>%
    # common plurals / variants
    str_replace(regex("^t\\s*cells?$", ignore_case = TRUE), "T cell") %>%
    str_replace(regex("^b\\s*cells?$", ignore_case = TRUE), "B cell") %>%
    str_replace(regex("^mono(cyte|cytes)?.*", ignore_case = TRUE), "Monocyte") %>%
    str_replace(regex("^dend(ritic)?\\s*cells?$|^dc\\b.*", ignore_case = TRUE), "Dendritic cell") %>%
    str_replace(regex("^endo(thelial)?\\s*cells?$|^endothelium.*", ignore_case = TRUE), "Endothelial cell") %>%
    str_replace(regex("^fibro(blast)?s?$", ignore_case = TRUE), "Fibroblast") %>%
    str_replace(regex("^mast\\s*cells?$", ignore_case = TRUE), "Mast cell") %>%
    str_replace(regex("^plasma\\s*cells?$", ignore_case = TRUE), "Plasma cell") %>%
    str_replace(regex("^malig(nant)?(\\s*cells?)?$|^tumou?r\\s*cells?$|^cancer\\s*cells?$",
                      ignore_case = TRUE), "Malignant cell")
}

harmonize_subtype <- function(x) {
  case_when(
    grepl("^Immuno", x, ignore.case = TRUE) ~ "IMR",
    grepl("^Diff",   x, ignore.case = TRUE) ~ "DIF",
    grepl("^Prolif", x, ignore.case = TRUE) ~ "PRO",
    grepl("^Mes",    x, ignore.case = TRUE) ~ "MES",
    TRUE ~ x
  )
}

apply_hgsc_factors <- function(df_long,
                               subtype_col = "subtype",
                               celltype_col = "cell_type",
                               warn_unmapped = TRUE) {
  out <- df_long %>%
    mutate(
      "{subtype_col}" := harmonize_subtype(.data[[subtype_col]]),
      "{celltype_col}" := normalize_celltype(.data[[celltype_col]])
    )

  if (warn_unmapped) {
    bad_ct <- setdiff(unique(out[[celltype_col]]), celltype_levels)
    if (length(bad_ct) > 0) {
      warning(
        "Unmapped cell_type values (will become NA after factoring): ",
        paste(bad_ct, collapse = ", ")
      )
    }
    bad_st <- setdiff(unique(out[[subtype_col]]), subtype_levels)
    # bad_st often includes NAs/other labels if the data has unknown subtypes; warn but don't stop
    bad_st <- bad_st[!is.na(bad_st)]
    if (length(bad_st) > 0) {
      warning(
        "Unmapped subtype values (will become NA after factoring): ",
        paste(bad_st, collapse = ", ")
      )
    }
  }

  out %>%
    mutate(
      "{subtype_col}" := factor(.data[[subtype_col]], levels = subtype_levels),
      "{celltype_col}" := factor(.data[[celltype_col]], levels = celltype_levels)
    )
}

# --------------------------
# 5) Scale helpers (so plots stay consistent)
# --------------------------
scale_fill_subtype <- function(...) {
  ggplot2::scale_fill_manual(values = subtype_colors, drop = FALSE, ...)
}

scale_color_celltype <- function(...) {
  ggplot2::scale_color_manual(values = celltype_colors, drop = FALSE, ...)
}

scale_fill_celltype <- function(...) {
  ggplot2::scale_fill_manual(values = celltype_colors, drop = FALSE, ...)
}
