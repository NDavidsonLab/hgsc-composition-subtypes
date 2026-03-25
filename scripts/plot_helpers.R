# Plot helper functions and styling utilities used for Figures 2 and 3.
suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(stringr)
})

# --------------------------
# 1) Global theme
# --------------------------

# --------------------------
# ConsensusOV subtype palette
# --------------------------
subtype_levels <- c("IMR", "DIF", "PRO", "MES")

subtype_colors <- c(
  IMR = "#000000",  # black
  DIF = "#CC2C7A",  # magenta
  PRO = "#00A9A5",  # turquoise
  MES = "#6E6E6E"   # medium gray
)

scale_fill_subtype <- function(...) {
  ggplot2::scale_fill_manual(
    values = subtype_colors,
    breaks = subtype_levels,
    drop   = FALSE,
    ...
  )
}


# --------------------------
# Theme to match scatter facets
# --------------------------
theme_scatter_facets <- function(base_size = 24) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "plain", size = base_size * 0.70),

      panel.border = ggplot2::element_rect(fill = NA, colour = "grey30", linewidth = 0.6),

      axis.line = ggplot2::element_line(linewidth = 0.6, colour = "grey10"),
      axis.ticks = ggplot2::element_line(linewidth = 0.6, colour = "grey10"),
      axis.ticks.length = grid::unit(2.5, "pt"),
      axis.text = ggplot2::element_text(size = base_size * 0.75, colour = "grey10"),

      axis.title = ggplot2::element_blank(),
      legend.position = "none",
      plot.background = ggplot2::element_rect(fill = NA, colour = NA),

      # avoid weird gaps in faceting
      plot.margin = ggplot2::margin(10, 10, 10, 10),
      panel.spacing = grid::unit(0.35, "lines")
    )
}

# --------------------------
# 3) Cell-type ordering + colors
#    Using Okabe–Ito-inspired, colorblind-friendly picks.
# --------------------------
celltype_levels <- c(
  "T cell", "B cell", "Monocyte",
  "Dendritic cell", "Mast cell", "Plasma cell",
  "Endothelial cell", "Fibroblast", "Malignant cell"
)

# Colorblind- & print-friendly palette
# Tuned for stronger hue + luminance separation

celltype_colors <- c(
  # immune: blues (clearly separated)
  "T cell"           = "#0072B2",  # strong Okabe–Ito blue
  "B cell"           = "#56B4E9",  # light cyan-blue
  "Monocyte"         = "#08306B",  # deep navy (very distinct)

  # immune: greens (spread across green space)
  "Dendritic cell"   = "#009E73",  # bluish green (Okabe–Ito)
  "Mast cell"        = "#66A61E",  # yellow-green (ColorBrewer)
  "Plasma cell"      = "#1B7837",  # dark green (high contrast)

  # stromal + malignant
  "Endothelial cell" = "#D55E00",  # vermillion (better than orange for print)
  "Fibroblast"       = "#C9A000",  # darker ochre yellow (print-safe)
  "Malignant cell"   = "#CC79A7"   # reddish purple (Okabe–Ito)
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
