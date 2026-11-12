# ============================================================
# Shared plotting helpers
#
# Sourced by the figure scripts in scripts/fig1 to scripts/fig5 and
# scripts/supp_fig (directly, or through supp_fig/00_helpers.R); not run
# on its own. Each script looks for this file beside itself first and
# then one level up, here in scripts/.
#
# What it defines:
#
#   subtype_levels, subtype_colors     consensusOV subtypes, in the order
#                                      used in every figure, and their
#                                      colors
#   celltype_levels, celltype_colors   the nine compartments and their
#                                      colors (the epithelial compartment
#                                      is "Malignant cell" here; scripts
#                                      relabel it "Epithelial cell" for
#                                      display)
#   theme_scatter_facets()             the theme of the scatter panels
#   normalize_celltype()               any spelling of a compartment name
#                                      -> the names in celltype_levels
#   harmonize_subtype()                long consensusOV names
#                                      (Immunoreactive, ...) -> IMR, DIF,
#                                      PRO, MES; short codes pass through
#   apply_hgsc_factors()               both of the above on a long table,
#                                      then factors in the standard order
#   scale_fill_subtype(), scale_fill_celltype(), scale_color_celltype()
#                                      manual scales with these palettes
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)     # mutate, case_when, %>%
  library(stringr)   # str_replace, regex, str_squish
})

# ------------------------------------------------------------
# 1. consensusOV subtypes
# ------------------------------------------------------------
subtype_levels <- c("IMR", "DIF", "PRO", "MES")

subtype_colors <- c(
  IMR = "#000000",  # black
  DIF = "#CC2C7A",  # magenta
  PRO = "#00A9A5",  # turquoise
  MES = "#6E6E6E"   # medium gray
)

# ------------------------------------------------------------
# 2. Compartments
#
# Colors are colorblind- and print-friendly, based on the Okabe-Ito
# palette: immune compartments in blues and greens, stromal in
# vermilion and ochre, malignant in reddish purple.
# ------------------------------------------------------------
celltype_levels <- c(
  "T cell", "B cell", "Monocyte",
  "Dendritic cell", "Mast cell", "Plasma cell",
  "Endothelial cell", "Fibroblast", "Malignant cell"
)

celltype_colors <- c(
  # immune: blues
  "T cell"           = "#0072B2",  # Okabe-Ito blue
  "B cell"           = "#56B4E9",  # light cyan-blue
  "Monocyte"         = "#08306B",  # deep navy

  # immune: greens
  "Dendritic cell"   = "#009E73",  # Okabe-Ito bluish green
  "Mast cell"        = "#66A61E",  # yellow-green (ColorBrewer)
  "Plasma cell"      = "#1B7837",  # dark green

  # stromal and malignant
  "Endothelial cell" = "#D55E00",  # vermilion
  "Fibroblast"       = "#C9A000",  # dark ochre
  "Malignant cell"   = "#CC79A7"   # Okabe-Ito reddish purple
)

# ------------------------------------------------------------
# 3. Theme for the scatter panels
#
# Plain strip titles, a thin panel border, no axis titles and no legend:
# titles, axis labels and legends are added by hand on the assembled
# figures.
# ------------------------------------------------------------
theme_scatter_facets <- function(base_size = 24) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "plain", size = base_size * 0.70),

      panel.border = ggplot2::element_rect(fill = NA, color = "gray30", linewidth = 0.6),

      axis.line = ggplot2::element_line(linewidth = 0.6, color = "gray10"),
      axis.ticks = ggplot2::element_line(linewidth = 0.6, color = "gray10"),
      axis.ticks.length = grid::unit(2.5, "pt"),
      axis.text = ggplot2::element_text(size = base_size * 0.75, color = "gray10"),

      axis.title = ggplot2::element_blank(),
      legend.position = "none",
      plot.background = ggplot2::element_rect(fill = NA, color = NA),

      # small, even margins and facet spacing
      plot.margin = ggplot2::margin(10, 10, 10, 10),
      panel.spacing = grid::unit(0.35, "lines")
    )
}

# ------------------------------------------------------------
# 4. Name harmonization
# ------------------------------------------------------------

# Compartment names as written by the simulation ("T.cell"), the
# deconvolution reference ("T cell") or the merged tables ("t_cells") ->
# the names in celltype_levels. Names that match none of the patterns are
# returned unchanged (cleaned of "_", "." and extra spaces).
normalize_celltype <- function(x) {
  x %>%
    str_replace_all("_", " ") %>%
    str_replace_all("\\.", " ") %>%
    str_squish() %>%
    str_replace(regex("^t\\s*cells?$", ignore_case = TRUE), "T cell") %>%
    str_replace(regex("^b\\s*cells?$", ignore_case = TRUE), "B cell") %>%
    str_replace(regex("^mono(cyte|cytes)?.*", ignore_case = TRUE), "Monocyte") %>%
    str_replace(regex("^dend(ritic)?\\s*cells?$|^dc\\b.*", ignore_case = TRUE), "Dendritic cell") %>%
    str_replace(regex("^endo(thelial)?\\s*cells?$|^endothelium.*", ignore_case = TRUE), "Endothelial cell") %>%
    str_replace(regex("^fibro(blast)?s?$", ignore_case = TRUE), "Fibroblast") %>%
    str_replace(regex("^mast\\s*cells?$", ignore_case = TRUE), "Mast cell") %>%
    str_replace(regex("^plasma\\s*cells?$", ignore_case = TRUE), "Plasma cell") %>%
    # "tumou?r" matches either spelling in the input
    str_replace(regex("^malig(nant)?(\\s*cells?)?$|^tumou?r\\s*cells?$|^cancer\\s*cells?$",
                      ignore_case = TRUE), "Malignant cell")
}

# Long consensusOV names -> IMR, DIF, PRO, MES. Anything else, including
# the short codes themselves, is returned unchanged.
harmonize_subtype <- function(x) {
  case_when(
    grepl("^Immuno", x, ignore.case = TRUE) ~ "IMR",
    grepl("^Diff",   x, ignore.case = TRUE) ~ "DIF",
    grepl("^Prolif", x, ignore.case = TRUE) ~ "PRO",
    grepl("^Mes",    x, ignore.case = TRUE) ~ "MES",
    TRUE ~ x
  )
}

# Harmonize the subtype and compartment columns of a long table and turn
# both into factors in the standard order. Values outside subtype_levels
# or celltype_levels become NA; with warn_unmapped = TRUE they are named
# in a warning first.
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
    # missing subtypes are expected in some tables, so only named values
    # outside the four are reported
    bad_st <- setdiff(unique(out[[subtype_col]]), subtype_levels)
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

# ------------------------------------------------------------
# 5. Scales
#
# drop = FALSE keeps every level in the scale even when a panel lacks
# one, so colors stay fixed across panels.
# ------------------------------------------------------------
scale_fill_subtype <- function(...) {
  ggplot2::scale_fill_manual(values = subtype_colors, drop = FALSE, ...)
}

scale_color_celltype <- function(...) {
  ggplot2::scale_color_manual(values = celltype_colors, drop = FALSE, ...)
}

scale_fill_celltype <- function(...) {
  ggplot2::scale_fill_manual(values = celltype_colors, drop = FALSE, ...)
}