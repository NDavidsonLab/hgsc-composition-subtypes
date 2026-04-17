#!/usr/bin/env Rscript
# ============================================================
# Plot: Cell-type proportion vs ConsensusOV subtype probability
#
# Standalone script to:
#   (1) plot subtype probability vs cell-type proportion scatterplots
#       across simulated tumors (Fig 2A-D), and
#   (2) recalculate linear regression statistics after restricting
#       cell-type proportions to the range observed in primary HGSC tumors (Supp Fig 2).
#
# Input:
#   Excel/CSV/TSV file in LONG format with columns:
#     id, cell_type, cell_type_proportion, subtype, values_ov
#
# Main plot output:
#   2x2 grid of subtype blocks (IMR / DIF / PRO / MES),
#   where each subtype block is a 3x3 grid of cell types (when available).
#   Each mini-panel shows:
#     - x: cell-type proportion
#     - y: ConsensusOV subtype probability
#     - dashed linear fit
#     - per-panel R²
#   X-axis limits are scaled separately for each cell type;
#   y-axis is fixed to 0..1.
#
# Additional table outputs:
#   The script also writes two regression summary tables next to the plot files:
#
#   1) cellprop_vs_consensusOV_realworld_stats.csv
#      Linear regression results after restricting each cell type to a
#      reviewer-specified "real-world" maximum proportion.
#
#   2) cellprop_vs_consensusOV_full_vs_realworld_stats.csv
#      Side-by-side comparison of regression statistics from:
#        - the full simulated compositional space
#        - the real-world-restricted compositional space
#
# Real-world maximum proportions used:
#   T cell           <= 0.35
#   B cell           <= 0.25
#   Monocyte         <= 0.40
#   Dendritic cell   <= 0.08
#   Mast cell        <= 0.06
#   Plasma cell      <= 0.20
#   Endothelial cell <= 0.55
#   Fibroblast       <= 0.70
#   Malignant cell   <= 1.00
#
# Usage:
#   Rscript plot_CellProp_vs_ConsensusOV_fromExcel.R \
#     <in.xlsx|in.csv|in.tsv> <out_pdf> <out_tiff> <out_png> [sheet]
#
# Example (CSV):
#   Rscript plot_CellProp_vs_ConsensusOV_fromExcel.R \
#     BuDDI_ConsensusOV_merged.csv \
#     CellProp_vs_ConsensusOV.pdf \
#     CellProp_vs_ConsensusOV.tiff \
#     CellProp_vs_ConsensusOV.png
#
# Example (Excel):
#   Rscript plot_CellProp_vs_ConsensusOV_fromExcel.R \
#     results/table.xlsx \
#     results/plot.pdf \
#     results/plot.tiff \
#     results/plot.png \
#     Sheet1
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(patchwork)
  library(tools)
  library(grid)
  library(magrittr)
})

# --------------------------
# Args
# --------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop(
    "Usage:\n",
    "  Rscript plot_CellProp_vs_ConsensusOV_fromExcel.R <in.xlsx|in.csv|in.tsv> <out_pdf> <out_tiff> <out_png> [sheet]\n"
  )
}

in_file  <- args[[1]]
out_pdf  <- args[[2]]
out_tiff <- args[[3]]
out_png  <- args[[4]]
sheet    <- ifelse(length(args) >= 5, args[[5]], NA_character_)

if (!file.exists(in_file)) stop("Input file not found: ", in_file)

dir.create(dirname(out_pdf),  recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_tiff), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_png),  recursive = TRUE, showWarnings = FALSE)

# --------------------------
# Helpers
# --------------------------
subtype_levels <- c("IMR", "DIF", "PRO", "MES")

subtype_colors <- c(
  IMR = "#6A3D9A",
  DIF = "#4D4D4D",
  PRO = "#1F4E79",
  MES = "#8C2D23"
)

celltype_levels <- c(
  "T cell", "B cell", "Monocyte",
  "Dendritic cell", "Mast cell", "Plasma cell",
  "Endothelial cell", "Fibroblast", "Malignant cell"
)

celltype_colors <- c(
  "T cell"           = "#0072B2",
  "B cell"           = "#56B4E9",
  "Monocyte"         = "#08306B",
  "Dendritic cell"   = "#009E73",
  "Mast cell"        = "#66A61E",
  "Plasma cell"      = "#1B7837",
  "Endothelial cell" = "#D55E00",
  "Fibroblast"       = "#C9A000",
  "Malignant cell"   = "#CC79A7"
)

normalize_celltype <- function(x) {
  x %>%
    str_replace_all("_", " ") %>%
    str_replace_all("\\.", " ") %>%
    str_squish() %>%
    str_replace(regex("^t\\s*cells?$", ignore_case = TRUE), "T cell") %>%
    str_replace(regex("^b\\s*cells?$", ignore_case = TRUE), "B cell") %>%
    str_replace(regex("^mono(cyte|cytes|cytes)?s?.*", ignore_case = TRUE), "Monocyte") %>%
    str_replace(regex("^monocytes?$", ignore_case = TRUE), "Monocyte") %>%
    str_replace(regex("^dend(ritic)?\\s*cells?$|^dc\\b.*", ignore_case = TRUE), "Dendritic cell") %>%
    str_replace(regex("^endo(thelial)?\\s*cells?$|^endothelium.*", ignore_case = TRUE), "Endothelial cell") %>%
    str_replace(regex("^fibro(blast)?s?$", ignore_case = TRUE), "Fibroblast") %>%
    str_replace(regex("^mast\\s*cells?$", ignore_case = TRUE), "Mast cell") %>%
    str_replace(regex("^plasma\\s*cells?$", ignore_case = TRUE), "Plasma cell") %>%
    str_replace(
      regex("^malig(nant)?(\\s*cells?)?$|^tumou?r\\s*cells?$|^cancer\\s*cells?$", ignore_case = TRUE),
      "Malignant cell"
    )
}

harmonize_subtype <- function(x) {
  dplyr::case_when(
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
      "{subtype_col}" := harmonize_subtype(as.character(.data[[subtype_col]])),
      "{celltype_col}" := normalize_celltype(as.character(.data[[celltype_col]]))
    )

  if (warn_unmapped) {
    bad_ct <- setdiff(unique(out[[celltype_col]]), celltype_levels)
    bad_ct <- bad_ct[!is.na(bad_ct)]
    if (length(bad_ct) > 0) {
      warning("Unmapped cell_type values (will become NA after factoring): ",
              paste(bad_ct, collapse = ", "))
    }
    bad_st <- setdiff(unique(out[[subtype_col]]), subtype_levels)
    bad_st <- bad_st[!is.na(bad_st)]
    if (length(bad_st) > 0) {
      warning("Unmapped subtype values (will become NA after factoring): ",
              paste(bad_st, collapse = ", "))
    }
  }

  out %>%
    mutate(
      "{subtype_col}" := factor(.data[[subtype_col]], levels = subtype_levels),
      "{celltype_col}" := factor(.data[[celltype_col]], levels = celltype_levels)
    )
}

scale_color_celltype <- function(...) {
  ggplot2::scale_color_manual(values = celltype_colors, drop = FALSE, ...)
}

theme_scatter_facets <- function(base_size = 24) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "plain", size = base_size * 0.70, color = "grey30"),

      panel.border = ggplot2::element_rect(fill = NA, colour = "grey50", linewidth = 0.6),

      axis.line = ggplot2::element_line(linewidth = 0.6, colour = "grey50"),
      axis.ticks = ggplot2::element_line(linewidth = 0.6, colour = "grey50"),
      axis.ticks.length = grid::unit(2.5, "pt"),

      axis.text = ggplot2::element_text(size = base_size * 0.75, colour = "grey30"),
      axis.title = ggplot2::element_blank(),

      legend.position = "none",

      plot.background = ggplot2::element_rect(fill = NA, colour = NA),
      plot.margin = ggplot2::margin(10, 10, 10, 10)
    )
}

round_up <- function(x, step) ceiling(x / step) * step

three_ticks <- function(xmax_raw) {
  if (!is.finite(xmax_raw) || xmax_raw <= 0) {
    xmax <- 1
  } else if (xmax_raw <= 0.1) {
    xmax <- round_up(xmax_raw, 0.02)
  } else {
    xmax <- round_up(xmax_raw, 0.05)
  }
  c(0, xmax / 2, xmax)
}

# --------------------------
# Read input
# --------------------------
ext <- tolower(tools::file_ext(in_file))

read_long_table <- function(path, ext, sheet = NA_character_) {
  if (ext %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("Package 'readxl' is required to read Excel files. Install with: install.packages('readxl')")
    }
    df <- if (is.na(sheet) || sheet == "") {
      readxl::read_excel(path)
    } else {
      readxl::read_excel(path, sheet = sheet)
    }
    return(as.data.frame(df))
  }

  if (ext %in% c("csv")) {
    if (!requireNamespace("data.table", quietly = TRUE)) {
      stop("Package 'data.table' is required to read CSV quickly. Install with: install.packages('data.table')")
    }
    return(as.data.frame(data.table::fread(path)))
  }

  if (ext %in% c("tsv", "txt")) {
    if (!requireNamespace("data.table", quietly = TRUE)) {
      stop("Package 'data.table' is required to read TSV quickly. Install with: install.packages('data.table')")
    }
    return(as.data.frame(data.table::fread(path, sep = "\t")))
  }

  stop("Unsupported input extension: ", ext, " (use .xlsx/.xls/.csv/.tsv)")
}

dat <- read_long_table(in_file, ext, sheet)

# --------------------------
# Validate required columns
# --------------------------
required <- c("id", "cell_type", "cell_type_proportion", "subtype", "values_ov")
missing <- setdiff(required, names(dat))
if (length(missing) > 0) {
  stop(
    "Missing required columns: ", paste(missing, collapse = ", "), "\n",
    "Expected: ", paste(required, collapse = ", ")
  )
}

dat <- dat %>%
  mutate(
    id = as.character(.data$id),
    cell_type = as.character(.data$cell_type),
    subtype = as.character(.data$subtype),
    cell_type_proportion = suppressWarnings(as.numeric(.data$cell_type_proportion)),
    values_ov = suppressWarnings(as.numeric(.data$values_ov))
  ) %>%
  filter(is.finite(cell_type_proportion), is.finite(values_ov))

dat <- apply_hgsc_factors(dat, subtype_col = "subtype", celltype_col = "cell_type") %>%
  filter(!is.na(subtype), !is.na(cell_type))

# --------------------------
# Real-world limits
# --------------------------
real_world_limits <- c(
  "T cell"           = 0.35,
  "B cell"           = 0.25,
  "Monocyte"         = 0.40,
  "Dendritic cell"   = 0.08,
  "Mast cell"        = 0.06,
  "Plasma cell"      = 0.20,
  "Endothelial cell" = 0.55,
  "Fibroblast"       = 0.70,
  "Malignant cell"   = 1.00
)

dat_realworld <- dat %>%
  mutate(realworld_max = real_world_limits[as.character(cell_type)]) %>%
  filter(!is.na(realworld_max),
         cell_type_proportion >= 0,
         cell_type_proportion <= realworld_max) %>%
  select(-realworld_max)

# --------------------------
# Plot builder
# --------------------------
make_subtype_plot <- function(df_input, st, r2_pop_threshold = 0.195,
                              alpha_pop = 0.9, alpha_fade = 0.35) {
  df_st <- df_input %>% filter(subtype == st)

  cell_levels_present <- celltype_levels[celltype_levels %in% unique(as.character(df_st$cell_type))]
  if (length(cell_levels_present) == 0) {
    return(ggplot() + theme_void() + labs(title = st))
  }

  cell_plots <- lapply(cell_levels_present, function(ct) {
    d <- df_st %>% filter(as.character(cell_type) == ct)

    xmax_raw <- suppressWarnings(max(d$cell_type_proportion, na.rm = TRUE))
    x_breaks <- three_ticks(xmax_raw)
    xmax <- max(x_breaks)

    r2 <- NA_real_
    if (nrow(d) >= 3 &&
        sd(d$cell_type_proportion, na.rm = TRUE) > 0 &&
        sd(d$values_ov, na.rm = TRUE) > 0) {
      r2 <- summary(lm(values_ov ~ cell_type_proportion, data = d))$r.squared
    }
    is_pop <- !is.na(r2) && r2 > r2_pop_threshold

point_outline_color <- if (is_pop) "black" else "grey60"
line_color <- if (is_pop) "black" else "grey60"
    point_alpha <- if (!is.na(r2) && r2 > r2_pop_threshold) alpha_pop else alpha_fade
    r2_label <- ifelse(is.na(r2), "R\u00B2 = NA", sprintf("R\u00B2 = %.3f", r2))

    ggplot(d, aes(x = cell_type_proportion, y = values_ov)) +
      geom_point(
        fill = celltype_colors[[ct]],
        shape = 21,
        color = point_outline_color,
        stroke = 0.35,
        alpha = point_alpha,
        size = 2.4
      ) +
      geom_smooth(
        method = "lm", se = FALSE, color = line_color,
        linetype = "dashed", linewidth = 0.9,
        alpha = point_alpha
      ) +
      geom_label(
  inherit.aes = FALSE,
  x = Inf, y = Inf,
  label = r2_label,
  hjust = 1.05, vjust = 1.15,
  size = 5.0,
  color = if (is_pop) "black" else "grey40",
  fill = "white",
  alpha = 0.85,
  label.size = 0,
  fontface = if (is_pop) "bold" else "plain"
) +
      coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1), expand = FALSE) +
      scale_x_continuous(
        expand = c(0, 0),
        breaks = x_breaks,
        labels = scales::label_number(accuracy = 0.01)
      ) +
      theme_scatter_facets(base_size = 20) +
      labs(title = ct) +
      theme(
  plot.title = element_text(
    face = "plain",
    size = 16,
    hjust = 0.5,
    color = "black"
  )
)
  })

  wrap_plots(cell_plots, ncol = 3) +
    plot_annotation(
      title = as.character(st),
      theme = theme(
        plot.title  = element_text(size = 24, face = "plain", hjust = 0.5),
        plot.margin = margin(10, 10, 10, 10)
      )
    )
}

make_full_plot <- function(df_input) {
  plots <- lapply(subtype_levels, function(st) make_subtype_plot(df_input, st))
  names(plots) <- subtype_levels

  wrap_plots(
    list(plots[["IMR"]], plots[["DIF"]], plots[["PRO"]], plots[["MES"]]),
    ncol = 2
  ) +
    plot_layout(heights = c(1, 1), widths = c(1, 1))
}

p_all <- make_full_plot(dat)
p_realworld <- make_full_plot(dat_realworld)

# --------------------------
# Output names for real-world plot
# --------------------------
make_rw_name <- function(path) {
  file.path(
    dirname(path),
    paste0(tools::file_path_sans_ext(basename(path)), "_realworld.", tools::file_ext(path))
  )
}

out_pdf_realworld  <- make_rw_name(out_pdf)
out_tiff_realworld <- make_rw_name(out_tiff)
out_png_realworld  <- make_rw_name(out_png)

# --------------------------
# Save plots
# --------------------------
ggsave(out_pdf,  p_all, width = 16, height = 15, units = "in", useDingbats = FALSE)
ggsave(out_tiff, p_all, width = 16, height = 15, units = "in", dpi = 600, compression = "lzw")
ggsave(out_png,  p_all, width = 16, height = 15, units = "in", dpi = 600)

ggsave(out_pdf_realworld,  p_realworld, width = 16, height = 15, units = "in", useDingbats = FALSE)
ggsave(out_tiff_realworld, p_realworld, width = 16, height = 15, units = "in", dpi = 600, compression = "lzw")
ggsave(out_png_realworld,  p_realworld, width = 16, height = 15, units = "in", dpi = 600)

message("✅ Input  → ", in_file, ifelse(is.na(sheet), "", paste0(" (sheet: ", sheet, ")")))
message("✅ Saved full-space PDF  → ", out_pdf)
message("✅ Saved full-space TIFF → ", out_tiff)
message("✅ Saved full-space PNG  → ", out_png)
message("✅ Saved real-world PDF  → ", out_pdf_realworld)
message("✅ Saved real-world TIFF → ", out_tiff_realworld)
message("✅ Saved real-world PNG  → ", out_png_realworld)

# --------------------------
# Regression stats
# --------------------------
calc_lm_stats <- function(df) {
  n <- nrow(df)

  if (n < 3 ||
      sd(df$cell_type_proportion, na.rm = TRUE) == 0 ||
      sd(df$values_ov, na.rm = TRUE) == 0) {
    return(data.frame(
      n_points = n,
      x_min = suppressWarnings(min(df$cell_type_proportion, na.rm = TRUE)),
      x_max = suppressWarnings(max(df$cell_type_proportion, na.rm = TRUE)),
      r2 = NA_real_,
      adj_r2 = NA_real_,
      alpha_intercept = NA_real_,
      beta_slope = NA_real_,
      slope_p_value = NA_real_
    ))
  }

  fit <- lm(values_ov ~ cell_type_proportion, data = df)
  fit_sum <- summary(fit)
  coefs <- coef(fit_sum)

  data.frame(
    n_points = n,
    x_min = min(df$cell_type_proportion, na.rm = TRUE),
    x_max = max(df$cell_type_proportion, na.rm = TRUE),
    r2 = fit_sum$r.squared,
    adj_r2 = fit_sum$adj.r.squared,
    alpha_intercept = unname(coef(fit)[1]),
    beta_slope = unname(coef(fit)[2]),
    slope_p_value = if ("cell_type_proportion" %in% rownames(coefs)) {
      coefs["cell_type_proportion", "Pr(>|t|)"]
    } else {
      NA_real_
    }
  )
}

stats_realworld <- dat_realworld %>%
  group_by(subtype, cell_type) %>%
  group_modify(~ calc_lm_stats(.x)) %>%
  ungroup() %>%
  mutate(
    subtype = as.character(subtype),
    cell_type = as.character(cell_type)
  ) %>%
  arrange(subtype, factor(cell_type, levels = celltype_levels))

stats_full <- dat %>%
  group_by(subtype, cell_type) %>%
  group_modify(~ calc_lm_stats(.x)) %>%
  ungroup() %>%
  mutate(
    subtype = as.character(subtype),
    cell_type = as.character(cell_type)
  ) %>%
  arrange(subtype, factor(cell_type, levels = celltype_levels)) %>%
  rename(
    n_points_full = n_points,
    x_min_full = x_min,
    x_max_full = x_max,
    r2_full = r2,
    adj_r2_full = adj_r2,
    alpha_intercept_full = alpha_intercept,
    beta_slope_full = beta_slope,
    slope_p_value_full = slope_p_value
  )

stats_compare <- stats_full %>%
  left_join(
    stats_realworld %>%
      rename(
        n_points_realworld = n_points,
        x_min_realworld = x_min,
        x_max_realworld = x_max,
        r2_realworld = r2,
        adj_r2_realworld = adj_r2,
        alpha_intercept_realworld = alpha_intercept,
        beta_slope_realworld = beta_slope,
        slope_p_value_realworld = slope_p_value
      ),
    by = c("subtype", "cell_type")
  )

stats_realworld_csv <- file.path(dirname(out_pdf), "cellprop_vs_consensusOV_realworld_stats.csv")
stats_compare_csv   <- file.path(dirname(out_pdf), "cellprop_vs_consensusOV_full_vs_realworld_stats.csv")

write.csv(stats_realworld, stats_realworld_csv, row.names = FALSE)
write.csv(stats_compare, stats_compare_csv, row.names = FALSE)

message("✅ Saved real-world limited stats → ", stats_realworld_csv)
message("✅ Saved full vs real-world stats → ", stats_compare_csv)