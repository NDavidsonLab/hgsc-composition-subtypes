#!/usr/bin/env Rscript
# ============================================================
# Plot: Schildkraut cell-type proportion vs ConsensusOV subtype probability (Supp Figure 7)
#
# Inputs:
#   1) ConsensusOV subtype probability table (TSV/CSV/XLSX) with columns:
#        sample, subtype, IMR, DIF, PRO, MES, margin
#   2) InstaPrism cell-type proportion table (XLSX/CSV/TSV)
#
# Outputs:
#   - 2x2 grid of subtype blocks (IMR / DIF / PRO / MES)
#   - each subtype block is a 5-row x 3-column grid of cell types
#   - one regression stats CSV with R² values, coefficients, and slope p-values
#
# Usage:
#   Rscript plot_Schildkraut_CellProp_vs_ConsensusOV.R \
#     subtypes_SCHILDKRAUT.tsv \
#     instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx \
#     Schildkraut_CellProp_vs_ConsensusOV.pdf \
#     Schildkraut_CellProp_vs_ConsensusOV.tiff \
#     Schildkraut_CellProp_vs_ConsensusOV.png \
#     [sheet]
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(patchwork)
  library(readxl)
  library(data.table)
  library(scales)
  library(grid)
  library(tools)
  library(magrittr)
})

# --------------------------
# Args
# --------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop(
    "Usage:\n",
    "  Rscript plot_Schildkraut_CellProp_vs_ConsensusOV.R <subtypes.tsv|csv|xlsx> <instaprism.xlsx|csv|tsv> <out_pdf> <out_tiff> <out_png> [sheet]\n"
  )
}

subtype_file <- args[[1]]
insta_file   <- args[[2]]
out_pdf      <- args[[3]]
out_tiff     <- args[[4]]
out_png      <- args[[5]]
sheet        <- ifelse(length(args) >= 6, args[[6]], NA_character_)

if (!file.exists(subtype_file)) stop("Subtype file not found: ", subtype_file)
if (!file.exists(insta_file))   stop("InstaPrism file not found: ", insta_file)

dir.create(dirname(out_pdf),  recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_tiff), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_png),  recursive = TRUE, showWarnings = FALSE)

# --------------------------
# Settings
# --------------------------
subtype_levels <- c("IMR", "DIF", "PRO", "MES")

celltype_levels <- c(
  "T cell",
  "B cell",
  "Plasma cell",
  "NK cell",
  "ILC",
  "Monocyte",
  "Macrophage",
  "Dendritic cell",
  "pDC",
  "Mast cell",
  "Endothelial cell",
  "Fibroblast",
  "Adipocyte",
  "Malignant cell"
)

celltype_colors <- c(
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

# --------------------------
# Helpers
# --------------------------
read_any_table <- function(path, sheet = NA_character_) {
  ext <- tolower(file_ext(path))

  if (ext %in% c("xlsx", "xls")) {
    df <- if (is.na(sheet) || sheet == "") {
      readxl::read_excel(path)
    } else {
      readxl::read_excel(path, sheet = sheet)
    }
    return(as.data.frame(df))
  }

  if (ext == "csv") {
    return(as.data.frame(data.table::fread(path)))
  }

  if (ext %in% c("tsv", "txt")) {
    return(as.data.frame(data.table::fread(path, sep = "\t")))
  }

  stop("Unsupported file type: ", path)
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

theme_scatter_facets <- function(base_size = 20) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "plain", size = base_size * 0.70),
      panel.border = element_rect(fill = NA, colour = "grey30", linewidth = 0.6),
      axis.line = element_line(linewidth = 0.6, colour = "grey10"),
      axis.ticks = element_line(linewidth = 0.6, colour = "grey10"),
      axis.ticks.length = grid::unit(2.5, "pt"),
      axis.text = element_text(size = base_size * 0.70, colour = "grey10"),
      axis.title = element_blank(),
      legend.position = "none",
      plot.background = element_rect(fill = NA, colour = NA),
      plot.margin = margin(8, 8, 8, 8)
    )
}

normalize_celltype <- function(x) {
  x %>%
    str_replace_all("_", " ") %>%
    str_replace_all("\\.", " ") %>%
    str_squish() %>%
    str_replace(regex("^t\\s*cells?$", ignore_case = TRUE), "T cell") %>%
    str_replace(regex("^b\\s*cells?$", ignore_case = TRUE), "B cell") %>%
    str_replace(regex("^plasma\\s*cells?$", ignore_case = TRUE), "Plasma cell") %>%
    str_replace(regex("^nk\\s*cells?$", ignore_case = TRUE), "NK cell") %>%
    str_replace(regex("^ilc(s)?$", ignore_case = TRUE), "ILC") %>%
    str_replace(regex("^monocytes?$", ignore_case = TRUE), "Monocyte") %>%
    str_replace(regex("^macrophages?$", ignore_case = TRUE), "Macrophage") %>%
    str_replace(regex("^dendritic\\s*cells?$|^dc$", ignore_case = TRUE), "Dendritic cell") %>%
    str_replace(regex("^pdc$", ignore_case = TRUE), "pDC") %>%
    str_replace(regex("^mast\\s*cells?$", ignore_case = TRUE), "Mast cell") %>%
    str_replace(regex("^endothelial\\s*cells?$", ignore_case = TRUE), "Endothelial cell") %>%
    str_replace(regex("^fibroblasts?$", ignore_case = TRUE), "Fibroblast") %>%
    str_replace(regex("^adipocytes?$", ignore_case = TRUE), "Adipocyte") %>%
    str_replace(regex("^epithelial\\s*cells?$|^malignant\\s*cells?$", ignore_case = TRUE), "Malignant cell")
}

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
      slope_se = NA_real_,
      slope_t_value = NA_real_,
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
    slope_se = if ("cell_type_proportion" %in% rownames(coefs)) {
      coefs["cell_type_proportion", "Std. Error"]
    } else {
      NA_real_
    },
    slope_t_value = if ("cell_type_proportion" %in% rownames(coefs)) {
      coefs["cell_type_proportion", "t value"]
    } else {
      NA_real_
    },
    slope_p_value = if ("cell_type_proportion" %in% rownames(coefs)) {
      coefs["cell_type_proportion", "Pr(>|t|)"]
    } else {
      NA_real_
    }
  )
}

format_p_value <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 2.2e-16) return("p < 2.2e-16")
  if (p < 0.001)   return("p < 0.001")
  sprintf("p = %.3f", p)
}

# --------------------------
# Read ConsensusOV
# --------------------------
subdat <- read_any_table(subtype_file, sheet = NA_character_)

required_sub <- c("sample", "subtype", "IMR", "DIF", "PRO", "MES")
missing_sub <- setdiff(required_sub, names(subdat))
if (length(missing_sub) > 0) {
  stop("Subtype table is missing columns: ", paste(missing_sub, collapse = ", "))
}

subdat <- subdat %>%
  mutate(
    sample = as.character(sample),
    subtype_called = as.character(subtype),
    id = str_remove(sample, "^Sample_")
  ) %>%
  select(id, subtype_called, IMR, DIF, PRO, MES)

sub_long <- subdat %>%
  pivot_longer(
    cols = c("IMR", "DIF", "PRO", "MES"),
    names_to = "subtype",
    values_to = "values_ov"
  ) %>%
  mutate(
    id = as.character(id),
    subtype = factor(subtype, levels = subtype_levels),
    subtype_called = as.character(subtype_called),
    values_ov = as.numeric(values_ov)
  ) %>%
  select(id, subtype_called, subtype, values_ov)

# --------------------------
# Read InstaPrism
# --------------------------
insta <- read_any_table(insta_file, sheet = sheet)

# Drop completely empty unnamed columns, then force first real column to be sample ID
empty_cols <- names(insta)[grepl("^\\.\\.\\.[0-9]+$", names(insta)) | names(insta) == ""]
if (length(empty_cols) > 0) {
  for (cc in empty_cols) {
    if (all(is.na(insta[[cc]]) | insta[[cc]] == "")) {
      insta[[cc]] <- NULL
    }
  }
}

names(insta)[1] <- "id"

insta <- insta %>%
  rename(
    `Plasma cell`      = `Plasma cells`,
    `B cell`           = `B cells`,
    `Endothelial cell` = `Endothelial cells`,
    `T cell`           = `T cells`,
    `Monocyte`         = `Monocytes`,
    `Fibroblast`       = `Fibroblasts`,
    `NK cell`          = `NK cells`,
    `Malignant cell`   = `Epithelial cells`,
    `pDC`              = `pDC`,
    `Dendritic cell`   = `DC`,
    `ILC`              = `ILC`,
    `Macrophage`       = `Macrophages`,
    `Mast cell`        = `Mast cells`,
    `Adipocyte`        = `Adipocytes`
  )

required_insta <- c("id", celltype_levels)
missing_insta <- setdiff(required_insta, names(insta))
if (length(missing_insta) > 0) {
  stop("InstaPrism table is missing columns: ", paste(missing_insta, collapse = ", "))
}

insta_long <- insta %>%
  mutate(id = as.character(id)) %>%
  select(id, all_of(celltype_levels)) %>%
  pivot_longer(
    cols = all_of(celltype_levels),
    names_to = "cell_type",
    values_to = "cell_type_proportion"
  ) %>%
  mutate(
    cell_type = normalize_celltype(cell_type),
    cell_type = factor(cell_type, levels = celltype_levels),
    cell_type_proportion = as.numeric(cell_type_proportion)
  )

insta_long <- insta_long %>%
  distinct(id, cell_type, .keep_all = TRUE)

# --------------------------
# Merge
# --------------------------
dat <- sub_long %>%
  inner_join(insta_long, by = "id") %>%
  filter(
    !is.na(subtype),
    !is.na(cell_type),
    is.finite(values_ov),
    is.finite(cell_type_proportion)
  ) %>%
  arrange(subtype, cell_type, id)

# --------------------------
# Regression stats
# --------------------------
stats_full <- dat %>%
  group_by(subtype, cell_type) %>%
  group_modify(~ calc_lm_stats(.x)) %>%
  ungroup() %>%
  mutate(
    subtype = as.character(subtype),
    cell_type = as.character(cell_type)
  ) %>%
  arrange(factor(subtype, levels = subtype_levels),
          factor(cell_type, levels = celltype_levels))

stats_csv <- file.path(dirname(out_pdf), "cellprop_vs_consensusOV_stats_Schildkraut.csv")
write.csv(stats_full, stats_csv, row.names = FALSE)

adipocyte_stats_csv <- file.path(dirname(out_pdf), "cellprop_vs_consensusOV_stats_Schildkraut_adipocyte_only.csv")

stats_full %>%
  filter(cell_type == "Adipocyte") %>%
  write.csv(adipocyte_stats_csv, row.names = FALSE)

# --------------------------
# Plot builder
# --------------------------
make_subtype_plot <- function(df_input, st) {
  df_st <- df_input %>% filter(subtype == st)

  cell_plots <- lapply(celltype_levels, function(ct) {
    d <- df_st %>% filter(as.character(cell_type) == ct)

    if (nrow(d) == 0) {
      return(
        ggplot() +
          theme_void() +
          labs(title = ct) +
          theme(
            plot.title = element_text(face = "plain", size = 16, hjust = 0.5),
            plot.margin = margin(8, 8, 8, 8)
          )
      )
    }

    xmax_raw <- suppressWarnings(max(d$cell_type_proportion, na.rm = TRUE))
    x_breaks <- three_ticks(xmax_raw)
    xmax <- max(x_breaks)

        r2 <- NA_real_
    pval <- NA_real_

    if (nrow(d) >= 3 &&
        sd(d$cell_type_proportion, na.rm = TRUE) > 0 &&
        sd(d$values_ov, na.rm = TRUE) > 0) {
      fit <- lm(values_ov ~ cell_type_proportion, data = d)
      fit_sum <- summary(fit)
      r2 <- fit_sum$r.squared
      coefs <- coef(fit_sum)
      if ("cell_type_proportion" %in% rownames(coefs)) {
        pval <- coefs["cell_type_proportion", "Pr(>|t|)"]
      }
    }

    stat_label <- paste0(
      ifelse(is.na(r2), "R\u00B2 = NA", sprintf("R\u00B2 = %.3f", r2)),
      "\n",
      format_p_value(pval)
    )

    ggplot(d, aes(x = cell_type_proportion, y = values_ov, color = cell_type)) +
      geom_point(alpha = 0.75, size = 1.5) +
      geom_smooth(
        method = "lm",
        se = FALSE,
        color = "black",
        linetype = "dashed",
        linewidth = 0.9
      ) +
      geom_label(
        inherit.aes = FALSE,
        x = Inf, y = Inf,
        label = stat_label,
        hjust = 1.05, vjust = 1.15,
        size = 5.0,
        color = "black",
        fill = "white",
        alpha = 0.85,
        label.size = 0
      ) +
      coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1), expand = FALSE) +
      scale_x_continuous(
        expand = c(0, 0),
        breaks = x_breaks,
        labels = scales::label_number(accuracy = 0.01)
      ) +
      scale_color_manual(values = celltype_colors, drop = FALSE) +
      theme_scatter_facets(base_size = 20) +
      labs(title = ct) +
      theme(
        plot.title = element_text(face = "plain", size = 16, hjust = 0.5)
      )
  })

  # Pad to 15 panels so every subtype uses a fixed 5 x 3 layout
  while (length(cell_plots) < 15) {
    cell_plots[[length(cell_plots) + 1]] <- ggplot() + theme_void()
  }

  wrap_plots(cell_plots, ncol = 3, nrow = 5) +
    plot_annotation(
      title = as.character(st),
      theme = theme(
        plot.title  = element_text(size = 24, face = "plain", hjust = 0.5),
        plot.margin = margin(10, 10, 10, 10)
      )
    )
}

# --------------------------
# Output-name helpers
# --------------------------
add_suffix_before_ext <- function(path, suffix) {
  file.path(
    dirname(path),
    paste0(
      tools::file_path_sans_ext(basename(path)),
      "_",
      suffix,
      ".",
      tools::file_ext(path)
    )
  )
}

# --------------------------
# Save one plot per subtype
# --------------------------
fig_width  <- 8
fig_height <- 12

for (st in subtype_levels) {
  p_st <- make_subtype_plot(dat, st)

  out_pdf_st  <- add_suffix_before_ext(out_pdf, st)
  out_tiff_st <- add_suffix_before_ext(out_tiff, st)
  out_png_st  <- add_suffix_before_ext(out_png, st)

  ggsave(out_pdf_st,  p_st, width = fig_width, height = fig_height,
         units = "in", useDingbats = FALSE)
  ggsave(out_tiff_st, p_st, width = fig_width, height = fig_height,
         units = "in", dpi = 600, compression = "lzw")
  ggsave(out_png_st,  p_st, width = fig_width, height = fig_height,
         units = "in", dpi = 600)

  message("✅ Saved PDF  → ", out_pdf_st)
  message("✅ Saved TIFF → ", out_tiff_st)
  message("✅ Saved PNG  → ", out_png_st)
}

message("✅ Saved stats → ", stats_csv)
message("Merged samples: ", dplyr::n_distinct(dat$id))
message("Rows in merged long table: ", nrow(dat))