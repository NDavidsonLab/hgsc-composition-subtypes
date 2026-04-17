#!/usr/bin/env Rscript
# ============================================================
# Side-by-side heatmaps: Spearman correlation between subtype signal and cell-type proportions
#
# Input (each): either
#   A) "spearman table" TSV/CSV with columns: subtype, cell_type, rho
#      OR
#   B) "merged-long" TSV/CSV with columns: id, cell_type, cell_type_proportion, subtype, values_ov
#      (the script will compute rho internally)
#
# Output: PDF + TIFF + PNG
#
# Usage:
#   Rscript scripts/plot_SpearmanHeatmap_fromMergedLong.R \
#     <in1.tsv|in1.csv> <in2.tsv|in2.csv> <out_pdf> <out_tiff> <out_png> [label1] [label2]
#
# Notes:
#   - Uses a shared diverging color scale across both panels based on max(|rho|) across BOTH inputs.
#   - Each heatmap panel keeps the same internal dimensions as your original single-panel heatmap.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
  library(patchwork)
  library(grid)
  library(tools)
  library(stringr)
})

# --------------------------
# Helpers
# --------------------------
read_any_table <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("tsv", "txt")) return(as.data.frame(data.table::fread(path, sep = "\t")))
  if (ext %in% c("csv"))       return(as.data.frame(data.table::fread(path)))
  as.data.frame(data.table::fread(path))
}

clean_label_from_path <- function(path) {
  nm <- tools::file_path_sans_ext(basename(path))
  nm <- gsub("^merged_|^spearman_|^rho_", "", nm)
  nm
}

# ---- normalization (matches your scatter script behavior) ----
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
      regex("^malig(nant)?(\\s*cells?)?$|^tumou?r\\s*cells?$|^cancer\\s*cells?$",
            ignore_case = TRUE),
      "Epithelial cell"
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

spearman_rho_safe <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 3) return(NA_real_)
  if (sd(x) == 0 || sd(y) == 0) return(NA_real_)
  suppressWarnings(cor(x, y, method = "spearman"))
}

# Detect input schema and return a rho table: subtype, cell_type, rho
as_rho_table <- function(dt) {
  nm <- names(dt)

  # -------------------------
  # Case A: already a rho table
  # -------------------------
  if (all(c("subtype", "cell_type", "rho") %in% nm)) {
    out <- dt %>%
      transmute(
        subtype   = harmonize_subtype(as.character(subtype)),
        cell_type = normalize_celltype(as.character(cell_type)),
        rho       = suppressWarnings(as.numeric(rho))
      )
    return(out)
  }

  # -------------------------
  # Case B: merged-long; compute rho
  # -------------------------
  if (all(c("id", "cell_type", "cell_type_proportion", "subtype", "values_ov") %in% nm)) {
    out <- dt %>%
      transmute(
        id = as.character(id),
        subtype = harmonize_subtype(as.character(subtype)),
        cell_type = normalize_celltype(as.character(cell_type)),
        cell_type_proportion = suppressWarnings(as.numeric(cell_type_proportion)),
        values_ov = suppressWarnings(as.numeric(values_ov))
      ) %>%
      filter(is.finite(cell_type_proportion), is.finite(values_ov)) %>%
      group_by(subtype, cell_type) %>%
      summarise(rho = spearman_rho_safe(cell_type_proportion, values_ov), .groups = "drop")
    return(out)
  }

  # -------------------------
  # Case C: "merged wide" (your merged_ALL.csv)
  #   - one row per sample
  #   - cell-type proportions as columns
  #   - subtype probabilities IMR/DIF/PRO/MES as columns
  # -------------------------
  subtype_levels <- c("IMR","DIF","PRO","MES")

  has_subprob <- all(subtype_levels %in% nm)
  has_id <- any(c("sample_global", "id", "sample") %in% nm)

  # candidate celltype columns (accept either your exact names or close variants)
  # We'll look for anything that normalizes into one of plotted cell types.
  target_celltypes <- c("T cell","B cell","Monocyte","Dendritic cell","Mast cell",
                        "Plasma cell","Endothelial cell","Fibroblast","Epithelial cell")

  if (has_subprob && has_id) {
    id_col <- if ("sample_global" %in% nm) "sample_global" else if ("id" %in% nm) "id" else "sample"

    # Identify cell-type proportion columns by exclusion, then normalize names and keep those that map
    exclude <- c("dataset","sample","sample_global","id","subtype","margin", subtype_levels)
    ct_cols_raw <- setdiff(nm, exclude)

    # map raw column names -> normalized canonical cell type names
    ct_map <- setNames(normalize_celltype(ct_cols_raw), ct_cols_raw)
    keep_ct_cols <- names(ct_map)[ct_map %in% target_celltypes]

    if (length(keep_ct_cols) == 0) {
      stop("Wide merged detected, but couldn't find any recognizable cell-type proportion columns.")
    }

    # long cell-type proportions
    ct_long <- dt %>%
      transmute(
        id = as.character(.data[[id_col]]),
        across(all_of(keep_ct_cols), ~ suppressWarnings(as.numeric(.x)))
      ) %>%
      tidyr::pivot_longer(
        cols = all_of(keep_ct_cols),
        names_to = "cell_type_raw",
        values_to = "cell_type_proportion"
      ) %>%
      mutate(cell_type = normalize_celltype(cell_type_raw)) %>%
      select(id, cell_type, cell_type_proportion)

    # long subtype probabilities ("subtype signal")
    ov_long <- dt %>%
      transmute(
        id = as.character(.data[[id_col]]),
        across(all_of(subtype_levels), ~ suppressWarnings(as.numeric(.x)))
      ) %>%
      tidyr::pivot_longer(
        cols = all_of(subtype_levels),
        names_to = "subtype",
        values_to = "values_ov"
      ) %>%
      mutate(subtype = harmonize_subtype(subtype))

    # combine and compute rho per subtype x cell_type
    out <- ct_long %>%
      inner_join(ov_long, by = "id") %>%
      filter(is.finite(cell_type_proportion), is.finite(values_ov)) %>%
      group_by(subtype, cell_type) %>%
      summarise(rho = spearman_rho_safe(cell_type_proportion, values_ov), .groups = "drop")

    return(out)
  }

  stop(
    "Unrecognized input format. Provide either:\n",
    "  (A) subtype, cell_type, rho\n",
    "   OR\n",
    "  (B) id, cell_type, cell_type_proportion, subtype, values_ov\n",
    "   OR\n",
    "  (C) wide merged table with subtype prob cols IMR/DIF/PRO/MES + cell-type proportion cols\n"
  )
}

prep_df <- function(rho_dt, subtype_levels, celltype_levels, celltype_group, group_levels) {
  required <- c("subtype", "cell_type", "rho")
  miss <- setdiff(required, names(rho_dt))
  if (length(miss) > 0) stop("Missing required columns after rho extraction: ", paste(miss, collapse = ", "))

  df <- rho_dt |>
  mutate(
    subtype   = as.character(subtype),
    cell_type = dplyr::recode(
      as.character(cell_type),
      "Malignant cell" = "Epithelial cell"
    ),
    rho       = as.numeric(rho)
  ) |>
    filter(!is.na(subtype), !is.na(cell_type)) |>
    mutate(
      subtype   = factor(subtype, levels = subtype_levels),
      cell_type = factor(cell_type, levels = celltype_levels),
      group     = factor(unname(celltype_group[cell_type]), levels = group_levels)
    ) |>
    filter(!is.na(subtype), !is.na(cell_type), !is.na(group))

  df <- df |>
    tidyr::complete(subtype, cell_type, fill = list(rho = NA_real_)) |>
    mutate(group = factor(unname(celltype_group[as.character(cell_type)]), levels = group_levels))

  df
}

make_heat <- function(df, rho_lim, title_text = NULL, show_legend = TRUE, subtype_levels = c("IMR","DIF","PRO","MES")) {
  p <- ggplot(df, aes(x = cell_type, y = subtype, fill = rho)) +
    geom_tile(color = "grey35", linewidth = 0.35, na.rm = FALSE) +
    facet_grid(. ~ group, scales = "free_x", space = "free_x", switch = "x") +
    scale_fill_gradient2(
      low = "#2F4B8F",
      mid = "#FFFFFF",
      high = "#B43C5A",
      midpoint = 0,
      limits = c(-rho_lim, rho_lim),
      oob = scales::squish,
      breaks = c(-0.6, 0, 0.6),
      labels = c("-0.6", "0", "0.6"),
      name = "Spearman \u03c1"
    ) +
    scale_y_discrete(limits = rev(subtype_levels)) +
    theme_classic(base_size = 22) +
    theme(
      axis.title = element_blank(),
      axis.line = element_blank(),
      axis.ticks = element_blank(),

      axis.text.x = element_text(
        angle = 90, vjust = 0.5, hjust = 1,
        color = "black", size = 18
      ),
      axis.text.y = element_text(
        color = "black", size = 18, face = "plain"
      ),

      strip.background = element_blank(),
      strip.placement = "outside",
      strip.text.x = element_blank(),

      panel.spacing.x = unit(1.0, "lines"),
      panel.border = element_blank(),

      legend.position = if (show_legend) "left" else "none",
      legend.title = element_text(size = 16, face = "plain", color = "black"),
      legend.text  = element_text(size = 14, color = "black"),

      plot.margin = margin(8, 8, 8, 8)
    )

  if (!is.null(title_text) && nzchar(title_text)) {
    p <- p + ggtitle(title_text) +
      theme(
        plot.title = element_text(
          size = 18,
          face = "plain",
          hjust = 0.5,
          color = "grey30"
        )
      )
  }
  p
}

# --------------------------
# Args
# --------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) {
  stop(
    "Usage:\n",
    "  Rscript plot_SpearmanHeatmap_fromMergedLong.R <in1> <in2> <out_pdf> <out_tiff> <out_png> [label1] [label2]\n\n",
    "Each input may be either:\n",
    "  (A) subtype, cell_type, rho\n",
    "   OR\n",
    "  (B) id, cell_type, cell_type_proportion, subtype, values_ov\n"
  )
}

in1      <- args[[1]]
in2      <- args[[2]]
out_pdf  <- args[[3]]
out_tiff <- args[[4]]
out_png  <- args[[5]]
label1   <- ifelse(length(args) >= 6, args[[6]], clean_label_from_path(in1))
label2   <- ifelse(length(args) >= 7, args[[7]], clean_label_from_path(in2))

if (!file.exists(in1)) stop("Input not found: ", in1)
if (!file.exists(in2)) stop("Input not found: ", in2)

dir.create(dirname(out_pdf),  recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_tiff), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(out_png),  recursive = TRUE, showWarnings = FALSE)

# --------------------------
# Palette / ordering (match your paper)
# --------------------------
subtype_levels <- c("IMR", "DIF", "PRO", "MES")

immune_ct  <- c("T cell", "B cell", "Monocyte", "Dendritic cell", "Mast cell", "Plasma cell")
stromal_ct <- c("Endothelial cell", "Fibroblast")
eoc_ct     <- c("Epithelial cell")

celltype_levels <- c(immune_ct, stromal_ct, eoc_ct)

celltype_group <- c(
  setNames(rep("Immune",  length(immune_ct)),  immune_ct),
  setNames(rep("Stromal", length(stromal_ct)), stromal_ct),
  setNames(rep("EOC",     length(eoc_ct)),     eoc_ct)
)

group_levels <- c("Immune", "Stromal", "EOC")

# --------------------------
# Read + convert each input -> rho table
# --------------------------
dt1_raw <- read_any_table(in1)
dt2_raw <- read_any_table(in2)

rho1 <- as_rho_table(dt1_raw)
rho2 <- as_rho_table(dt2_raw)

# Prep for plotting (factor + group + complete)
df1 <- prep_df(rho1, subtype_levels, celltype_levels, celltype_group, group_levels)
df2 <- prep_df(rho2, subtype_levels, celltype_levels, celltype_group, group_levels)

# --------------------------
# Shared scale across BOTH
# --------------------------
rho_lim <- max(abs(c(df1$rho, df2$rho)), na.rm = TRUE)
if (!is.finite(rho_lim)) rho_lim <- 1
rho_lim <- max(rho_lim, 0.2)

# --------------------------
# Build plots (collect legend once)
# --------------------------
p1 <- make_heat(df1, rho_lim, title_text = label1, show_legend = TRUE, subtype_levels = subtype_levels)
p2 <- make_heat(df2, rho_lim, title_text = label2, show_legend = TRUE, subtype_levels = subtype_levels)

p <- p1 + p2 + plot_layout(ncol = 2, guides = "collect") &
  theme(legend.position = "left")

# --------------------------
# Save
# --------------------------
ggsave(out_pdf,  p, width = 16.5, height = 5.5, units = "in", useDingbats = FALSE)
ggsave(out_tiff, p, width = 16.5, height = 5.5, units = "in", dpi = 600, compression = "lzw")
ggsave(out_png,  p, width = 16.5, height = 5.5, units = "in", dpi = 300)

message("✅ Inputs → ", in1, " | ", in2)
message("✅ Shared |rho| limit → ", sprintf("%.3f", rho_lim))
message("✅ Saved PDF  → ", out_pdf)
message("✅ Saved TIFF → ", out_tiff)
message("✅ Saved PNG  → ", out_png)
