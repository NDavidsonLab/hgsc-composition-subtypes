#!/usr/bin/env Rscript
# ============================================================
# Spearman correlation heatmap: subtype signal vs cell-type proportions
#
# Replaces BOTH of the earlier scripts:
#   - plot_Subtype_vs_CellType_Spearman_Heatmap.R  (single panel, but only
#     accepted a pre-computed subtype/cell_type/rho table, which nothing
#     in the pipeline produces)
#   - plot_SpearmanHeatmap_fromMergedLong.R        (two panels)
#
# They also carried two divergent copies of normalize_celltype() — one
# mapped the tumour compartment to "Malignant cell", the other to
# "Epithelial cell" — so the same data could be labelled differently
# depending on which script ran. One definition now.
#
# Input formats accepted (auto-detected, per panel):
#   A) rho table   : subtype, cell_type, rho
#   B) merged-long : id, cell_type, cell_type_proportion, subtype, values_ov
#   C) merged-wide : one row per sample, subtype probability columns +
#                    cell-type proportion columns  (e.g. merged_ALL.csv)
#
# Usage (named args; 1 or 2 panels):
#   Rscript plot_spearman_heatmap.R \
#     --in1 data_local/merged/merged_ALL.csv --label1 "All cohorts" \
#     [--datasets1 A,B,C] \
#     [--in2 ... --label2 ... --datasets2 ...] \
#     --out_png f.png
#
#   --datasetsN  comma-separated values of the `dataset` column to keep.
#                Omit to use every row. This is how the microarray vs
#                RNA-seq panels are built without writing intermediate
#                subset files.
#
# With two panels the colour scale is shared, computed from max(|rho|)
# across both, so the panels are directly comparable.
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
  library(scales)
})

# --------------------------
# Named-argument parsing
# --------------------------
`%||%` <- function(a, b) if (!is.null(a)) a else b

parse_args <- function(a) {
  out <- list()
  i <- 1
  while (i <= length(a)) {
    if (grepl("^--", a[i])) {
      key <- sub("^--", "", a[i])
      val <- if (i + 1 <= length(a) && !grepl("^--", a[i + 1])) a[i + 1] else TRUE
      out[[key]] <- val
      i <- i + if (isTRUE(val)) 1 else 2
    } else i <- i + 1
  }
  out
}

args <- parse_args(commandArgs(trailingOnly = TRUE))

need <- c("in1", "out_png")
miss <- setdiff(need, names(args))
if (length(miss)) {
  stop("Missing required argument(s): ", paste0("--", miss, collapse = ", "),
       "\nSee the usage block at the top of this script.")
}

in1  <- args$in1
in2  <- args$in2 %||% NULL
if (!file.exists(in1)) stop("Input not found: ", in1)
if (!is.null(in2) && !file.exists(in2)) stop("Input not found: ", in2)

clean_label_from_path <- function(path) {
  nm <- tools::file_path_sans_ext(basename(path))
  gsub("^merged_|^spearman_|^rho_", "", nm)
}

label1 <- args$label1 %||% clean_label_from_path(in1)
label2 <- if (!is.null(in2)) (args$label2 %||% clean_label_from_path(in2)) else NULL

split_csv <- function(x) if (is.null(x)) NULL else trimws(strsplit(x, ",")[[1]])
datasets1 <- split_csv(args$datasets1)
datasets2 <- split_csv(args$datasets2)

out_png <- args$out_png

for (p in out_png) {
  dir.create(dirname(p), recursive = TRUE, showWarnings = FALSE)
}

# --------------------------
# Naming / ordering (matches the paper)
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

# Single canonical definition. "Malignant cell" and "Epithelial cell" both
# resolve here to "Epithelial cell" so the two former scripts can no longer
# disagree about the tumour compartment's label.
normalize_celltype <- function(x) {
  x <- as.character(x)
  x <- gsub("_", " ", x)
  x <- gsub("\\.", " ", x)
  x <- str_squish(x)

  dplyr::case_when(
    grepl("^t\\s*(lymphocyte|cell)s?$", x, ignore.case = TRUE)            ~ "T cell",
    grepl("^b\\s*(lymphocyte|cell)s?$", x, ignore.case = TRUE)            ~ "B cell",
    grepl("^mono(cyte)?s?$|^myeloid(\\s*cells?)?$", x, ignore.case = TRUE) ~ "Monocyte",
    grepl("^dend(ritic)?\\s*cells?$|^dc$|^pdc$", x, ignore.case = TRUE)    ~ "Dendritic cell",
    grepl("^mast\\s*cells?$", x, ignore.case = TRUE)                       ~ "Mast cell",
    grepl("^plasma\\s*cells?$", x, ignore.case = TRUE)                     ~ "Plasma cell",
    grepl("^endo(thelial)?(\\s*cells?)?$|^endothelium$", x, ignore.case = TRUE) ~ "Endothelial cell",
    grepl("^fibro(blast)?s?$|^caf s?$", x, ignore.case = TRUE)             ~ "Fibroblast",
    grepl("^malig(nant)?(\\s*cells?)?$|^tumou?r\\s*cells?$|^cancer\\s*cells?$|^epi(thelial)?(\\s*cells?)?$|^ov(arian)?\\.?cancer.*",
          x, ignore.case = TRUE)                                          ~ "Epithelial cell",
    TRUE ~ x
  )
}

normalize_subtype <- function(x) {
  x <- as.character(x)
  dplyr::case_when(
    grepl("^imr$|^immuno",  x, ignore.case = TRUE) ~ "IMR",
    grepl("^dif$|^diff",    x, ignore.case = TRUE) ~ "DIF",
    grepl("^pro$|^prolif",  x, ignore.case = TRUE) ~ "PRO",
    grepl("^mes$|^mesench", x, ignore.case = TRUE) ~ "MES",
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

read_any_table <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("tsv", "txt")) return(as.data.frame(data.table::fread(path, sep = "\t")))
  as.data.frame(data.table::fread(path))
}

# --------------------------
# Input -> rho table
# --------------------------
as_rho_table <- function(dt, keep_datasets = NULL, panel_label = "") {
  nm <- names(dt)

  # Optional dataset filter (wide/long inputs carrying a `dataset` column)
  if (!is.null(keep_datasets)) {
    if (!"dataset" %in% nm) {
      stop("--datasets was supplied for panel '", panel_label,
           "' but the input has no `dataset` column. Available columns: ",
           paste(nm, collapse = ", "))
    }
    present <- unique(as.character(dt$dataset))
    unknown <- setdiff(keep_datasets, present)
    if (length(unknown)) {
      stop("Panel '", panel_label, "': requested dataset(s) not present: ",
           paste(unknown, collapse = ", "),
           "\nAvailable: ", paste(sort(present), collapse = ", "))
    }
    dt <- dt[as.character(dt$dataset) %in% keep_datasets, , drop = FALSE]
    message("[", panel_label, "] Filtered to ", length(keep_datasets),
            " dataset(s): ", nrow(dt), " rows.")
  }

  # ---- Case A: already a rho table ----
  if (all(c("subtype", "cell_type", "rho") %in% nm)) {
    message("[", panel_label, "] Input format: pre-computed rho table.")
    return(dt %>% transmute(
      subtype   = normalize_subtype(subtype),
      cell_type = normalize_celltype(cell_type),
      rho       = suppressWarnings(as.numeric(rho))
    ))
  }

  # ---- Case B: merged-long ----
  if (all(c("id", "cell_type", "cell_type_proportion", "subtype", "values_ov") %in% nm)) {
    message("[", panel_label, "] Input format: merged-long; computing rho.")
    return(dt %>%
      transmute(
        subtype   = normalize_subtype(subtype),
        cell_type = normalize_celltype(cell_type),
        cell_type_proportion = suppressWarnings(as.numeric(cell_type_proportion)),
        values_ov = suppressWarnings(as.numeric(values_ov))
      ) %>%
      filter(is.finite(cell_type_proportion), is.finite(values_ov)) %>%
      group_by(subtype, cell_type) %>%
      summarise(rho = spearman_rho_safe(cell_type_proportion, values_ov), .groups = "drop"))
  }

  # ---- Case C: merged-wide (merged_ALL.csv) ----
  # Subtype probability columns are found by normalising every column name
  # and keeping those that resolve to IMR/DIF/PRO/MES, so both short codes
  # and full names (immunoreactive, mesenchymal, ...) are accepted.
  sub_map  <- setNames(normalize_subtype(nm), nm)
  sub_cols <- names(sub_map)[sub_map %in% subtype_levels]

  id_col <- intersect(c("sample_global", "sample", "id"), nm)[1]

  if (length(sub_cols) >= 2 && !is.na(id_col)) {
    message("[", panel_label, "] Input format: merged-wide.")
    message("[", panel_label, "] Subtype columns: ",
            paste(sprintf("%s -> %s", sub_cols, sub_map[sub_cols]), collapse = ", "))

    exclude <- unique(c(id_col, "dataset", "sample", "sample_global", "id",
                        "subtype", "margin", sub_cols))
    ct_cols_raw <- setdiff(nm, exclude)
    # only numeric columns can be proportions
    ct_cols_raw <- ct_cols_raw[vapply(dt[ct_cols_raw], is.numeric, logical(1))]

    ct_map <- setNames(normalize_celltype(ct_cols_raw), ct_cols_raw)
    keep_ct <- names(ct_map)[ct_map %in% celltype_levels]
    dropped <- setdiff(ct_cols_raw, keep_ct)

    message("[", panel_label, "] Cell-type columns kept (", length(keep_ct), "): ",
            paste(sprintf("%s -> %s", keep_ct, ct_map[keep_ct]), collapse = ", "))
    if (length(dropped)) {
      warning("[", panel_label, "] Numeric columns NOT mapped to a cell type ",
              "and therefore excluded: ", paste(dropped, collapse = ", "),
              ". If any of these are cell types, extend normalize_celltype().")
    }
    if (!length(keep_ct)) {
      stop("No recognisable cell-type proportion columns in panel '", panel_label,
           "'. Columns seen: ", paste(nm, collapse = ", "))
    }

    ct_long <- dt %>%
      transmute(.id = as.character(.data[[id_col]]),
                across(all_of(keep_ct), ~ suppressWarnings(as.numeric(.x)))) %>%
      pivot_longer(all_of(keep_ct), names_to = "cell_type_raw",
                   values_to = "cell_type_proportion") %>%
      mutate(cell_type = normalize_celltype(cell_type_raw)) %>%
      select(.id, cell_type, cell_type_proportion)

    ov_long <- dt %>%
      transmute(.id = as.character(.data[[id_col]]),
                across(all_of(sub_cols), ~ suppressWarnings(as.numeric(.x)))) %>%
      pivot_longer(all_of(sub_cols), names_to = "subtype_raw",
                   values_to = "values_ov") %>%
      mutate(subtype = normalize_subtype(subtype_raw)) %>%
      select(.id, subtype, values_ov)

    out <- ct_long %>%
      inner_join(ov_long, by = ".id", relationship = "many-to-many") %>%
      filter(is.finite(cell_type_proportion), is.finite(values_ov)) %>%
      group_by(subtype, cell_type) %>%
      summarise(rho = spearman_rho_safe(cell_type_proportion, values_ov),
                n = n(), .groups = "drop")

    message("[", panel_label, "] Computed rho for ", nrow(out),
            " subtype x cell-type pairs.")
    return(out %>% select(subtype, cell_type, rho))
  }

  stop("Unrecognised input format for panel '", panel_label, "'.\n",
       "Columns seen: ", paste(nm, collapse = ", "), "\n",
       "Expected one of:\n",
       "  (A) subtype, cell_type, rho\n",
       "  (B) id, cell_type, cell_type_proportion, subtype, values_ov\n",
       "  (C) wide table with an id column, subtype probability columns, and\n",
       "      numeric cell-type proportion columns")
}

prep_df <- function(rho_dt) {
  df <- rho_dt %>%
    mutate(subtype   = normalize_subtype(subtype),
           cell_type = normalize_celltype(cell_type),
           rho       = as.numeric(rho)) %>%
    filter(!is.na(subtype), !is.na(cell_type)) %>%
    mutate(subtype   = factor(subtype, levels = subtype_levels),
           cell_type = factor(cell_type, levels = celltype_levels)) %>%
    filter(!is.na(subtype), !is.na(cell_type))

  df %>%
    tidyr::complete(subtype, cell_type, fill = list(rho = NA_real_)) %>%
    mutate(group = factor(unname(celltype_group[as.character(cell_type)]),
                          levels = group_levels)) %>%
    filter(!is.na(group))
}

make_heat <- function(df, rho_lim, title_text = NULL, show_legend = TRUE) {
  p <- ggplot(df, aes(x = cell_type, y = subtype, fill = rho)) +
    geom_tile(color = "grey35", linewidth = 0.35, na.rm = FALSE) +
    facet_grid(. ~ group, scales = "free_x", space = "free_x", switch = "x") +
    scale_fill_gradient2(
      low = "#2F4B8F", mid = "#FFFFFF", high = "#B43C5A",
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
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                 color = "black", size = 18),
      axis.text.y = element_text(color = "black", size = 18, face = "plain"),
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
      theme(plot.title = element_text(size = 18, face = "plain",
                                      hjust = 0.5, color = "grey30"))
  }
  p
}

# --------------------------
# Build
# --------------------------
message("[READ] Panel 1: ", in1)
df1 <- prep_df(as_rho_table(read_any_table(in1), datasets1, label1))

df2 <- NULL
if (!is.null(in2)) {
  message("[READ] Panel 2: ", in2)
  df2 <- prep_df(as_rho_table(read_any_table(in2), datasets2, label2))
}

rho_lim <- max(abs(c(df1$rho, df2$rho)), na.rm = TRUE)
if (!is.finite(rho_lim)) rho_lim <- 1
rho_lim <- max(rho_lim, 0.2)
message("[SCALE] Shared |rho| limit: ", sprintf("%.3f", rho_lim))

if (is.null(df2)) {
  p <- make_heat(df1, rho_lim, title_text = label1, show_legend = TRUE)
  w <- 9.2; h <- 4.2
} else {
  p1 <- make_heat(df1, rho_lim, title_text = label1, show_legend = TRUE)
  p2 <- make_heat(df2, rho_lim, title_text = label2, show_legend = TRUE)
  p <- p1 + p2 + plot_layout(ncol = 2, guides = "collect") &
    theme(legend.position = "left")
  w <- 16.5; h <- 5.5
}

# Also write the underlying rho values, so the figure's numbers are
# inspectable without re-deriving them.
rho_out <- sub("\\.png$", "_values.tsv", out_png)
vals <- df1 %>% mutate(panel = label1)
if (!is.null(df2)) vals <- bind_rows(vals, df2 %>% mutate(panel = label2))
data.table::fwrite(vals, rho_out, sep = "\t")

ggsave(out_png,  p, width = w, height = h, units = "in", dpi = 300)

message("[SAVE] ", out_png)
message("[SAVE] ", rho_out, "  (rho values behind the figure)")