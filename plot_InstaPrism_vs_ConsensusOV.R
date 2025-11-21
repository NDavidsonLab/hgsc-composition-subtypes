#!/usr/bin/env Rscript
# ============================================================
# Plot: InstaPrism vs. ConsensusOV subtype correlation scatterplot
# (9-cell-type version; auto-merges datasets if dataset = "ALL")
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(purrr)
})

# ---- Argument ----
args <- commandArgs(trailingOnly = TRUE)
dataset <- ifelse(length(args) > 0, args[1], "ALL")

# ---- Base paths ----
base_dir <- "/CU/HGSC_subtype_deconvolution/Fig3_Snakemake"
merged_dir <- file.path(base_dir, "data_local/merged")
results_dir <- file.path(base_dir, "results")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Load merged file(s) ----
if (dataset == "ALL") {
  message("Combining all merged datasets...")
  merged_files <- list.files(merged_dir, pattern = "^merged_.*\\.csv$", full.names = TRUE)
  merged_list <- lapply(merged_files, fread)
  merged <- bind_rows(merged_list, .id = "source")
} else {
  merged_file <- file.path(merged_dir, paste0("merged_", dataset, ".csv"))
  if (!file.exists(merged_file))
    stop("Merged file not found: ", merged_file)
  merged <- fread(merged_file)
}

# ---- Validate ----
expected_subtypes <- c("Immunoreactive", "Differentiated", "Proliferative", "Mesenchymal")
missing_cols <- setdiff(expected_subtypes, colnames(merged))
if (length(missing_cols) > 0)
  stop("Missing subtype probability columns: ", paste(missing_cols, collapse = ", "))

# ---- Auto-detect cell-type columns ----
excluded_cols <- c("sample", "subtype", expected_subtypes, "consensusOV", "source")
cell_cols <- setdiff(colnames(merged), excluded_cols)
message("Detected cell-type columns: ", paste(cell_cols, collapse = ", "))

if (length(cell_cols) == 0)
  stop("No cell-type columns detected; check merged file column names.")

# ---- Convert to long format ----
merged_long <- merged |>
  pivot_longer(cols = all_of(cell_cols),
               names_to = "cell_type",
               values_to = "proportion") |>
  pivot_longer(cols = all_of(expected_subtypes),
               names_to = "subtype_label",
               values_to = "probability") |>
  filter(!is.na(probability) & !is.na(proportion))

# ---- Harmonize subtype naming ----
merged_long <- merged_long |>
  mutate(subtype = case_when(
    subtype_label == "Immunoreactive" ~ "IMR",
    subtype_label == "Differentiated" ~ "DIF",
    subtype_label == "Proliferative"  ~ "PRO",
    subtype_label == "Mesenchymal"    ~ "MES",
    TRUE ~ subtype_label
  ))

merged_long$subtype <- factor(merged_long$subtype,
                              levels = c("IMR", "DIF", "PRO", "MES"))

# ---- Harmonize cell-type naming (9 fixed) ----
merged_long <- merged_long |>
  mutate(cell_type = case_when(
    grepl("B", cell_type, ignore.case = TRUE) ~ "B cell",
    grepl("T", cell_type, ignore.case = TRUE) ~ "T cell",
    grepl("dendritic", cell_type, ignore.case = TRUE) ~ "dendritic cell",
    grepl("endo", cell_type, ignore.case = TRUE) ~ "endothelial cell",
    grepl("fibro", cell_type, ignore.case = TRUE) ~ "fibroblast",
    grepl("malig", cell_type, ignore.case = TRUE) ~ "malignant",
    grepl("mast", cell_type, ignore.case = TRUE) ~ "mast cell",
    grepl("mono", cell_type, ignore.case = TRUE) ~ "monocyte",
    grepl("plasma", cell_type, ignore.case = TRUE) ~ "plasma cell",
    TRUE ~ cell_type
  ))

# ---- Define color palettes ----
subtype_colors <- c(
  "IMR" = "#2166AC",
  "DIF" = "#92C5DE",
  "PRO" = "#F4A582",
  "MES" = "#B2182B"
)

celltype_colors <- c(
  "B cell"          = "#00BFC4",  # teal
  "T cell"          = "#E69F00",  # amber
  "dendritic cell"  = "#619CFF",  # sky blue
  "endothelial cell"= "#F8766D",  # coral
  "fibroblast"      = "#C77CFF",  # lavender
  "malignant"       = "#D55E00",  # brick red
  "mast cell"       = "#F564E3",  # pink
  "monocyte"        = "#00BA38",  # green
  "plasma cell"     = "#7CAE00"   # olive
)

# ---- Generate scatterplots per subtype ----
plots <- lapply(levels(merged_long$subtype), function(st) {
  df_st <- merged_long %>% filter(subtype == st)
  
  ggplot(df_st, aes(x = proportion, y = probability, color = cell_type)) +
    geom_point(alpha = 0.7, size = 2) +
    geom_smooth(method = "lm", se = FALSE, color = "black", linetype = "dashed") +
    facet_wrap(~ cell_type, ncol = 3, scales = "free") +
    scale_color_manual(values = celltype_colors, guide = "none") +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold"),
      legend.position = "none",
      plot.title = element_text(face = "bold")
    ) +
    labs(
      title = paste0("InstaPrism vs ConsensusOV ... ",
                     switch(st,
                            "IMR" = "Immunoreactive",
                            "DIF" = "Differentiated",
                            "PRO" = "Proliferative",
                            "MES" = "Mesenchymal"),
                     " (", dataset, ")"),
      x = "Cell-type proportion (InstaPrism)",
      y = paste0(
        switch(st,
               "IMR" = "Immunoreactive",
               "DIF" = "Differentiated",
               "PRO" = "Proliferative",
               "MES" = "Mesenchymal"),
        " probability (ConsensusOV)"
      )
    )
})

# ---- Combine into 2x2 grid ----
p_all <- (plots[[1]] + plots[[2]]) / (plots[[3]] + plots[[4]])

# ---- Save ----
outfile <- file.path(results_dir,
                     paste0("Fig3_InstaPrism_vs_ConsensusOV_Scatter_", dataset, ".pdf"))
ggsave(outfile, p_all, width = 12, height = 8, useDingbats = FALSE)
message("✅ Saved scatterplot grid → ", outfile)
