#!/usr/bin/env Rscript
# ============================================================
# Plot: Cell-type proportions by ConsensusOV subtype (InstaPrism inbuilt Φ)
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(tools)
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

# ---- Helper: load merged file(s) ----
if (dataset == "ALL") {
  message("Combining all merged datasets...")
  merged_files <- list.files(merged_dir, pattern = "^merged_.*\\.csv$", full.names = TRUE)
  merged_list <- lapply(merged_files, fread)
  merged <- bind_rows(merged_list, .id = "source")
} else {
  merged_file <- file.path(merged_dir, paste0("merged_", dataset, ".csv"))
  if (!file.exists(merged_file))
    stop("❌ Merged file not found: ", merged_file)
  merged <- fread(merged_file)
}

# ---- Validate columns ----
if (!"subtype" %in% colnames(merged))
  stop("❌ 'subtype' column not found in merged file.")

# ---- Auto-detect cell-type columns ----
excluded_cols <- c("sample", "subtype", "Immunoreactive", "Differentiated",
                   "Proliferative", "Mesenchymal", "consensusOV", "source")
cell_cols <- setdiff(colnames(merged), excluded_cols)
message("Detected cell-type columns: ", paste(cell_cols, collapse = ", "))

if (length(cell_cols) == 0)
  stop("❌ No cell-type columns detected; check merged file column names.")

# ---- Convert to long format ----
merged_long <- merged |>
  pivot_longer(cols = all_of(cell_cols),
               names_to = "cell_type",
               values_to = "proportion") |>
  filter(!is.na(subtype) & !is.na(proportion))

# ---- Harmonize subtype naming ----
# Convert long-form names to short codes for plotting consistency
merged_long <- merged_long |>
  mutate(subtype = case_when(
    grepl("^Immuno", subtype, ignore.case = TRUE) ~ "IMR",
    grepl("^Diff", subtype,  ignore.case = TRUE) ~ "DIF",
    grepl("^Prolif", subtype, ignore.case = TRUE) ~ "PRO",
    grepl("^Mes", subtype,    ignore.case = TRUE) ~ "MES",
    TRUE ~ subtype
  ))

# Define ordered factor levels for consistent x-axis order
merged_long$subtype <- factor(merged_long$subtype,
                              levels = c("IMR", "DIF", "PRO", "MES"))

# ---- Colors ----
subtype_colors <- c(
  "IMR" = "#2166AC",        # Immunoreactive
  "DIF" = "#92C5DE",        # Differentiated
  "PRO" = "#F4A582",        # Proliferative
  "MES" = "#B2182B"         # Mesenchymal
)

# ---- Plot ----
p <- ggplot(merged_long, aes(x = subtype, y = proportion, fill = subtype)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8, color = "gray30") +
  geom_jitter(width = 0.2, alpha = 0.3, size = 0.6) +
  scale_fill_manual(values = subtype_colors) +
  facet_wrap(~ cell_type, ncol = 3, scales = "free_y") +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "none",
    strip.text = element_text(face = "bold")
  ) +
  labs(
    title = paste0("Cell-type proportions by ConsensusOV subtype (", dataset, ")"),
    x = "ConsensusOV subtype",
    y = "Estimated cell-type proportion (InstaPrism inbuilt Φ)"
  )

# ---- Save ----
outfile <- file.path(
  results_dir,
  paste0("Fig3_CellType_by_Subtype_Boxplot_", dataset, ".pdf")
)
ggsave(outfile, p, width = 10, height = 6, useDingbats = FALSE)
message("✅ Saved boxplot → ", outfile)
