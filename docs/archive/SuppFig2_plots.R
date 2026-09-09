#!/usr/bin/env Rscript

# ============================================================
# SuppFig2: Malignant purity vs ConsensusOV subtype probabilities
#
# Panels:
#   (A) Scatterplots: malignant fraction ("purity") vs subtype probability (IMR/DIF/PRO/MES)
#   (B) Spearman correlations: malignant fraction vs subtype probabilities
#
# Standalone script (outside Snakemake), using your project layout.
#
# Usage (from project root, inside docker/container):
#   Rscript scripts/SuppFig2_plots.R
#
# Optional:
#   Rscript scripts/SuppFig2_plots.R \
#     --input data_local/merged/merged_ALL.csv \
#     --outdir results \
#     --purity_col malignant \
#     --subtypes IMR --subtypes DIF --subtypes PRO --subtypes MES
# ============================================================

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(patchwork)
  library(forcats)
})

# ----------------------------
# CLI parsing (base R)
# ----------------------------
args <- commandArgs(trailingOnly = TRUE)

get_arg <- function(flag, default = NULL) {
  hit <- which(args == flag)
  if (length(hit) == 0) return(default)
  if (max(hit) == length(args)) stop("Missing value after ", flag)
  args[[hit[1] + 1]]
}

get_multi_arg <- function(flag) {
  hit <- which(args == flag)
  if (length(hit) == 0) return(character(0))
  out <- character(0)
  for (h in hit) {
    if (h == length(args)) stop("Missing value after ", flag)
    out <- c(out, args[[h + 1]])
  }
  out
}

input_path   <- get_arg("--input", NULL)
outdir       <- get_arg("--outdir", "results")
purity_name  <- get_arg("--purity_col", "malignant")
subtype_cols_user <- get_multi_arg("--subtypes")
if (length(subtype_cols_user) == 0) subtype_cols_user <- c("IMR", "DIF", "PRO", "MES")

# ----------------------------
# Resolve input path from your project structure
# ----------------------------
candidate_inputs <- unique(c(
  input_path,
  "data_local/merged/merged_ALL.csv",
  "data_local/merged/merged_ALL.csv.gz",
  "data/merged/merged_ALL.csv",
  "results/merged_ALL.csv",
  "merged_ALL.csv"
))
candidate_inputs <- candidate_inputs[!is.na(candidate_inputs)]

pick_existing <- function(paths) {
  for (p in paths) if (file.exists(p)) return(p)
  NULL
}

infile <- pick_existing(candidate_inputs)
if (is.null(infile)) {
  stop(
    "Could not find merged_ALL.csv. Tried:\n  ",
    paste(candidate_inputs, collapse = "\n  "),
    "\nProvide with --input <path>."
  )
}
message("[INFO] Using input: ", infile)

# ----------------------------
# Robust reader: auto-detect delimiter; stop if parsed as 1 column
# ----------------------------
read_safe <- function(path) {
  hdr <- readLines(path, n = 1, warn = FALSE)
  hdr <- sub("^\ufeff", "", hdr)  # strip UTF-8 BOM if present

  sep <- if (grepl(",", hdr, fixed = TRUE)) "," else if (grepl("\t", hdr, fixed = TRUE)) "\t" else ","

  d <- read.csv(path, sep = sep, check.names = FALSE, stringsAsFactors = FALSE)

  if (ncol(d) == 1) {
    stop(
      "Parsed only 1 column. Detected sep='", sep, "'.\n",
      "First line was:\n", hdr, "\n",
      "This indicates delimiter mismatch in the input."
    )
  }

  # Clean column names (trim + remove BOM/CR just in case)
  cn <- colnames(d)
  cn <- sub("^\ufeff", "", cn)
  cn <- gsub("[\r\n\t]", "", cn)
  cn <- trimws(cn)
  colnames(d) <- cn

  d
}

df <- read_safe(infile)
message("[INFO] n=", nrow(df), " rows; p=", ncol(df), " cols")

# ----------------------------
# Purity column (malignant fraction)
# ----------------------------
if (!purity_name %in% colnames(df)) {
  stop(
    "Purity column not found: '", purity_name, "'.\n",
    "Columns are:\n  ", paste(colnames(df), collapse = ", ")
  )
}
purity_col <- purity_name
df[[purity_col]] <- suppressWarnings(as.numeric(as.character(df[[purity_col]])))
if (all(is.na(df[[purity_col]]))) stop("Purity column '", purity_col, "' became all NA after numeric coercion.")
message("[INFO] Purity column: ", purity_col)

# ----------------------------
# Subtype probability columns
# ----------------------------
subtype_cols <- intersect(subtype_cols_user, colnames(df))
if (length(subtype_cols) == 0) {
  stop(
    "No requested subtype probability columns found.\n",
    "Requested: ", paste(subtype_cols_user, collapse = ", "), "\n",
    "Available: ", paste(colnames(df), collapse = ", ")
  )
}

# Coerce subtype probability columns to numeric
for (sc in subtype_cols) {
  df[[sc]] <- suppressWarnings(as.numeric(as.character(df[[sc]])))
}

# ----------------------------
# Plot styling to mimic Fig3 scatterplots
#   - points: small, semi-transparent, black/grey
#   - fit: straight line (lm), black
#   - faceting with strip boxes
# ----------------------------
base_scatter_theme <- theme_classic(base_size = 11) +
  theme(
    strip.background = element_rect(fill = "white", color = "black", linewidth = 0.3),
    strip.text = element_text(color = "black", size = 10),
    panel.spacing = unit(0.6, "lines")
  )

# ----------------------------
# Panel A: Purity vs subtype probability (faceted)
# ----------------------------
plot_A <- df %>%
  select(all_of(c(purity_col, subtype_cols))) %>%
  pivot_longer(cols = all_of(subtype_cols), names_to = "subtype", values_to = "prob") %>%
  filter(is.finite(.data[[purity_col]]), is.finite(prob)) %>%
  ggplot(aes(x = .data[[purity_col]], y = prob)) +
  geom_point(alpha = 0.35, size = 0.9) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 0.6) +
  facet_wrap(~ subtype, nrow = 1) +
  labs(
    x = "Tumor purity (malignant fraction)",
    y = "ConsensusOV subtype probability"
  ) +
  scale_x_continuous(limits = c(0, 1)) +
  scale_y_continuous(limits = c(0, 1)) +
  base_scatter_theme

# ----------------------------
# Panel B: Spearman rho between purity and subtype probabilities
# ----------------------------
cor_df <- map_dfr(subtype_cols, function(sc) {
  x <- df[[purity_col]]
  y <- df[[sc]]
  keep <- is.finite(x) & is.finite(y)
  if (sum(keep) < 5) {
    return(tibble(subtype = sc, rho = NA_real_, p_value = NA_real_, n = sum(keep)))
  }
  test <- suppressWarnings(cor.test(x[keep], y[keep], method = "spearman", exact = FALSE))
  tibble(subtype = sc, rho = unname(test$estimate), p_value = test$p.value, n = sum(keep))
}) %>%
  mutate(subtype = fct_reorder(subtype, rho))

plot_B <- ggplot(cor_df, aes(x = subtype, y = rho)) +
  geom_col(fill = "grey30") +
  coord_flip() +
  labs(
    x = NULL,
    y = "Spearman \u03c1 with malignant fraction"
  ) +
  theme_classic(base_size = 11)

final_plot <- plot_A / plot_B + plot_layout(heights = c(2, 1))

# ----------------------------
# Write outputs to /results/
# ----------------------------
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

pdf_out  <- file.path(outdir, "SuppFig2_Purity_vs_ConsensusOV.pdf")
png_out  <- file.path(outdir, "SuppFig2_Purity_vs_ConsensusOV.png")
tiff_out <- file.path(outdir, "SuppFig2_Purity_vs_ConsensusOV.tiff")
tsv_out  <- file.path(outdir, "SuppFig2_Purity_vs_ConsensusOV_Spearman.tsv")

ggsave(pdf_out,  final_plot, width = 7.8, height = 6.8, units = "in")
ggsave(png_out,  final_plot, width = 7.8, height = 6.8, units = "in", dpi = 300)
ggsave(tiff_out, final_plot, width = 7.8, height = 6.8, units = "in", dpi = 300, compression = "lzw")

write.table(
  cor_df %>% mutate(subtype = as.character(subtype)),
  file = tsv_out, sep = "\t", quote = FALSE, row.names = FALSE
)

message("[OK] Wrote:")
message("  ", pdf_out)
message("  ", png_out)
message("  ", tiff_out)
message("  ", tsv_out)
