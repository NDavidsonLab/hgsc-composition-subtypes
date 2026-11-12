#!/usr/bin/env Rscript
# ============================================================
# Figure 3D: every compartment against every subtype, simulated and
# primary tumors
#
# Spearman correlation between each of the nine compartment proportions
# and each of the four subtype probabilities, in two sets of tumors:
#
#   upper  simulated tumors with all nine compartments varied at once,
#          compositions resampled from the primary cohorts (the design of
#          Fig. 2G), with composition set rather than inferred
#   lower  the 2,161 primary tumors, with composition inferred by
#          deconvolution
#
# Panel:
#
#   Fig3D  two heatmaps stacked, compartments grouped as immune, stromal
#          and epithelial. Cells are outlined where R2 > 0.195, R2 being
#          the variance in subtype probability explained by the
#          compartment in an ordinary least squares fit (the same
#          threshold as the bold labels in every scatter panel). Both
#          heatmaps share one color scale.
#
# Outputs, named here for --out_png results/Fig3_composition/Fig3D.png:
#
#   Fig3D.png          the panel, PNG at 300 dpi
#   Fig3D_values.tsv   per panel, subtype and compartment: Spearman rho,
#                      R2 and n
#
# The console log lists the outlined pairs in each panel, which the
# Results text compares.
#
# Usage, from the repository root (normally run through 99_run_Fig3.R):
#
#   Rscript scripts/fig3/03_fig3D_heatmap.R \
#     --in1    results/simulation/subtypes_empirical.csv \
#     --label1 "Simulated Tumors" \
#     --in2    data_local/deconvolution/merged/merged_ALL.csv \
#     --label2 "Primary Tumors" \
#     --out_png results/Fig3_composition/Fig3D.png \
#     [--r2_threshold 0.195]
#
# Input formats, detected per panel:
#   long  one row per mixture, compartment and subtype: id, cell_type,
#         cell_type_proportion, subtype, values_ov (simulation output)
#   wide  one row per tumor: an id column (sample), subtype probability
#         columns and one numeric column per compartment (merged_ALL.csv)
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite
  library(dplyr)
  library(tidyr)        # pivot_longer, complete
  library(ggplot2)
  library(patchwork)    # stacks the two heatmaps
  library(grid)         # unit()
})

# ------------------------------------------------------------
# 0. Shared helpers
#
# plot_helpers.R holds the subtype palette (subtype_colors,
# subtype_levels), normalize_celltype() and harmonize_subtype(). It may
# sit beside this script or one level up in scripts/.
# ------------------------------------------------------------
get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
.helpers <- c(file.path(get_script_dir(), "plot_helpers.R"),
              file.path(dirname(get_script_dir()), "plot_helpers.R"))
.hit <- .helpers[file.exists(.helpers)]
if (!length(.hit))
  stop("plot_helpers.R not found in ",
       paste(unique(dirname(.helpers)), collapse = " or "))
source(.hit[1])

# ------------------------------------------------------------
# 1. Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)

# Value following --<name>, or the default if the flag is absent.
opt <- function(name, default = NULL) {
  i <- which(args == paste0("--", name))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else default
}

in1       <- opt("in1")
in2       <- opt("in2")
label1    <- opt("label1", "Simulated Tumors")
label2    <- opt("label2", "Primary Tumors")
out_png   <- opt("out_png", "Fig3D.png")
r2_thresh <- as.numeric(opt("r2_threshold", 0.195))

if (is.null(in1) || is.null(in2)) stop("--in1 and --in2 are both required.")
for (f in c(in1, in2)) if (!file.exists(f)) stop("Not found: ", f)
dir.create(dirname(out_png), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Compartment order and grouping, as in the paper
# ------------------------------------------------------------
IMMUNE  <- c("T cell", "B cell", "Monocyte", "Dendritic cell", "Mast cell",
             "Plasma cell")
STROMAL <- c("Endothelial cell", "Fibroblast")
EPI     <- "Epithelial cell"
CT_LEVELS    <- c(IMMUNE, STROMAL, EPI)
GROUP_OF     <- c(setNames(rep("Immune", length(IMMUNE)), IMMUNE),
                  setNames(rep("Stromal", length(STROMAL)), STROMAL),
                  setNames("Epithelial", EPI))
GROUP_LEVELS <- c("Immune", "Stromal", "Epithelial")

# normalize_celltype() calls the epithelial compartment "Malignant cell";
# the paper calls it "Epithelial cell".
ct_display <- function(x) {
  x <- normalize_celltype(x)
  ifelse(x == "Malignant cell", "Epithelial cell", x)
}

# ------------------------------------------------------------
# 3. Input -> one row per subtype and compartment with rho and R2
# ------------------------------------------------------------
pair_stats <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(x) < 3 || sd(x) == 0 || sd(y) == 0)
    return(data.frame(rho = NA_real_, r2 = NA_real_, n = length(x)))
  data.frame(rho = suppressWarnings(cor(x, y, method = "spearman")),
             # the R2 of a one-predictor least squares fit is the squared
             # Pearson correlation
             r2  = cor(x, y)^2,
             n   = length(x))
}

to_long <- function(path, label) {
  d <- as.data.frame(fread(path))
  nm <- names(d)

  if (all(c("id", "cell_type", "cell_type_proportion", "subtype", "values_ov") %in% nm)) {
    message("[", label, "] long format")
    long <- d %>%
      transmute(cell_type = ct_display(cell_type),
                subtype   = harmonize_subtype(subtype),
                proportion  = suppressWarnings(as.numeric(cell_type_proportion)),
                probability = suppressWarnings(as.numeric(values_ov)))
  } else {
    sub_cols <- intersect(subtype_levels, nm)
    id_col   <- intersect(c("sample_global", "sample", "id"), nm)[1]
    if (length(sub_cols) < 4 || is.na(id_col))
      stop(label, ": not a recognized format. Columns: ", paste(nm, collapse = ", "))
    message("[", label, "] wide format")

    non_ct  <- c("dataset", "sample", "sample_global", "id", "subtype",
                 "margin", "consensusOV", "source", "platform", sub_cols)
    ct_cols <- setdiff(nm, non_ct)
    ct_cols <- ct_cols[vapply(d[ct_cols], is.numeric, logical(1))]

    # row number as the join key, since sample ids can repeat across cohorts
    long <- d %>%
      mutate(.row = row_number()) %>%
      select(.row, all_of(ct_cols), all_of(sub_cols)) %>%
      pivot_longer(all_of(ct_cols), names_to = "cell_type", values_to = "proportion") %>%
      pivot_longer(all_of(sub_cols), names_to = "subtype", values_to = "probability") %>%
      mutate(cell_type = ct_display(cell_type))
  }

  unmapped <- setdiff(unique(long$cell_type), CT_LEVELS)
  if (length(unmapped))
    message("[", label, "] not drawn (not one of the nine compartments): ",
            paste(unmapped, collapse = ", "))

  long %>%
    filter(cell_type %in% CT_LEVELS, subtype %in% subtype_levels) %>%
    group_by(subtype, cell_type) %>%
    group_modify(~ pair_stats(.x$proportion, .x$probability)) %>%
    ungroup() %>%
    complete(subtype = subtype_levels, cell_type = CT_LEVELS) %>%
    mutate(subtype   = factor(subtype, levels = subtype_levels),
           cell_type = factor(cell_type, levels = CT_LEVELS),
           group     = factor(GROUP_OF[as.character(cell_type)], levels = GROUP_LEVELS),
           panel     = label)
}

df1 <- to_long(in1, label1)
df2 <- to_long(in2, label2)

for (d in list(df1, df2)) {
  hits <- d %>% filter(r2 > r2_thresh) %>% arrange(desc(r2))
  cat(sprintf("\n=== %s: pairs outlined (R2 > %.3f) ===\n", d$panel[1], r2_thresh))
  print(as.data.frame(hits %>%
          transmute(cell_type, subtype, rho = round(rho, 3), r2 = round(r2, 3))),
        row.names = FALSE)
}
fwrite(bind_rows(df1, df2), sub("\\.png$", "_values.tsv", out_png), sep = "\t")

# One color scale for both heatmaps, symmetric about zero and set by the
# largest |rho| in either.
rho_lim <- max(abs(c(df1$rho, df2$rho)), na.rm = TRUE)
if (!is.finite(rho_lim)) rho_lim <- 1
rho_lim <- max(rho_lim, 0.2)
message("[SCALE] shared |rho| limit: ", sprintf("%.3f", rho_lim))

# ============================================================
# Panel D
# ============================================================
make_heat <- function(df) {
  outlined <- df %>% filter(is.finite(r2), r2 > r2_thresh)

  # A colored dot beside each subtype name, left of the first tile. It is
  # placed in the immune facet only, at x = 0.2: the tiles there start at
  # 0.5, and the axis expansion leaves room for it.
  dots <- data.frame(subtype = factor(subtype_levels, levels = subtype_levels),
                     group = factor("Immune", levels = GROUP_LEVELS),
                     x = 0.2)

  ggplot(df, aes(x = cell_type, y = subtype, fill = rho)) +
    geom_tile(color = "gray35", linewidth = 0.35) +
    # outline drawn as a second tile layer so it sits above the grid lines
    geom_tile(data = outlined, fill = NA, color = "black", linewidth = 1.3) +
    geom_point(data = dots, inherit.aes = FALSE,
               aes(x = x, y = subtype, color = subtype), size = 4) +
    scale_color_manual(values = subtype_colors, guide = "none") +
    facet_grid(. ~ group, scales = "free_x", space = "free_x") +
    scale_fill_gradient2(low = "#2F4B8F", mid = "#FFFFFF", high = "#B43C5A",
                         midpoint = 0, limits = c(-rho_lim, rho_lim),
                         oob = scales::squish,
                         breaks = c(-0.6, 0, 0.6), labels = c("-0.6", "0", "0.6"),
                         name = "Spearman ρ") +
    scale_y_discrete(limits = rev(subtype_levels)) +
    coord_cartesian(clip = "off") +
    theme_classic(base_size = 22) +
    theme(
      axis.title  = element_blank(),
      axis.line   = element_blank(),
      axis.ticks  = element_blank(),
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                 color = "black", size = 18),
      axis.text.y = element_text(color = "black", size = 18, face = "plain"),
      strip.background = element_blank(),
      strip.text.x = element_blank(),   # groups are shown by the gaps
      panel.spacing.x = unit(1.0, "lines"),
      panel.border = element_blank(),
      legend.title = element_text(size = 16, face = "plain", color = "black"),
      legend.text  = element_text(size = 14, color = "black"),
      plot.title = element_text(size = 18, face = "plain", hjust = 0.5,
                                color = "gray30"),
      plot.margin = margin(8, 8, 8, 8)
    ) +
    labs(title = df$panel[1])
}

p <- (make_heat(df1) / make_heat(df2)) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")

ggsave(out_png, p, width = 9.2, height = 8.4, units = "in", dpi = 300)
message("[SAVE] ", out_png)
