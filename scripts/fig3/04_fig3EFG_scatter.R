#!/usr/bin/env Rscript
# ============================================================
# Figure 3E, 3F and 3G: epithelial proportion against each subtype
# probability in primary tumors
#
# The primary-tumor counterpart of Fig. 2F and 2G, in the same scatter
# style. Three rows, each differing from the one above in one respect:
#
#   Fig3E  all 2,161 tumors, nine-compartment reference
#   Fig3F  Schildkraut alone (571 tumors), same reference: differs from
#          E by cohort only
#   Fig3G  Schildkraut deconvolved against the expanded fourteen-population
#          reference of Ivich et al.: differs from F by reference only
#
# In G the proportions come from the expanded reference while the subtype
# probabilities are the same consensusOV calls used in E and F, taken from
# merged_ALL.csv.
#
# Each row has four panels, one per subtype. Dashed lines are ordinary
# least squares fits. An R2 label is bold, with full-opacity points, where
# R2 > 0.195 (--r2_threshold), and plain gray with faded points otherwise.
# Rows 1 and 2 carry n in their titles.
#
# E, F and G are written as one image so the rows share their layout;
# they are split when the figure is assembled. Every compartment against
# every subtype is drawn in Fig. S9 (E and F) and Fig. S10 (G) by their
# own scripts.
#
# Outputs, named here for --out_prefix results/Fig3_composition/Fig3EFG:
#
#   Fig3EFG.png         the three rows, PNG at 300 dpi
#   Fig3EFG_stats.tsv   per row and subtype: n, x range, R2, adjusted R2,
#                       slope and slope p value
#
# The console log prints the R2 values reported in the Results text.
#
# Usage, from the repository root (normally run through 99_run_Fig3.R):
#
#   Rscript scripts/fig3/04_fig3EFG_scatter.R \
#     --merged         data_local/deconvolution/merged/merged_ALL.csv \
#     --focal          malignant \
#     --label          "All cohorts" \
#     --alt_cohort     SCHILDKRAUT \
#     --cohort_label   "Schildkraut" \
#     --alt_instaprism data_local/deconvolution/instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx \
#     --alt_label      "Schildkraut, expanded reference (Ivich et al.)" \
#     --out_prefix     results/Fig3_composition/Fig3EFG
#
# --alt_cohort and --alt_instaprism are optional; each adds a row.
#
# Input formats. merged_ALL.csv, one row per tumor (see 01_fig3B_binned.R).
# The expanded reference is a spreadsheet with a sample id in the first
# column and one column per population, provided by Ivich et al. rather
# than produced by the deconvolution pipeline.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite
  library(dplyr)
  library(tidyr)        # pivot_longer
  library(ggplot2)
  library(patchwork)    # rows of panels
  library(scales)       # label_number for axis labels
  library(grid)         # textGrob for row titles, unit()
  library(readxl)       # the expanded-reference spreadsheet
})

# ------------------------------------------------------------
# 0. Shared helpers
#
# plot_helpers.R holds celltype_colors (point fill), subtype_levels,
# normalize_celltype() and apply_hgsc_factors(). It may sit beside this
# script or one level up in scripts/.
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

merged_in  <- opt("merged")
alt_insta  <- opt("alt_instaprism")
alt_cohort <- opt("alt_cohort")
focal_in   <- opt("focal", "malignant")
lab_all    <- opt("label", "All cohorts")
lab_coh    <- opt("cohort_label", alt_cohort)
lab_alt    <- opt("alt_label", "Expanded reference")
out_prefix <- opt("out_prefix", "Fig3EFG")
r2_thresh  <- as.numeric(opt("r2_threshold", 0.195))

if (is.null(merged_in)) stop("--merged is required.")
if (!file.exists(merged_in)) stop("Not found: ", merged_in)
if (!is.null(alt_insta) && is.null(alt_cohort))
  stop("--alt_instaprism needs --alt_cohort, the cohort it was deconvolved for.")
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# The compartment on x, in the names apply_hgsc_factors() produces. The
# epithelial compartment is "Malignant cell" there.
focal <- normalize_celltype(focal_in)

# ------------------------------------------------------------
# 2. Theme
#
# The scatter theme shared with Fig. 2F and 2G. Named differently from
# the theme_scatter_facets() in plot_helpers.R, which uses darker grays.
# ------------------------------------------------------------
theme_fig3_scatter <- function(base_size = 24) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "plain", size = base_size * 0.70,
                                color = "gray20"),
      panel.border = element_rect(fill = NA, color = "gray40", linewidth = 0.6),
      axis.line  = element_line(linewidth = 0.6, color = "gray40"),
      axis.ticks = element_line(linewidth = 0.6, color = "gray40"),
      axis.ticks.length = unit(2.5, "pt"),
      axis.text  = element_text(size = base_size * 0.75, color = "gray20"),
      axis.title = element_blank(),
      legend.position = "none",
      plot.background = element_rect(fill = NA, color = NA),
      plot.margin = margin(10, 10, 10, 10)
    )
}

# ------------------------------------------------------------
# 3. Load
# ------------------------------------------------------------

# merged_ALL.csv to one row per tumor, compartment and subtype.
m <- as.data.frame(fread(merged_in))
sub_cols <- intersect(subtype_levels, names(m))
if (length(sub_cols) < 4) stop("Expected IMR, DIF, PRO and MES columns.")
non_ct  <- c("dataset", "sample", "sample_global", "subtype", "margin",
             "consensusOV", "source", "platform", sub_cols)
ct_cols <- setdiff(names(m), non_ct)
ct_cols <- ct_cols[vapply(m[ct_cols], is.numeric, logical(1))]

message("[LOAD] merged_ALL: ", nrow(m), " tumors, ", length(ct_cols),
        " compartments, ", length(unique(m$dataset)), " cohorts")

primary <- m %>%
  select(-any_of(c("subtype", "margin"))) %>%
  pivot_longer(all_of(ct_cols), names_to = "cell_type", values_to = "proportion") %>%
  pivot_longer(all_of(sub_cols), names_to = "subtype", values_to = "probability") %>%
  filter(is.finite(proportion), is.finite(probability)) %>%
  apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
  filter(!is.na(subtype), !is.na(cell_type))

# The expanded reference: proportions from the spreadsheet, subtype
# probabilities from merged_ALL.csv for the same tumors.
load_expanded <- function(path, cohort) {
  insta <- as.data.frame(read_excel(path))
  # drop empty spreadsheet columns ("...12" and the like)
  empty <- names(insta)[grepl("^\\.\\.\\.[0-9]+$", names(insta)) | names(insta) == ""]
  for (cc in empty)
    if (all(is.na(insta[[cc]]) | insta[[cc]] == "")) insta[[cc]] <- NULL
  names(insta)[1] <- "id"

  # population names as the plotting helpers know them
  ren <- c("Plasma cells" = "Plasma cell", "B cells" = "B cell",
           "Endothelial cells" = "Endothelial cell", "T cells" = "T cell",
           "Monocytes" = "Monocyte", "Fibroblasts" = "Fibroblast",
           "NK cells" = "NK cell", "Epithelial cells" = "Malignant cell",
           "DC" = "Dendritic cell", "Macrophages" = "Macrophage",
           "Mast cells" = "Mast cell", "Adipocytes" = "Adipocyte")
  names(insta) <- ifelse(names(insta) %in% names(ren), ren[names(insta)], names(insta))

  ct <- setdiff(names(insta), "id")
  ct <- ct[vapply(insta[ct], is.numeric, logical(1))]
  message("[LOAD] expanded reference: ", nrow(insta), " tumors, ", length(ct),
          " populations (", paste(ct, collapse = ", "), ")")

  props <- insta %>%
    mutate(id = sub("^Sample_", "", as.character(id))) %>%
    select(id, all_of(ct)) %>%
    pivot_longer(all_of(ct), names_to = "cell_type", values_to = "proportion") %>%
    distinct(id, cell_type, .keep_all = TRUE)

  # One row per tumor and subtype. The long primary table repeats each
  # probability once per compartment, and joining it as it stands would
  # count every tumor nine times.
  samp_col <- intersect(c("sample", "sample_global"), names(m))[1]
  if (is.na(samp_col)) stop("merged_ALL has no sample column to match on.")
  probs <- m %>%
    filter(dataset == cohort) %>%
    transmute(id = sub("^Sample_", "", as.character(.data[[samp_col]])),
              across(all_of(sub_cols))) %>%
    pivot_longer(all_of(sub_cols), names_to = "subtype", values_to = "probability") %>%
    distinct(id, subtype, .keep_all = TRUE)

  n_match <- length(intersect(unique(props$id), unique(probs$id)))
  message("[LOAD] ", n_match, " of ", length(unique(props$id)),
          " expanded-reference tumors matched to merged_ALL")
  if (n_match < 10)
    stop("Too few sample ids matched. Examples, expanded: ",
         paste(head(unique(props$id), 3), collapse = ", "),
         " | merged_ALL: ", paste(head(unique(probs$id), 3), collapse = ", "))

  inner_join(props, probs, by = "id", relationship = "many-to-many") %>%
    filter(is.finite(proportion), is.finite(probability)) %>%
    mutate(subtype = factor(subtype, levels = subtype_levels))
}

# ------------------------------------------------------------
# 4. Assemble the rows
# ------------------------------------------------------------
pick_focal <- function(d, tag) {
  x <- d %>% filter(as.character(cell_type) == focal)
  if (!nrow(x))
    stop(tag, ": no rows for '", focal, "'. Available: ",
         paste(sort(unique(as.character(d$cell_type))), collapse = ", "))
  x
}

# n tumors in a row, for its title
with_n <- function(label, d) {
  n <- d %>% filter(subtype == subtype_levels[1]) %>% nrow()
  paste0(label, ", n = ", format(n, big.mark = ","))
}

rows <- list()

d_all <- pick_focal(primary, "all cohorts")
rows[[1]] <- list(data = d_all, label = with_n(lab_all, d_all))

if (!is.null(alt_cohort)) {
  d_coh <- primary %>% filter(dataset == alt_cohort)
  if (!nrow(d_coh))
    stop("Cohort '", alt_cohort, "' not in merged_ALL. Available: ",
         paste(sort(unique(primary$dataset)), collapse = ", "))
  d_coh <- pick_focal(d_coh, alt_cohort)
  rows[[2]] <- list(data = d_coh, label = with_n(lab_coh, d_coh))
}

if (!is.null(alt_insta)) {
  if (!file.exists(alt_insta)) stop("Not found: ", alt_insta)
  d_alt <- pick_focal(load_expanded(alt_insta, alt_cohort), "expanded reference")
  rows[[length(rows) + 1]] <- list(data = d_alt, label = lab_alt)
}

# Every subtype in a row should have the same n; uneven n means a join
# went wrong.
for (r in rows) {
  ns <- r$data %>% count(subtype) %>% pull(n)
  if (length(unique(ns)) > 1)
    warning("[", r$label, "] uneven n across subtypes: ", paste(ns, collapse = ", "))
}

# ------------------------------------------------------------
# 5. Regression of probability on proportion, per row and subtype
# ------------------------------------------------------------
calc_lm_stats <- function(d) {
  out <- data.frame(n_points = nrow(d),
                    x_min = if (nrow(d)) min(d$proportion) else NA_real_,
                    x_max = if (nrow(d)) max(d$proportion) else NA_real_,
                    r2 = NA_real_, adj_r2 = NA_real_,
                    beta_slope = NA_real_, slope_p_value = NA_real_)
  if (nrow(d) < 3 || sd(d$proportion) == 0 || sd(d$probability) == 0)
    return(out)
  sm <- summary(lm(probability ~ proportion, data = d))
  co <- sm$coefficients
  out$r2            <- sm$r.squared
  out$adj_r2        <- sm$adj.r.squared
  out$beta_slope    <- co["proportion", "Estimate"]
  out$slope_p_value <- co["proportion", "Pr(>|t|)"]
  out
}

stats_df <- bind_rows(lapply(rows, function(r)
  r$data %>%
    group_by(subtype) %>%
    group_modify(~ calc_lm_stats(.x)) %>%
    ungroup() %>%
    mutate(row = r$label, .before = 1)))
fwrite(stats_df, paste0(out_prefix, "_stats.tsv"), sep = "\t")

cat("\n=== EPITHELIAL PROPORTION vs SUBTYPE PROBABILITY ===\n")
print(as.data.frame(stats_df %>%
        transmute(row, subtype, n = n_points, r2 = round(r2, 3),
                  x_range = sprintf("%.3f-%.3f", x_min, x_max))),
      row.names = FALSE)

# ------------------------------------------------------------
# 6. One scatter panel, as in Fig. 2F and 2G
# ------------------------------------------------------------

# x axis: 0, the midpoint and a top value rounded up to 0.02 (small
# ranges) or 0.05, so the last label sits at the panel edge.
round_up <- function(x, step) ceiling(x / step) * step
three_ticks <- function(xmax_raw) {
  xmax <- if (!is.finite(xmax_raw) || xmax_raw <= 0) 1 else
          if (xmax_raw <= 0.1) round_up(xmax_raw, 0.02) else
          round_up(xmax_raw, 0.05)
  c(0, xmax / 2, xmax)
}

one_scatter <- function(d, panel_title) {
  x_breaks <- three_ticks(max(d$proportion, na.rm = TRUE))
  xmax <- max(x_breaks)

  r2 <- calc_lm_stats(d)$r2
  above <- !is.na(r2) && r2 > r2_thresh

  # Panels above the threshold are drawn dark and opaque, the rest faded.
  outline  <- if (above) "black" else "gray60"
  alpha_pt <- if (above) 0.9 else 0.35
  r2_label <- if (is.na(r2)) "R² = NA" else sprintf("R² = %.3f", r2)

  fill_col <- celltype_colors[[focal]]

  ggplot(d, aes(x = proportion, y = probability)) +
    geom_point(fill = fill_col, shape = 21, color = outline,
               stroke = 0.35, alpha = alpha_pt, size = 2.0) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, color = outline,
                linetype = "dashed", linewidth = 0.9) +
    geom_label(inherit.aes = FALSE, x = Inf, y = Inf, label = r2_label,
               hjust = 1.05, vjust = 1.15, size = 5.2,
               color = if (above) "black" else "gray40",
               fill = "white", alpha = 0.85, label.size = 0,
               fontface = if (above) "bold" else "plain") +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(expand = c(0, 0), breaks = x_breaks,
                       labels = label_number(accuracy = 0.01)) +
    theme_fig3_scatter(base_size = 22) +
    labs(title = panel_title, x = NULL, y = NULL) +
    theme(plot.title = element_text(face = "plain", size = 18,
                                    hjust = 0.5, color = "black"))
}

# One row: a title line above four panels. The title is a text grob
# stacked above the panels, since a plot_annotation() title is dropped
# when the rows are nested in the outer layout below.
make_row <- function(d, row_title) {
  panels <- lapply(subtype_levels, function(st)
    one_scatter(d %>% filter(subtype == st), panel_title = st))
  ttl <- wrap_elements(textGrob(row_title, x = 0, hjust = 0,
                                gp = gpar(fontsize = 22, col = "gray20")))
  (ttl / wrap_plots(panels, nrow = 1)) + plot_layout(heights = c(0.10, 1))
}

# ============================================================
# Panels E, F and G
# ============================================================
g <- wrap_plots(lapply(rows, function(r) make_row(r$data, r$label)), ncol = 1)

ggsave(paste0(out_prefix, ".png"), g, width = 10.5, height = 3.0 * length(rows),
       units = "in", dpi = 300)
message("[SAVE] ", out_prefix, ".png")
