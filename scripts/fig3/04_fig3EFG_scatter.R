#!/usr/bin/env Rscript
# ============================================================
# Figure 3: subtype probability vs cell-type proportion, primary tumours
#
# The real-tumour counterpart of the Figure 2 focal scatter row, using the
# same conventions throughout - shape 21 points filled by cell type, black
# outline and a bold R2 label where the association clears the threshold,
# grey and faded where it does not, three x ticks scaled to the observed
# range, y fixed 0-1, expand = FALSE - so the two figures can be laid
# beside one another and read as one relationship measured two ways.
#
# Three rows, each isolating one thing:
#
#   1  all cohorts, primary reference        the pooled association
#   2  one cohort, primary reference         same reference, one cohort:
#                                            the difference from row 1 is
#                                            cohort, not method
#   3  one cohort, independent reference     same cohort, different
#                                            reference: the difference from
#                                            row 2 is the reference alone
#
# Rows 2 and 3 exist because the second reference is available for one
# cohort only. Comparing it directly against the pooled row would confound
# reference with cohort; the middle row removes that.
#
# What row 3 tests: whether the compositional structure is a property of
# the tumours or of one reference's cell-type definitions. The independent
# reference was built separately and resolves the stromal compartment
# differently, so agreement between rows 2 and 3 is not guaranteed by
# construction.
#
# Usage:
#   Rscript plot_Fig3_scatter.R \
#     --merged data_local/merged/merged_ALL.csv \
#     --focal "malignant" \
#     --out_prefix results/Fig3_scatter \
#     [--alt_instaprism <ivich xlsx>] \
#     [--alt_cohort SCHILDKRAUT] \
#     [--focal_alt "malignant"] \
#     [--row_titles no]
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
  library(stringr)
  library(readxl)
  library(tools)
})

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
source(file.path(get_script_dir(), "plot_helpers.R"))

theme_scatter_facets <- function(base_size = 24) {
  theme_classic(base_size = base_size) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "plain", size = base_size * 0.70,
                                color = "grey20"),
      panel.border = element_rect(fill = NA, colour = "grey40", linewidth = 0.6),
      axis.line = element_line(linewidth = 0.6, colour = "grey40"),
      axis.ticks = element_line(linewidth = 0.6, colour = "grey40"),
      axis.ticks.length = unit(2.5, "pt"),
      axis.text = element_text(size = base_size * 0.75, colour = "grey20"),
      axis.title = element_blank(),
      legend.position = "none",
      plot.background = element_rect(fill = NA, colour = NA),
      plot.margin = margin(10, 10, 10, 10)
    )
}

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}

merged_in  <- opt("merged", "data_local/merged/merged_ALL.csv")
alt_in     <- opt("merged_alt", NULL)
alt_insta  <- opt("alt_instaprism", NULL)
alt_sheet  <- opt("alt_sheet", NA_character_)
focal_in   <- opt("focal", "malignant")
focal_alt  <- opt("focal_alt", focal_in)
alt_cohort <- opt("alt_cohort", NULL)
out_prefix <- opt("out_prefix", "results/Fig3_scatter")
r2_thresh  <- as.numeric(opt("r2_threshold", 0.195))
lab_all    <- opt("label", "All cohorts")
lab_coh    <- opt("cohort_label", NULL)
lab_alt    <- opt("alt_label", NULL)
row_titles <- !identical(tolower(opt("row_titles", "yes")), "no")

if (!file.exists(merged_in)) stop("Merged file not found: ", merged_in)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Wide -> long, for either reference's merged file
# ------------------------------------------------------------
load_wide <- function(path, tag) {
  m <- as.data.frame(fread(path))

  long_names  <- c("Immunoreactive", "Differentiated", "Proliferative", "Mesenchymal")
  short_names <- c("IMR", "DIF", "PRO", "MES")
  prob_cols <- if (all(long_names %in% names(m))) {
    long_names
  } else if (all(short_names %in% names(m))) {
    short_names
  } else {
    stop(tag, ": missing subtype probability columns")
  }

  excluded <- unique(c("dataset", "sample", "sample_global", "subtype",
                       "consensusOV", "source", "margin", "platform",
                       long_names, short_names))
  excluded <- intersect(excluded, names(m))
  cell_cols <- setdiff(names(m), excluded)
  cell_cols <- cell_cols[vapply(m[cell_cols], is.numeric, logical(1))]
  if (!length(cell_cols)) stop(tag, ": no numeric cell-type columns")

  message("[LOAD] ", tag, ": ", nrow(m), " tumours, ", length(cell_cols),
          " cell types",
          if ("dataset" %in% names(m))
            paste0(", ", length(unique(m$dataset)), " cohort(s)") else "")

  keep_ds <- if ("dataset" %in% names(m)) m$dataset else rep(NA_character_, nrow(m))
  samp_col <- intersect(c("sample", "sample_global"), names(m))[1]
  keep_samp <- if (!is.na(samp_col)) as.character(m[[samp_col]])
               else as.character(seq_len(nrow(m)))

  m %>%
    mutate(.dataset = keep_ds, .sample = keep_samp) %>%
    select(-any_of(c("subtype", "margin"))) %>%
    pivot_longer(all_of(cell_cols), names_to = "cell_type",
                 values_to = "proportion") %>%
    pivot_longer(all_of(prob_cols), names_to = "subtype",
                 values_to = "probability") %>%
    filter(is.finite(probability), is.finite(proportion)) %>%
    apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
    filter(!is.na(subtype), !is.na(cell_type)) %>%
    mutate(subtype = factor(as.character(subtype),
                            levels = c("IMR", "DIF", "PRO", "MES")))
}

read_any_table <- function(path, sheet = NA_character_) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx", "xls"))
    return(as.data.frame(if (is.na(sheet) || sheet == "")
      readxl::read_excel(path) else readxl::read_excel(path, sheet = sheet)))
  if (ext == "csv") return(as.data.frame(fread(path)))
  if (ext %in% c("tsv", "txt")) return(as.data.frame(fread(path, sep = "\t")))
  stop("Unsupported file type: ", path)
}

# The expanded reference supplies PROPORTIONS only; the subtype
# probabilities are taken from merged_ALL.csv, the same calls used in rows
# 1 and 2. Rows 2 and 3 therefore differ in the reference alone.
load_alt_props <- function(insta_path, subtypes_long, sheet = NA_character_) {
  insta <- read_any_table(insta_path, sheet = sheet)
  empty <- names(insta)[grepl("^\\.\\.\\.[0-9]+$", names(insta)) | names(insta) == ""]
  for (cc in empty)
    if (all(is.na(insta[[cc]]) | insta[[cc]] == "")) insta[[cc]] <- NULL
  names(insta)[1] <- "id"

  ren <- c("Plasma cells" = "Plasma cell", "B cells" = "B cell",
           "Endothelial cells" = "Endothelial cell", "T cells" = "T cell",
           "Monocytes" = "Monocyte", "Fibroblasts" = "Fibroblast",
           "NK cells" = "NK cell", "Epithelial cells" = "Malignant cell",
           "DC" = "Dendritic cell", "Macrophages" = "Macrophage",
           "Mast cells" = "Mast cell", "Adipocytes" = "Adipocyte")
  for (o in names(ren))
    if (o %in% names(insta)) names(insta)[names(insta) == o] <- ren[[o]]

  ct <- setdiff(names(insta), "id")
  ct <- ct[vapply(insta[ct], is.numeric, logical(1))]
  message("[LOAD] expanded reference: ", nrow(insta), " tumours, ",
          length(ct), " cell types (", paste(ct, collapse = ", "), ")")

  ip <- insta %>% mutate(id = as.character(id)) %>%
    select(id, all_of(ct)) %>%
    pivot_longer(all_of(ct), names_to = "cell_type", values_to = "proportion") %>%
    mutate(proportion = as.numeric(proportion)) %>%
    distinct(id, cell_type, .keep_all = TRUE)

  # subtypes_long is long over BOTH cell type and subtype, so each
  # (sample, subtype) appears once per cell type - nine times over. Joining
  # that directly multiplied every tumour ninefold and inflated n from 571
  # to 5139. The fitted line barely moved, but n and every interval derived
  # from it were wrong. Collapse to one row per (sample, subtype) first.
  sl <- subtypes_long %>%
    mutate(id = str_remove(as.character(.sample), "^Sample_")) %>%
    distinct(id, subtype, .keep_all = TRUE) %>%
    select(id, subtype, probability)
  ip$id <- str_remove(ip$id, "^Sample_")

  n_match <- length(intersect(unique(ip$id), unique(sl$id)))
  message("[LOAD] ", n_match, " sample ids matched between the expanded ",
          "reference and merged_ALL (expanded file has ",
          length(unique(ip$id)), ")")
  if (n_match < 10)
    message("[LOAD] examples - expanded: ",
            paste(head(unique(ip$id), 3), collapse = ", "),
            " | merged: ", paste(head(unique(sl$id), 3), collapse = ", "))

  inner_join(ip, sl, by = "id", relationship = "many-to-many") %>%
    filter(is.finite(proportion), is.finite(probability)) %>%
    mutate(subtype = factor(as.character(subtype),
                            levels = c("IMR", "DIF", "PRO", "MES")),
           .dataset = "SCHILDKRAUT")
}

primary <- load_wide(merged_in, "primary reference")
focal   <- normalize_celltype(focal_in)

pick_focal <- function(d, ct, tag) {
  x <- d %>% filter(as.character(cell_type) == ct)
  if (!nrow(x))
    stop(tag, ": no rows for '", ct, "'. Available: ",
         paste(sort(unique(as.character(d$cell_type))), collapse = ", "))
  x
}

# ------------------------------------------------------------
# Assemble the rows
# ------------------------------------------------------------
row_specs <- list()

row_specs[[length(row_specs) + 1]] <- list(
  data = pick_focal(primary, focal, "primary"),
  label = lab_all,
  tag = "all")

if (!is.null(alt_cohort)) {
  sub <- primary %>% filter(.dataset == alt_cohort)
  if (!nrow(sub)) {
    message("[ROW] cohort '", alt_cohort, "' not found in the primary file; ",
            "available: ",
            paste(sort(unique(primary$.dataset)), collapse = ", "))
  } else {
    row_specs[[length(row_specs) + 1]] <- list(
      data = pick_focal(sub, focal, alt_cohort),
      label = if (is.null(lab_coh)) paste0(alt_cohort, ", primary reference")
              else lab_coh,
      tag = "cohort")
  }
}

alt <- NULL
if (!is.null(alt_insta) && file.exists(alt_insta)) {
  sub_src <- if (!is.null(alt_cohort))
    primary %>% filter(.dataset == alt_cohort) else primary
  alt <- load_alt_props(alt_insta, sub_src, alt_sheet)
} else if (!is.null(alt_in) && file.exists(alt_in)) {
  alt <- load_wide(alt_in, "independent reference")
}

if (!is.null(alt)) {
  focal_a <- normalize_celltype(focal_alt)
  if (!is.null(alt_cohort) && ".dataset" %in% names(alt) &&
      any(alt$.dataset == alt_cohort, na.rm = TRUE))
    alt <- alt %>% filter(.dataset == alt_cohort)
  row_specs[[length(row_specs) + 1]] <- list(
    data = pick_focal(alt, focal_a, "independent reference"),
    label = if (is.null(lab_alt))
              paste0(if (is.null(alt_cohort)) "" else paste0(alt_cohort, ", "),
                     "expanded reference")
            else lab_alt,
    tag = "alt")
} else if (!is.null(alt_in) || !is.null(alt_insta)) {
  message("[ROW] expanded reference not loaded; third row skipped")
}

message("[ROWS] ", length(row_specs), ": ",
        paste(vapply(row_specs, function(r) r$tag, character(1)), collapse = ", "))

# Every row should carry the same n per subtype. A row that does not is
# a join problem, not a data property - say so rather than plotting it.
for (r in row_specs) {
  ns <- r$data %>% count(subtype) %>% pull(n)
  if (length(unique(ns)) > 1)
    warning("[ROW ", r$tag, "] uneven n across subtypes: ",
            paste(ns, collapse = ", "))
  message("[ROW ", r$tag, "] n per subtype: ", paste(unique(ns), collapse = "/"))
}

# ------------------------------------------------------------
# Stats
# ------------------------------------------------------------
calc_lm_stats <- function(d) {
  d <- d[is.finite(d$proportion) & is.finite(d$probability), , drop = FALSE]
  out <- data.frame(n_points = nrow(d),
                    x_min = if (nrow(d)) min(d$proportion) else NA_real_,
                    x_max = if (nrow(d)) max(d$proportion) else NA_real_,
                    r2 = NA_real_, adj_r2 = NA_real_,
                    beta_slope = NA_real_, slope_p_value = NA_real_)
  if (nrow(d) < 3) return(out)
  if (sd(d$proportion) == 0 || sd(d$probability) == 0) return(out)
  fit <- tryCatch(lm(probability ~ proportion, data = d), error = function(e) NULL)
  if (is.null(fit)) return(out)
  sm <- summary(fit); co <- sm$coefficients
  if (!all(c("(Intercept)", "proportion") %in% rownames(co))) return(out)
  out$r2 <- unname(sm$r.squared)
  out$adj_r2 <- unname(sm$adj.r.squared)
  out$beta_slope <- unname(co["proportion", "Estimate"])
  out$slope_p_value <- unname(co["proportion", "Pr(>|t|)"])
  out
}

stats_df <- bind_rows(lapply(row_specs, function(r) {
  r$data %>% group_by(subtype) %>% group_modify(~ calc_lm_stats(.x)) %>%
    ungroup() %>% mutate(row = r$label, .before = 1)
}))

fwrite(stats_df, paste0(out_prefix, "_stats.csv"))

cat("\n=== ", toupper(focal), " vs SUBTYPE PROBABILITY ===\n", sep = "")
print(as.data.frame(stats_df %>%
        transmute(row, subtype, n = n_points, r2 = round(r2, 3),
                  x_range = sprintf("%.3f-%.3f", x_min, x_max))),
      row.names = FALSE)
cat("\n  Row 2 differs from row 1 by cohort only; row 3 differs from row 2\n")
cat("  by reference only. Agreement between rows 2 and 3 means the\n")
cat("  structure is not an artefact of one reference's cell-type\n")
cat("  definitions.\n\n")

# ------------------------------------------------------------
# Panel machinery, identical to the Figure 2 script
# ------------------------------------------------------------
round_up <- function(x, step) ceiling(x / step) * step

three_ticks <- function(xmax_raw) {
  if (!is.finite(xmax_raw) || xmax_raw <= 0) xmax <- 1
  else if (xmax_raw <= 0.1) xmax <- round_up(xmax_raw, 0.02)
  else xmax <- round_up(xmax_raw, 0.05)
  c(0, xmax / 2, xmax)
}

one_scatter <- function(d, ct, panel_title = NULL, title_size = 18,
                        pt_size = 2.0, lab_size = 5.2, base = 22) {
  x_breaks <- three_ticks(suppressWarnings(max(d$proportion, na.rm = TRUE)))
  xmax <- max(x_breaks)

  r2 <- NA_real_
  if (nrow(d) >= 3 && sd(d$proportion) > 0 && sd(d$probability) > 0)
    r2 <- summary(lm(probability ~ proportion, data = d))$r.squared

  is_pop   <- !is.na(r2) && r2 > r2_thresh
  outline  <- if (is_pop) "black" else "grey60"
  line_col <- if (is_pop) "black" else "grey60"
  alpha_pt <- if (is_pop) 0.9 else 0.35
  r2_label <- ifelse(is.na(r2), "R\u00B2 = NA", sprintf("R\u00B2 = %.3f", r2))

  fill_col <- celltype_colors[[as.character(ct)]]
  if (is.null(fill_col) || is.na(fill_col)) fill_col <- "grey60"

  ggplot(d, aes(x = proportion, y = probability)) +
    geom_point(fill = fill_col, shape = 21, color = outline,
               stroke = 0.35, alpha = alpha_pt, size = pt_size) +
    geom_smooth(method = "lm", se = FALSE, color = line_col,
                linetype = "dashed", linewidth = 0.9, alpha = alpha_pt) +
    geom_label(inherit.aes = FALSE, x = Inf, y = Inf, label = r2_label,
               hjust = 1.05, vjust = 1.15, size = lab_size,
               color = if (is_pop) "black" else "grey40",
               fill = "white", alpha = 0.85, label.size = 0,
               fontface = if (is_pop) "bold" else "plain") +
    coord_cartesian(xlim = c(0, xmax), ylim = c(0, 1), expand = FALSE) +
    scale_x_continuous(expand = c(0, 0), breaks = x_breaks,
                       labels = scales::label_number(accuracy = 0.01)) +
    theme_scatter_facets(base_size = base) +
    labs(title = if (is.null(panel_title)) as.character(ct) else panel_title,
         x = NULL, y = NULL) +
    theme(plot.title = element_text(face = "plain", size = title_size,
                                    hjust = 0.5, color = "black"))
}

make_row <- function(d, row_title, ct) {
  panels <- lapply(levels(d$subtype), function(st)
    one_scatter(d %>% filter(subtype == st), ct, panel_title = st))
  g <- wrap_plots(panels, nrow = 1)
  if (!row_titles) return(g)
  # plot_annotation attaches the title to a patchwork object, and nesting
  # those inside the outer wrap_plots below drops it. A text grob stacked
  # above the row survives, because it is part of the row rather than an
  # annotation on it.
  ttl <- wrap_elements(grid::textGrob(
    row_title, x = 0, hjust = 0,
    gp = grid::gpar(fontsize = 22, col = "grey20")))
  (ttl / g) + plot_layout(heights = c(0.10, 1))
}

rows <- lapply(row_specs, function(r)
  make_row(r$data, r$label, as.character(r$data$cell_type[1])))

g  <- if (length(rows) > 1) wrap_plots(rows, ncol = 1) else rows[[1]]
hh <- 3.0 * length(rows)

# The driver calls this once per panel and passes the letter in
# out_prefix, so the compartment does not belong in the filename.
base2 <- out_prefix

ggsave(paste0(base2, ".png"),  g, width = 10.5, height = hh,
       units = "in", dpi = 600)

message("[SAVE] ", base2, ".pdf / .tiff / .png")
message("[SAVE] ", out_prefix, "_stats.csv")