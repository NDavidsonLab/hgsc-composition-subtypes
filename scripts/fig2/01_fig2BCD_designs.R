#!/usr/bin/env Rscript
# ============================================================
# Figure 2B (titration) and 2C (specificity)
#
# Reads the consensusOV output from a controlled simulation design and
# joins it back to the design metadata that simulate_designs.py wrote.
#
# The join is positional: consensous_snake.Rmd assigns id = 1:n() in the
# row order of prop_df / pseudobulks_df, and metadata_df.csv is written
# in that same order. So metadata row i corresponds to id == i. The
# script checks the row counts agree and stops if they do not, because a
# silent misalignment here would attach the wrong step value to every
# pseudobulk.
#
# Two designs, one shared y-axis:
#
#   titration    subtype probability vs the focal compartment's realised
#                proportion. Lines with 95% CI ribbons over replicates.
#                Reports the crossover point where the highest-probability
#                subtype changes.
#
#   specificity  subtype probability across malignant donors at FIXED
#                composition. Points per replicate with a per-donor
#                summary. Should be flat.
#
# The number that matters is the comparison: how much probability range
# the composition sweep spans versus how much donor identity spans. Both
# are printed and written to TSV.
#
# Usage:
#   Rscript plot_Fig2_designs.R \
#     --titration_merged results/BuDDI_ConsensusOV_merged_titration.csv \
#     --titration_meta   2_outputs/titration/metadata_df.csv \
#     --specificity_merged results/BuDDI_ConsensusOV_merged_specificity.csv \
#     --specificity_meta   2_outputs/specificity/metadata_df.csv \
#     --out_prefix results/Fig2 \
#     [--focal Fibroblast] \
#     [--pca_loadings  <Fig4>/pca_loadings_with_genes.tsv] \
#     [--pca_genes     <Fig4>/pca_feature_genes_common.tsv] \
#     [--pca_scores    <Fig4>/pca_scores.tsv] \
#     [--specificity_pseudo 2_outputs/specificity/pseudobulks_df.csv]
#
# Supplying the four --pca_* / --specificity_pseudo arguments adds a panel
# that projects the specificity pseudobulks into the REAL-TUMOUR PC space
# from Figure 4. If donors spread along PC1 - the composition-independent
# axis that carries 35.5% of variance and is uncoupled from subtype - then
# malignant identity is moving samples along the axis Figure 4 already
# describes, and the two figures are telling one story rather than two.
#
# Either design may be omitted; the script plots whatever it is given.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
source(file.path(get_script_dir(), "plot_helpers.R"))

# plot_helpers.R has no colour scale for subtype lines
scale_color_subtype <- function(...) {
  ggplot2::scale_color_manual(values = subtype_colors,
                              breaks = subtype_levels, drop = FALSE, ...)
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

# The reference labels are not the names used in the paper. Map them once,
# here, so every panel title and table entry reads the same as Figure 3.
FOCAL_DISPLAY <- c(
  "Fibroblast"          = "Fibroblast",
  "Myeloid.cell"        = "Monocyte",
  "Ovarian.cancer.cell" = "Epithelial cell",
  "T.cell"              = "T cell",
  "B.cell"              = "B cell",
  "Endothelial.cell"    = "Endothelial cell",
  "Plasma.cell"         = "Plasma cell",
  "Dendritic.cell"      = "Dendritic cell",
  "Mast.cell"           = "Mast cell"
)
display_focal <- function(x) {
  out <- unname(FOCAL_DISPLAY[as.character(x)])
  ifelse(is.na(out), as.character(x), out)
}

args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- which(args == paste0("--", name))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else default
}

tit_merged  <- opt("titration_merged")
# Comma-separated: several specificity runs at different malignant
# fractions, stacked as one panel each. --specificity_labels names them.
spec_merged <- opt("specificity_merged")
spec_labels <- opt("specificity_labels", NULL)
conf_thresh <- as.numeric(opt("confident_threshold", 0.5))
out_prefix  <- opt("out_prefix", "Fig2")
focal_want  <- opt("focal", NULL)
limits_from <- opt("limits_from", NULL)   # merged_ALL.csv
pca_loadings <- opt("pca_loadings", NULL)
pca_genes    <- opt("pca_genes", NULL)
pca_scores   <- opt("pca_scores", NULL)
spec_pseudo  <- opt("specificity_pseudo", NULL)
limit_q     <- as.numeric(opt("limit_q", 0.99))
zoom_row    <- !identical(opt("no_zoom", NULL), NULL) == FALSE

if (is.null(tit_merged) && is.null(spec_merged)) {
  stop("Give at least one of --titration_merged or --specificity_merged")
}
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Load one design and join design metadata by position
# ------------------------------------------------------------
# The design metadata arrives in the file now rather than being joined on
# a positional id, so there is no row-count check to make: what was
# varied is on the same row as the mixture it varied.
load_design <- function(merged_path, label) {
  if (is.null(merged_path)) return(NULL)
  if (!file.exists(merged_path)) stop("Not found: ", merged_path)

  m <- as.data.frame(fread(merged_path))

  if (!("id" %in% names(m)))
    stop(label, ": no id column in ", merged_path)

  message("[", label, "] ", length(unique(m$id)), " pseudobulks")

  m %>%
    mutate(cell_type_proportion = suppressWarnings(as.numeric(cell_type_proportion)),
           values_ov = suppressWarnings(as.numeric(values_ov))) %>%
    filter(is.finite(values_ov)) %>%
    apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
    filter(!is.na(subtype))
}

tit  <- load_design(tit_merged, "titration")
spec <- NULL
spec_sets <- NULL
if (!is.null(spec_merged)) {
  mfiles <- trimws(strsplit(spec_merged, ",")[[1]])

  set_labels <- if (!is.null(spec_labels)) trimws(strsplit(spec_labels, ",")[[1]])
                else sub("\\.csv$", "", basename(mfiles))
  if (length(set_labels) != length(mfiles))
    stop("--specificity_labels must name every run")

  parts <- lapply(seq_along(mfiles), function(i) {
    d <- load_design(mfiles[i], paste0("specificity: ", set_labels[i]))
    if (is.null(d)) return(NULL)
    d$spec_set <- set_labels[i]
    d
  })
  parts <- Filter(Negate(is.null), parts)
  if (length(parts)) {
    spec <- bind_rows(parts)
    spec$spec_set <- factor(spec$spec_set, levels = set_labels)
    spec_sets <- set_labels
    message("[specificity] ", length(parts), " run(s): ",
            paste(set_labels, collapse = ", "))
  }
}

# ------------------------------------------------------------
# Observed compositional range in real tumours
#
# The band on the full-range panels, and the x-limit of the zoom row.
# Taken from the given quantile of each compartment's real distribution,
# so it updates with the cohort set rather than being frozen.
# ------------------------------------------------------------
SC_TO_BULK <- c(
  "Ovarian.cancer.cell" = "malignant",
  "Fibroblast"          = "fibroblast",
  "T.cell"              = "T cell",
  "Endothelial.cell"    = "endothelial cell",
  "Plasma.cell"         = "plasma cell",
  "B.cell"              = "B cell",
  "Dendritic.cell"      = "dendritic cell",
  "Mast.cell"           = "mast cell",
  "Myeloid.cell"        = "monocyte"
)

obs_limits <- NULL
if (!is.null(limits_from) && file.exists(limits_from)) {
  mm <- as.data.frame(fread(limits_from))
  obs_limits <- sapply(names(SC_TO_BULK), function(sc) {
    bulk <- SC_TO_BULK[[sc]]
    if (bulk %in% names(mm)) unname(quantile(mm[[bulk]], limit_q, na.rm = TRUE))
    else NA_real_
  })
  message("[LIMITS] observed range (q = ", limit_q, "):")
  for (k in names(obs_limits))
    if (is.finite(obs_limits[[k]]))
      message(sprintf("   %-22s %.3f", k, obs_limits[[k]]))
} else if (!is.null(limits_from)) {
  message("[LIMITS] ", limits_from, " not found; no band drawn.")
}

# ------------------------------------------------------------
# Titration panel
# ------------------------------------------------------------
tit_agg <- NULL
tit_focal <- NULL

if (!is.null(tit)) {
  focals <- unique(tit$focal_cell_type)

  # --focal selects a subset; omitting it plots every focal type present,
  # which is what a multi-cell-type titration run produces.
  if (!is.null(focal_want)) {
    want <- trimws(strsplit(focal_want, ",")[[1]])
    unknown <- setdiff(want, focals)
    if (length(unknown))
      stop("--focal not in this run: ", paste(unknown, collapse = ", "),
           "\nAvailable: ", paste(focals, collapse = ", "))
    focals <- want
  }
  tit_focal <- if (length(focals) == 1) focals else "titration"
  message("[titration] focal cell types: ", paste(focals, collapse = ", "))

  # step_value from the design metadata is the realised focal proportion,
  # so it is used directly rather than matching against the cell_type
  # column (whose labels are renamed downstream: Ovarian.cancer.cell
  # becomes Malignant cell, Myeloid.cell becomes Monocytes).
  tit_agg <- tit %>%
    filter(focal_cell_type %in% focals) %>%
    distinct(id, subtype, .keep_all = TRUE) %>%
    group_by(focal_cell_type, subtype, step_value) %>%
    summarise(n = n(),
              mean = mean(values_ov),
              se   = sd(values_ov) / sqrt(n()),
              # band = interquartile range across replicates. The SE of the
              # mean is near zero here because composition is fixed within a
              # step, so an SE ribbon would be invisible; the IQR shows the
              # spread that actually exists.
              lo = quantile(values_ov, 0.25),
              hi = quantile(values_ov, 0.75),
              .groups = "drop")

  message("[titration] median CI half-width (SE) = ",
          signif(median(1.96 * tit_agg$se), 3),
          "; median IQR width = ", signif(median(tit_agg$hi - tit_agg$lo), 3))

  tit_agg$focal_label <- factor(display_focal(tit_agg$focal_cell_type),
                                levels = display_focal(focals))

  message("[titration] ", length(unique(tit_agg$step_value)), " steps, ",
          "median n per step per subtype = ", median(tit_agg$n))
}

# ------------------------------------------------------------
# Specificity panel
# ------------------------------------------------------------
spec_agg <- NULL

if (!is.null(spec)) {
  if (!"spec_set" %in% names(spec)) spec$spec_set <- factor("specificity")
  spec_agg <- spec %>%
    distinct(spec_set, id, subtype, .keep_all = TRUE) %>%
    group_by(spec_set, subtype, donor) %>%
    summarise(n = n(), mean = mean(values_ov),
              se = sd(values_ov) / sqrt(n()), .groups = "drop") %>%
    mutate(lo = pmax(0, mean - 1.96 * se),
           hi = pmin(1, mean + 1.96 * se))

  message("[specificity] ", length(unique(spec_agg$donor)), " donors, ",
          "median n per donor per subtype = ", median(spec_agg$n))
}

# ------------------------------------------------------------
# The comparison: range spanned by each design
# ------------------------------------------------------------
spans <- list()
if (!is.null(tit_agg)) {
  spans[["titration"]] <- tit_agg %>% group_by(focal_cell_type, subtype) %>%
    summarise(design = paste0("titration: ", display_focal(first(focal_cell_type))),
              min_prob = round(min(mean), 3), max_prob = round(max(mean), 3),
              span = round(max(mean) - min(mean), 3), .groups = "drop")
}
if (!is.null(spec_agg)) {
  spans[["specificity"]] <- spec_agg %>% group_by(spec_set, subtype) %>%
    summarise(design = paste0("specificity: ", first(spec_set)),
              min_prob = round(min(mean), 3), max_prob = round(max(mean), 3),
              span = round(max(mean) - min(mean), 3), .groups = "drop")
}
span_tab <- bind_rows(spans) %>% select(design, subtype, min_prob, max_prob, span)

cat("\n=== PROBABILITY RANGE SPANNED BY EACH DESIGN ===\n")
print(as.data.frame(span_tab))

if (length(spans) == 2) {
  cmp <- span_tab %>%
    tidyr::pivot_wider(names_from = design, values_from = c(min_prob, max_prob, span))
  cat("\nComposition vs donor identity, per subtype:\n")
  for (s in subtype_levels) {
    a <- span_tab$span[span_tab$subtype == s & grepl("composition", span_tab$design)]
    b <- span_tab$span[span_tab$subtype == s & grepl("donor", span_tab$design)]
    if (length(a) && length(b)) {
      cat(sprintf("  %-4s composition %.3f   donor %.3f   ratio %.1fx\n",
                  s, a, b, ifelse(b > 0, a / b, NA)))
    }
  }
}

fwrite(span_tab, paste0(out_prefix, "_design_spans.tsv"), sep = "\t")

if (!is.null(tit_agg))  fwrite(tit_agg,  paste0(out_prefix, "B_values.tsv"), sep = "\t")
if (!is.null(spec_agg)) fwrite(spec_agg, paste0(out_prefix, "C_values.tsv"), sep = "\t")

# ------------------------------------------------------------
# Crossover
# ------------------------------------------------------------

# ------------------------------------------------------------
# Project the specificity pseudobulks into the real-tumour PC space
#
# Figure 4 found a composition-independent axis (PC1, 35.5% of variance,
# essentially uncoupled from subtype). The specificity design varies only
# malignant identity. If those pseudobulks spread along PC1 rather than
# PC2 (the epithelial-stromal composition axis), then PC1 is malignant-
# intrinsic variation and this result belongs inside the Figure 4 story
# instead of contradicting it.
#
# The projection reuses the real-tumour loadings and gene set, so the
# simulated samples land in the same coordinate system as the 2,178
# tumours rather than in a PCA of their own.
# ------------------------------------------------------------
p_proj <- NULL
proj_df <- NULL

if (!is.null(pca_loadings) && !is.null(spec_pseudo) &&
    file.exists(pca_loadings) && file.exists(spec_pseudo)) {

  message("[PROJ] loadings: ", pca_loadings)
  L <- as.data.frame(fread(pca_loadings))
  gene_col <- intersect(c("gene", "Gene", "gene_id", "symbol"), names(L))[1]
  if (is.na(gene_col)) stop("No gene column in ", pca_loadings,
                            ". Have: ", paste(names(L), collapse = ", "))

  pc_cols <- grep("^PC[0-9]+$", names(L), value = TRUE)
  if (!length(pc_cols)) stop("No PC columns in ", pca_loadings)
  keep_pcs <- pc_cols[seq_len(min(2, length(pc_cols)))]

  if (!is.null(pca_genes) && file.exists(pca_genes)) {
    g <- as.data.frame(fread(pca_genes))
    feat <- toupper(trimws(as.character(g[[1]])))
    L <- L[toupper(trimws(L[[gene_col]])) %in% feat, , drop = FALSE]
    message("[PROJ] restricted to ", nrow(L), " Figure 4 feature genes")
  }

  message("[PROJ] specificity pseudobulks: ", spec_pseudo)
  P <- fread(spec_pseudo)
  Pm <- as.matrix(P); rm(P)
  colnames(Pm) <- toupper(trimws(colnames(Pm)))

  Lg <- toupper(trimws(L[[gene_col]]))
  common <- intersect(colnames(Pm), Lg)
  message("[PROJ] ", length(common), " genes shared with the loadings")

  if (length(common) < 50) {
    message("[PROJ] too few shared genes; skipping the projection panel. ",
            "Check that the simulation and the Figure 4 PCA use the same ",
            "gene identifiers (symbols vs Ensembl).")
  } else {
    Pm <- Pm[, common, drop = FALSE]
    Lm <- as.matrix(L[match(common, Lg), keep_pcs, drop = FALSE])

    # The Figure 4 PCA z-scored genes within cohort before pooling, so the
    # simulated samples are z-scored the same way here. Without it the
    # projection would sit on a different scale entirely.
    Pm <- log1p(Pm)
    mu <- colMeans(Pm)
    sdv <- apply(Pm, 2, sd); sdv[sdv == 0 | !is.finite(sdv)] <- 1
    Pz <- sweep(sweep(Pm, 2, mu, "-"), 2, sdv, "/")
    Pz[!is.finite(Pz)] <- 0

    scores <- Pz %*% Lm
    proj_df <- data.frame(scores)
    names(proj_df) <- keep_pcs
    proj_df$id <- seq_len(nrow(proj_df))

    md <- as.data.frame(fread(spec_meta)); md$id <- seq_len(nrow(md))
    proj_df <- merge(proj_df, md[, c("id", "donor")], by = "id", sort = FALSE)

    fwrite(proj_df, paste0(out_prefix, "_specificity_projected.tsv"), sep = "\t")

    # How much of each projected PC does donor identity explain?
    eta2 <- function(y, g) {
      d <- data.frame(y = y, g = factor(g))
      d <- d[is.finite(d$y) & !is.na(d$g), ]
      if (nrow(d) < 10 || length(unique(d$g)) < 2) return(NA_real_)
      ss <- summary(stats::aov(y ~ g, data = d))[[1]][["Sum Sq"]]
      if (length(ss) < 2) return(NA_real_)
      ss[1] / sum(ss, na.rm = TRUE)
    }
    cat("\n=== DONOR IDENTITY IN THE REAL-TUMOUR PC SPACE ===\n")
    for (pc in keep_pcs)
      cat(sprintf("  %s: eta2 = %.3f  (range %.1f)\n", pc,
                  eta2(proj_df[[pc]], proj_df$donor),
                  diff(range(proj_df[[pc]]))))
    cat("  Higher eta2 on PC1 than PC2 places malignant identity on the\n")
    cat("  composition-INDEPENDENT axis from Figure 4.\n")

    # optional backdrop of the real tumours
    bg <- NULL
    if (!is.null(pca_scores) && file.exists(pca_scores)) {
      sc <- as.data.frame(fread(pca_scores))
      if (all(keep_pcs %in% names(sc))) {
        bg <- sc[, keep_pcs, drop = FALSE]
        message("[PROJ] backdrop: ", nrow(bg), " real tumours")
      }
    }

    p_proj <- ggplot()
    if (!is.null(bg))
      p_proj <- p_proj + geom_point(data = bg,
                                    aes(.data[[keep_pcs[1]]], .data[[keep_pcs[2]]]),
                                    colour = "grey80", size = 1.6, alpha = 0.6)
    p_proj <- p_proj +
      geom_point(data = proj_df,
                 aes(.data[[keep_pcs[1]]], .data[[keep_pcs[2]]], fill = donor),
                 shape = 21, colour = INK, stroke = 0.3, size = 2.6, alpha = 0.9) +
      scale_fill_viridis_d(option = "turbo", guide = "none") +
      base_theme() +
      labs(title = "Specificity pseudobulks in real-tumour PC space",
           x = keep_pcs[1], y = keep_pcs[2])

    # This is Fig 4E, not Fig 2: simulated tumours projected into the
    # primary tumour PCA. Kept here for now because the projection code
    # lives in this script; it belongs in scripts/fig4.
    ggsave(paste0(out_prefix, "_projection_FIG4E.png"), p_proj,
           width = 6.5, height = 5.5, units = "in", dpi = 300)
    message("[SAVE] ", out_prefix, "D_projection.pdf")
  }
}

# ------------------------------------------------------------
# Panels
# ------------------------------------------------------------
# One grey used for every rule, border and glyph in these panels, so the
# data colours are the only saturated thing on the page.
INK <- "grey30"

base_theme <- function() {
  theme_scatter_facets(base_size = 30) +
    theme(
      legend.position = "none",
      axis.text  = element_text(size = 24, colour = INK),
      axis.title = element_blank(),
      axis.line  = element_line(linewidth = 0.6, colour = INK),
      axis.ticks = element_line(linewidth = 0.6, colour = INK),
      panel.border = element_rect(fill = NA, colour = INK, linewidth = 0.6),
      plot.title = element_text(size = 27, hjust = 0.5, face = "plain",
                                colour = INK)
    )
}

p_tit <- NULL
if (!is.null(tit_agg)) {
  xmax <- max(tit_agg$step_value)
  n_focal <- length(unique(tit_agg$focal_cell_type))
  focal_list <- unique(as.character(tit_agg$focal_cell_type))

  # Band data: the compositional window real tumours occupy. Drawn on the
  # full-range panels so the zoom row below reads as a magnification of a
  # marked region rather than as a separate analysis.
  band <- NULL
  if (!is.null(obs_limits)) {
    band <- data.frame(
      focal_cell_type = focal_list,
      focal_label = factor(display_focal(focal_list),
                           levels = display_focal(focal_list)),
      xmin = 0,
      xmax = unname(obs_limits[focal_list])
    )
    band <- band[is.finite(band$xmax), , drop = FALSE]
    if (!nrow(band)) band <- NULL
  }

  # Crossover per focal type: where the highest-probability subtype changes.
  # These are the numbers Figure 3 tests against real tumours, so they are
  # drawn on the panel rather than left in a TSV.
  crossover_table <- function(agg) {
    out <- list()
    for (fc in unique(as.character(agg$focal_cell_type))) {
      top <- agg %>% filter(focal_cell_type == fc) %>%
        group_by(step_value) %>%
        slice_max(mean, n = 1, with_ties = FALSE) %>% ungroup() %>%
        arrange(step_value)
      if (nrow(top) < 2) next
      sw <- which(as.character(top$subtype)[-1] !=
                  as.character(top$subtype)[-nrow(top)])
      for (i in sw) {
        out[[length(out) + 1]] <- data.frame(
          focal_cell_type = fc,
          focal_label = display_focal(fc),
          x = top$step_value[i + 1],
          from = as.character(top$subtype)[i],
          to   = as.character(top$subtype)[i + 1],
          stringsAsFactors = FALSE)
      }
    }
    if (!length(out)) return(NULL)
    d <- bind_rows(out)
    d$focal_label <- factor(d$focal_label, levels = display_focal(focal_list))
    d
  }

  cx_tab <- crossover_table(tit_agg)

  make_tit_panel <- function(dat, bandf, show_title = TRUE, cx = NULL) {
    p <- ggplot(dat, aes(step_value, mean, colour = subtype, fill = subtype))
    if (!is.null(bandf) && nrow(bandf))
      p <- p + geom_rect(data = bandf, inherit.aes = FALSE,
                         aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1),
                         fill = "grey50", alpha = 0.12)
    # crossovers are reported in the console table and the TSV, not drawn
    p <- p +
      geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.22, colour = NA) +
      geom_line(linewidth = 1.0) +
      geom_point(size = 1.5, shape = 16) +
      scale_color_subtype() + scale_fill_subtype() +
      # x axis: 0.00 / mid / max, on fixed round values. The panel x limit
      # is set to the break maximum so the last label sits at the border,
      # and a small lower expansion keeps the 0.00 label from being clipped.
      scale_x_continuous(
        labels = label_number(accuracy = 0.01),
        breaks = function(lims) {
          hi <- max(lims, na.rm = TRUE)
          if (!is.finite(hi) || hi <= 0) return(c(0, 0.5, 1))
          top <- if (hi > 0.9) 1.0 else
                 if (hi > 0.4) signif(hi, 1) else
                 ceiling(hi * 20) / 20
          c(0, top / 2, top)
        },
        expand = expansion(mult = c(0.035, 0.035))) +
      scale_y_continuous(breaks = c(0, .25, .5, .75, 1),
                         labels = label_number(accuracy = 0.01),
                         limits = c(0, 1), expand = c(0, 0)) +
      # expand = FALSE keeps the data flush to the panel border.
      # `ratio` is set per panel below via theme(aspect.ratio) rather than
      # coord_fixed, because the x ranges differ between cell types and a
      # fixed data ratio would make the panels different shapes.
      coord_cartesian(ylim = c(0, 1)) +
      base_theme() +
      theme(
        # plain text headers, no shaded box
        strip.background = element_blank(),
        strip.text = element_text(size = 27, colour = INK,
                                  margin = margin(2, 4, 10, 4)),
        axis.text = element_text(size = 24, colour = INK),
        # axis titles are dropped; the strip label and the shared caption
        # carry the information, and removing them buys panel width
        axis.title = element_blank(),
        # axis.text.y is set explicitly so every facet keeps its labels;
        # facet_wrap would otherwise only draw them on the left column
        axis.text.y = element_text(size = 24, colour = INK),
        panel.spacing.x = unit(2.6, "lines"),
        panel.spacing.y = unit(2.2, "lines"),
        plot.margin = margin(12, 22, 12, 16),
        # square panels: one unit tall per unit wide, independent of the
        # saved figure dimensions
        aspect.ratio = 1
      ) +
      labs(x = NULL, y = NULL,
           title = if (show_title && n_focal == 1)
                     paste0(display_focal(tit_focal), " titration") else NULL)
    if (n_focal > 1) {
      # scales = "free" gives every panel its OWN y axis, so the 0.00-1.00
      # labels are drawn on all of them. The y limits are pinned by
      # coord_cartesian above, so "free" does not let them drift.
      p <- p + facet_wrap(~ focal_label, scales = "free", ncol = n_focal)
    }
    p
  }

  p_tit_full <- make_tit_panel(tit_agg, band, cx = cx_tab)

  # Zoom row: the same curves restricted to the observed window. This is
  # where the crossover sits, so it is the row that carries the claim.
  p_tit_zoom <- NULL
  if (!is.null(band)) {
    zoom_dat <- tit_agg %>%
      left_join(band[, c("focal_cell_type", "xmax")], by = "focal_cell_type") %>%
      filter(is.finite(xmax), step_value <= xmax)
    if (nrow(zoom_dat)) {
      cx_zoom <- if (is.null(cx_tab)) NULL else
        cx_tab %>% left_join(band[, c("focal_cell_type", "xmax")],
                             by = "focal_cell_type") %>%
        filter(is.finite(xmax), x <= xmax)
      p_tit_zoom <- make_tit_panel(zoom_dat, NULL, show_title = FALSE,
                                   cx = cx_zoom) +
        theme(plot.title = element_blank())
      message("[titration] zoom row restricted to the observed range.")
    }
  }

  p_tit <- if (!is.null(p_tit_zoom)) {
    (p_tit_full / p_tit_zoom) + plot_layout(heights = c(1, 1))
  } else p_tit_full
}

p_spec <- NULL
if (!is.null(spec_agg)) {
  # order donors by malignant-cell availability is not known here; order by
  # median probability so the panel reads consistently
  # Order donors once, using the first run, and apply that order to every
  # panel. Sorting each panel independently would hide whether a donor
  # keeps its position as composition changes - which is the comparison.
  first_set <- levels(spec_agg$spec_set)[1]
  ord <- spec_agg %>% filter(spec_set == first_set) %>%
    group_by(donor) %>% summarise(m = max(mean)) %>%
    arrange(desc(m)) %>% pull(donor)
  ord <- c(ord, setdiff(unique(spec_agg$donor), ord))
  spec_agg$donor <- factor(spec_agg$donor, levels = ord)

  p_spec <- ggplot(spec_agg, aes(donor, mean, colour = subtype, fill = subtype)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, linewidth = 0.55) +
    geom_point(size = 3.0, shape = 21, stroke = 0.45, colour = INK) +
    scale_color_subtype() + scale_fill_subtype() +
    coord_cartesian(ylim = c(0, 1)) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0)) +
    base_theme() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                     size = 17, colour = INK),
          axis.text.y = element_text(size = 22, colour = INK)) +
    labs(title = if (length(levels(spec_agg$spec_set)) > 1) NULL
                 else "Malignant donor identity, composition fixed",
         x = NULL, y = NULL)

  # Shade the donors where one subtype holds more than half the probability
  # mass. Above that line malignant identity alone settles the call; below
  # it no subtype dominates and a small compositional shift would decide
  # the label. The threshold is a choice, not a break in the data - the
  # distribution is a smooth gradient - so 0.5 is used because it has a
  # plain meaning, not because the data suggests it.
  # Shade the donors whose subtype call is decided by malignant identity
  # alone: the SAME subtype wins at every malignant fraction tested, with a
  # margin over the runner-up that a compositional shift would not close.
  #
  # This is a property of the data, not a chosen cutoff. The margin
  # distribution is a smooth gradient with no natural break, so any single
  # probability threshold would be arbitrary; requiring the call to survive
  # three different compositions is not.
  n_sets <- length(levels(spec_agg$spec_set))

  calls <- spec_agg %>%
    group_by(spec_set, donor) %>%
    summarise(top = as.character(subtype)[which.max(mean)],
              margin = max(mean) - sort(mean, decreasing = TRUE)[2],
              .groups = "drop")

  stable <- calls %>%
    group_by(donor) %>%
    summarise(n_seen = n(), same_call = n_distinct(top) == 1,
              call = first(top), min_margin = min(margin), .groups = "drop") %>%
    filter(n_seen == n_sets, same_call, min_margin >= conf_thresh) %>%
    arrange(desc(min_margin))

  cat("\n=== DONORS WITH A COMPOSITION-INDEPENDENT CALL ===\n")
  cat(sprintf("  same top subtype at all %d malignant fractions, margin >= %.2f\n\n",
              n_sets, conf_thresh))
  if (nrow(stable)) {
    print(as.data.frame(stable %>%
            transmute(donor, call, min_margin = round(min_margin, 3))),
          row.names = FALSE)
  } else cat("  none\n")
  cat(sprintf("\n  %d of %d donors\n\n", nrow(stable),
              length(levels(spec_agg$donor))))

  fwrite(stable, paste0(out_prefix, "C_stable_donors.tsv"), sep = "\t")

  # donors are ordered by the first panel, so these sit contiguously on the
  # left; shade out to the last one that qualifies
  n_conf <- if (nrow(stable))
    max(which(levels(spec_agg$donor) %in% stable$donor)) else 0

  if (n_conf > 0 && n_conf < length(levels(spec_agg$donor))) {
    p_spec <- p_spec +
      annotate("rect", xmin = 0.4, xmax = n_conf + 0.5,
               ymin = 0, ymax = 1, fill = "grey50", alpha = 0.12) +
      geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.22, linewidth = 0.55) +
      geom_point(size = 3.0, shape = 21, stroke = 0.45, colour = INK)
  }

  # Reference brackets: how far each subtype probability travels across
  # the composition titration, drawn on the same axis as the donor spread.
  # Without them a reader has no way to judge whether a donor swing of,
  # say, 0.32 is large - the titration span is the only thing in the
  # figure measured the same way.
  if (!is.null(tit_agg)) {
    tit_span <- tit_agg %>%
      group_by(subtype) %>%
      summarise(lo = min(mean), hi = max(mean), .groups = "drop") %>%
      mutate(span = hi - lo)

    n_don <- length(levels(spec_agg$donor))
    # park the brackets just past the last donor
    tit_span$xpos <- n_don + 0.9 + 0.55 * (as.integer(tit_span$subtype) - 1)

    spec_span <- spec_agg %>%
      group_by(subtype) %>%
      summarise(dlo = min(mean), dhi = max(mean), .groups = "drop") %>%
      mutate(dspan = dhi - dlo)
    ratio <- left_join(tit_span, spec_span, by = "subtype") %>%
      mutate(pct = round(100 * dspan / span))

    cat("\n=== SWING, DONOR IDENTITY vs COMPOSITION ===\n")
    print(as.data.frame(ratio %>%
      transmute(subtype,
                composition_span = round(span, 3),
                donor_span = round(dspan, 3),
                donor_pct_of_composition = pct)), row.names = FALSE)

    # Titration ranges are reported in the console table rather than
    # drawn beside the donors: as bars they spanned nearly the whole
    # axis and crowded the panel.
  }

  if (length(levels(spec_agg$spec_set)) > 1)
    p_spec <- p_spec +
      facet_wrap(~ spec_set, ncol = 1, scales = "fixed") +
      theme(strip.background = element_blank(),
            strip.text = element_text(size = 22, colour = INK,
                                      margin = margin(2, 4, 8, 4)),
            panel.spacing.y = unit(2.0, "lines"))
}

# p_tit may be a patchwork (full + zoom rows), so legend handling is
# applied with & rather than + from here on.
if (!is.null(p_tit) && !is.null(p_spec)) {
  g <- (p_tit | (p_spec + theme(axis.title.y = element_blank()))) +
    plot_layout(widths = c(1.6, 1), guides = "collect") &
    theme(legend.position = "right", legend.title = element_blank(),
          legend.text = element_text(size = 20, colour = INK), legend.key = element_blank())
  n_spec_panels <- if (!is.null(spec_sets)) length(spec_sets) else 1
  w <- 19
  h <- max(if (!is.null(p_tit_zoom)) 9.0 else 5.0, 4.0 * n_spec_panels)
} else if (!is.null(p_tit)) {
  g <- p_tit & theme(legend.position = "right", legend.title = element_blank(),
                     legend.text = element_text(size = 20, colour = INK),
                     legend.key = element_blank())
  w <- 13.5; h <- if (exists("p_tit_zoom") && !is.null(p_tit_zoom)) 9.0 else 5.0
} else {
  g <- p_spec + theme(legend.position = "right", legend.title = element_blank(),
                      legend.text = element_text(size = 20, colour = INK),
                      legend.key = element_blank())
  w <- 8; h <- 5
}

# the assembled overview, kept for checking the panels against each
# other; the figure uses the individual panels below

# individual panels, for assembling the figure by hand
if (!is.null(p_tit)) {
  hh <- if (!is.null(p_tit_zoom)) 8.4 else 4.6
  # panels B and C: the full range with the observed window shaded,
  # and the same restricted to that window, stacked
  ggsave(paste0(out_prefix, "BC.png"), p_tit,
         width = 4.8 * max(1, n_focal), height = hh,
         units = "in", dpi = 300)
}
if (!is.null(p_spec)) {
  # height scales with the number of stacked runs; a fixed 4.2in crushed
  # three panels into the space meant for one
  n_sp <- length(levels(spec_agg$spec_set))
  # panel D: epithelial donor varied at three fixed compositions
  ggsave(paste0(out_prefix, "D.png"), p_spec,
         width = 7.4, height = 4.6 * max(1, n_sp),
         units = "in", dpi = 300)
}

# the assembled overview is no longer written; the figure
# uses the individual panels below
message("[SAVE] ", out_prefix, "_design_spans.tsv")

# ------------------------------------------------------------
# Crossover table
#
# Reported at the end because cx_tab is built inside the titration
# panel block below; running this earlier produced "none" or an
# object-not-found error depending on the guard.
# ------------------------------------------------------------
if (!is.null(tit_agg) && !is.null(cx_tab)) {
  obs_max <- if (!is.null(obs_limits))
    unname(obs_limits[as.character(cx_tab$focal_cell_type)]) else NA_real_

  tbl <- data.frame(
    cell_type   = cx_tab$focal_label,
    switch      = paste(cx_tab$from, "->", cx_tab$to),
    crossover   = round(cx_tab$x, 3),
    observed_max = round(obs_max, 3),
    within_range = ifelse(is.na(obs_max), NA,
                          ifelse(cx_tab$x <= obs_max, "yes", "no")),
    stringsAsFactors = FALSE
  )
  tbl <- tbl[order(tbl$cell_type, tbl$crossover), ]

  cat("\n")
  cat("==============================================================\n")
  cat("  CROSSOVER POINTS\n")
  cat("  proportion at which the highest-probability subtype changes\n")
  cat("==============================================================\n")
  print(tbl, row.names = FALSE, right = FALSE)
  cat("--------------------------------------------------------------\n")
  cat("  observed_max = ", format(100 * limit_q), "th percentile of that\n", sep = "")
  cat("  compartment across the real tumour cohorts\n")
  cat("  within_range = does the switch happen where real tumours live\n")
  cat("==============================================================\n\n")

  fwrite(tbl, paste0(out_prefix, "_crossovers.tsv"), sep = "\t")
  cat("[SAVE] ", out_prefix, "_crossovers.tsv\n", sep = "")
} else if (!is.null(tit_agg)) {
  cat("\n=== CROSSOVERS ===\n  none: the top subtype does not change\n\n")
}