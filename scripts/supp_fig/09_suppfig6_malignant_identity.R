#!/usr/bin/env Rscript
# ============================================================
# 09  Supplementary Figure 6: varying the malignant compartment at fixed
#     composition, across every donor and every patient-site
#
# Composition is not the only thing that moves the subtype call. Figure
# 2D and 2E show a selection; this shows the full set for both
# manipulations, and the sampling control that rules out pool depth.
#
# The two designs are the same manipulation at different scales. The
# specificity design swaps which patient's epithelial cells fill the
# malignant compartment, so genetic background differs too. The site
# design swaps which anatomical site within one patient supplies them,
# where the clone is largely shared, so any shift is spatial rather than
# genetic.
#
# Panels (ordered as the Results cite them: donor first, then site):
#   A  every donor with pools equalized and with pools left at natural
#      depth. Fig. 2D uses the equalized run, in which every donor
#      contributes the same number of cells; if the donor ordering holds
#      when depths differ, pool depth is not driving it. The comparison of
#      runs is the control, since the equalized design makes a regression
#      on depth impossible within one run. The rank agreement between the
#      two runs (Spearman rho per subtype) is written to
#      SuppFig6A_rank_agreement.tsv and reported in the Results text.
#   B  every patient with two or more sampled sites, shaded where the call
#      is the same at every site. Fig. 2E shows a balanced selection of
#      concordant and discordant patients, so the true rate is here.
#   C  call margin per donor in each run, and per patient-site, the same
#      quantity Fig. S3 reports for the Figure 1 builds
#
# Nov 2026: panels A and B swapped to follow the order of the text, and
# every output renamed to match (site files are now SuppFig6B_*, donor
# files SuppFig6A_*).
#
# Inputs:
#   results/simulation/subtypes_site.csv
#   results/simulation/subtypes_specificity_q50.csv    pools equalized
#   results/simulation/subtypes_specificity_noeq.csv   natural depth
#
# Outputs (results/supp_fig):
#   SuppFig6A.png  SuppFig6B.png  SuppFig6C.png
#   SuppFig6A_pool_depth.tsv  SuppFig6A_stable_donors.tsv
#   SuppFig6A_rank_agreement.tsv
#   SuppFig6B_site_calls.tsv  SuppFig6B_site_summary.tsv
#   SuppFig6C_margins.tsv
#
# Usage (from the repo root):
#   Rscript scripts/supp_fig/09_suppfig6_malignant_identity.R \
#     [--site site] \
#     [--spec "specificity_q50,specificity_noeq"] \
#     [--spec_labels "Pools equalized,Pools at natural depth"] \
#     [--min_sites 2] [--out_dir results/supp_fig]
#
# Designs are named, read from results/simulation/subtypes_<design>.csv.
# Either half may be passed as none. The donor order is taken from the
# first specificity run and reused for the rest, so a donor keeps its
# position between rows. Seed 302 fixes the jitter in panel C.
# ============================================================

suppressPackageStartupMessages({
  library(tidyr)
  library(grid)
})
.here <- local({
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit)) dirname(normalizePath(sub("^--file=", "", hit[1]))) else getwd()
})
source(file.path(.here, "00_helpers.R"))

site_design <- opt("site", "site")
spec_arg    <- opt("spec", "specificity_q50,specificity_noeq")
spec_lab_in <- opt("spec_labels", "Pools equalized,Pools at natural depth")
min_sites   <- as.integer(opt("min_sites", 2))
out_dir     <- opt("out_dir", PATHS$out_dir)

SHADE_FILL  <- "grey50"
SHADE_ALPHA <- 0.14
short <- function(x) sub("^SPECTRUM-OV-", "OV-", x)

scale_colour_subtype <- function(...)
  ggplot2::scale_colour_manual(values = subtype_colors,
                               breaks = subtype_levels, drop = FALSE, ...)

base_theme <- function(base = 26) {
  theme_classic(base_size = base) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text  = element_text(size = base, colour = INK,
                                 margin = margin(2, 4, 10, 4)),
      axis.title  = element_blank(),
      axis.text   = element_text(size = base, colour = INK),
      axis.line   = element_line(linewidth = 1, colour = "black"),
      axis.ticks  = element_line(linewidth = 1, colour = "black"),
      axis.ticks.length = unit(3, "pt"),
      panel.border = element_rect(fill = NA, colour = "black", linewidth = 1),
      panel.spacing = unit(2.0, "lines"),
      plot.title  = element_blank(),
      plot.margin = margin(14, 26, 14, 22)
    )
}

load_design <- function(design, label, need) {
  load_subtypes(subtypes_path(design), label, need = need) %>%
    distinct(id, subtype, .keep_all = TRUE)
}

margin_rows <- list()

# ------------------------------------------------------------
# A: donor identity at fixed composition, two pool depths
# ------------------------------------------------------------
if (!identical(tolower(spec_arg), "none")) {
  s_designs <- trimws(strsplit(spec_arg, ",")[[1]])
  s_labels  <- trimws(strsplit(spec_lab_in, ",")[[1]])
  if (length(s_labels) != length(s_designs))
    stop("--spec_labels must name every run in --spec")

  spec <- bind_rows(lapply(seq_along(s_designs), function(i)
    load_design(s_designs[i], s_labels[i],
                need = c("id", "cell_type", "subtype", "values_ov", "donor")) %>%
      mutate(run = s_labels[i])))
  spec$run <- factor(spec$run, levels = s_labels)
  has_pool <- "n_donor_cells" %in% names(spec)

  spec_agg <- spec %>%
    group_by(run, subtype, donor) %>%
    summarise(n = n(), mean = mean(values_ov),
              se = sd(values_ov) / sqrt(n()),
              pool = if (has_pool) first(n_donor_cells) else NA_real_,
              .groups = "drop") %>%
    mutate(lo = pmax(0, mean - 1.96 * se), hi = pmin(1, mean + 1.96 * se))

  # one donor order, from the first run, applied to all of them
  first_run <- levels(spec_agg$run)[1]
  ord <- spec_agg %>% filter(run == first_run) %>%
    group_by(donor) %>% summarise(m = max(mean), .groups = "drop") %>%
    arrange(desc(m)) %>% pull(donor)
  ord <- c(ord, setdiff(unique(spec_agg$donor), ord))

  by_run <- split(as.character(spec_agg$donor), spec_agg$run)
  shared_donors <- Reduce(intersect, by_run)
  message("[SPEC] ", length(ord), " donors across ", nlevels(spec_agg$run),
          " run(s); ", length(shared_donors), " present in all of them")
  for (rn in names(by_run)) {
    only <- setdiff(unique(by_run[[rn]]), shared_donors)
    if (length(only))
      message("[SPEC] only in ", rn, ": ", paste(short(only), collapse = ", "))
  }

  calls <- spec_agg %>% group_by(run, donor) %>%
    summarise(top = as.character(subtype)[which.max(mean)],
              margin = max(mean) - sort(mean, decreasing = TRUE)[2],
              .groups = "drop")
  stable <- calls %>% group_by(donor) %>%
    summarise(n_seen = n(), same = n_distinct(top) == 1,
              call = first(top), min_margin = min(margin), .groups = "drop") %>%
    filter(n_seen == nlevels(spec_agg$run), same)

  cat("\n=== DONOR CALL ACROSS RUNS ===\n")
  cat(sprintf("  %d of %d donors keep the same call in every run\n\n",
              nrow(stable), length(ord)))
  print(as.data.frame(calls %>% count(run, top, name = "n")), row.names = FALSE)

  # rank agreement: if the donor ordering survives a change in pool
  # depth, depth is not what produces the spread in Fig. 2D
  rr <- NULL
  if (nlevels(spec_agg$run) == 2) {
    r1 <- levels(spec_agg$run)[1]; r2 <- levels(spec_agg$run)[2]
    rk <- spec_agg %>% group_by(run, subtype) %>%
      mutate(rank = rank(-mean)) %>% ungroup() %>%
      select(run, subtype, donor, rank) %>%
      pivot_wider(names_from = run, values_from = rank)
    rr <- rk %>% group_by(subtype) %>%
      summarise(n_paired = sum(complete.cases(.data[[r1]], .data[[r2]])),
                rho = suppressWarnings(cor(.data[[r1]], .data[[r2]],
                                           method = "spearman",
                                           use = "complete.obs")),
                .groups = "drop")
    cat("\n=== DONOR RANK AGREEMENT BETWEEN RUNS ===\n")
    print(as.data.frame(rr %>% transmute(subtype, n_paired, rho = round(rho, 3))),
          row.names = FALSE)
    save_tsv(rr, "SuppFig6A_rank_agreement", out_dir)
  }
  save_tsv(spec_agg, "SuppFig6A_pool_depth",    out_dir)
  save_tsv(stable,   "SuppFig6A_stable_donors", out_dir)

  spec_agg$donor <- factor(short(spec_agg$donor), levels = short(ord))

  pA <- ggplot(spec_agg, aes(donor, mean, colour = subtype, fill = subtype)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.28, linewidth = 0.8) +
    geom_point(size = 5.5, shape = 21, stroke = 0.7, colour = INK) +
    scale_colour_subtype() + scale_fill_subtype() +
    facet_wrap(~ run, ncol = 1) +
    coord_cartesian(ylim = c(0, 1)) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0),
                       labels = label_number(accuracy = 0.01)) +
    base_theme() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                     size = 20, colour = INK)) +
    labs(x = NULL, y = NULL)
  save_png(pA, "SuppFig6A", 8.8, 6.0 * max(1, nlevels(spec_agg$run)), out_dir)

  margin_rows[["Malignant donor"]] <- calls %>%
    transmute(group = as.character(run), margin,
              call = factor(top, levels = subtype_levels))
}

# ------------------------------------------------------------
# B: anatomical site within a patient
# ------------------------------------------------------------
if (!identical(tolower(site_design), "none")) {
  site <- load_design(site_design, "site",
                      need = c("id", "cell_type", "subtype", "values_ov",
                               "donor", "site")) %>%
    filter(!is.na(site), site != "")

  site_agg <- site %>%
    group_by(donor, site, subtype) %>%
    summarise(mean = mean(values_ov),
              lo = quantile(values_ov, 0.25),
              hi = quantile(values_ov, 0.75), .groups = "drop")

  scalls <- site_agg %>% group_by(donor, site) %>%
    summarise(call = as.character(subtype)[which.max(mean)],
              margin = max(mean) - sort(mean, decreasing = TRUE)[2],
              .groups = "drop")
  ssum <- scalls %>% group_by(donor) %>%
    summarise(n_sites = n(), agree = n_distinct(call) == 1,
              calls_seen = paste(sort(unique(call)), collapse = "/"),
              min_margin = min(margin), .groups = "drop") %>%
    filter(n_sites >= min_sites) %>%
    arrange(desc(agree), desc(n_sites), desc(min_margin))

  cat("\n=== SUBTYPE CALL ACROSS SITES WITHIN A PATIENT ===\n")
  cat(sprintf("  %d of %d patients give the same call at every site\n\n",
              sum(ssum$agree), nrow(ssum)))
  print(as.data.frame(ssum %>% transmute(donor, n_sites, agree, calls_seen,
                                         min_margin = round(min_margin, 3))),
        row.names = FALSE)
  save_tsv(scalls, "SuppFig6B_site_calls",   out_dir)
  save_tsv(ssum,   "SuppFig6B_site_summary", out_dir)

  sd_plot <- site_agg %>% filter(donor %in% ssum$donor) %>%
    left_join(ssum[, c("donor", "agree")], by = "donor") %>%
    mutate(site = factor(as.character(site)),
           patient = factor(short(donor), levels = short(ssum$donor)))
  # one row per concordant patient, carrying its own rectangle, so each
  # shaded facet gets exactly one rect and the count can be checked
  shade <- sd_plot %>% filter(agree) %>% distinct(patient) %>%
    mutate(xmin = -Inf, xmax = Inf, ymin = 0, ymax = 1)
  message("[SHADE] ", nrow(shade), " of ", nrow(ssum),
          " patients shaded as concordant")

  nc <- min(4L, nrow(ssum))
  nr <- ceiling(nrow(ssum) / nc)

  pB <- ggplot(sd_plot, aes(site, mean))
  if (nrow(shade))
    pB <- pB + geom_rect(data = shade, inherit.aes = FALSE,
                         aes(xmin = -Inf, xmax = Inf, ymin = 0, ymax = 1),
                         fill = SHADE_FILL, alpha = SHADE_ALPHA)
  pB <- pB +
    geom_errorbar(aes(ymin = lo, ymax = hi, colour = subtype),
                  width = 0.34, linewidth = 1.3) +
    geom_point(aes(fill = subtype), size = 9, shape = 21,
               stroke = 0.9, colour = INK) +
    scale_colour_subtype() + scale_fill_subtype() +
    facet_wrap(~ patient, nrow = nr, ncol = nc, scales = "free_x") +
    coord_cartesian(ylim = c(0, 1)) +
    scale_y_continuous(breaks = c(0, .5, 1), expand = c(0, 0),
                       labels = label_number(accuracy = 0.01)) +
    base_theme(base = 44) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                     size = 36, colour = INK),
          axis.text.y = element_text(size = 42, colour = INK),
          strip.text = element_text(size = 48, colour = INK,
                                    margin = margin(2, 4, 10, 4))) +
    labs(x = NULL, y = NULL)
  save_png(pB, "SuppFig6B", 5.4 * nc, 6.8 * nr, out_dir)

  margin_rows[["Anatomical site"]] <- scalls %>%
    transmute(group = "All sites", margin,
              call = factor(call, levels = subtype_levels))
}

# ------------------------------------------------------------
# C: call margin, both manipulations
#
# Same quantity and grammar as Fig. S3: the top subtype probability minus
# the second, jittered per call with the median marked.
# ------------------------------------------------------------
if (length(margin_rows)) {
  # donor runs first, then sites, as in the previous version
  order_d <- intersect(c("Malignant donor", "Anatomical site"), names(margin_rows))
  mdf <- bind_rows(margin_rows[order_d], .id = "design")
  mdf$group <- factor(mdf$group, levels = unique(mdf$group))

  medM <- mdf %>% group_by(design, group, call) %>%
    summarise(m = median(margin), n = n(), .groups = "drop")

  cat("\n=== CALL MARGIN ===\n")
  cat("  top subtype probability minus the second\n\n")
  print(as.data.frame(medM %>% transmute(design, group, call, n,
                                         median = round(m, 3))),
        row.names = FALSE)
  save_tsv(mdf, "SuppFig6C_margins", out_dir)

  pC <- ggplot(mdf, aes(call, margin, fill = call)) +
    geom_point(position = position_jitter(width = 0.16, height = 0, seed = SEED),
               shape = 21, colour = "black", stroke = 0.7,
               size = 8.5, alpha = 0.85) +
    geom_crossbar(data = medM, inherit.aes = FALSE,
                  aes(x = call, y = m, ymin = m, ymax = m),
                  width = 0.55, linewidth = 1.4, colour = "black", fatten = 0) +
    scale_fill_subtype() +
    facet_wrap(~ group, ncol = 1) +
    coord_cartesian(ylim = c(0, 1)) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0),
                       labels = label_number(accuracy = 0.01)) +
    base_theme(base = 38) +
    labs(x = NULL, y = NULL)
  save_png(pC, "SuppFig6C", 8.0, 5.5 * nlevels(mdf$group), out_dir)
}