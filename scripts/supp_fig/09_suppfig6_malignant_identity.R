#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 6: the malignant compartment varied at fixed
# composition, every donor and every patient-site
#
# Two designs hold composition fixed and change which epithelial cells
# fill the malignant compartment: the specificity design swaps the donor
# patient, the site design swaps the anatomical site within one patient.
# Fig. 2D and 2E show selections; this shows every donor and every
# patient with two or more sites.
#
# Panels:
#
#   S6A  mean subtype probability (95% CI) per donor, with donor pools
#        equalized (the run in Fig. 2D) and at natural depth. Donors are
#        ordered by the first run and keep that order in the second.
#   S6B  mean subtype probability (interquartile range) per site, one
#        panel per patient, shaded where every site gives the same call
#   S6C  call margin per donor in each run, and per patient-site, jittered
#        with the median marked, as in Fig. S3
#
# The console log gives the donors with the same call in both runs, the
# Spearman correlation of donor ranks between runs per subtype, and the
# patients whose call agrees across sites.
#
# Outputs, written to [--out_dir] (default results/supp_fig):
#
#   SuppFig6A.png to SuppFig6C.png   PNG at 300 dpi
#   SuppFig6A_pool_depth.tsv         per run, subtype and donor: n, mean,
#                                    CI, pool size
#   SuppFig6A_stable_donors.tsv      donors with one call in every run
#   SuppFig6A_rank_agreement.tsv     per subtype: Spearman rho of donor
#                                    ranks between the two runs
#   SuppFig6B_site_calls.tsv         per patient and site: call and margin
#   SuppFig6B_site_summary.tsv       per patient: sites, agreement, calls
#   SuppFig6C_margins.tsv            margins drawn in S6C
#
# Usage, from the repository root (normally run through 99_run_SuppFigs.R):
#
#   Rscript scripts/supp_fig/09_suppfig6_malignant_identity.R \
#     [--site site] \
#     [--spec "specificity_q50,specificity_noeq"] \
#     [--spec_labels "Pools equalized,Pools at natural depth"] \
#     [--min_sites 2] [--out_dir results/supp_fig]
#
# Inputs: design names, read from results/simulation/subtypes_<design>.csv.
# Either half may be passed as none.
#
# Seed 302 fixes the jitter in S6C.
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

SHADE_FILL  <- "gray50"
SHADE_ALPHA <- 0.14
short <- function(x) sub("^SPECTRUM-OV-", "OV-", x)

scale_color_subtype <- function(...)
  ggplot2::scale_color_manual(values = subtype_colors,
                               breaks = subtype_levels, drop = FALSE, ...)

base_theme <- function(base = 26) {
  theme_classic(base_size = base) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text  = element_text(size = base, color = INK,
                                 margin = margin(2, 4, 10, 4)),
      axis.title  = element_blank(),
      axis.text   = element_text(size = base, color = INK),
      axis.line   = element_line(linewidth = 1, color = "black"),
      axis.ticks  = element_line(linewidth = 1, color = "black"),
      axis.ticks.length = unit(3, "pt"),
      panel.border = element_rect(fill = NA, color = "black", linewidth = 1),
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
    summarize(n = n(), mean = mean(values_ov),
              se = sd(values_ov) / sqrt(n()),
              pool = if (has_pool) first(n_donor_cells) else NA_real_,
              .groups = "drop") %>%
    mutate(lo = pmax(0, mean - 1.96 * se), hi = pmin(1, mean + 1.96 * se))

  # one donor order, from the first run, applied to all of them
  first_run <- levels(spec_agg$run)[1]
  ord <- spec_agg %>% filter(run == first_run) %>%
    group_by(donor) %>% summarize(m = max(mean), .groups = "drop") %>%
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
    summarize(top = as.character(subtype)[which.max(mean)],
              margin = max(mean) - sort(mean, decreasing = TRUE)[2],
              .groups = "drop")
  stable <- calls %>% group_by(donor) %>%
    summarize(n_seen = n(), same = n_distinct(top) == 1,
              call = first(top), min_margin = min(margin), .groups = "drop") %>%
    filter(n_seen == nlevels(spec_agg$run), same)

  cat("\n=== DONOR CALL ACROSS RUNS ===\n")
  cat(sprintf("  %d of %d donors keep the same call in every run\n\n",
              nrow(stable), length(ord)))
  print(as.data.frame(calls %>% count(run, top, name = "n")), row.names = FALSE)

  # Spearman correlation of donor ranks between the two runs, per subtype
  rr <- NULL
  if (nlevels(spec_agg$run) == 2) {
    r1 <- levels(spec_agg$run)[1]; r2 <- levels(spec_agg$run)[2]
    rk <- spec_agg %>% group_by(run, subtype) %>%
      mutate(rank = rank(-mean)) %>% ungroup() %>%
      select(run, subtype, donor, rank) %>%
      pivot_wider(names_from = run, values_from = rank)
    rr <- rk %>% group_by(subtype) %>%
      summarize(n_paired = sum(complete.cases(.data[[r1]], .data[[r2]])),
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

  pA <- ggplot(spec_agg, aes(donor, mean, color = subtype, fill = subtype)) +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.28, linewidth = 0.8) +
    geom_point(size = 5.5, shape = 21, stroke = 0.7, color = INK) +
    scale_color_subtype() + scale_fill_subtype() +
    facet_wrap(~ run, ncol = 1) +
    coord_cartesian(ylim = c(0, 1)) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0),
                       labels = label_number(accuracy = 0.01)) +
    base_theme() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                     size = 20, color = INK)) +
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
    summarize(mean = mean(values_ov),
              lo = quantile(values_ov, 0.25),
              hi = quantile(values_ov, 0.75), .groups = "drop")

  scalls <- site_agg %>% group_by(donor, site) %>%
    summarize(call = as.character(subtype)[which.max(mean)],
              margin = max(mean) - sort(mean, decreasing = TRUE)[2],
              .groups = "drop")
  ssum <- scalls %>% group_by(donor) %>%
    summarize(n_sites = n(), agree = n_distinct(call) == 1,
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
    geom_errorbar(aes(ymin = lo, ymax = hi, color = subtype),
                  width = 0.34, linewidth = 1.3) +
    geom_point(aes(fill = subtype), size = 9, shape = 21,
               stroke = 0.9, color = INK) +
    scale_color_subtype() + scale_fill_subtype() +
    facet_wrap(~ patient, nrow = nr, ncol = nc, scales = "free_x") +
    coord_cartesian(ylim = c(0, 1)) +
    scale_y_continuous(breaks = c(0, .5, 1), expand = c(0, 0),
                       labels = label_number(accuracy = 0.01)) +
    base_theme(base = 44) +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                     size = 36, color = INK),
          axis.text.y = element_text(size = 42, color = INK),
          strip.text = element_text(size = 48, color = INK,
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
  # donor runs first, then sites
  order_d <- intersect(c("Malignant donor", "Anatomical site"), names(margin_rows))
  mdf <- bind_rows(margin_rows[order_d], .id = "design")
  mdf$group <- factor(mdf$group, levels = unique(mdf$group))

  medM <- mdf %>% group_by(design, group, call) %>%
    summarize(m = median(margin), n = n(), .groups = "drop")

  cat("\n=== CALL MARGIN ===\n")
  cat("  top subtype probability minus the second\n\n")
  print(as.data.frame(medM %>% transmute(design, group, call, n,
                                         median = round(m, 3))),
        row.names = FALSE)
  save_tsv(mdf, "SuppFig6C_margins", out_dir)

  pC <- ggplot(mdf, aes(call, margin, fill = call)) +
    geom_point(position = position_jitter(width = 0.16, height = 0, seed = SEED),
               shape = 21, color = "black", stroke = 0.7,
               size = 8.5, alpha = 0.85) +
    geom_crossbar(data = medM, inherit.aes = FALSE,
                  aes(x = call, y = m, ymin = m, ymax = m),
                  width = 0.55, linewidth = 1.4, color = "black", fatten = 0) +
    scale_fill_subtype() +
    facet_wrap(~ group, ncol = 1) +
    coord_cartesian(ylim = c(0, 1)) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0),
                       labels = label_number(accuracy = 0.01)) +
    base_theme(base = 38) +
    labs(x = NULL, y = NULL)
  save_png(pC, "SuppFig6C", 8.0, 5.5 * nlevels(mdf$group), out_dir)
}