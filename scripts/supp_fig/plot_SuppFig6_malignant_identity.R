#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 6: varying the malignant compartment at fixed
# composition, across every donor and every patient-site
#
# One idea: composition is not the only thing that moves the subtype
# call. Figure 2D and 2E show a selection; this shows the full set for
# both manipulations, and the sampling controls that rule out pool depth
# as the explanation.
#
# The two designs are the same manipulation at different scales. The
# specificity design swaps which patient's epithelial cells fill the
# malignant compartment, where genetic background differs too. The site
# design swaps which anatomical site within one patient supplies them,
# where the clone is largely shared, so any shift is spatial rather than
# genetic.
#
# Panels:
#   A  every patient with two or more sampled sites, shaded where the
#      call is the same at every site. Fig. 2E shows a balanced selection
#      of concordant and discordant patients, so the true rate is here.
#   B  the same donors with pools equalized and with pools left at their
#      natural depth. Fig. 2D uses the equalized run, in which every
#      donor contributes the same number of cells; if the donor ordering
#      holds when depths differ, pool depth is not driving it. This is
#      the pool-depth control, done as a comparison of runs rather than
#      as a regression, which the equalized design makes impossible
#      within a single run.
#   C  call margin per donor at each malignant fraction, and per patient
#      site. Fig. 2D and 2E show probabilities; this shows how far ahead
#      the winning subtype was, the same question Fig. S3 asks of the
#      Figure 1 builds, so both manipulations are reported on the same
#      terms.
#
# Usage:
#   Rscript plot_SuppFig7_malignant_identity.R \
#     --site_merged results/merged_site.csv \
#     --site_meta   2_outputs/site/metadata_df.csv \
#     --spec_merged "results/merged_specificity_eq.csv,results/merged_specificity.csv" \
#     --spec_meta   "2_outputs/specificity_eq/metadata_df.csv,2_outputs/specificity/metadata_df.csv" \
#     --spec_labels "Pools equalized,Pools at natural depth" \
#     --out_prefix  results/SuppFig6
#
# Either half may be omitted; the script draws what it is given. The
# donor order is taken from the first run listed and reused for the rest,
# so a donor keeps its position between panels.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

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

INK        <- "grey20"
SHADE_FILL <- "grey50"
SHADE_ALPHA <- 0.14

scale_colour_subtype <- function(...)
  ggplot2::scale_colour_manual(values = subtype_colors,
                               breaks = subtype_levels, drop = FALSE, ...)

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
spec_merged <- opt("spec_merged", NULL)
spec_meta   <- opt("spec_meta", NULL)
spec_labels <- opt("spec_labels", NULL)
site_merged <- opt("site_merged", NULL)
site_meta   <- opt("site_meta", NULL)
min_sites   <- as.integer(opt("min_sites", 2))
out_prefix  <- opt("out_prefix", "SuppFig6")

if (is.null(spec_merged) && is.null(site_merged))
  stop("give at least one of --spec_merged or --site_merged")
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

short <- function(x) sub("^SPECTRUM-OV-", "OV-", x)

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

save_all <- function(p, base, w, h) {
  ggsave(paste0(base, ".pdf"),  p, width = w, height = h,
         units = "in", useDingbats = FALSE)
  ggsave(paste0(base, ".png"),  p, width = w, height = h,
         units = "in", dpi = 300)
  ggsave(paste0(base, ".tiff"), p, width = w, height = h,
         units = "in", dpi = 600, compression = "lzw")
  message("[SAVE] ", base, ".pdf / .png / .tiff")
}

load_design <- function(mp, dp, lab) {
  for (f in c(mp, dp)) if (!file.exists(f)) stop("Not found: ", f)
  m  <- as.data.frame(fread(mp))
  md <- as.data.frame(fread(dp)); md$id <- seq_len(nrow(md))
  if (length(unique(m$id)) != nrow(md))
    stop(lab, ": ", length(unique(m$id)), " pseudobulks but ", nrow(md),
         " metadata rows; the positional join is not safe.")
  message("[", lab, "] ", length(unique(m$id)), " pseudobulks")
  m %>%
    mutate(values_ov = suppressWarnings(as.numeric(values_ov))) %>%
    filter(is.finite(values_ov)) %>%
    left_join(md, by = "id") %>%
    apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
    filter(!is.na(subtype)) %>%
    distinct(id, subtype, .keep_all = TRUE)
}

pA <- NULL; pB <- NULL; pC <- NULL

# ------------------------------------------------------------
# A and B: donor identity at fixed composition
# ------------------------------------------------------------
if (!is.null(spec_merged) && !is.null(spec_meta)) {
  smf <- trimws(strsplit(spec_merged, ",")[[1]])
  sdf <- trimws(strsplit(spec_meta, ",")[[1]])
  if (length(smf) != length(sdf))
    stop("--spec_merged and --spec_meta must list the same number of files")
  slb <- if (!is.null(spec_labels)) {
    trimws(strsplit(spec_labels, ",")[[1]])
  } else {
    sub("\\.csv$", "", basename(smf))
  }
  if (length(slb) != length(smf)) stop("--spec_labels must name every run")

  spec <- bind_rows(lapply(seq_along(smf), function(i)
    load_design(smf[i], sdf[i], slb[i]) %>% mutate(run = slb[i])))
  spec$run <- factor(spec$run, levels = slb)

  spec_agg <- spec %>%
    group_by(run, subtype, donor) %>%
    summarise(n = n(), mean = mean(values_ov),
              se = sd(values_ov) / sqrt(n()),
              pool = if ("n_donor_cells" %in% names(spec))
                       first(n_donor_cells) else NA_real_,
              .groups = "drop") %>%
    mutate(lo = pmax(0, mean - 1.96 * se), hi = pmin(1, mean + 1.96 * se))

  # one donor order, taken from the first run and applied to all of them,
  # so a donor keeps its position as the composition changes
  first_run <- levels(spec_agg$run)[1]
  ord <- spec_agg %>% filter(run == first_run) %>%
    group_by(donor) %>% summarise(m = max(mean), .groups = "drop") %>%
    arrange(desc(m)) %>% pull(donor)
  ord <- c(ord, setdiff(unique(spec_agg$donor), ord))
  spec_agg$donor <- factor(short(spec_agg$donor), levels = short(ord))

  by_run <- split(as.character(spec_agg$donor), spec_agg$run)
  shared_donors <- Reduce(intersect, by_run)
  message("[SPEC] ", nlevels(spec_agg$donor), " donors across ",
          nlevels(spec_agg$run), " run(s); ", length(shared_donors),
          " present in all of them")
  for (rn in names(by_run)) {
    only <- setdiff(unique(by_run[[rn]]), shared_donors)
    if (length(only))
      message("[SPEC] only in ", rn, ": ", paste(short(only), collapse = ", "))
  }

  # donors whose call is the same at every malignant fraction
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
              nrow(stable), nlevels(spec_agg$donor)))
  print(as.data.frame(calls %>% count(run, top, name = "n")), row.names = FALSE)

  # rank agreement between runs: if the donor ordering survives a change in
  # pool depth, depth is not what produces the spread in Fig. 2D
  if (nlevels(spec_agg$run) == 2) {
    rk <- spec_agg %>% group_by(run, subtype) %>%
      mutate(rank = rank(-mean)) %>% ungroup() %>%
      select(run, subtype, donor, rank) %>%
      pivot_wider(names_from = run, values_from = rank)
    rr <- rk %>% group_by(subtype) %>%
      summarise(n_paired = sum(complete.cases(
                  .data[[levels(spec_agg$run)[1]]],
                  .data[[levels(spec_agg$run)[2]]])),
                rho = suppressWarnings(cor(.data[[levels(spec_agg$run)[1]]],
                                           .data[[levels(spec_agg$run)[2]]],
                                           method = "spearman",
                                           use = "complete.obs")),
                .groups = "drop")
    cat("\n=== DONOR RANK AGREEMENT BETWEEN RUNS ===\n")
    print(as.data.frame(rr %>% transmute(subtype, n_paired,
                                         rho = round(rho, 3))),
          row.names = FALSE)
    fwrite(rr, paste0(out_prefix, "B_rank_agreement.tsv"), sep = "\t")
  }
  fwrite(spec_agg, paste0(out_prefix, "B_pool_depth.tsv"), sep = "\t")
  fwrite(stable,   paste0(out_prefix, "B_stable_donors.tsv"), sep = "\t")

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
}

# ------------------------------------------------------------
# A: anatomical site within a patient
# ------------------------------------------------------------
if (!is.null(site_merged) && !is.null(site_meta)) {
  site <- load_design(site_merged, site_meta, "site")
  if (!all(c("donor", "site") %in% names(site)))
    stop("site metadata needs donor and site columns")
  site <- site %>% filter(!is.na(site), site != "")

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
  fwrite(scalls, paste0(out_prefix, "A_site_calls.tsv"),   sep = "\t")
  fwrite(ssum,   paste0(out_prefix, "A_site_summary.tsv"), sep = "\t")

  sd_plot <- site_agg %>% filter(donor %in% ssum$donor) %>%
    left_join(ssum[, c("donor", "agree")], by = "donor") %>%
    mutate(site = factor(as.character(site)),
           patient = factor(short(donor), levels = short(ssum$donor)))

  shade <- sd_plot %>% filter(agree) %>% distinct(patient)

  nc <- min(4L, nrow(ssum))
  nr <- ceiling(nrow(ssum) / nc)

  pC <- ggplot(sd_plot, aes(site, mean))
  if (nrow(shade))
    pC <- pC + geom_rect(data = shade, inherit.aes = FALSE,
                         aes(xmin = -Inf, xmax = Inf, ymin = 0, ymax = 1),
                         fill = SHADE_FILL, alpha = SHADE_ALPHA)
  pC <- pC +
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

# ------------------------------------------------------------
# C: call margin
#
# Same quantity and same grammar as Fig. S3: the top subtype probability
# minus the second, jittered per group with the median marked. Reported
# for both manipulations so the donor and site designs are described on
# the same terms as the Figure 1 builds.
# ------------------------------------------------------------
marg <- list()
if (exists("calls") && nrow(calls))
  marg[["Malignant donor"]] <- calls %>%
    transmute(group = as.character(run), margin, call = factor(top,
              levels = subtype_levels))
if (exists("scalls") && nrow(scalls))
  marg[["Anatomical site"]] <- scalls %>%
    transmute(group = "All sites", margin, call = factor(call,
              levels = subtype_levels))

pM <- NULL
if (length(marg)) {
  mdf <- bind_rows(marg, .id = "design")
  mdf$design <- factor(mdf$design, levels = names(marg))
  grp_levels <- unique(mdf$group)
  mdf$group <- factor(mdf$group, levels = grp_levels)

  medM <- mdf %>% group_by(design, group, call) %>%
    summarise(m = median(margin), n = n(), .groups = "drop")

  cat("\n=== CALL MARGIN ===\n")
  cat("  top subtype probability minus the second\n\n")
  print(as.data.frame(medM %>% transmute(design, group, call, n,
                                         median = round(m, 3))),
        row.names = FALSE)
  fwrite(mdf, paste0(out_prefix, "C_margins.tsv"), sep = "\t")

  pM <- ggplot(mdf, aes(call, margin, fill = call)) +
    geom_point(position = position_jitter(width = 0.16, height = 0),
               shape = 21, colour = "black", stroke = 0.7,
               size = 8.5, alpha = 0.85) +
    geom_crossbar(data = medM, inherit.aes = FALSE,
                  aes(x = call, y = m, ymin = m, ymax = m),
                  width = 0.55, linewidth = 1.4, colour = "black",
                  fatten = 0) +
    scale_fill_subtype() +
    facet_wrap(~ group, ncol = 1) +
    coord_cartesian(ylim = c(0, 1)) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0),
                       labels = label_number(accuracy = 0.01)) +
    base_theme(base = 38) +
    labs(x = NULL, y = NULL)

  save_all(pM, paste0(out_prefix, "C_margins"),
           8.0, 5.5 * length(grp_levels))
}

  save_all(pC, paste0(out_prefix, "A_sites"), 5.4 * nc, 6.8 * nr)
}

if (!is.null(pA))
  save_all(pA, paste0(out_prefix, "B_pool_depth"), 8.8,
           6.0 * max(1, nlevels(spec_agg$run)))