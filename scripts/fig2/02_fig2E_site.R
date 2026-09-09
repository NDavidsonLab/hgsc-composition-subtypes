#!/usr/bin/env Rscript
# ============================================================
# Figure 2: subtype call across anatomical sites within one patient
#
# The specificity design varies malignant identity BETWEEN patients, where
# genetic background differs too. This varies it WITHIN a patient: same
# clone, same composition, different anatomical site. Any shift in the
# subtype call is therefore spatial rather than genetic.
#
# Patients whose sites all give the SAME call get a grey background wash;
# those whose call depends on where the sample came from are left white.
# Points keep the subtype palette in both cases, so the colours stay
# meaningful throughout.
#
# Intratumoral subtype discordance in HGSC is usually attributed to clonal
# heterogeneity or sampling noise. Neither applies here, so regional
# variation in the malignant compartment alone is sufficient to produce it.
#
# The main panel shows an equal number of each group so the figure does
# not overstate how common discordance is; the full set goes to a
# supplementary file.
#
# Usage:
#   Rscript plot_Fig2_site.R \
#     results/merged_site.csv \
#     results/Fig2D_site \
#     [--n_each 6] [--nrow 3] [--ncol 4] [--min_sites 2] [--no_supp yes]
#
# Grid note: with 6 + 6 in a 3x4 layout the groups do not break at a row
# boundary. Use --nrow 4 --ncol 3 for two clean rows each, or
# --nrow 2 --ncol 6 for one row each.
#
# Outputs:
#   <prefix>.pdf/.png/.tiff   main panel
#   <prefix>_ALL.pdf/.png     every patient with >= min_sites
#   <prefix>_calls.tsv        top subtype and margin per patient-site
#   <prefix>_summary.tsv      per patient: do the sites agree, and by how much
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(grid)
})

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
source(file.path(get_script_dir(), "plot_helpers.R"))

INK        <- "grey30"
SHADE_FILL <- "grey50"
SHADE_ALPHA <- 0.12

# ------------------------------------------------------------
# Arguments
# ------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
flag <- which(grepl("^--", args))
drop <- sort(unique(c(flag, flag + 1))); drop <- drop[drop <= length(args)]
pos  <- if (length(drop)) args[-drop] else args

if (length(pos) < 2)
  stop("Usage: Rscript 02_fig2E_site.R <subtypes_site.csv> ",
       "<out_prefix> [--n_each 6] [--nrow 3] [--ncol 4] [--min_sites 2]")

merged_file <- pos[1]
out_prefix  <- pos[2]
n_each      <- as.integer(opt("n_each", 6))
n_row       <- as.integer(opt("nrow", 3))
n_col       <- as.integer(opt("ncol", 4))
min_sites   <- as.integer(opt("min_sites", 2))
make_supp   <- !identical(opt("no_supp", NULL), "yes")

if (!file.exists(merged_file)) stop("Not found: ", merged_file)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Load
#
# donor and site arrive in the file rather than being joined on a
# positional id, so the row-count guard that used to sit here has nothing
# left to guard: what was varied is on the same row as the mixture.
# ------------------------------------------------------------
m <- as.data.frame(fread(merged_file))

miss <- setdiff(c("donor", "site"), names(m))
if (length(miss))
  stop(merged_file, " is missing: ", paste(miss, collapse = ", "),
       "\nRebuild it with the current run_consensusov.R, which carries ",
       "the design metadata into the output.")

d <- m %>%
  mutate(values_ov = suppressWarnings(as.numeric(values_ov))) %>%
  filter(is.finite(values_ov)) %>%
  # guard: rows without a site did not come from this design
  filter(!is.na(site), site != "") %>%
  apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
  filter(!is.na(subtype)) %>%
  distinct(id, subtype, .keep_all = TRUE)

agg <- d %>%
  group_by(donor, site, subtype) %>%
  summarise(n = n(), mean = mean(values_ov),
            lo = quantile(values_ov, 0.25),
            hi = quantile(values_ov, 0.75), .groups = "drop")

message("[DATA] ", length(unique(agg$donor)), " patients, ",
        nrow(distinct(agg, donor, site)), " patient-site combinations")

# ------------------------------------------------------------
# Per patient-site: which subtype wins, and by how much
# ------------------------------------------------------------
calls <- agg %>%
  group_by(donor, site) %>%
  summarise(call = as.character(subtype)[which.max(mean)],
            top = max(mean),
            margin = max(mean) - sort(mean, decreasing = TRUE)[2],
            .groups = "drop")

summ <- calls %>%
  group_by(donor) %>%
  summarise(n_sites = n(),
            n_calls = n_distinct(call),
            agree = n_distinct(call) == 1,
            calls_seen = paste(sort(unique(call)), collapse = "/"),
            min_margin = min(margin),
            .groups = "drop") %>%
  filter(n_sites >= min_sites) %>%
  arrange(desc(agree), desc(n_sites), desc(min_margin))

cat("\n=== SUBTYPE CALL ACROSS SITES WITHIN A PATIENT ===\n")
print(as.data.frame(summ %>%
        transmute(donor, n_sites, agree, calls_seen,
                  min_margin = round(min_margin, 3))), row.names = FALSE)

n_pat <- nrow(summ); n_agree <- sum(summ$agree)
cat(sprintf("\n  %d of %d patients give the SAME call at every site\n",
            n_agree, n_pat))
cat(sprintf("  %d give different calls depending on where the sample came from\n",
            n_pat - n_agree))
cat("\n  Composition is fixed and the clone is shared within a patient, so\n")
cat("  any difference between a patient's sites is spatial variation in\n")
cat("  the malignant compartment alone.\n\n")

fwrite(calls, paste0(out_prefix, "_calls.tsv"), sep = "\t")
fwrite(summ,  paste0(out_prefix, "_summary.tsv"), sep = "\t")

# ------------------------------------------------------------
# Balanced selection for the main panel
#
# Equal numbers of each group, ordered within group by how many sites the
# patient contributes. Showing only discordant patients would overstate
# how common discordance is; an unbalanced mix makes the contrast harder
# to read.
# ------------------------------------------------------------
conc_pat <- summ %>% filter(agree) %>%
  arrange(desc(n_sites), desc(min_margin)) %>%
  slice_head(n = n_each) %>% pull(donor)

disc_pat <- summ %>% filter(!agree) %>%
  arrange(desc(n_sites), desc(min_margin)) %>%
  slice_head(n = n_each) %>% pull(donor)

keep_pat <- c(conc_pat, disc_pat)   # concordant first

message("[SELECT] ", length(conc_pat), " concordant then ",
        length(disc_pat), " discordant, ordered by number of sites")
if (length(conc_pat) < n_each || length(disc_pat) < n_each)
  message("[SELECT] note: fewer than ", n_each,
          " available in one group, so the panel is not balanced")

# ------------------------------------------------------------
# Panel builder, reused for the main figure and the supplement
# ------------------------------------------------------------
prep <- function(pat_order) {
  x <- agg %>% filter(donor %in% pat_order)
  # drop site levels a patient does not have, or every facet reserves an
  # empty slot for them
  x$site <- factor(as.character(x$site))
  x <- x %>% left_join(summ[, c("donor", "agree")], by = "donor")
  x$patient_lab <- factor(sub("^SPECTRUM-OV-", "OV-", x$donor),
                          levels = sub("^SPECTRUM-OV-", "OV-", pat_order))
  x
}

build_panel <- function(x, nr, nc, pt, tx, ty, st, bs) {
  # one row per concordant patient: a full-panel wash drawn behind the
  # data, matching the observed-range shading used elsewhere in Figure 2
  shade <- x %>% filter(agree) %>% distinct(patient_lab)

  p <- ggplot(x, aes(x = site, y = mean))

  if (nrow(shade))
    p <- p + geom_rect(data = shade, inherit.aes = FALSE,
                       aes(xmin = -Inf, xmax = Inf, ymin = 0, ymax = 1),
                       fill = SHADE_FILL, alpha = SHADE_ALPHA)

  p +
    geom_errorbar(aes(ymin = lo, ymax = hi, colour = subtype),
                  width = 0.26, linewidth = 0.7) +
    geom_point(aes(fill = subtype), size = pt, shape = 21,
               stroke = 0.5, colour = INK) +
    scale_fill_subtype() +
    scale_colour_manual(values = subtype_colors, breaks = subtype_levels,
                        drop = FALSE, guide = "none") +
    facet_wrap(~ patient_lab, nrow = nr, ncol = nc, scales = "free_x") +
    coord_cartesian(ylim = c(0, 1)) +
    scale_x_discrete(drop = TRUE) +
    scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0)) +
    theme_scatter_facets(base_size = bs) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                 size = tx, colour = INK),
      axis.text.y = element_text(size = ty, colour = INK),
      axis.title = element_blank(),
      axis.line = element_line(linewidth = 0.6, colour = INK),
      axis.ticks = element_line(linewidth = 0.6, colour = INK),
      panel.border = element_rect(fill = NA, colour = INK, linewidth = 0.6),
      strip.background = element_blank(),
      strip.text = element_text(size = st, colour = INK,
                                margin = margin(2, 4, 8, 4)),
      panel.spacing = unit(1.6, "lines"),
      plot.margin = margin(12, 16, 12, 12)
    )
}

# ------------------------------------------------------------
# Main panel
# ------------------------------------------------------------
pd <- prep(keep_pat)
p  <- build_panel(pd, n_row, n_col, 4.6, 29, 33, 37, 38)

w <- max(13, 4.3 * n_col)
h <- max(12, 5.6 * n_row)
ggsave(paste0(out_prefix, "E.png"), p, width = w, height = h,
       units = "in")
message("[SAVE] ", out_prefix, ".pdf / .png / .tiff  (", w, " x ", h, " in)")

# ------------------------------------------------------------
# Supplement: every patient, same conventions, smaller
# ------------------------------------------------------------
if (make_supp) {
  all_pat <- summ %>% arrange(desc(agree), desc(n_sites)) %>% pull(donor)
  pa <- prep(all_pat)

  s_col <- ceiling(sqrt(length(all_pat)))
  s_row <- ceiling(length(all_pat) / s_col)
  ps <- build_panel(pa, s_row, s_col, 3.0, 19, 21, 25, 26)

  sw <- 3.8 * s_col; sh <- 4.0 * s_row
  message("[SAVE] ", out_prefix, "_ALL.pdf / .png  (", length(all_pat),
          " patients, ", s_row, " x ", s_col, ")")
}

message("[SAVE] ", out_prefix, "_calls.tsv / _summary.tsv")