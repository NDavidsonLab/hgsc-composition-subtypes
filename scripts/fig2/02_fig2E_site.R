#!/usr/bin/env Rscript
# ============================================================
# Figure 2E: subtype call across anatomical sites within one patient
#
# Composition and patient are held fixed while the anatomical site
# supplying the epithelial cells varies. The simulation pipeline builds
# this design for the 23 patients with two or more separately sampled
# sites (Vazquez-Garcia et al., GSE180661), and each mixture is assigned a
# subtype with consensusOV.
#
# Panel:
#
#   Fig2E  eight of the 23 patients, one facet each: by default four whose
#          call is the same at every site (shaded, top row) and four whose
#          call changes with site (bottom row), the patients with the most
#          sites first within each group. Points are the mean subtype
#          probability across replicate mixtures at each site, bars the
#          interquartile range.
#
# Equal numbers of each group are shown so the panel does not suggest how
# common either is; the counts are in the console log and the Results
# text, and all 23 patients are drawn in Fig. S6B by
# plot_SuppFig6_malignant_identity.R.
#
# Outputs, named here for --out_prefix results/Fig2_designs/Fig2:
#
#   Fig2E.png            the panel, PNG at 300 dpi
#   Fig2E_values.tsv     per patient, site and subtype: mean probability
#                        and interquartile range across replicates
#   Fig2E_calls.tsv      per patient and site: the call and its margin
#   Fig2E_summary.tsv    per patient: number of sites, whether every site
#                        gives the same call, and the smallest margin
#
# The console log prints how many patients keep the same call at every
# site, as reported in the Results text.
#
# Usage, from the repository root (normally run through 99_run_Fig2.R):
#
#   Rscript scripts/fig2/02_fig2E_site.R \
#     --site_merged results/simulation/subtypes_site.csv \
#     --out_prefix  results/Fig2_designs/Fig2 \
#     [--n_each 4] [--nrow 2] [--ncol 4] [--min_sites 2]
#
#   --n_each     patients shown from each group
#   --nrow/ncol  facet grid; with the defaults each group fills one row
#   --min_sites  patients with fewer sites than this are left out
#
# Input format. The subtype table is self-contained: one row per mixture
# per compartment per subtype, carrying the mixture id, the patient
# (donor), the site, the consensusOV subtype and its probability.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite
  library(dplyr)
  library(ggplot2)
  library(scales)
  library(grid)         # unit()
})

# ------------------------------------------------------------
# 0. Shared helpers
#
# plot_helpers.R holds the subtype palette (subtype_colors,
# subtype_levels, scale_fill_subtype), theme_scatter_facets(), and
# apply_hgsc_factors(). It may sit beside this script or one level up in
# scripts/.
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

merged_file <- opt("site_merged")
out_prefix  <- opt("out_prefix", "Fig2")
n_each      <- as.integer(opt("n_each", 4))
n_row       <- as.integer(opt("nrow", 2))
n_col       <- as.integer(opt("ncol", 4))
min_sites   <- as.integer(opt("min_sites", 2))

if (is.null(merged_file)) stop("--site_merged is required.")
if (!file.exists(merged_file)) stop("Not found: ", merged_file)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Constants
# ------------------------------------------------------------

# One grey for every line, outline and piece of text, as in Fig. 2B to D.
INK <- "grey30"

# Shading for patients whose call is the same at every site, the same as
# in Fig. 1D and 2D.
SHADE_FILL  <- "grey50"
SHADE_ALPHA <- 0.12

# ------------------------------------------------------------
# 3. Load
# ------------------------------------------------------------
m <- as.data.frame(fread(merged_file))

miss <- setdiff(c("id", "donor", "site", "subtype", "values_ov", "cell_type"),
                names(m))
if (length(miss))
  stop(merged_file, " is missing: ", paste(miss, collapse = ", "),
       "\nRebuild it with the current run_consensusov.R, which carries ",
       "the design metadata into the output.")

# The table repeats each probability once per compartment, so distinct()
# keeps one row per mixture and subtype. Rows without a site did not come
# from this design.
d <- m %>%
  mutate(values_ov = suppressWarnings(as.numeric(values_ov))) %>%
  filter(is.finite(values_ov), !is.na(site), site != "") %>%
  apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
  filter(!is.na(subtype)) %>%
  distinct(id, subtype, .keep_all = TRUE)

# Mean and interquartile range across replicate mixtures, per patient,
# site and subtype.
agg <- d %>%
  group_by(donor, site, subtype) %>%
  summarise(n = n(), mean = mean(values_ov),
            lo = quantile(values_ov, 0.25),
            hi = quantile(values_ov, 0.75), .groups = "drop")

message("[DATA] ", length(unique(agg$donor)), " patients, ",
        nrow(distinct(agg, donor, site)), " patient-site combinations")
fwrite(agg, paste0(out_prefix, "E_values.tsv"), sep = "\t")

# ------------------------------------------------------------
# 4. Call per patient and site, and whether a patient's sites agree
# ------------------------------------------------------------
calls <- agg %>%
  group_by(donor, site) %>%
  summarise(call   = as.character(subtype)[which.max(mean)],
            top    = max(mean),
            margin = max(mean) - sort(mean, decreasing = TRUE)[2],
            .groups = "drop")

summ <- calls %>%
  group_by(donor) %>%
  summarise(n_sites    = n(),
            agree      = n_distinct(call) == 1,
            calls_seen = paste(sort(unique(call)), collapse = "/"),
            min_margin = min(margin),
            .groups = "drop") %>%
  filter(n_sites >= min_sites) %>%
  arrange(desc(agree), desc(n_sites), desc(min_margin))

cat("\n=== SUBTYPE CALL ACROSS SITES WITHIN A PATIENT ===\n")
print(as.data.frame(summ %>%
        transmute(donor, n_sites, agree, calls_seen,
                  min_margin = round(min_margin, 3))), row.names = FALSE)
cat(sprintf("\n  %d of %d patients have the same call at every site\n\n",
            sum(summ$agree), nrow(summ)))

fwrite(calls, paste0(out_prefix, "E_calls.tsv"), sep = "\t")
fwrite(summ,  paste0(out_prefix, "E_summary.tsv"), sep = "\t")

# ------------------------------------------------------------
# 5. Patients shown
#
# n_each from each group, the patients with the most sites first and ties
# broken by the larger smallest margin. Patients whose sites agree come
# first, so with the default grid they fill the top row.
# ------------------------------------------------------------
pick <- function(agree_value) {
  summ %>%
    filter(agree == agree_value) %>%
    arrange(desc(n_sites), desc(min_margin)) %>%
    slice_head(n = n_each) %>%
    pull(donor)
}
conc_pat <- pick(TRUE)
disc_pat <- pick(FALSE)
keep_pat <- c(conc_pat, disc_pat)

message("[SELECT] ", length(conc_pat), " with the same call at every site, then ",
        length(disc_pat), " whose call changes")
if (length(conc_pat) < n_each || length(disc_pat) < n_each)
  message("[SELECT] fewer than ", n_each, " available in one group, ",
          "so the two groups are not the same size")

# Plotting table for the chosen patients. "SPECTRUM-OV-007" is shortened
# to "OV-007" for the facet titles.
pd <- agg %>%
  filter(donor %in% keep_pat) %>%
  left_join(summ[, c("donor", "agree")], by = "donor") %>%
  mutate(site = factor(as.character(site)),
         patient_lab = factor(sub("^SPECTRUM-OV-", "OV-", donor),
                              levels = sub("^SPECTRUM-OV-", "OV-", keep_pat)))

# ============================================================
# Panel E
# ============================================================

# One full-facet wash behind each patient whose sites agree.
shade <- pd %>% filter(agree) %>% distinct(patient_lab)

p <- ggplot(pd, aes(x = site, y = mean))
if (nrow(shade))
  p <- p + geom_rect(data = shade, inherit.aes = FALSE,
                     aes(xmin = -Inf, xmax = Inf, ymin = 0, ymax = 1),
                     fill = SHADE_FILL, alpha = SHADE_ALPHA)
p <- p +
  geom_errorbar(aes(ymin = lo, ymax = hi, colour = subtype),
                width = 0.26, linewidth = 0.7) +
  geom_point(aes(fill = subtype), size = 4.6, shape = 21,
             stroke = 0.5, colour = INK) +
  scale_fill_subtype() +
  scale_colour_manual(values = subtype_colors, breaks = subtype_levels,
                      drop = FALSE, guide = "none") +
  # free_x so each facet shows only the sites that patient has
  facet_wrap(~ patient_lab, nrow = n_row, ncol = n_col, scales = "free_x") +
  coord_cartesian(ylim = c(0, 1)) +
  scale_x_discrete(drop = TRUE) +
  scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0)) +
  theme_scatter_facets(base_size = 38) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                               size = 29, colour = INK),
    axis.text.y = element_text(size = 33, colour = INK),
    axis.title  = element_blank(),
    axis.line   = element_line(linewidth = 0.6, colour = INK),
    axis.ticks  = element_line(linewidth = 0.6, colour = INK),
    panel.border = element_rect(fill = NA, colour = INK, linewidth = 0.6),
    strip.background = element_blank(),
    strip.text = element_text(size = 37, colour = INK,
                              margin = margin(2, 4, 8, 4)),
    panel.spacing = unit(1.6, "lines"),
    plot.margin = margin(12, 16, 12, 12)
  )

w <- max(13, 4.3 * n_col)
h <- max(12, 5.6 * n_row)
ggsave(paste0(out_prefix, "E.png"), p, width = w, height = h,
       units = "in", dpi = 300)
message("[SAVE] ", out_prefix, "E.png  (", w, " x ", h, " in)")