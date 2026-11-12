#!/usr/bin/env Rscript
# ============================================================
# Figure 1: the subtype call depends on which cells are in the mixture
#
# Draws panels B, C and D of Figure 1. Panel A, the schematic, is drawn
# by hand.
#
# Composition here is counted, not set and not inferred. Each patient's
# tumor is reconstituted as a pseudobulk profile from that patient's own
# annotated single cells (Vazquez-Garcia et al., GSE180661), so every
# proportion comes from the cell labels rather than from deconvolution.
# The simulation pipeline builds two versions of the same patients:
#
#   native      all annotated cells, at that patient's own composition
#               (labeled "Whole tumor" in the figure)
#   epithelial  the same patients, epithelial cells only
#               (labeled "Epithelial cells only" in the figure)
#
# Patients enter both builds if they have at least 500 total and 200
# epithelial cells. That filter is applied upstream in the simulation
# pipeline, not here; 39 of 41 patients pass.
#
# Panels:
#
#   Fig1B  counted proportion of each of the nine compartments, one point
#          per patient, with the between-patient fold range (p90 / p10)
#          printed above each
#   Fig1C  stromal, immune and epithelial content against the subtype
#          each tracks (MES, IMR, DIF), in both builds. The x axis is the
#          whole-tumor composition in both columns, so the only thing
#          that differs between columns is which cells were in the mixture
#   Fig1D  composition strip and subtype probabilities per patient, whole
#          tumor above epithelial-only, shaded where the epithelial-only
#          call matches the whole-tumor call
#
# Outputs, named here for --out_prefix results/Fig1_mixture/Fig1:
#
#   Fig1B.png, Fig1C.png, Fig1D.png   the panels, PNG at 300 dpi
#   Fig1B_values.tsv        counted proportion per patient per cell type
#   Fig1B_stats.tsv         per cell type: n, min, quartiles, max
#   Fig1B_fold.tsv          per cell type: p10, p90, absolute span, fold
#   Fig1C_values.tsv        every point drawn in panel C, both builds
#   Fig1C_stats.tsv         the six regressions: n, R2, p, BH-adjusted p
#   Fig1C_r2_drop.tsv       R2 in each build and the loss between them
#   Fig1D_values.tsv        per patient per build: mean subtype
#                           probability across replicates and its 95% CI
#   Fig1D_strip.tsv         the three-compartment strip above each row
#   Fig1_paired_calls.tsv   per patient, both calls and their margins
#   Fig1_range.tsv          counted range against primary tumors; written
#                           only when --primary_merged is given
#
# The console log prints every number the Results text reports for
# Figure 1: how many patients changed call, the R2 values in panel C, and
# the fold ranges in panel B.
#
# Usage, from the repository root (normally run through 99_run_Fig1.R):
#
#   Rscript scripts/fig1/01_fig1_mixture.R \
#     --native_merged     results/simulation/subtypes_native.csv \
#     --epithelial_merged results/simulation/subtypes_epithelial.csv \
#     --out_prefix        results/Fig1_mixture/Fig1 \
#     [--primary_merged   data_local/deconvolution/merged/merged_ALL.csv]
#
# Input format. Each subtype table is self-contained: one row per mixture
# per compartment per subtype, carrying the mixture id, the patient
# (donor), the counted proportion of that compartment, the consensusOV
# subtype and its probability. The design metadata used to arrive as a
# separate file joined on a positional id, which could attach the wrong
# patient to a mixture without anything failing, so it now travels in the
# same table.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)   # fread, fwrite
  library(dplyr)
  library(tidyr)        # pivot_wider for the R2 table
  library(ggplot2)
  library(patchwork)    # stacks the four rows of panel D
  library(scales)       # label_number for axis labels
  library(grid)         # unit()
})

# ------------------------------------------------------------
# 0. Shared helpers
#
# plot_helpers.R holds the subtype palette (subtype_colors,
# subtype_levels, scale_fill_subtype) and apply_hgsc_factors(), which
# harmonizes subtype names ("Immunoreactive" becomes "IMR") and cell type
# names ("T.cells" becomes "T cell") and sets their factor order. It may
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

nat_merged <- opt("native_merged")
epi_merged <- opt("epithelial_merged")
primary_in <- opt("primary_merged")
out_prefix <- opt("out_prefix", "Fig1")

if (is.null(nat_merged) || is.null(epi_merged))
  stop("Both --native_merged and --epithelial_merged are required.")
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Constants
# ------------------------------------------------------------

# One dark grey for every line, outline and piece of text.
INK <- "grey20"

# Nine compartments collapsed to three, for panels C and D and for the
# coloring of panel B. Endothelial cells go with stroma: they are neither
# malignant nor immune, and the Fig. 1C legend says so.
#
# Keys are the names apply_hgsc_factors() produces. The epithelial
# compartment is "Malignant cell" there, and is relabeled "Epithelial
# cell" only where it is drawn.
COMPARTMENT_3 <- c(
  "Malignant cell"   = "Malignant",
  "Fibroblast"       = "Stromal",
  "Endothelial cell" = "Stromal",
  "Monocyte"         = "Immune",
  "T cell"           = "Immune",
  "B cell"           = "Immune",
  "Plasma cell"      = "Immune",
  "Dendritic cell"   = "Immune",
  "Mast cell"        = "Immune"
)
COMPARTMENT_LEVELS <- c("Malignant", "Stromal", "Immune")

# The same three colors as the arrows in Fig. 4D.
COMPARTMENT_COLS <- c(Malignant = "#CC79A7",
                      Stromal   = "#C9A000",
                      Immune    = "#0072B2")

# Column labels for the two builds, in the order they are drawn.
BUILD_LEVELS <- c("Whole tumor", "Epithelial\ncells only")

# Significance-style highlighting used in every figure of the paper: an
# R2 label is drawn bold above this value and plain grey below it.
R2_BOLD <- 0.195

# ------------------------------------------------------------
# 3. Theme and saving
# ------------------------------------------------------------

# Base theme for all three panels. Axis titles are blank because they are
# added when the figure is assembled. Each panel then overrides text
# sizes for its own canvas.
base_theme <- function(base = 22) {
  theme_classic(base_size = base) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text  = element_text(size = base * 1.05, colour = INK,
                                 margin = margin(2, 4, 8, 4)),
      axis.text   = element_text(size = base * 0.95, colour = INK),
      axis.title  = element_blank(),
      axis.line   = element_line(linewidth = 0.6, colour = INK),
      axis.ticks  = element_line(linewidth = 0.6, colour = INK),
      axis.ticks.length = unit(2.5, "pt"),
      panel.border = element_rect(fill = NA, colour = INK, linewidth = 0.6),
      panel.spacing = unit(1.8, "lines"),
      plot.title  = element_text(size = base * 1.1, hjust = 0.5,
                                 face = "plain", colour = INK),
      plot.margin = margin(10, 14, 10, 12)
    )
}

# PNG at 300 dpi is what the assembled figure uses. PDF and TIFF are not
# written: nothing opened them, and they tripled the write time on the
# two large panels.
save_png <- function(p, base, w, h) {
  ggsave(paste0(base, ".png"), p, width = w, height = h,
         units = "in", dpi = 300)
  message("[SAVE] ", base, ".png")
}

# ------------------------------------------------------------
# 4. Load both builds
# ------------------------------------------------------------
REQUIRED_COLS <- c("id", "donor", "subtype", "values_ov",
                   "cell_type", "cell_type_proportion")

load_design <- function(path, label) {
  if (!file.exists(path)) stop("Not found: ", path)
  m <- as.data.frame(fread(path))

  miss <- setdiff(REQUIRED_COLS, names(m))
  if (length(miss))
    stop(label, " is missing: ", paste(miss, collapse = ", "),
         ". Rebuild it with the current run_consensusov.R, which carries ",
         "the design metadata into the output.")

  message("[", label, "] ", length(unique(m$id)), " pseudobulks")

  m %>%
    mutate(values_ov = suppressWarnings(as.numeric(values_ov)),
           cell_type_proportion =
             suppressWarnings(as.numeric(cell_type_proportion))) %>%
    filter(is.finite(values_ov)) %>%
    apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
    filter(!is.na(subtype))
}

nat <- load_design(nat_merged, "native")
epi <- load_design(epi_merged, "epithelial")

# ------------------------------------------------------------
# 5. Subtype call per patient, in each build
#
# Each patient has 10 replicate pseudobulks per build. The subtype
# probability for a patient is the mean across replicates, and the call is
# the subtype with the highest mean. The call margin is that probability
# minus the second highest (used in Fig. S3).
# ------------------------------------------------------------

# Mean probability of each subtype per patient. The table repeats every
# probability once per compartment, so distinct() keeps one row per
# mixture and subtype before averaging.
per_patient <- function(d) {
  d %>%
    distinct(id, subtype, .keep_all = TRUE) %>%
    group_by(donor, subtype) %>%
    summarise(prob = mean(values_ov), n_rep = n(), .groups = "drop")
}

# Call, top probability and margin per patient.
call_of <- function(d) {
  d %>%
    group_by(donor) %>%
    summarise(call   = as.character(subtype)[which.max(prob)],
              top    = max(prob),
              margin = max(prob) - sort(prob, decreasing = TRUE)[2],
              .groups = "drop")
}

nat_p <- per_patient(nat)
epi_p <- per_patient(epi)

nat_call <- call_of(nat_p) %>%
  rename(native_call = call, native_top = top, native_margin = margin)
epi_call <- call_of(epi_p) %>%
  rename(epi_call = call, epi_top = top, epi_margin = margin)

# Only patients present in both builds are compared anywhere below.
shared <- intersect(nat_call$donor, epi_call$donor)
if (!length(shared)) stop("No donors shared between the two designs.")
message("[PAIR] ", length(shared), " patients in both builds")

paired <- nat_call %>%
  filter(donor %in% shared) %>%
  left_join(epi_call, by = "donor") %>%
  mutate(switched = native_call != epi_call)

cat("\n=== CALL CHANGE, WHOLE TUMOR vs EPITHELIAL ONLY ===\n")
cat(sprintf("  %d of %d patients changed subtype call\n\n",
            sum(paired$switched), nrow(paired)))
print(as.data.frame(paired %>% count(native_call, epi_call, name = "n") %>%
        arrange(desc(n))), row.names = FALSE)

cat("\n=== CALL MARGINS ===\n")
cat("  top probability minus second, in each build\n\n")
print(summary(paired[, c("native_margin", "epi_margin")]))

fwrite(paired, paste0(out_prefix, "_paired_calls.tsv"), sep = "\t")

# ------------------------------------------------------------
# 6. Counted composition per patient
#
# Proportions come from the whole-tumor build only: the epithelial-only
# build is 100% epithelial by construction. Every replicate of a patient
# is drawn at the same composition, so the mean across replicates is that
# composition.
# ------------------------------------------------------------

# Nine cell types, one row per patient per cell type.
comp_all <- nat %>%
  filter(donor %in% shared, !is.na(cell_type)) %>%
  distinct(id, cell_type, .keep_all = TRUE) %>%
  group_by(donor, cell_type) %>%
  summarise(proportion = mean(cell_type_proportion), .groups = "drop") %>%
  filter(is.finite(proportion)) %>%
  mutate(ct_lab = as.character(cell_type))

# The same collapsed to three compartments, renormalized to sum to one.
comp3 <- comp_all %>%
  mutate(comp = unname(COMPARTMENT_3[ct_lab])) %>%
  filter(!is.na(comp)) %>%
  group_by(donor, comp) %>%
  summarise(proportion = sum(proportion), .groups = "drop") %>%
  group_by(donor) %>%
  mutate(proportion = proportion / sum(proportion)) %>%
  ungroup()

# ============================================================
# Panel B: counted composition across the 39 patients
#
# A distribution, one point per patient per cell type, rather than a
# per-patient stack. The per-patient view already appears as the strip in
# panel D; what panel B needs to show is the range, which is what makes
# the question panel C asks worth asking.
#
# All nine cell types are drawn, grouped and colored by compartment, so the
# three-compartment collapse used in C and D is visible without being
# asserted.
# ============================================================
compB <- comp_all %>%
  mutate(comp = unname(COMPARTMENT_3[ct_lab])) %>%
  filter(!is.na(comp)) %>%
  group_by(donor) %>%
  mutate(proportion = proportion / sum(proportion)) %>%
  ungroup() %>%
  mutate(comp = factor(comp, levels = COMPARTMENT_LEVELS))

# x order: by compartment, then by mean proportion within it.
ct_order <- compB %>%
  group_by(comp, ct_lab) %>%
  summarise(mean_p = mean(proportion), .groups = "drop") %>%
  arrange(comp, desc(mean_p))
compB$ct_lab <- factor(compB$ct_lab, levels = ct_order$ct_lab)

compB_stats <- compB %>%
  group_by(comp, ct_lab) %>%
  summarise(n = n_distinct(donor),
            min = min(proportion), q25 = quantile(proportion, 0.25),
            median = median(proportion), q75 = quantile(proportion, 0.75),
            max = max(proportion), .groups = "drop")

cat("\n=== COUNTED PROPORTIONS BY CELL TYPE ===\n")
cat(sprintf("  %d patients, %d annotated cell types\n\n",
            n_distinct(compB$donor), n_distinct(compB$ct_lab)))
print(as.data.frame(compB_stats %>%
        mutate(across(where(is.numeric), ~ round(.x, 4)))),
      row.names = FALSE)
fwrite(compB_stats, paste0(out_prefix, "B_stats.tsv"), sep = "\t")
fwrite(compB,       paste0(out_prefix, "B_values.tsv"), sep = "\t")

# How much does each cell type vary between patients? The 90th over the
# 10th percentile, printed above the panel. It is scale-free, so a type
# present at half a percent and one present at half the tissue are
# comparable.
#
# The absolute span (p90 minus p10) is closer to what a bulk profile
# responds to, and is written to the table, but at two decimals the six
# rare types all read 0.00 and the labels collide. The fold range is what
# fits above the panel.
compB_fold <- compB %>%
  group_by(ct_lab) %>%
  summarise(p10  = quantile(proportion, 0.10),
            p90  = quantile(proportion, 0.90),
            span = p90 - p10,
            fold = p90 / p10, .groups = "drop") %>%
  mutate(lab = sprintf("%.0f\u00D7", fold))

cat("\n=== BETWEEN-PATIENT SPREAD ===\n")
cat("  p10, p90, absolute span, and the p90/p10 fold range\n\n")
print(as.data.frame(compB_fold %>%
        mutate(across(where(is.numeric), ~ signif(.x, 3)))),
      row.names = FALSE)
fwrite(compB_fold, paste0(out_prefix, "B_fold.tsv"), sep = "\t")

# Square-root y axis. A linear axis flattens the six rare types against
# zero; a log axis lifts them but compresses the abundant ones, so the
# threefold spread in epithelial content reads as a tight cluster. Square
# root sits between the two and, unlike log, can show zero.
p1B <- ggplot(compB, aes(ct_lab, proportion)) +
  geom_boxplot(aes(fill = comp), width = 0.55, outlier.shape = NA,
               colour = INK, linewidth = 1.2, alpha = 0.15) +
  geom_jitter(aes(fill = comp), shape = 21, colour = INK, stroke = 0.7,
              size = 7.0, alpha = 0.9, width = 0.12, height = 0) +
  scale_fill_manual(values = COMPARTMENT_COLS, guide = "none") +
  # Relabel at the axis only. COMPARTMENT_3 keys on "Malignant cell", so
  # renaming the factor level itself would break the collapse.
  scale_x_discrete(labels = function(x)
    ifelse(x %in% c("Malignant cell", "Malignant"), "Epithelial cell", x)) +
  # Fold range above each box. clip = "off" below lets the labels sit in
  # the top margin instead of competing with the points.
  geom_text(data = compB_fold, inherit.aes = FALSE,
            aes(x = ct_lab, y = 0.90, label = lab),
            size = 17, colour = INK, fontface = "bold") +
  scale_y_sqrt(breaks = c(0, 0.01, 0.05, 0.1, 0.25, 0.5),
               labels = c("0", "0.01", "0.05", "0.10", "0.25", "0.50")) +
  coord_cartesian(ylim = c(0, 0.62), clip = "off") +
  base_theme() +
  theme(axis.text.x = element_text(size = 40, colour = INK, angle = 90,
                                   hjust = 1, vjust = 0.5),
        axis.text.y = element_text(size = 44, colour = INK),
        # Thicker lines so they survive being scaled down in assembly.
        panel.border = element_rect(fill = NA, colour = INK, linewidth = 2.0),
        axis.line    = element_line(linewidth = 2.0, colour = INK),
        axis.ticks   = element_line(linewidth = 2.0, colour = INK),
        axis.ticks.length = unit(6, "pt"),
        # Large top margin holds the fold-range labels.
        plot.margin = margin(110, 50, 40, 50),
        plot.title = element_blank()) +
  labs(x = NULL, y = NULL)

# Fixed seed so the jittered point positions are the same on every run.
set.seed(1)
save_png(p1B, paste0(out_prefix, "B"), 22.0, 11.5)

# ============================================================
# Panel C: compartment content against subtype probability, both builds
#
# The left column on its own shows that composition tracks subtype
# probability, which is a correlation. Running the same three regressions
# on the epithelial-only probabilities, over the same patients and the
# same counted proportions, turns it into a controlled comparison: the
# only thing that changed is which cells were in the mixture. R2
# collapsing in the right-hand column is the claim.
#
# The x axis is the whole-tumor composition in BOTH columns. The
# epithelial-only build has no stromal or immune content by construction,
# so plotting its own composition would be plotting a constant. The
# question is whether a tumor's composition still predicts its subtype
# probability once those cells are removed.
#
# Compartments rather than single cell types, matching the strip in
# panel D. It also avoids resting the immune row on one population:
# monocyte alone is flat against IMR in these tumors (R2 = 0.01) while
# total immune content is not. All 36 cell type and subtype pairs are in
# Fig. S2.
# ============================================================

# Compartment paired with the subtype it tracks, one row of the panel each.
PAIRS <- list(
  c("Stromal",   "MES"),
  c("Immune",    "IMR"),
  c("Malignant", "DIF")
)
# Row names used in the output tables (the row strip itself is not drawn).
ROW_LABEL <- c(Stromal = "Stromal", Immune = "Immune",
               Malignant = "Epithelial")

# Join each patient's whole-tumor compartment proportion to that patient's
# probability for the paired subtype, from the given build.
pair_with_subtype <- function(prob_tab, build_label) {
  bind_rows(lapply(PAIRS, function(pr) {
    comp3 %>%
      filter(comp == pr[1]) %>%
      transmute(donor, proportion, ct_lab = pr[1]) %>%
      left_join(
        prob_tab %>%
          filter(donor %in% shared) %>%
          transmute(donor, subtype = as.character(subtype), prob) %>%
          filter(subtype == pr[2]),
        by = "donor")
  })) %>%
    filter(is.finite(proportion), is.finite(prob)) %>%
    mutate(build = build_label)
}

pC <- bind_rows(
  pair_with_subtype(nat_p, BUILD_LEVELS[1]),
  pair_with_subtype(epi_p, BUILD_LEVELS[2])
)
row_levels <- unname(ROW_LABEL[sapply(PAIRS, `[`, 1)])
pC$facet_lab <- factor(unname(ROW_LABEL[pC$ct_lab]), levels = row_levels)
pC$ct_lab    <- factor(pC$ct_lab, levels = COMPARTMENT_LEVELS)
pC$build     <- factor(pC$build, levels = BUILD_LEVELS)

# Point fill follows what is in the mixture, not what is on x. In the
# whole-tumor column that is the compartment the row is about; in the
# epithelial-only column every mixture is epithelial cells, so the whole
# column carries the epithelial color.
pC$fill_group <- factor(
  ifelse(pC$build == BUILD_LEVELS[1], as.character(pC$ct_lab), "Malignant"),
  levels = COMPARTMENT_LEVELS)

# Ordinary least squares, probability on proportion, for each of the six
# panels. p values are for the slope, BH-adjusted across the six.
pC_stats <- pC %>%
  group_by(build, facet_lab, ct_lab) %>%
  summarise(n  = n(),
            r2 = summary(lm(prob ~ proportion))$r.squared,
            p  = summary(lm(prob ~ proportion))$coefficients[2, 4],
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         lab   = sprintf("R\u00B2 = %.3f", r2))

cat("\n=== SUBTYPE PROBABILITY vs COUNTED COMPARTMENT PROPORTION ===\n")
cat("  same patients, same counted proportions, both builds\n\n")
print(as.data.frame(pC_stats %>%
        transmute(build, compartment = facet_lab, n,
                  r2 = round(r2, 3), p = signif(p, 3),
                  p_adj = signif(p_adj, 3))),
      row.names = FALSE)

# The sentence the panel supports, as numbers: R2 in each build and how
# much was lost when the non-epithelial cells were removed.
r2_drop <- pC_stats %>%
  select(build, facet_lab, r2) %>%
  pivot_wider(names_from = build, values_from = r2) %>%
  as.data.frame()
names(r2_drop)[match(BUILD_LEVELS, names(r2_drop))] <-
  c("whole_tumor", "epithelial")
r2_drop$drop <- r2_drop$whole_tumor - r2_drop$epithelial

cat("\n=== VARIANCE EXPLAINED, LOST ===\n\n")
print(as.data.frame(r2_drop %>%
        mutate(across(where(is.numeric), ~ round(.x, 3)))),
      row.names = FALSE)

fwrite(pC_stats, paste0(out_prefix, "C_stats.tsv"), sep = "\t")
fwrite(pC,       paste0(out_prefix, "C_values.tsv"), sep = "\t")
fwrite(r2_drop,  paste0(out_prefix, "C_r2_drop.tsv"), sep = "\t")

# Two x ticks per column, the midpoint and the top. The top is rounded
# down to a value that sits inside the panel so its label is not
# clipped; zero is dropped because the panel border already marks it.
# Three labels ran into each other at the boundary between columns.
two_ticks <- function(lims) {
  hi <- max(lims, na.rm = TRUE)
  if (!is.finite(hi) || hi <= 0) return(c(0.5, 1))
  top <- if (hi > 0.9) 1.0 else if (hi > 0.4) floor(hi * 10) / 10 else
         floor(hi * 20) / 20
  if (!is.finite(top) || top <= 0) top <- hi
  c(top / 2, top)
}

p1C <- ggplot(pC, aes(proportion, prob)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = INK,
              linetype = "dashed", linewidth = 1.6) +
  geom_point(aes(fill = fill_group), shape = 21, colour = INK,
             stroke = 0.7, size = 12.0, alpha = 0.9) +
  # R2 label in the top right of each panel: bold above R2_BOLD, plain
  # grey at or below it, the convention used in every figure.
  geom_label(data = pC_stats %>% filter(r2 > R2_BOLD), inherit.aes = FALSE,
             aes(x = Inf, y = Inf, label = lab),
             hjust = 1.05, vjust = 1.15, size = 20, colour = INK,
             fontface = "bold", fill = "white", alpha = 0.85,
             label.size = 0) +
  geom_label(data = pC_stats %>% filter(r2 <= R2_BOLD), inherit.aes = FALSE,
             aes(x = Inf, y = Inf, label = lab),
             hjust = 1.05, vjust = 1.15, size = 20, colour = "grey45",
             fontface = "plain", fill = "white", alpha = 0.85,
             label.size = 0) +
  scale_fill_manual(values = COMPARTMENT_COLS, guide = "none") +
  # Rows are the compartment, columns the build. The row strip is hidden:
  # the y axis is a subtype probability, and a compartment name beside it
  # reads as if it were the y variable. The subtype is written in per row
  # when the figure is assembled, and the compartment is carried by the
  # point color.
  facet_grid(facet_lab ~ build, scales = "free_x") +
  coord_cartesian(ylim = c(0, 1)) +
  scale_x_continuous(breaks = two_ticks,
                     expand = expansion(mult = c(0.07, 0.11)),
                     labels = label_number(accuracy = 0.01)) +
  scale_y_continuous(breaks = c(0, .25, .5, .75, 1), limits = c(0, 1),
                     expand = c(0, 0), labels = label_number(accuracy = 0.01)) +
  base_theme() +
  theme(aspect.ratio = 1.15,
        axis.text   = element_text(size = 56, colour = INK),
        strip.text.x = element_text(size = 70, colour = INK,
                                    lineheight = 0.9,
                                    margin = margin(8, 8, 16, 8)),
        strip.text.y = element_blank(),
        panel.spacing.y = unit(7.0, "lines"),
        panel.spacing.x = unit(6.5, "lines"),
        # Thicker lines so they survive being scaled down in assembly.
        panel.border = element_rect(fill = NA, colour = INK, linewidth = 2.0),
        axis.line    = element_line(linewidth = 2.0, colour = INK),
        axis.ticks   = element_line(linewidth = 2.0, colour = INK),
        axis.ticks.length = unit(6, "pt"),
        # Generous outer margin: at 56 pt the outermost tick labels and the
        # two-line column headers otherwise clip on export.
        plot.margin = margin(40, 50, 40, 50),
        plot.title = element_blank()) +
  labs(x = NULL, y = NULL)

save_png(p1C, paste0(out_prefix, "C"), 20.5, 32.5)

# ============================================================
# Panel D: composition strip and subtype probabilities per patient
#
# Four stacked rows: whole-tumor composition strip, whole-tumor subtype
# probabilities, epithelial-only strip (all epithelial), epithelial-only
# probabilities. Built in the same layout as Fig. 2D.
#
# Patients are ordered by whole-tumor call, and within a call with
# retained patients first. The grey shading marks patients whose
# epithelial-only call matches their whole-tumor call, the same use of
# shading as Fig. 2D and 2E: samples the manipulation did not move.
# ============================================================

# Mean probability per patient per subtype per build, with a normal 95%
# CI across the 10 replicates.
stack_df <- bind_rows(
  nat %>% filter(donor %in% shared) %>% mutate(panel = "Whole tumor"),
  epi %>% filter(donor %in% shared) %>% mutate(panel = "Epithelial cells only")
) %>%
  distinct(panel, id, subtype, .keep_all = TRUE) %>%
  group_by(panel, subtype, donor) %>%
  summarise(n = n(), mean = mean(values_ov),
            se = sd(values_ov) / sqrt(n()), .groups = "drop") %>%
  mutate(lo = pmax(0, mean - 1.96 * se), hi = pmin(1, mean + 1.96 * se))

# Patient order along x.
ord_tab <- paired %>%
  mutate(native_call = factor(native_call, levels = subtype_levels)) %>%
  arrange(native_call, desc(switched), desc(native_top))
ord <- c(ord_tab$donor, setdiff(unique(stack_df$donor), ord_tab$donor))

# "SPECTRUM-OV-045" is shortened to "OV-045" for the axis.
short <- function(x) sub("^SPECTRUM-OV-", "OV-", x)
stack_df$donor <- factor(short(stack_df$donor), levels = short(ord))
stack_df$panel <- factor(stack_df$panel,
                         levels = c("Whole tumor", "Epithelial cells only"))

# x extent of each shaded band (one per retained patient).
grp <- ord_tab %>%
  mutate(pos = row_number()) %>%
  filter(!switched) %>%
  transmute(xmin = pos - 0.5, xmax = pos + 0.5)

cat("\n=== CALL RETAINED WITHOUT THE NON-EPITHELIAL CELLS ===\n")
print(as.data.frame(ord_tab %>% group_by(native_call) %>%
        summarise(n = n(), retained = sum(!switched), .groups = "drop")),
      row.names = FALSE)
cat(sprintf("\n  %d of %d patients keep their call\n\n",
            sum(!ord_tab$switched), nrow(ord_tab)))
fwrite(stack_df, paste0(out_prefix, "D_values.tsv"), sep = "\t")

# Composition strips. The epithelial-only strip is 100% epithelial for
# every patient by construction.
strip_all <- bind_rows(
  comp3 %>% mutate(panel = "Whole tumor"),
  data.frame(donor = unique(comp3$donor), comp = "Malignant",
             proportion = 1, panel = "Epithelial cells only")
) %>%
  mutate(donor = factor(short(donor), levels = levels(stack_df$donor)),
         comp  = factor(comp, levels = COMPARTMENT_LEVELS),
         panel = factor(panel,
                        levels = c("Whole tumor", "Epithelial cells only")))
fwrite(strip_all, paste0(out_prefix, "D_strip.tsv"), sep = "\t")

# Probability dots, drawn once on the full data and then subset per build
# in panel_one(), so both builds share every scale and setting.
p_dots <- ggplot(stack_df, aes(donor, mean, colour = subtype, fill = subtype)) +
  geom_rect(data = grp, inherit.aes = FALSE,
            aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1),
            fill = "grey50", alpha = 0.12) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.30, linewidth = 0.85) +
  geom_point(size = 7.0, shape = 21, stroke = 0.8, colour = INK) +
  scale_color_manual(values = subtype_colors, breaks = subtype_levels,
                     drop = FALSE, guide = "none") +
  scale_fill_subtype() +
  coord_cartesian(ylim = c(0, 1)) +
  scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0)) +
  base_theme() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1,
                                   size = 30, colour = INK),
        axis.text.y = element_text(size = 38, colour = INK),
        legend.position = "right", legend.title = element_blank(),
        legend.text = element_text(size = 34, colour = INK),
        legend.key = element_blank()) +
  guides(fill = guide_legend(override.aes = list(size = 8))) +
  labs(x = NULL, y = NULL)

# One composition strip. The build name sits on the strip as its title,
# so the strip reads as part of the panel below it rather than a plot of
# its own.
strip_one <- function(which_panel) {
  ggplot(strip_all %>% filter(panel == which_panel),
         aes(donor, proportion, fill = comp)) +
    geom_col(width = 0.92, colour = INK, linewidth = 0.35) +
    scale_fill_manual(values = COMPARTMENT_COLS, name = NULL) +
    scale_y_continuous(limits = c(0, 1), expand = c(0, 0), breaks = NULL) +
    coord_cartesian(expand = FALSE) +
    base_theme() +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          plot.title = element_text(size = 40, hjust = 0.5, face = "plain",
                                    colour = INK, margin = margin(0, 0, 8, 0)),
          plot.margin = margin(8, 14, 14, 12),
          legend.position = "right",
          legend.text = element_text(size = 30, colour = INK),
          legend.key = element_blank()) +
    labs(x = NULL, y = NULL, title = which_panel)
}

# One row of probability dots. Patient labels are shown only on the
# bottom row.
panel_one <- function(which_panel, show_x) {
  p <- p_dots %+% (stack_df %>% filter(panel == which_panel)) +
    theme(plot.margin = margin(10, 14, 8, 12))
  if (!show_x)
    p <- p + theme(axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
  p
}

p1D <- (strip_one("Whole tumor") /
        panel_one("Whole tumor", FALSE) /
        strip_one("Epithelial cells only") /
        panel_one("Epithelial cells only", TRUE)) +
  plot_layout(heights = c(0.12, 1, 0.12, 1), guides = "collect")

save_png(p1D, paste0(out_prefix, "D"), 24.5, 16.0)

# ============================================================
# Compositional range against primary tumors (no panel)
#
# Written only when --primary_merged is given. Compares the counted range
# in these 39 patients with the inferred range in the primary cohorts, the
# comparison Fig. S4 shows.
# ============================================================

# Cell type name -> column in the primary merged file.
DISPLAY_TO_BULK <- c(
  "Malignant cell"   = "malignant",
  "Fibroblast"       = "fibroblast",
  "Monocyte"         = "monocyte",
  "T cell"           = "T cell",
  "B cell"           = "B cell",
  "Dendritic cell"   = "dendritic cell",
  "Mast cell"        = "mast cell",
  "Plasma cell"      = "plasma cell",
  "Endothelial cell" = "endothelial cell"
)

if (!is.null(primary_in) && file.exists(primary_in)) {
  pm <- as.data.frame(fread(primary_in))

  # Reconstituted tumors: min, median, max of counted proportion.
  cmp <- comp_all %>%
    group_by(ct_lab) %>%
    summarise(sc_min = min(proportion), sc_med = median(proportion),
              sc_max = max(proportion), .groups = "drop")

  # Primary tumors: 5th, 50th, 95th percentile of inferred proportion.
  prim <- lapply(cmp$ct_lab, function(lab) {
    b <- DISPLAY_TO_BULK[[lab]]
    if (is.null(b) || is.na(b) || !(b %in% names(pm)))
      return(data.frame(ct_lab = lab, primary_p05 = NA_real_,
                        primary_med = NA_real_, primary_p95 = NA_real_))
    v <- suppressWarnings(as.numeric(pm[[b]]))
    v <- v[is.finite(v)]
    data.frame(ct_lab = lab,
               primary_p05 = unname(quantile(v, 0.05)),
               primary_med = median(v),
               primary_p95 = unname(quantile(v, 0.95)))
  })
  cmp <- cmp %>% left_join(bind_rows(prim), by = "ct_lab") %>% arrange(sc_med)

  cat("\n=== COUNTED RANGE vs PRIMARY TUMORS ===\n")
  cat("  reconstituted: min / median / max of counted proportions\n")
  cat("  primary: 5th / median / 95th percentile of inferred proportions\n\n")
  print(as.data.frame(cmp %>% mutate(across(where(is.numeric), ~ round(.x, 3)))),
        row.names = FALSE)
  fwrite(cmp, paste0(out_prefix, "_range.tsv"), sep = "\t")
} else if (!is.null(primary_in)) {
  message("[RANGE] ", primary_in, " not found; range table skipped.")
}

cat("\n[NOTE] Panel A, the schematic, is drawn by hand.\n\n")