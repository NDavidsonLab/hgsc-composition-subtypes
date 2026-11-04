#!/usr/bin/env Rscript
# ============================================================
# Figure 1: the subtype call depends on which cells are in the mixture
#
# Composition here is counted, not set and not inferred. Tumours are
# reconstituted from their own annotated single cells, so every
# proportion comes from the cell labels rather than from deconvolution.
#
# Two builds of the same patients:
#
#   native      all annotated cells, at that patient's own composition
#   epithelial  the same patients, epithelial cells only
#
# Panels, named for their place in the figure:
#
#   Fig1B  counted proportions of all nine compartments, one point per
#          patient, with the between-patient fold range above each
#   Fig1C  three compartments against the subtype each tracks, in both
#          builds; R2 falls when the non-epithelial cells are removed
#   Fig1D  composition strip and subtype probabilities per patient,
#          whole tumour above epithelial-only, shaded where the call is
#          retained
#
# Panel A, the schematic, is drawn by hand.
#
# PNG only, at 300 dpi. The PDF and TIFF versions were never opened and
# tripled the write time on the two large panels.
#
# Also written, with no panel attached:
#
#   Fig1_range.tsv         counted compositional range against the range
#                          primary tumours occupy, for Fig. S4
#   Fig1_paired_calls.tsv  per patient, both calls with their margins,
#                          for Fig. S3
#   Fig1C_r2_drop.tsv      variance explained in each build, and the loss
#
# Usage:
#   Rscript 01_fig1_mixture.R \
#     --native_merged     results/simulation/subtypes_native.csv \
#     --epithelial_merged results/simulation/subtypes_epithelial.csv \
#     --out_prefix        results/Fig1_mixture/Fig1 \
#     [--primary_merged   data_local/deconvolution/merged/merged_ALL.csv] \
#     [--donor_subset     data_local/simulation/specificity_q50/metadata_df.csv]
#
# Each subtype table is self-contained: one row per mixture per
# compartment per subtype, carrying the composition the mixture was built
# at, what was varied to build it, the call and its margin. The design
# metadata used to arrive as a separate file joined on a positional id,
# which is a place the wrong donor can be attached to the wrong mixture
# without anything failing.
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
# plot_helpers.R may sit beside this script or one level up in scripts/
.helpers <- c(file.path(get_script_dir(), "plot_helpers.R"),
              file.path(dirname(get_script_dir()), "plot_helpers.R"))
.hit <- .helpers[file.exists(.helpers)]
if (!length(.hit))
  stop("plot_helpers.R not found in ",
       paste(unique(dirname(.helpers)), collapse = " or "))
source(.hit[1])

INK <- "grey20"

# Reference labels are not the names used in the paper.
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

# Nine compartments collapsed to three, in the colours used for the Fig. 4D
# arrows. Endothelial cells go with stroma: they are neither malignant nor
# immune, and the legend says so.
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
COMPARTMENT_COLS <- c(Malignant = "#CC79A7",
                      Stromal   = "#C9A000",
                      Immune    = "#0072B2")

# display name -> column in the primary merged file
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

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}

nat_merged   <- opt("native_merged")
epi_merged   <- opt("epithelial_merged")
primary_in   <- opt("primary_merged", NULL)
donor_subset <- opt("donor_subset", NULL)
out_prefix   <- opt("out_prefix", "Fig1")

if (is.null(nat_merged) || is.null(epi_merged))
  stop("Both --native_merged and --epithelial_merged are required.")
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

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

# PNG at 300 dpi is what the assembled figure uses. Writing PDF and TIFF
# as well tripled the time on the two large panels, for files nothing
# opened.
save_png <- function(p, base, w, h) {
  ggsave(paste0(base, ".png"), p, width = w, height = h,
         units = "in", dpi = 300)
  message("[SAVE] ", base, ".png")
}

# ------------------------------------------------------------
# Load
#
# donor arrives in the file now rather than being joined in from a
# metadata table on a positional id.
# ------------------------------------------------------------
load_design <- function(merged_path, label) {
  if (!file.exists(merged_path)) stop("Not found: ", merged_path)

  m <- as.data.frame(fread(merged_path))

  miss <- setdiff(c("id", "subtype", "values_ov", "donor"), names(m))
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

per_patient <- function(d) {
  d %>% distinct(id, subtype, .keep_all = TRUE) %>%
    group_by(donor, subtype) %>%
    summarise(prob = mean(values_ov), n_rep = n(), .groups = "drop")
}
nat_p <- per_patient(nat)
epi_p <- per_patient(epi)

call_of <- function(d) {
  d %>% group_by(donor) %>%
    summarise(call = as.character(subtype)[which.max(prob)],
              top = max(prob),
              margin = max(prob) - sort(prob, decreasing = TRUE)[2],
              .groups = "drop")
}
nat_call <- call_of(nat_p) %>% rename(native_call = call, native_top = top,
                                      native_margin = margin)
epi_call <- call_of(epi_p) %>% rename(epi_call = call, epi_top = top,
                                      epi_margin = margin)

shared <- intersect(nat_call$donor, epi_call$donor)
if (!length(shared)) stop("No donors shared between the two designs.")

# Restrict to another design's patients, so Figure 1 and Figure 2D
# describe the same people.
if (!is.null(donor_subset)) {
  if (!file.exists(donor_subset)) stop("Not found: ", donor_subset)
  ds <- tryCatch(as.data.frame(fread(donor_subset)), error = function(e) NULL)
  keep_donors <- if (!is.null(ds) && "donor" %in% names(ds))
    unique(as.character(ds$donor)) else unique(trimws(readLines(donor_subset)))
  keep_donors <- keep_donors[!is.na(keep_donors) & keep_donors != ""]
  before <- length(shared)
  shared <- intersect(shared, keep_donors)
  message("[SUBSET] ", length(shared), " of ", before, " patients retained")
  if (!length(shared))
    stop("No donors left after --donor_subset. The two designs probably use ",
         "different identifier columns: check --donor_col against ",
         "--patient_col in simulate_designs.py.")
}
message("[PAIR] ", length(shared), " donors in both designs")

paired <- nat_call %>% filter(donor %in% shared) %>%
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
# Counted composition, per patient
# ------------------------------------------------------------
comp_all <- nat %>%
  filter(donor %in% shared) %>%
  distinct(id, cell_type, .keep_all = TRUE) %>%
  group_by(donor, cell_type) %>%
  summarise(proportion = mean(cell_type_proportion), .groups = "drop") %>%
  filter(is.finite(proportion)) %>%
  mutate(ct_lab = display_focal(as.character(cell_type)))

comp3 <- comp_all %>%
  mutate(comp = unname(COMPARTMENT_3[as.character(ct_lab)])) %>%
  filter(!is.na(comp)) %>%
  group_by(donor, comp) %>%
  summarise(proportion = sum(proportion), .groups = "drop") %>%
  group_by(donor) %>% mutate(proportion = proportion / sum(proportion)) %>%
  ungroup()

# ------------------------------------------------------------
# The three compartment-subtype pairings
#
# Compartments rather than individual cell types, matching the strip in
# panel D. It also avoids resting the immune row on one population:
# monocyte alone is flat against IMR in these tumours (R2 = 0.01) while
# total immune content is not.
# ------------------------------------------------------------
A2_PAIRS <- list(
  c("Stromal",   "MES"),
  c("Immune",    "IMR"),
  c("Malignant", "DIF")
)
A2_HEADER <- c("Stromal" = "Stromal", "Immune" = "Immune",
               "Malignant" = "Epithelial")

prob_wide <- nat_p %>% filter(donor %in% shared) %>%
  transmute(donor, subtype = as.character(subtype), prob)

a2 <- bind_rows(lapply(A2_PAIRS, function(pr) {
  comp3 %>% filter(comp == pr[1]) %>%
    transmute(donor, proportion, ct_lab = pr[1]) %>%
    left_join(prob_wide %>% filter(subtype == pr[2]), by = "donor")
})) %>% filter(is.finite(proportion), is.finite(prob))

a2_levels <- unname(A2_HEADER[sapply(A2_PAIRS, `[`, 1)])
a2$facet_lab <- factor(unname(A2_HEADER[as.character(a2$ct_lab)]),
                       levels = a2_levels)
a2$ct_lab <- factor(a2$ct_lab, levels = c("Malignant", "Stromal", "Immune"))

a2_stats <- a2 %>% group_by(facet_lab, ct_lab) %>%
  summarise(n = n(),
            r2 = summary(lm(prob ~ proportion))$r.squared,
            p  = summary(lm(prob ~ proportion))$coefficients[2, 4],
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         lab = sprintf("R\u00B2 = %.3f", r2))

cat("\n=== SUBTYPE PROBABILITY vs COUNTED COMPARTMENT PROPORTION ===\n")
print(as.data.frame(a2_stats %>%
        transmute(compartment = facet_lab, n, r2 = round(r2, 3),
                  p = signif(p, 3), p_adj = signif(p_adj, 3))),
      row.names = FALSE)
fwrite(a2_stats, paste0(out_prefix, "C_stats_wholetumor.tsv"), sep = "\t")
fwrite(a2,       paste0(out_prefix, "C_values_wholetumor.tsv"), sep = "\t")

# Two ticks per panel, the midpoint and the top, with the top rounded to a
# value that sits inside the panel so the last label is not clipped. Zero
# is dropped: the panel border already marks the origin.
three_ticks_a2 <- function(lims) {
  hi <- max(lims, na.rm = TRUE)
  if (!is.finite(hi) || hi <= 0) return(c(0.5, 1))
  top <- if (hi > 0.9) 1.0 else if (hi > 0.4) floor(hi * 10) / 10 else
         floor(hi * 20) / 20
  if (!is.finite(top) || top <= 0) top <- hi
  c(top / 2, top)
}

# The whole-tumour column alone was a panel in an earlier layout. It is
# now the left half of Fig 1C, so the statistics above are kept and no
# panel is drawn from them.

# ============================================================
# Panel C: both builds
#
# The scatter on its own shows that composition tracks the subtype
# probability, which is a correlation. Running the same three regressions
# on the epithelial-only probabilities, over the same patients and the
# same counted proportions, turns it into a controlled comparison: the
# only thing that changed is which cells were in the mixture. R2
# collapsing in the right-hand column is the claim.
#
# Note the x axis is the whole-tumour composition in BOTH columns. The
# epithelial-only build has no stromal or immune content by
# construction, so plotting its own composition would be plotting a
# constant. The question is whether a tumour's composition still
# predicts its subtype probability once those cells are removed.
# ============================================================

build_a2 <- function(prob_tab, build_label) {
  bind_rows(lapply(A2_PAIRS, function(pr) {
    comp3 %>%
      filter(comp == pr[1]) %>%
      transmute(donor, proportion, ct_lab = pr[1]) %>%
      left_join(
        prob_tab %>%
          filter(donor %in% shared) %>%
          transmute(donor, subtype = as.character(subtype), prob) %>%
          filter(subtype == pr[2]),
        by = "donor"
      )
  })) %>%
    filter(is.finite(proportion), is.finite(prob)) %>%
    mutate(build = build_label)
}

BUILD_LEVELS <- c("Whole tumor", "Epithelial\ncells only")

a2_both <- bind_rows(
  build_a2(nat_p, BUILD_LEVELS[1]),
  build_a2(epi_p, BUILD_LEVELS[2])
)

a2_levels_b <- unname(A2_HEADER[sapply(A2_PAIRS, `[`, 1)])
a2_both$facet_lab <- factor(unname(A2_HEADER[as.character(a2_both$ct_lab)]),
                            levels = a2_levels_b)
a2_both$ct_lab <- factor(a2_both$ct_lab,
                         levels = c("Malignant", "Stromal", "Immune"))
a2_both$build <- factor(a2_both$build, levels = BUILD_LEVELS)

# Point fill follows what is in the mixture, not what is on x. In the
# whole-tumour column that is the compartment the row is about; in the
# epithelial-only column every mixture is malignant cells, so the whole
# column carries the malignant colour.
a2_both$fill_group <- factor(
  ifelse(a2_both$build == BUILD_LEVELS[1],
         as.character(a2_both$ct_lab), "Malignant"),
  levels = c("Malignant", "Stromal", "Immune"))

a2_both_stats <- a2_both %>%
  group_by(build, facet_lab, ct_lab) %>%
  summarise(n  = n(),
            r2 = summary(lm(prob ~ proportion))$r.squared,
            p  = summary(lm(prob ~ proportion))$coefficients[2, 4],
            .groups = "drop") %>%
  mutate(p_adj = p.adjust(p, method = "BH"),
         lab   = sprintf("R\u00B2 = %.3f", r2))

cat("\n=== SUBTYPE PROBABILITY vs COUNTED COMPARTMENT PROPORTION ===\n")
cat("  same patients, same counted proportions, both builds\n\n")
print(as.data.frame(a2_both_stats %>%
        transmute(build, compartment = facet_lab, n,
                  r2 = round(r2, 3), p = signif(p, 3),
                  p_adj = signif(p_adj, 3))),
      row.names = FALSE)

# The sentence the panel is meant to support, stated as a number so it
# can go straight into the results text.
r2_drop <- a2_both_stats %>%
  select(build, facet_lab, r2) %>%
  tidyr::pivot_wider(names_from = build, values_from = r2) %>%
  as.data.frame()
names(r2_drop)[match(BUILD_LEVELS, names(r2_drop))] <-
  c("whole_tumor", "epithelial")
r2_drop$drop <- r2_drop$whole_tumor - r2_drop$epithelial
cat("\n=== VARIANCE EXPLAINED, LOST ===\n\n")
print(as.data.frame(r2_drop %>%
        mutate(across(where(is.numeric), ~ round(.x, 3)))),
      row.names = FALSE)

fwrite(a2_both_stats, paste0(out_prefix, "C_stats.tsv"), sep = "\t")
fwrite(a2_both,       paste0(out_prefix, "C_values.tsv"), sep = "\t")
fwrite(r2_drop,       paste0(out_prefix, "C_r2_drop.tsv"), sep = "\t")

p1C <- ggplot(a2_both, aes(proportion, prob)) +
  geom_smooth(method = "lm", se = FALSE, colour = INK,
              linetype = "dashed", linewidth = 1.6) +
  geom_point(aes(fill = fill_group), shape = 21, colour = INK,
             stroke = 0.7, size = 12.0, alpha = 0.9) +
    # Bold only where R2 > 0.195, the convention used in every figure.
  # Labels below the threshold are drawn plain and grey, as in Fig. S2.
  geom_label(data = a2_both_stats %>% filter(r2 > 0.195), inherit.aes = FALSE,
             aes(x = Inf, y = Inf, label = lab),
             hjust = 1.05, vjust = 1.15, size = 20, colour = INK,
             fontface = "bold", fill = "white", alpha = 0.85,
             label.size = 0) +
  geom_label(data = a2_both_stats %>% filter(r2 <= 0.195), inherit.aes = FALSE,
             aes(x = Inf, y = Inf, label = lab),
             hjust = 1.05, vjust = 1.15, size = 20, colour = "grey45",
             fontface = "plain", fill = "white", alpha = 0.85,
             label.size = 0) +
  scale_fill_manual(values = COMPARTMENT_COLS, guide = "none") +
  # Rows are the compartment, columns the build. The compartment strip
  # sits on the right, not on the left: the y axis is a subtype
  # probability, and a compartment name in the y-title slot reads as if
  # it were the y variable. The left margin is left empty so the subtype
  # can be written in per row.
  facet_grid(facet_lab ~ build, scales = "free_x") +
  coord_cartesian(ylim = c(0, 1)) +
  # two x ticks per panel. The columns sit close enough that three
  # labels run into each other at the panel boundary.
  scale_x_continuous(breaks = three_ticks_a2,
                     expand = expansion(mult = c(0.07, 0.11)),
                     labels = label_number(accuracy = 0.01)) +
  scale_y_continuous(breaks = c(0, .25, .5, .75, 1), limits = c(0, 1),
                     expand = c(0, 0), labels = label_number(accuracy = 0.01)) +
  base_theme() +
  theme(aspect.ratio = 1.15,
        axis.text   = element_text(size = 56, colour = INK),
        # Column headers only. The compartment on x is carried by the
        # point colour and named in the legend, not by a row strip.
        strip.text.x = element_text(size = 70, colour = INK,
                                    lineheight = 0.9,
                                    margin = margin(8, 8, 16, 8)),
        strip.text.y = element_blank(),
        panel.spacing.y = unit(7.0, "lines"),
        panel.spacing.x = unit(6.5, "lines"),
        # base_theme draws these at 0.6, which reads as a hairline once
        # the panels are scaled down into the assembled figure.
        panel.border = element_rect(fill = NA, colour = INK, linewidth = 2.0),
        axis.line    = element_line(linewidth = 2.0, colour = INK),
        axis.ticks   = element_line(linewidth = 2.0, colour = INK),
        axis.ticks.length = unit(6, "pt"),
        # Generous outer margin: at 56pt the outermost tick labels and
        # the two-line column headers otherwise sit hard against the
        # canvas edge and clip on export.
        plot.margin = margin(40, 50, 40, 50),
        plot.title = element_blank()) +
  labs(x = NULL, y = NULL)

save_png(p1C, paste0(out_prefix, "C"), 20.5, 32.5)

# ------------------------------------------------------------
# Panel D: composition strip and subtype probability per patient
#
# Built in the grammar of Fig. 2D. Patients are ordered by whole-tumour
# call, and the wash marks the patients whose epithelial-only call
# matches it, the same convention Fig. 2D and 2E use to mark the samples
# a manipulation does not move.
# ------------------------------------------------------------
stack_df <- bind_rows(
  nat %>% filter(donor %in% shared) %>% mutate(panel = "Whole tumor"),
  epi %>% filter(donor %in% shared) %>% mutate(panel = "Epithelial cells only")
) %>%
  distinct(panel, id, subtype, .keep_all = TRUE) %>%
  group_by(panel, subtype, donor) %>%
  summarise(n = n(), mean = mean(values_ov),
            se = sd(values_ov) / sqrt(n()), .groups = "drop") %>%
  mutate(lo = pmax(0, mean - 1.96 * se), hi = pmin(1, mean + 1.96 * se))

ord_tab <- paired %>%
  mutate(native_call = factor(native_call, levels = subtype_levels)) %>%
  arrange(native_call, desc(switched), desc(native_top))
ord <- c(ord_tab$donor, setdiff(unique(stack_df$donor), ord_tab$donor))

short <- function(x) sub("^SPECTRUM-OV-", "OV-", x)
stack_df$donor <- factor(short(stack_df$donor), levels = short(ord))
stack_df$panel <- factor(stack_df$panel,
                         levels = c("Whole tumor", "Epithelial cells only"))

grp <- ord_tab %>% mutate(pos = row_number()) %>% filter(!switched) %>%
  transmute(xmin = pos - 0.5, xmax = pos + 0.5)

cat("\n=== CALL RETAINED WITHOUT THE NON-EPITHELIAL CELLS ===\n")
print(as.data.frame(ord_tab %>% group_by(native_call) %>%
        summarise(n = n(), retained = sum(!switched), .groups = "drop")),
      row.names = FALSE)
cat(sprintf("\n  %d of %d patients keep their call\n\n",
            sum(!ord_tab$switched), nrow(ord_tab)))
fwrite(stack_df, paste0(out_prefix, "D_values.tsv"), sep = "\t")

strip_all <- bind_rows(
  comp3 %>% mutate(panel = "Whole tumor"),
  data.frame(donor = unique(comp3$donor), comp = "Malignant",
             proportion = 1, panel = "Epithelial cells only")
) %>%
  mutate(donor = factor(short(donor), levels = levels(stack_df$donor)),
         comp  = factor(comp, levels = c("Malignant", "Stromal", "Immune")),
         panel = factor(panel,
                        levels = c("Whole tumor", "Epithelial cells only")))
fwrite(strip_all, paste0(out_prefix, "D_strip.tsv"), sep = "\t")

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

# The panel title sits on the strip, so the strip reads as part of the
# panel it labels rather than as a plot of its own.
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

# ------------------------------------------------------------
# Panel B: counted composition across the cohort
#
# A distribution, one point per patient per cell type, rather than a
# per-patient stack. The per-patient view already appears as the strip in
# panel D; what is needed here is the range, which is what makes the
# question panel C asks worth asking.
#
# All nine annotated types, ordered by compartment and coloured by it, so
# the collapse used in the panels after it is visible without being
# asserted.
# ------------------------------------------------------------
compB <- comp_all %>%
  mutate(comp = unname(COMPARTMENT_3[as.character(ct_lab)])) %>%
  filter(!is.na(comp)) %>%
  group_by(donor) %>%
  mutate(proportion = proportion / sum(proportion)) %>%
  ungroup() %>%
  mutate(comp = factor(comp, levels = c("Malignant", "Stromal", "Immune")))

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

# One panel, all nine types, on a square-root axis. A linear axis flattens
# the six rare types against zero; a log axis makes them legible but then
# compresses the abundant ones, so the threefold spread in epithelial
# content reads as a tight cluster. Square root sits between the two: it
# lifts the rare types clear of the floor while leaving the abundant ones
# with visible spread, and unlike log it represents zero.
#
# How much does each type vary between patients? The 90th over the 10th
# percentile, printed above the panel. Scale-free, so a type present at
# half a percent and one present at half the tissue are comparable.
#
# The absolute span is the better statistic for what a bulk profile
# responds to, and it is written to the table below, but at two decimal
# places nine of them collide above the panel and the rare types all read
# 0.00. The fold-range is what fits.
compB_fold <- compB %>%
  group_by(ct_lab) %>%
  summarise(p10 = quantile(proportion, 0.10),
            p90 = quantile(proportion, 0.90),
            span = p90 - p10,
            fold = p90 / p10, .groups = "drop") %>%
  mutate(lab = sprintf("%.0f\u00D7", fold))

cat("\n=== BETWEEN-PATIENT SPREAD ===\n")
cat("  p10, p90, absolute span, and the p90/p10 fold-range\n\n")
print(as.data.frame(compB_fold %>%
        mutate(across(where(is.numeric), ~ signif(.x, 3)))),
      row.names = FALSE)
fwrite(compB_fold, paste0(out_prefix, "B_fold.tsv"), sep = "\t")

p1B <- ggplot(compB, aes(ct_lab, proportion)) +
  geom_boxplot(aes(fill = comp), width = 0.55, outlier.shape = NA,
               colour = INK, linewidth = 1.2, alpha = 0.15) +
  geom_jitter(aes(fill = comp), shape = 21, colour = INK, stroke = 0.7,
              size = 7.0, alpha = 0.9, width = 0.12, height = 0) +
  scale_fill_manual(values = COMPARTMENT_COLS, guide = "none") +
  # Relabelled at the axis only. COMPARTMENT_3 and COMPARTMENT_COLS key
  # on the reference's own name, so renaming the level itself would break
  # the collapse.
  scale_x_discrete(labels = function(x)
    ifelse(x %in% c("Malignant cell", "Malignant"), "Epithelial cell", x)) +
  # Placed above the panel, not inside it. clip = "off" lets the
  # annotation sit in the top margin rather than competing with the
  # points for space.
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
        panel.border = element_rect(fill = NA, colour = INK, linewidth = 2.0),
        axis.line    = element_line(linewidth = 2.0, colour = INK),
        axis.ticks   = element_line(linewidth = 2.0, colour = INK),
        axis.ticks.length = unit(6, "pt"),
        plot.margin = margin(110, 50, 40, 50),
        plot.title = element_blank()) +
  labs(x = NULL, y = NULL)

save_png(p1B, paste0(out_prefix, "B"), 22.0, 11.5)

# ------------------------------------------------------------
# Compositional range against primary tumours
#
# No panel in the main figure. Written out because a reviewer will ask
# whether these tumours resemble bulk ones, and the answer belongs in the
# supplement rather than in a reader's head.
# ------------------------------------------------------------
if (!is.null(primary_in) && file.exists(primary_in)) {
  pm <- as.data.frame(fread(primary_in))
  cmp <- comp_all %>% group_by(ct_lab) %>%
    summarise(sc_min = min(proportion), sc_med = median(proportion),
              sc_max = max(proportion), .groups = "drop")
  prim <- lapply(cmp$ct_lab, function(lab) {
    b <- DISPLAY_TO_BULK[[lab]]
    if (is.null(b) || is.na(b) || !(b %in% names(pm)))
      return(data.frame(ct_lab = lab, primary_p05 = NA_real_,
                        primary_med = NA_real_, primary_p95 = NA_real_))
    v <- suppressWarnings(as.numeric(pm[[b]])); v <- v[is.finite(v)]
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