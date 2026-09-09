#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 3: what the epithelial-only build does to
# classifier confidence
#
# One idea: consensusOV was trained on bulk tumours, all of which contain
# stroma and immune cells. A profile built from epithelial cells alone is
# outside that domain, and this figure asks whether the calls it returns
# should be read as subtype assignments at all.
#
# Panels:
#   A  call margin per patient, whole tumour against epithelial only,
#      identity line. Points below the line lost confidence when the
#      other cells were removed.
#   B  margin distribution in each build, split by the call made, so a
#      collapse concentrated in one subtype is visible
#
# The distribution of epithelial-only calls is not shown: it is the
# marginal of Fig. 1C's bottom row and can be counted there.
#
# Usage:
#   Rscript plot_SuppFig3_margins.R \
#     --native_merged     results/BuDDI_ConsensusOV_merged_native.csv \
#     --native_meta       2_outputs/native/metadata_df.csv \
#     --epithelial_merged results/BuDDI_ConsensusOV_merged_epithelial.csv \
#     --epithelial_meta   2_outputs/epithelial/metadata_df.csv \
#     --out_prefix        results/SuppFig3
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

INK <- "grey20"

args <- commandArgs(trailingOnly = TRUE)
opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}
nat_merged <- opt("native_merged")
nat_meta   <- opt("native_meta")
epi_merged <- opt("epithelial_merged")
epi_meta   <- opt("epithelial_meta")
out_prefix <- opt("out_prefix", "SuppFig3")

if (is.null(nat_merged) || is.null(epi_merged))
  stop("--native_merged and --epithelial_merged are required")
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

base_theme <- function(base = 38) {
  theme_classic(base_size = base) +
    theme(
      legend.position = "none",
      strip.background = element_blank(),
      strip.text  = element_text(size = base * 1.15, colour = INK,
                                 margin = margin(2, 4, 10, 4)),
      axis.text   = element_text(size = base * 1.05, colour = INK),
      axis.title  = element_blank(),
      axis.line   = element_line(linewidth = 1, colour = "black"),
      axis.ticks  = element_line(linewidth = 1, colour = "black"),
      axis.ticks.length = unit(3, "pt"),
      panel.border = element_rect(fill = NA, colour = "black", linewidth = 1),
      panel.spacing = unit(2.2, "lines"),
      plot.title  = element_text(size = base * 1.2, hjust = 0.5,
                                 face = "plain", colour = INK),
      plot.margin = margin(12, 18, 12, 14)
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

load_design <- function(merged_path, meta_path, label) {
  for (f in c(merged_path, meta_path)) if (!file.exists(f)) stop("Not found: ", f)
  m  <- as.data.frame(fread(merged_path))
  md <- as.data.frame(fread(meta_path)); md$id <- seq_len(nrow(md))
  if (length(unique(m$id)) != nrow(md))
    stop(label, ": ", length(unique(m$id)), " pseudobulks but ", nrow(md),
         " metadata rows; the positional join is not safe.")
  message("[", label, "] ", length(unique(m$id)), " pseudobulks")
  m %>%
    mutate(values_ov = suppressWarnings(as.numeric(values_ov))) %>%
    filter(is.finite(values_ov)) %>%
    left_join(md, by = "id") %>%
    apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
    filter(!is.na(subtype)) %>%
    distinct(id, subtype, .keep_all = TRUE) %>%
    group_by(donor, subtype) %>%
    summarise(prob = mean(values_ov), .groups = "drop")
}

nat <- load_design(nat_merged, nat_meta, "native")
epi <- load_design(epi_merged, epi_meta, "epithelial")

call_of <- function(d, tag) {
  d %>% group_by(donor) %>%
    summarise(call = as.character(subtype)[which.max(prob)],
              top = max(prob),
              margin = max(prob) - sort(prob, decreasing = TRUE)[2],
              .groups = "drop") %>%
    rename_with(~ paste0(tag, "_", .x), c("call", "top", "margin"))
}
nc <- call_of(nat, "native")
ec <- call_of(epi, "epi")

paired <- inner_join(nc, ec, by = "donor") %>%
  mutate(switched = native_call != epi_call,
         native_call = factor(native_call, levels = subtype_levels),
         epi_call    = factor(epi_call,    levels = subtype_levels))

cat("\n=== CALL MARGIN IN EACH BUILD ===\n")
print(summary(paired[, c("native_margin", "epi_margin")]))
cat(sprintf("\n  median whole tumor %.3f, median epithelial only %.3f\n",
            median(paired$native_margin), median(paired$epi_margin)))
w <- suppressWarnings(wilcox.test(paired$epi_margin, paired$native_margin,
                                  paired = TRUE))
cat(sprintf("  paired Wilcoxon on the change in margin, p = %.3g\n\n", w$p.value))
fwrite(paired, paste0(out_prefix, "_paired_calls.tsv"), sep = "\t")

# ------------------------------------------------------------
# A: margin, whole tumour against epithelial only
# ------------------------------------------------------------
pA <- ggplot(paired, aes(native_margin, epi_margin)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey55", linewidth = 1.6) +
  geom_point(aes(fill = epi_call), shape = 21, colour = "black",
             stroke = 0.8, size = 11, alpha = 0.9) +
  scale_fill_subtype() +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  scale_x_continuous(breaks = c(0, .5, 1),
                     labels = label_number(accuracy = 0.01)) +
  scale_y_continuous(breaks = c(0, .5, 1),
                     labels = label_number(accuracy = 0.01)) +
  base_theme() +
  theme(aspect.ratio = 1, legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 40, colour = INK),
        legend.key = element_blank()) +
  guides(fill = guide_legend(override.aes = list(size = 12))) +
  # titles and axis labels are written by hand on the assembled figure
  labs(title = NULL)

# ------------------------------------------------------------
# B: margin by call, in each build
# ------------------------------------------------------------
mg <- bind_rows(
  paired %>% transmute(donor, build = "Whole tumor",
                       call = native_call, margin = native_margin),
  paired %>% transmute(donor, build = "Epithelial cells only",
                       call = epi_call, margin = epi_margin)
) %>%
  mutate(build = factor(build, levels = c("Whole tumor",
                                          "Epithelial cells only")))

med <- mg %>% group_by(build, call) %>%
  summarise(m = median(margin), n = n(), .groups = "drop")

cat("=== MARGIN BY CALL ===\n")
print(as.data.frame(med %>% transmute(build, call, n, median = round(m, 3))),
      row.names = FALSE)
fwrite(mg, paste0(out_prefix, "_margins.tsv"), sep = "\t")

pB <- ggplot(mg, aes(call, margin, fill = call)) +
  geom_point(position = position_jitter(width = 0.16, height = 0),
             shape = 21, colour = "black", stroke = 0.7,
             size = 8.5, alpha = 0.85) +
  geom_crossbar(data = med, inherit.aes = FALSE,
                aes(x = call, y = m, ymin = m, ymax = m),
                width = 0.55, linewidth = 1.4, colour = "black", fatten = 0) +
  scale_fill_subtype() +
  facet_wrap(~ build, nrow = 1) +
  coord_cartesian(ylim = c(0, 1)) +
  scale_y_continuous(breaks = c(0, .25, .5, .75, 1), expand = c(0, 0),
                     labels = label_number(accuracy = 0.01)) +
  base_theme() +
  labs(title = NULL)

save_all(pA, paste0(out_prefix, "A_margin_scatter"), 12.0, 10.0)
save_all(pB, paste0(out_prefix, "B_margin_by_call"), 18.0,  9.5)

g <- pA | pB
save_all(g, paste0(out_prefix, "_assembled"), 28.0, 10.0)