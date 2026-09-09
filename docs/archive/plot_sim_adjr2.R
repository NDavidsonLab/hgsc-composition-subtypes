#!/usr/bin/env Rscript
# ============================================================
# How much of each subtype probability does composition explain?
#
# The simulation counterpart of the adjusted-R2 panel in Figure 5, which
# reports the same quantity for the 2,178 real tumours. Both regress each
# consensusOV subtype probability on the cell-type proportions and take
# the adjusted R2.
#
# The two are not measuring the same thing, and the difference is the
# point:
#
#   real tumours   proportions are INFERRED from the same expression
#                  matrix that produced the subtype probabilities, so the
#                  R2 carries shared-input dependency as well as the
#                  underlying relationship
#
#   simulation     proportions are SET by design, so the R2 is what
#                  composition explains when it is known exactly and
#                  malignant programs are held constant
#
# A simulated R2 near 1 with a real-tumour R2 well below it says the
# relationship is real but incompletely recovered from bulk data. A
# simulated R2 that is also low says composition genuinely does not
# determine that subtype, whatever the bulk association suggests.
#
# Input: a merged consensusOV file in long format
#   id, cell_type, cell_type_proportion, subtype, values_ov
# Use the RANDOM-composition run (the 1,900 baseline pseudobulks), not a
# titration: the titration varies one compartment at a time by design, so
# a multivariable fit on it is not comparable to the real-tumour model.
#
# Usage:
#   Rscript plot_sim_adjR2.R \
#     results/merged_baseline.csv \
#     results/Fig2_simR2 \
#     [real_adjR2.tsv] \
#     --meta 2_outputs/metadata_df.csv \
#     [--prop_types random] \
#     [--range_from <merged_ALL.csv> --range_q 0.99]
#
# --meta + --prop_types restricts to the RANDOM mixtures, excluding the
# 900 near-pure single-compartment pseudobulks that BuDDI also generates.
# --range_from restricts further to the compositional range real tumours
# occupy, which is the closest match to the real-tumour model.
#
# The optional third argument is a two-column table (subtype, adj_r2) of
# the real-tumour values; supplying it draws them alongside for contrast.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
source(file.path(get_script_dir(), "plot_helpers.R"))

INK <- "grey30"

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2)
  stop("Usage: Rscript plot_sim_adjR2.R <merged_long.csv> <out_prefix> [real_adjR2.tsv]")

opt <- function(n, d = NULL) {
  i <- which(args == paste0("--", n))
  if (length(i) && i[1] + 1 <= length(args)) args[i[1] + 1] else d
}

# Strip flags and their values before reading positionals, or --meta and
# its path get taken as the third positional (real_file).
flag_idx <- which(grepl("^--", args))
drop_idx <- sort(unique(c(flag_idx, flag_idx + 1)))
drop_idx <- drop_idx[drop_idx <= length(args)]
pos <- if (length(drop_idx)) args[-drop_idx] else args

if (length(pos) < 2)
  stop("Usage: Rscript plot_sim_adjr2.R <merged_long.csv> <out_prefix> ",
       "[real_adjR2.tsv] [--meta ...] [--prop_types ...] [--range_from ...]")

in_file    <- pos[1]
out_prefix <- pos[2]
real_file  <- if (length(pos) >= 3) pos[3] else NULL
meta_file  <- opt("meta", NULL)
prop_types <- opt("prop_types", "random")
range_from <- opt("range_from", NULL)   # merged_ALL.csv
range_q    <- as.numeric(opt("range_q", 0.99))

if (!file.exists(in_file)) stop("Not found: ", in_file)
dir.create(dirname(out_prefix), recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# Long -> wide: one row per pseudobulk, proportions and probabilities
# ------------------------------------------------------------
d <- as.data.frame(fread(in_file))
req <- c("id", "cell_type", "cell_type_proportion", "subtype", "values_ov")
miss <- setdiff(req, names(d))
if (length(miss)) stop("Missing columns: ", paste(miss, collapse = ", "))

d <- d %>%
  mutate(cell_type_proportion = suppressWarnings(as.numeric(cell_type_proportion)),
         values_ov = suppressWarnings(as.numeric(values_ov))) %>%
  filter(is.finite(cell_type_proportion), is.finite(values_ov)) %>%
  apply_hgsc_factors(subtype_col = "subtype", celltype_col = "cell_type") %>%
  filter(!is.na(subtype), !is.na(cell_type))

props <- d %>%
  distinct(id, cell_type, .keep_all = TRUE) %>%
  select(id, cell_type, cell_type_proportion) %>%
  pivot_wider(names_from = cell_type, values_from = cell_type_proportion)

probs <- d %>%
  distinct(id, subtype, .keep_all = TRUE) %>%
  select(id, subtype, values_ov) %>%
  pivot_wider(names_from = subtype, values_from = values_ov)

wide <- inner_join(props, probs, by = "id")
ct_cols <- setdiff(names(props), "id")
message("[DATA] ", nrow(wide), " pseudobulks; ", length(ct_cols), " cell types")

# ------------------------------------------------------------
# Restrict to comparable pseudobulks
#
# The baseline BuDDI run is 1,000 random mixtures PLUS 900 near-pure
# single-compartment ones (100 per cell type). Those 900 are extreme
# points with no counterpart in real tumours, and in a regression they
# dominate the fit - so an R2 computed on all 1,900 is not comparable to
# the real-tumour model. Default is to keep only the random mixtures.
# ------------------------------------------------------------
if (!is.null(meta_file) && file.exists(meta_file) && nzchar(prop_types)) {
  md <- as.data.frame(fread(meta_file))
  md$id <- seq_len(nrow(md))
  if ("cell_prop_type" %in% names(md)) {
    want <- trimws(strsplit(prop_types, ",")[[1]])
    keep_ids <- md$id[md$cell_prop_type %in% want]
    before <- nrow(wide)
    wide <- wide[wide$id %in% keep_ids, , drop = FALSE]
    message("[FILTER] cell_prop_type in {", paste(want, collapse = ", "),
            "}: ", before, " -> ", nrow(wide), " pseudobulks")
    message("[FILTER] available types: ",
            paste(names(table(md$cell_prop_type)), collapse = ", "))
  } else {
    message("[FILTER] no cell_prop_type column in ", meta_file, "; keeping all")
  }
} else if (is.null(meta_file)) {
  message("[FILTER] no --meta given; using ALL pseudobulks, including any ",
          "near-pure single-compartment mixtures. Pass --meta to restrict.")
}

# Optionally restrict further to the compositional range real tumours span
if (!is.null(range_from) && file.exists(range_from)) {
  SC_TO_BULK <- c("Malignant cell" = "malignant", "Fibroblast" = "fibroblast",
                  "T cell" = "T cell", "Endothelial cell" = "endothelial cell",
                  "Plasma cell" = "plasma cell", "B cell" = "B cell",
                  "Dendritic cell" = "dendritic cell", "Mast cell" = "mast cell",
                  "Monocyte" = "monocyte")
  mm <- as.data.frame(fread(range_from))
  before <- nrow(wide)
  ok <- rep(TRUE, nrow(wide))
  for (ct in ct_cols) {
    bulk <- SC_TO_BULK[[ct]]
    if (is.null(bulk) || !(bulk %in% names(mm))) next
    hi <- as.numeric(quantile(mm[[bulk]], range_q, na.rm = TRUE))
    ok <- ok & (wide[[ct]] <= hi)
  }
  wide <- wide[ok, , drop = FALSE]
  message("[RANGE] within the ", 100 * range_q, "th percentile of real tumours: ",
          before, " -> ", nrow(wide), " pseudobulks")
}

if (nrow(wide) < 50) stop("Only ", nrow(wide), " pseudobulks left after ",
                          "filtering; loosen the filters.")

# ------------------------------------------------------------
# Adjusted R2 per subtype
#
# One compartment is dropped as the reference: proportions sum to one, so
# including all of them makes the design matrix singular. This mirrors the
# real-tumour model, which omits endothelial for the same reason.
# ------------------------------------------------------------
ref_ct <- if ("Endothelial cell" %in% ct_cols) "Endothelial cell" else ct_cols[length(ct_cols)]
pred <- setdiff(ct_cols, ref_ct)
message("[MODEL] reference compartment dropped: ", ref_ct)

rows <- lapply(subtype_levels, function(st) {
  if (!st %in% names(wide)) return(NULL)
  f <- as.formula(paste0("`", st, "` ~ ",
                         paste0("`", pred, "`", collapse = " + ")))
  fit <- lm(f, data = wide)
  sm <- summary(fit)
  data.frame(subtype = st,
             adj_r2 = unname(sm$adj.r.squared),
             r2 = unname(sm$r.squared),
             n = nrow(wide),
             subset = prop_types)
})
res <- bind_rows(rows)
res$subtype <- factor(res$subtype, levels = subtype_levels)
res <- res[order(res$subtype), ]

cat("\n=== COMPOSITION EXPLAINS SUBTYPE PROBABILITY (simulated) ===\n")
print(res, row.names = FALSE, digits = 3)

fwrite(res, paste0(out_prefix, "_values.tsv"), sep = "\t")

# ------------------------------------------------------------
# Optional real-tumour comparison
# ------------------------------------------------------------
cmp <- NULL
if (!is.null(real_file) && file.exists(real_file)) {
  rt <- as.data.frame(fread(real_file))
  sc <- intersect(c("subtype", "Subtype"), names(rt))[1]
  rc <- intersect(c("adj_r2", "adjusted_r2", "adj.r.squared", "value"), names(rt))[1]
  if (!is.na(sc) && !is.na(rc)) {
    rt <- data.frame(subtype = normalize_subtype(rt[[sc]]),
                     adj_r2 = as.numeric(rt[[rc]]), source = "Real tumours")
    cmp <- bind_rows(
      res %>% transmute(subtype, adj_r2, source = "Simulated"),
      rt %>% filter(subtype %in% subtype_levels))
    cmp$subtype <- factor(cmp$subtype, levels = subtype_levels)
    cmp$source <- factor(cmp$source, levels = c("Simulated", "Real tumours"))
    message("[CMP] real-tumour values read from ", real_file)
  } else {
    message("[CMP] could not find subtype / adj_r2 columns in ", real_file)
  }
}

# ------------------------------------------------------------
# Plot — horizontal bars, subtype palette, value at the bar end
# ------------------------------------------------------------
plot_df <- if (is.null(cmp)) res %>% mutate(source = "Simulated") else cmp

p <- ggplot(plot_df, aes(x = adj_r2, y = subtype, fill = subtype)) +
  geom_col(width = 0.72, colour = INK, linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", adj_r2)),
            hjust = -0.18, size = 6.5, colour = INK) +
  scale_fill_subtype() +
  scale_y_discrete(limits = rev(subtype_levels)) +
  scale_x_continuous(limits = c(0, 1.14), breaks = c(0, 0.5, 1),
                     expand = c(0, 0)) +
  theme_classic(base_size = 26) +
  theme(
    legend.position = "none",
    axis.title.y = element_blank(),
    axis.title.x = element_text(size = 22, colour = INK),
    axis.text = element_text(size = 22, colour = INK),
    axis.line = element_line(linewidth = 0.6, colour = INK),
    axis.ticks = element_line(linewidth = 0.6, colour = INK),
    axis.ticks.y = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(size = 22, colour = INK),
    plot.margin = margin(12, 20, 12, 12)
  ) +
  labs(x = expression(paste("Adjusted ", R^2)))

if (!is.null(cmp)) p <- p + facet_wrap(~ source, nrow = 1)

w <- if (is.null(cmp)) 6.0 else 11.0
ggsave(paste0(out_prefix, ".pdf"),  p, width = w, height = 4.6,
       units = "in", useDingbats = FALSE)
ggsave(paste0(out_prefix, ".tiff"), p, width = w, height = 4.6,
       units = "in", dpi = 600, compression = "lzw")
ggsave(paste0(out_prefix, ".png"),  p, width = w, height = 4.6,
       units = "in", dpi = 300)

message("\n[SAVE] ", out_prefix, ".pdf / .tiff / .png")
message("[SAVE] ", out_prefix, "_values.tsv")