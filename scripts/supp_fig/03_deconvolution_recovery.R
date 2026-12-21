#!/usr/bin/env Rscript
# ============================================================
# Supplementary Figure 4 preparation: deconvolution recovery
#
# Runs InstaPrism, with the reference used on the primary tumors
# (OV_refPhi), on simulated mixtures whose composition is known, and
# scores the inferred proportions against the true ones. Tables only; Fig.
# S4C and S4D are drawn by 07_suppfig4_range.R.
#
# True and inferred proportions are both closed over the cell types the
# simulation and the reference share, so bias and slope compare like with
# like. The inferred mass on reference-only cell types is logged.
#
# Outputs, written to [out_dir] (default results/simulation):
#
#   recovery_<design>_proportions.tsv   per mixture and cell type: true and
#                                       inferred proportion (and the design
#                                       fields, when metadata_df.csv exists)
#   recovery_<design>_metrics.tsv       per cell type: n, Spearman rho,
#                                       Pearson r, RMSE, bias, slope, range
#
# Usage, from the repository root (normally run through 99_run_SuppFigs.R):
#
#   Rscript scripts/supp_fig/03_deconvolution_recovery.R \
#     [design = titration_all] [out_dir = results/simulation]
#
# Inputs, from the simulation pipeline, in the same row order:
#   data_local/simulation/<design>/pseudobulks_df.csv   mixtures x genes
#   data_local/simulation/<design>/prop_df.csv          mixtures x cell types
#   data_local/simulation/<design>/metadata_df.csv      optional
#
# titration_all is the default because it steps every compartment across
# its whole range. OV_refPhi.RDS is downloaded to $HOME on first use. Seed
# 302 is set before InstaPrism.
# ============================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(InstaPrism)
})

SEED <- 302
SIM_DIR <- "data_local/simulation"

get_script_dir <- function() {
  a <- commandArgs(trailingOnly = FALSE)
  hit <- grep("^--file=", a, value = TRUE)
  if (length(hit) > 0) return(dirname(normalizePath(sub("^--file=", "", hit[1]))))
  getwd()
}
# plot_helpers.R lives in scripts/; look beside this script first
sd <- get_script_dir()
helpers <- c(file.path(sd, "plot_helpers.R"), file.path(dirname(sd), "plot_helpers.R"))
helpers <- helpers[file.exists(helpers)]
if (!length(helpers)) stop("plot_helpers.R not found beside ", sd, " or in its parent")
source(helpers[1])

args <- commandArgs(trailingOnly = TRUE)
design  <- if (length(args) >= 1) args[1] else "titration_all"
out_dir <- if (length(args) >= 2) args[2] else "results/simulation"

in_dir      <- file.path(SIM_DIR, design)
pseudo_file <- file.path(in_dir, "pseudobulks_df.csv")
prop_file   <- file.path(in_dir, "prop_df.csv")
meta_file   <- file.path(in_dir, "metadata_df.csv")
for (f in c(pseudo_file, prop_file))
  if (!file.exists(f)) stop("Not found: ", f,
                            "\nBuild the '", design, "' design in simulation/snakemake first.")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_prefix <- file.path(out_dir, paste0("recovery_", design))

# pandas writes its row index as an unnamed first column unless told not
# to; drop it if present so it is not read as a gene or a cell type
# A non-numeric first column also counts for the count and proportion
# tables, which are all numeric; metadata is checked by name only, since
# its first column can legitimately be text.
drop_index_col <- function(dt, what, numeric_table = TRUE) {
  first <- names(dt)[1]
  if (first %in% c("", "V1", "...1", "Unnamed: 0", "index") ||
      (numeric_table && !is.numeric(dt[[1]]))) {
    message("[LOAD] ", what, ": dropping leading index column '", first, "'")
    dt[, (first) := NULL]
  }
  dt
}

# ------------------------------------------------------------
# Load
# ------------------------------------------------------------
message("[LOAD] ", pseudo_file)
P     <- drop_index_col(fread(pseudo_file), "pseudobulks")
truth <- drop_index_col(fread(prop_file), "proportions")
if (nrow(P) != nrow(truth))
  stop(nrow(P), " pseudobulks but ", nrow(truth), " rows of true proportions")

bulk <- t(as.matrix(P))          # genes x samples, as InstaPrism expects
colnames(bulk) <- paste0("sim_", seq_len(ncol(bulk)))
rm(P); invisible(gc())
message("[DATA] ", design, ": ", nrow(bulk), " genes x ", ncol(bulk), " pseudobulks")

# Summed raw counts are the linear, count-like scale InstaPrism's
# multinomial model expects. No transform.
if (max(bulk, na.rm = TRUE) < 30)
  message("[WARN] values look log-scaled; InstaPrism expects linear counts")

# The reference is in Ensembl; OV_refPhi is in symbols. Where two Ensembl
# ids map to one symbol their counts are summed, since the pseudobulks are
# sums and dropping one would discard reads.
if (any(grepl("^ENSG", rownames(bulk)))) {
  message("[MAP] Ensembl -> symbol")
  suppressPackageStartupMessages({
    library(org.Hs.eg.db); library(AnnotationDbi)
  })
  ens <- sub("\\..*$", "", rownames(bulk))
  m <- suppressMessages(AnnotationDbi::select(
    org.Hs.eg.db, keys = unique(ens), keytype = "ENSEMBL", columns = "SYMBOL"))
  m <- m[!is.na(m$SYMBOL) & !duplicated(m$ENSEMBL), ]
  lut <- setNames(toupper(m$SYMBOL), m$ENSEMBL)
  sym <- unname(lut[ens])
  keep <- !is.na(sym)
  bulk <- rowsum(bulk[keep, , drop = FALSE], sym[keep], reorder = FALSE)
  message("[MAP] ", nrow(bulk), " genes with symbols (",
          sum(keep) - nrow(bulk), " Ensembl ids summed into shared symbols)")
}

# ------------------------------------------------------------
# Deconvolve with the reference used on the real tumors
# ------------------------------------------------------------
# OV_refPhi is not exported by the package; the pipeline downloads it
# from the InstaPrismSourceCode repo, as instamake_inbuilt.R does.
ref_path <- file.path(Sys.getenv("HOME"), "OV_refPhi.RDS")
if (!file.exists(ref_path)) {
  message("[REF] downloading OV_refPhi.RDS")
  download.file(
    "https://github.com/humengying0907/InstaPrismSourceCode/raw/main/refPhi/OV_refPhi.RDS",
    ref_path, mode = "wb")
}
OV_refPhi <- readRDS(ref_path)
message("[REF] loaded reference with ", length(OV_refPhi@phi.cs[, 1]), " genes")

set.seed(SEED)
message("[INSTAPRISM] deconvolving, seed ", SEED)
res <- InstaPrism(bulk_Expr = bulk, refPhi_cs = OV_refPhi,
                  n.iter = 100, verbose = FALSE)
inferred <- t(res@Post.ini.ct@theta)   # samples x cell types
message("[INSTAPRISM] recovered ", ncol(inferred), " cell types")

# ------------------------------------------------------------
# Harmonize names and align
# ------------------------------------------------------------
# the simulation's labels are not the reference's; map before normalizing
fix_names <- function(x) {
  x <- gsub("\\.", " ", as.character(x))
  x <- sub("^Ovarian cancer cell$", "Malignant cell", x)
  x <- sub("^Myeloid cell$", "Monocyte", x)
  x
}
colnames(truth)    <- normalize_celltype(fix_names(colnames(truth)))
colnames(inferred) <- normalize_celltype(fix_names(colnames(inferred)))

common <- intersect(colnames(truth), colnames(inferred))
message("[MATCH] ", length(common), " cell types in both: ",
        paste(common, collapse = ", "))
miss_t <- setdiff(colnames(truth), common)
miss_i <- setdiff(colnames(inferred), common)
if (length(miss_t)) message("[MATCH] simulated only: ", paste(miss_t, collapse = ", "))
if (length(miss_i)) message("[MATCH] reference only: ", paste(miss_i, collapse = ", "))
if (!length(common)) stop("No shared cell types after harmonizing names")

tru <- as.matrix(as.data.frame(truth)[, common, drop = FALSE])
inf <- as.matrix(as.data.frame(inferred)[, common, drop = FALSE])

# Both sides are closed over the shared cell types, so bias and slope
# compare like with like. The mass InstaPrism put on reference-only types
# is reported, since that is what the closure removes.
if (length(miss_i)) {
  off <- 1 - rowSums(inf)
  message(sprintf("[MATCH] inferred mass on reference-only types: median %.3f, max %.3f",
                  median(off), max(off)))
}
tru <- tru / rowSums(tru)
inf <- inf / rowSums(inf)

long <- rbindlist(lapply(common, function(ct) {
  data.table(cell_type = ct, sample = seq_len(nrow(tru)),
             true = tru[, ct], inferred = inf[, ct])
}))

if (file.exists(meta_file)) {
  md <- drop_index_col(fread(meta_file), "metadata", numeric_table = FALSE)
  if (nrow(md) != nrow(tru)) {
    message("[WARN] metadata has ", nrow(md), " rows for ", nrow(tru),
            " mixtures; not joined")
  } else {
    md[, sample := seq_len(.N)]
    extra <- intersect(c("design", "focal_cell_type", "step_value"), names(md))
    if (length(extra))
      long <- merge(long, md[, c("sample", extra), with = FALSE],
                    by = "sample", all.x = TRUE, sort = FALSE)
  }
}

fwrite(long, paste0(out_prefix, "_proportions.tsv"), sep = "\t")

# ------------------------------------------------------------
# Metrics
# ------------------------------------------------------------
met <- as.data.frame(long) %>%
  group_by(cell_type) %>%
  summarize(
    n          = n(),
    rho        = suppressWarnings(cor(true, inferred, method = "spearman")),
    pearson    = suppressWarnings(cor(true, inferred)),
    rmse       = sqrt(mean((inferred - true)^2)),
    bias       = mean(inferred - true),
    slope      = tryCatch(unname(coef(lm(inferred ~ true))[2]),
                          error = function(e) NA_real_),
    true_range = diff(range(true)),
    .groups = "drop") %>%
  arrange(desc(rho))

cat("\n=== DECONVOLUTION RECOVERY: ", design, " ===\n", sep = "")
print(as.data.frame(met), row.names = FALSE, digits = 3)
cat("\n  rho    rank correlation between inferred and true proportion\n")
cat("  bias   mean over- (+) or under- (-) estimation\n")
cat("  slope  1.0 = proportional; < 1 = compressed toward the mean\n\n")

fwrite(met, paste0(out_prefix, "_metrics.tsv"), sep = "\t")

message("[SAVE] ", out_prefix, "_metrics.tsv")
message("[SAVE] ", out_prefix, "_proportions.tsv")
