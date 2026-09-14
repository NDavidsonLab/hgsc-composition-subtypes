# =====================================================================
# Stable Seurat / Bioconductor build for R 4.5.x (Ubuntu 22.04)
#   - Targets Bioconductor 3.22 (R 4.5)
#   - Keeps your Eigen-safe compilation flags
# =====================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"))
.libPaths("/usr/local/lib/R/library")

# ---------------------------------------------------------------------
# Compiler flags — fully disable Eigen vectorization & alignment
# ---------------------------------------------------------------------
Sys.setenv(
  MAKEFLAGS    = "-j1",
  PKG_CPPFLAGS = paste(
    "-I/usr/include/eigen3",
    "-DEIGEN_DONT_VECTORIZE",
    "-DEIGEN_DONT_ALIGN_STATICALLY",
    "-DEIGEN_MAX_ALIGN_BYTES=0",
    "-DEIGEN_DONT_PARALLELIZE",
    "-DEIGEN_MPL2_ONLY",
    "-DARMA_DONT_USE_OPENMP"
  ),
  PKG_CXXFLAGS = "-std=gnu++17 -Wno-ignored-attributes -Wno-deprecated-declarations -Wno-error"
)

# ---------------------------------------------------------------------
# Core package manager
# ---------------------------------------------------------------------
install.packages("remotes", repos = "https://cloud.r-project.org")

# ---------------------------------------------------------------------
# Pre-build C++ foundations (Eigen-safe)
#   NOTE: You pinned versions previously to keep things stable.
#   With R 4.5 / Bioc 3.22, Matrix/rlang/etc may need newer versions.
#   Keeping your pins for now, but if builds fail, unpin Matrix/rlang first.
# ---------------------------------------------------------------------
deps <- list(
  Rcpp          = "1.0.13",
  RcppArmadillo = "0.12.8.0.0",
  RcppParallel  = "5.1.7",
  rlang         = "1.1.3"
)

for (pkg in names(deps)) {
  cat("\n🔧 Installing", pkg, deps[[pkg]], "...\n")
  remotes::install_version(
    pkg, version = deps[[pkg]],
    repos = "https://cloud.r-project.org",
    dependencies = FALSE,
    upgrade = "never",
    verbose = TRUE
  )
}

# ---- Replace CRAN RcppEigen with GitHub build (Eigen-stability) ----
# Strongly recommended: pin a commit instead of "master" for reproducibility.
cat("\n🔧 Installing patched RcppEigen from GitHub...\n")
remotes::install_github("RcppCore/RcppEigen", ref = "master", upgrade = "never")
if (!"RcppEigen" %in% rownames(installed.packages()))
  stop("❌ Failed to install RcppEigen (GitHub)")

cat("\n✅ Core math stack built successfully.\n")

# ---------------------------------------------------------------------
# Bioconductor foundations (Bioc 3.22 for R 4.5)
# ---------------------------------------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", repos = "https://cloud.r-project.org")

BiocManager::install(version = "3.22", ask = FALSE, update = FALSE)
BiocManager::install(
  c("MatrixGenerics", "S4Vectors", "IRanges", "DelayedArray"),
  ask = FALSE, update = FALSE
)

# ---------------------------------------------------------------------
# consensusOV (needed again)
# ---------------------------------------------------------------------
BiocManager::install("consensusOV", ask = FALSE, update = FALSE)

# ---------------------------------------------------------------------
# SeuratObject (4.1.4, pinned)
# ---------------------------------------------------------------------
install.packages(
  c("sp", "future", "future.apply", "progressr"),
  repos = "https://cloud.r-project.org",
  dependencies = TRUE
)

url  <- "https://cran.r-project.org/src/contrib/Archive/SeuratObject/SeuratObject_4.1.4.tar.gz"
dest <- "/tmp/SeuratObject_4.1.4.tar.gz"
download.file(url, destfile = dest, mode = "wb")

# Force a local source install (bypasses CRAN version checks)
system2("R", c("CMD", "INSTALL", dest))

if (!"SeuratObject" %in% rownames(installed.packages()))
  stop("❌ SeuratObject failed to install — check logs under /tmp.")

# ---------------------------------------------------------------------
# Core CRAN utilities
# ---------------------------------------------------------------------
install.packages(c(
  "tidyverse", "dplyr", "ggplot2", "cowplot", "Matrix",
  "data.table", "patchwork", "tidyr", "readr", "tibble",
  "rmarkdown", "devtools", "knitr", "future", "future.apply",
  "RColorBrewer", "viridis", "gridExtra", "pheatmap", "optparse", "msigdbr"
), Ncpus = 2)

# ---------------------------------------------------------------------
# Bioconductor single-cell set
# ---------------------------------------------------------------------
BiocManager::install(c(
  "SingleR", "SingleCellExperiment", "SummarizedExperiment", "celldex",
  "scran", "scater", "biomaRt", "AnnotationHub", "AnnotationDbi",
  "ComplexHeatmap", "org.Hs.eg.db", "org.Mm.eg.db", "GenomicRanges", "MultiAssayExperiment",
  "DropletUtils", "curatedOvarianData", "zellkonverter", "GEOquery", "fgsea"
), ask = FALSE, update = FALSE, Ncpus = 2)

# ---------------------------------------------------------------------
# Pre-compile spatstat (Seurat dependency)
# ---------------------------------------------------------------------
install.packages(c(
  "spatstat.utils", "spatstat.data", "spatstat.geom",
  "spatstat.random", "spatstat.explore", "spatstat.core"
), Ncpus = 1, dependencies = TRUE)

# ---------------------------------------------------------------------
# Seurat 4.4.0 (from CRAN archive)
# ---------------------------------------------------------------------
remotes::install_url(
  "https://cran.r-project.org/src/contrib/Archive/Seurat/Seurat_4.4.0.tar.gz",
  dependencies = c("Depends", "Imports"),
  upgrade = "never",
  verbose = TRUE
)

# ---------------------------------------------------------------------
# InstaPrism (GitHub)
# ---------------------------------------------------------------------
remotes::install_github("humengying0907/InstaPrism", Ncpus = 2)

# ---------------------------------------------------------------------
# Verify core stack
# ---------------------------------------------------------------------
pkgs <- c(
  "RcppArmadillo", "RcppEigen", "Matrix",
  "SeuratObject", "Seurat",
  "SingleR", "InstaPrism",
  "consensusOV"
)

installed <- rownames(installed.packages())
cat("\n===== Package installation summary =====\n")
print(setNames(pkgs %in% installed, pkgs))
cat("========================================\n")

