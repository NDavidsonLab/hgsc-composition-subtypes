# Built as biohpc_slt97/instaprism_updated:2026-02-12.
# docker/Dockerfile builds on top of the resulting image.

# ======================================================================
# Base image and metadata
# ======================================================================
FROM ubuntu:22.04

LABEL maintainer="Stephanie Tanis" \
      description="Stable R 4.5.x + Bioconductor 3.22 + SeuratObject 4.1.4 + Seurat 4.4.0 + InstaPrism + BayesPrism build for single-cell and deconvolution analysis"

# ---- Versions (pin here) ----
ARG R_VERSION=4.5.2
ARG R_MAJOR_MINOR=4.5

ENV DEBIAN_FRONTEND=noninteractive \
    TZ=Etc/UTC \
    MAKEFLAGS="-j1" \
    R_LIBS_USER="/root/R/x86_64-pc-linux-gnu-library/${R_MAJOR_MINOR}"

WORKDIR /workdir/Stephanie_workspace

# ======================================================================
# System dependencies
# ======================================================================
RUN apt-get update && apt-get install -y --no-install-recommends \
    wget curl gnupg lsb-release software-properties-common git \
    build-essential cmake gfortran pkg-config \
    libeigen3-dev libomp-dev \
    libcurl4-openssl-dev libssl-dev libxml2-dev \
    libhdf5-dev libpng-dev libjpeg-dev libtiff5-dev zlib1g-dev \
    libfontconfig1-dev libfreetype6-dev libgit2-dev \
    libblas-dev liblapack-dev \
    pandoc libharfbuzz-dev libfribidi-dev \
    libwebp-dev libwebpdemux2 libwebpmux3 \
    libreadline-dev libx11-dev libxt-dev libcairo2-dev \
    libbz2-dev libzstd-dev liblzma-dev libpcre2-dev \
    libgmp-dev libxslt-dev libsqlite3-dev libpq-dev \
    libmagick++-dev libudunits2-dev libgdal-dev libavif-dev \
    libicu-dev libzip-dev libpango1.0-dev libgsl-dev tzdata \
    && rm -rf /var/lib/apt/lists/*

# ======================================================================
# Math + SuiteSparse stack
# ======================================================================
RUN apt-get update && apt-get install -y --no-install-recommends \
    libopenblas-dev libsuitesparse-dev \
    && ln -s /usr/include/suitesparse/* /usr/include/ \
    && rm -rf /var/lib/apt/lists/*

# ======================================================================
# Install R (source build)
# ======================================================================
RUN curl -fsSL "https://cran.r-project.org/src/base/R-4/R-${R_VERSION}.tar.gz" -o "R-${R_VERSION}.tar.gz" \
    && tar -xzf "R-${R_VERSION}.tar.gz" \
    && cd "R-${R_VERSION}" \
    && ./configure --enable-R-shlib --with-blas --with-lapack \
    && make -j"$(nproc)" \
    && make install \
    && cd .. \
    && rm -rf "R-${R_VERSION}" "R-${R_VERSION}.tar.gz"

# ======================================================================
# Disable Eigen vectorization/alignment (for RcppEigen)
# ======================================================================
ENV PKG_CPPFLAGS="-I/usr/include/eigen3 -I/usr/include/suitesparse \
    -DEIGEN_DONT_VECTORIZE \
    -DEIGEN_DONT_ALIGN_STATICALLY \
    -DEIGEN_MAX_ALIGN_BYTES=0 \
    -DEIGEN_DONT_PARALLELIZE \
    -DEIGEN_MPL2_ONLY \
    -DARMA_DONT_USE_OPENMP" \
    PKG_CXXFLAGS="-std=gnu++17 -Wno-ignored-attributes -Wno-deprecated-declarations"

# ======================================================================
# Install Python 3.10 + pip
# ======================================================================
RUN add-apt-repository ppa:deadsnakes/ppa -y \
    && apt-get update && apt-get install -y --no-install-recommends \
       python3.10 python3.10-venv python3.10-dev python3-pip \
    && rm -rf /var/lib/apt/lists/*

RUN python3.10 -m pip install --upgrade pip setuptools wheel

# ======================================================================
# Install R packages
# ======================================================================
COPY install_packages.R /tmp/install_packages.R
RUN Rscript /tmp/install_packages.R

# ======================================================================
# Install BayesPrism explicitly
# ======================================================================
RUN Rscript -e "\
  if (!requireNamespace('remotes', quietly = TRUE)) \
    install.packages('remotes', repos = 'https://cloud.r-project.org'); \
  remotes::install_github('Danko-Lab/BayesPrism/BayesPrism', upgrade = 'never', dependencies = TRUE)"

# ======================================================================
# Install Python packages
# ======================================================================
COPY requirements.txt /tmp/requirements.txt
RUN python3.10 -m pip install --no-cache-dir -r /tmp/requirements.txt

# ======================================================================
# Smoke tests – fail early if stack broken
# ======================================================================
RUN Rscript -e "\
  .libPaths(c(Sys.getenv('R_LIBS_USER'), '/usr/local/lib/R/library')); \
  pkgs <- c('SeuratObject','Seurat','SingleR','InstaPrism','consensusOV'); \
  sapply(pkgs, function(p) if(!require(p, character.only=TRUE)) stop(paste('Missing:', p))); \
  if (require('BayesPrism', character.only=TRUE)) message('BayesPrism loaded ✅') else message('BayesPrism missing ⚠️'); \
  cat('\n✅ Verified core R packages loaded successfully.\n')" \
  && python3.10 -c "import snakemake, torch; import buddi; print('✅ Python dependencies loaded successfully.')"

# ======================================================================
# Default shell
# ======================================================================
CMD ["/bin/bash"]

