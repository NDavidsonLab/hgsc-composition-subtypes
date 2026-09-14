# ============================================================
# Analysis image for the HGSC composition paper
#
# Built on the deconvolution image rather than from scratch, so the
# InstaPrism and consensusOV installs it already carries are not
# rebuilt. What this adds is what the figure and simulation scripts
# need, and a Python environment that would otherwise be built during
# the first pipeline run.
#
#   docker build -t biohpc_slt97/instaprism_updated:2026-09-14 \
#     -f docker/Dockerfile .
# ============================================================
FROM biohpc_slt97/instaprism_updated:2026-02-12

# EnrichmentBrowser maps Ensembl identifiers to Entrez in
# run_consensusov.R; without it every simulation design fails at
# classification. fgsea and msigdbr are the Hallmark enrichment in
# Fig. S12.
RUN R -e 'BiocManager::install(c("EnrichmentBrowser", "fgsea", "msigdbr"), ask = FALSE, update = FALSE)'

# used across the figure scripts
RUN R -e 'install.packages(c("ggrepel", "cowplot", "patchwork", "metafor"), repos = "https://cloud.r-project.org")'

# zellkonverter writes the h5ad through basilisk, which builds its own
# Python environment and ignores RETICULATE_PYTHON. Building it here
# means the first pipeline run does not stop to compile CPython from
# source. The directory is world-writable because the container runs as
# the calling user rather than root.
ENV BASILISK_EXTERNAL_DIR=/opt/basilisk
RUN mkdir -p /opt/basilisk \
 && R -e 'library(zellkonverter); basilisk::obtainEnvironmentPath(zellkonverter::zellkonverterAnnDataEnv())' \
 && chmod -R 777 /opt/basilisk

# fail the build rather than the pipeline if something did not install
RUN R -e 'pk <- c("consensusOV","InstaPrism","EnrichmentBrowser","fgsea","msigdbr","Seurat","zellkonverter","survival","nnet","randomForest","irlba","metafor"); \
          miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]; \
          if (length(miss)) stop("missing: ", paste(miss, collapse = ", ")); \
          cat("all present\n")'