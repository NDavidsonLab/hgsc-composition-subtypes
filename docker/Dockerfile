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

# ------------------------------------------------------------
# The Python environment zellkonverter needs
#
# zellkonverter writes the h5ad through basilisk, which builds its own
# environment and ignores RETICULATE_PYTHON. Building it here means the
# first pipeline run does not stop to compile CPython from source.
#
# Three things have to happen after the build, and the first two are
# easy to miss:
#
#   the lock files basilisk leaves behind are removed. They are created
#   during the build, owned by root and mode 600, and basilisk will not
#   proceed past them however the permissions on the directory itself
#   are set.
#
#   the environment tree is made readable and traversable by everyone,
#   not just the directory above it. The container runs as the calling
#   user rather than root, so root-owned directories inside it stop the
#   run with "Cannot open lock file: Permission denied".
#
#   a+rwX rather than 777, so directories get execute and ordinary files
#   do not.
# ------------------------------------------------------------
ENV BASILISK_EXTERNAL_DIR=/opt/basilisk
RUN mkdir -p /opt/basilisk \
 && chmod 777 /opt /opt/basilisk \
 && R -e 'library(zellkonverter); basilisk::obtainEnvironmentPath(zellkonverter::zellkonverterAnnDataEnv())' \
 && rm -f /opt/basilisk/*-00LOCK /opt/basilisk/*/*-00LOCK \
 && chmod -R a+rwX /opt/basilisk \
 && chmod -R a+rX /root /root/.pyenv

# papermill runs the BuDDI notebook through a Jupyter kernel, and the
# IPython in the base image needs a newer typing_extensions than it
# ships with. The symptom is an ImportError for TypeAliasType before
# the notebook runs at all.
RUN pip3 install --no-cache-dir --upgrade 'typing_extensions>=4.10'

# fail the build rather than the pipeline if something did not install
RUN R -e 'pk <- c("consensusOV","InstaPrism","EnrichmentBrowser","fgsea","msigdbr","Seurat","zellkonverter","survival","nnet","randomForest","irlba","metafor"); \
          miss <- pk[!vapply(pk, requireNamespace, logical(1), quietly = TRUE)]; \
          if (length(miss)) stop("missing: ", paste(miss, collapse = ", ")); \
          cat("all present\n")'

# and fail it if the environment is not usable by a non-root user, which
# is how the pipeline runs
RUN find /opt/basilisk -type d ! -perm -o+rx | head -5 > /tmp/bad_dirs \
 && if [ -s /tmp/bad_dirs ]; then \
      echo "directories not traversable by other users:"; cat /tmp/bad_dirs; exit 1; \
    else echo "basilisk environment is world-readable"; fi