# docker

The analysis runs in one image, built in two steps. Both are here,
because between them they say what every version in the Methods refers
to.

    base/
      Dockerfile          the 2026-02-12 image: Ubuntu 22.04, R 4.5.2,
                          Bioconductor 3.22, Seurat 4.4.0, InstaPrism,
                          BayesPrism, consensusOV
      install_packages.R  the R packages that image installs
      requirements.txt    its Python dependencies

    Dockerfile            the 2026-09-14 image, built on top of it, adding
                          what the figure and simulation scripts need.
                          This is the one the Methods cite and the one to
                          run.

## Getting the image

Either build it:

    cd <repo root>
    docker build -t biohpc_slt97/instaprism_updated:2026-09-14 -f docker/Dockerfile .

Twenty to forty minutes, most of it the Python environment zellkonverter
needs. Docker caches each step, so a package that fails is a one-line fix
and a fast rebuild. Building the base image first is only necessary if
you do not already have it; `docker images` will say.

Or load a saved copy, if one has been shared with you:

    docker load -i instaprism_updated_2026-09-14.tar

## What the second step adds, and why

**EnrichmentBrowser**, which `run_consensusov.R` uses to map Ensembl
identifiers to Entrez. Without it every simulation design fails at the
classification step.

**fgsea and msigdbr**, for the Hallmark enrichment in Figure S12.

**ggrepel, cowplot, patchwork and metafor**, used across the figure
scripts.

**The zellkonverter Python environment**, built here rather than on first
use. zellkonverter writes the h5ad through basilisk, which builds its own
environment and ignores `RETICULATE_PYTHON`. Left to itself on a machine
that has never run it, that means compiling CPython from source in the
middle of a pipeline run.

The build ends with a check that every package the pipelines need is
present, so a failed install stops the build rather than a run.

## Running

    docker run --rm -it \
      --user $(id -u):$(id -g) \
      -e HOME=/work/.dockerhome \
      -v <your clone>:/work \
      -v <your Schildkraut directory>:/data/Schildkraut:ro \
      -w /work \
      biohpc_slt97/instaprism_updated:2026-09-14 bash

`--user` runs as you rather than as root, so files the pipelines write
are owned by you on the host.

`HOME` has to point somewhere writable inside the container. It is set to
a directory inside the mounted repository, which is gitignored.

The second mount is only needed for the Schildkraut cohort, which is
controlled access through dbGaP (phs002262.v3.p1). Controlled-access data
should not sit inside the repository even in a gitignored directory, so
it stays wherever you keep it and `nonpublic_paths` in
`deconvolution/config.yml` points at the mount. Without it the
deconvolution pipeline runs on the nine public cohorts and reports which
ones it used.

## Recording versions

Two files worth regenerating whenever the image changes, since the
Methods cite specific versions:

    docker run --rm biohpc_slt97/instaprism_updated:2026-09-14 \
      R -e 'sessionInfo()' > docker/sessionInfo.txt

    docker run --rm biohpc_slt97/instaprism_updated:2026-09-14 \
      R -e 'write.csv(installed.packages()[, c("Package","Version")], "", row.names = FALSE)' \
      > docker/packages.csv

Those pin every version regardless of what the Dockerfiles say, which
matters because Bioconductor resolves versions at build time.