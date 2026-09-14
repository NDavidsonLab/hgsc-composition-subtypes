# docker

Two files, because the image was built in two steps and both are needed
to say what the analysis ran in.

    Dockerfile.base       the original image: R, Bioconductor, InstaPrism,
                          consensusOV, and the deconvolution dependencies.
                          Tagged 2026-02-12.

    Dockerfile            built on top of it, adding what the figure and
                          simulation scripts need. Tagged 2026-09-14, and
                          the one the Methods cite.

## Building

    cd <repo root>
    docker build -t biohpc_slt97/instaprism_updated:2026-09-14 -f docker/Dockerfile .

Twenty to forty minutes, most of it the Python environment that
zellkonverter needs. Docker caches each step, so a failed package is a
one-line fix and a fast rebuild.

## What the second step adds, and why

EnrichmentBrowser, which run_consensusov.R uses to map Ensembl
identifiers to Entrez. Without it every simulation design fails at the
classification step.

fgsea and msigdbr, for the Hallmark enrichment in Figure S12.

ggrepel, cowplot, patchwork and metafor, used across the figure scripts.

And the zellkonverter Python environment, built here rather than on
first use. zellkonverter writes the h5ad through basilisk, which builds
its own environment and ignores RETICULATE_PYTHON. Left to itself on a
machine that has never run it, that means compiling CPython from source
in the middle of a pipeline run.

## Running

    docker run --rm -it \
      --user $(id -u):$(id -g) \
      -e HOME=/work/.dockerhome \
      -v <your clone>:/work \
      -v <your Schildkraut directory>:/data/Schildkraut:ro \
      -w /work \
      biohpc_slt97/instaprism_updated:2026-09-14 bash

HOME has to point somewhere writable inside the container, which is why
it is set to a directory inside the mounted repository. That directory
is gitignored.

The second mount is only needed for the Schildkraut cohort. Without it
the deconvolution pipeline runs on the nine public cohorts.