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

    packages.csv          every R package in the image and its version

## Getting the image

Either build it:

    cd <repo root>
    docker build -t biohpc_slt97/instaprism_updated:2026-09-14 -f docker/Dockerfile .

Twenty to forty minutes, most of it the Python environment. Docker
caches each step, so a package that fails is a one-line fix and a fast
rebuild. Building the base image first is only necessary if you do not
already have it; `docker images` will say.

Or load a saved copy, if one has been shared with you:

    docker load -i instaprism_updated_2026-09-14.tar

## What the second step adds, and why

**EnrichmentBrowser**, which `run_consensusov.R` uses to map Ensembl
identifiers to Entrez. Without it every simulation design fails at the
classification step.

**fgsea and msigdbr**, for the Hallmark enrichment in Figure S12.

**ggrepel, cowplot, patchwork and metafor**, used across the figure
scripts.

**The Python environment zellkonverter needs**, built here rather than on
first use, which is the part worth explaining.

`zellkonverter` writes the h5ad that the simulation designs are built
from. It does that through `basilisk`, which builds its own isolated
Python environment and ignores `RETICULATE_PYTHON`. Left to itself on a
machine that has never run it, that means installing pyenv and compiling
CPython from source in the middle of a pipeline run, which takes about an
hour and produces no useful output.

Building it during the image build avoids that, but three things have to
happen afterward or the environment is unusable by anyone but root:

  The lock files basilisk leaves behind are removed. They are created
  during the build, owned by root and mode 600, and basilisk will not
  proceed past them however the directory permissions are set. The
  symptom is `Cannot open lock file: Permission denied`.

  The environment tree is made readable and traversable by everyone.
  The container runs as the calling user rather than root, and
  root-owned directories inside the environment stop the run.

  `/root/.pyenv` is made readable. basilisk builds the environment as a
  virtualenv whose interpreter symlinks into root's home, so without
  this the symlink resolves to nothing and the run fails with
  `Specified version of python ... does not exist` even though the file
  is plainly there.

The build ends with two checks: that every package the pipelines need is
present, and that every directory in the environment is traversable by a
non-root user. Either failing stops the build rather than a run.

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

Nothing else needs to be mounted. The container sees only the repository
and that directory, so anything you have to copy in is copied on the
host.

## Recording versions

`packages.csv` lists every R package in the image and its version. It is
what the Methods refer to, because Bioconductor resolves versions at
build time and the Dockerfile alone does not pin them.

Regenerate it whenever the image changes:

    docker run --rm biohpc_slt97/instaprism_updated:2026-09-14 \
      Rscript -e 'write.csv(installed.packages()[, c("Package","Version")], "", row.names = FALSE)' \
      > docker/packages.csv