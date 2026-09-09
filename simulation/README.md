# simulation

Pseudobulk tumors of known composition, built from annotated single cells
and classified with consensusOV.

Written by Manoel Lixandrao, edited by Stephanie Tanis.

## What it does

A real tumor cannot tell you whether a subtype label reports the cells or
the mixture, because composition and expression arrive together and any
estimate of one comes from the same matrix as the other. These designs
separate them: composition is counted from the cells that went in, or set
by construction, while the cells filling each compartment are held fixed.
Inverting that, composition is held fixed and the cells are varied.

Three stages.

**The annotated object.** `SingleCell_process.Rmd` reads the GSE180661
chunks, keeps the cells the original authors kept, carries the patient
and anatomical site fields through, and writes an h5ad. From 500,000
droplets this gives 337,765 annotated cells across 41 patients and 7
anatomical supersites.

**The designs.** `simulate_designs.py` builds pseudobulk profiles under
each design, writing the mixtures, the composition each was built at, and
metadata naming what was varied. That metadata is what the figures join
on, so a design without it cannot be plotted.

**Classification.** `run_consensusov.R` runs consensusOV on each design
and joins the result back to its composition and metadata, so every
mixture carries both what it was built from and what it was called.

## Running it

Inside the analysis image, from the repository root on the host:

    docker run --rm -it \
      --user $(id -u):$(id -g) \
      -e HOME=/work/.dockerhome \
      -e R_LIBS_USER=/work/.Rlib \
      -e RETICULATE_PYTHON=/usr/bin/python3 \
      -v /local/storage/projects/hgsc-composition-subtypes:/work \
      -v <path to>/.dockerhome:/work/.dockerhome \
      -w /work/simulation/snakemake \
      biohpc_slt97/instaprism_updated:2026-02-12 bash

    snakemake -j 1

**One core.** Every design holds the whole annotated matrix in memory, so
two at once exhausts RAM. The job is killed with no traceback, which
looks like a code error and is not one.

`HOME` matters more than it appears. `zellkonverter` writes the h5ad
through basilisk, which builds its own Python environment and ignores
`RETICULATE_PYTHON`. That environment is cached under `HOME`, so pointing
`HOME` somewhere new sends it to compile CPython from source, which takes
hours and produces nothing useful. Mount the directory that already holds
the cache.

Targets:

    snakemake -j 1                      everything, ten designs
    snakemake -j 1 singlecell           the annotated object only
    snakemake -j 1 designs              designs, no classification
    snakemake -j 1 ../../results/simulation/subtypes_native.csv

## The designs

| design | varies | held fixed | figure |
|---|---|---|---|
| `native` | nothing; each patient at its own composition | | 1C, 1D |
| `epithelial` | the same patients, epithelial cells only | | 1C, 1D |
| `titration_all` | one compartment's proportion | epithelial cells, ratios among the rest | 2B, 2C |
| `specificity_q25/q50/q75` | which patient's epithelial cells | composition, at three epithelial fractions | 2D |
| `specificity_noeq` | the same, pools left at natural depth | | S6B |
| `site` | which anatomical site | composition and patient | 2E |
| `baseline` | all nine compartments, drawn uniformly | nothing | 2F |
| `empirical` | all nine, drawn from primary tumor compositions | nothing | 2G |

Control decreases down the table.

`baseline` is the one design `simulate_designs.py` does not build. Its
empirical mode requires a base composition and resamples from it, so it
cannot draw over the whole range; those mixtures come from the BuDDI
notebook instead. Adding a `--sampling uniform` option to
`simulate_designs.py` would make Fig 2F and 2G one design with one
argument different, and remove both BuDDI and papermill from the
pipeline.

Adding a design to `DESIGNS` in the Snakefile is enough to build and
classify it.

## What it needs first

`reference/`, which fetches GSE180661 and splits it into chunks for both
pipelines.

`merged_ALL.csv` from the deconvolution pipeline. Three designs read it:
the titration takes its background composition from the median, and the
specificity runs take their epithelial fraction from the q25, q50 and q75
quantiles. Both follow the cohort set rather than being hardcoded, so
changing the cohorts changes the designs.

## Outputs

Nothing is written into this directory. Intermediates are large and
regenerable, so they go to `data_local`; the subtype tables are what the
figures read, so they go to `results` alongside the deconvolution
pipeline's. Both are set in `config.yml`.

    data_local/simulation/SingleCell.h5ad
    data_local/simulation/<design>/pseudobulks_df.csv   the mixtures
    data_local/simulation/<design>/prop_df.csv          what each was built at
    data_local/simulation/<design>/metadata_df.csv      what was varied

    results/simulation/subtypes_<design>.csv

Each subtype table is self-contained: one row per mixture per compartment
per subtype, carrying the composition the mixture was built at, what was
varied to build it, the call and its margin. A figure reads one file
rather than joining two on a positional id.

Read by `scripts/fig1`, `scripts/fig2` and `scripts/fig4`, and by
supplementary figures S1 through S7. Fig 4E and 4F read the pseudobulks
directly, to project the simulated tumors into the primary tumor PCA.

## Files

    Snakefile
    config.yml
    SingleCell_process.Rmd      chunks -> annotated h5ad
    simulate_designs.py         h5ad -> pseudobulks, per design
    buddi_version4.ipynb        the uniform-composition design
    run_consensusov.R           classification

One thing is in `docs/archive` rather than here.

`consensous_snake.Rmd` ran consensusOV and then drew scatter plots and
tables. `run_consensusov.R` was derived from it and keeps the
classification, with the same SingleCellExperiment construction, non-zero
gene filter and Ensembl to Entrez mapping; the plotting is now in
`scripts/fig2`.

The `BuDDI_` prefix that used to be on the output filenames is gone
regardless: those files are produced by consensusOV and never involved
BuDDI. Only `buddi_version4.ipynb` itself still does.