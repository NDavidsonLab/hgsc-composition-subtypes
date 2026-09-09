# Cellular composition and the transcriptomic subtypes of HGSC

Code for the paper. Two claims and the analyses behind them: that the
consensusOV subtype labels track how much of each cell type a tumor
contains, and that setting composition while holding the malignant cells
fixed moves the label.

## Layout

    reference/        GSE180661, fetched and split once for both pipelines
    simulation/       pseudobulk tumors of known composition
    deconvolution/    ten primary cohorts, deconvolved and subtyped
    scripts/          figures, one directory per figure
    results/          panels and the tables behind them
    data_local/       inputs and intermediates (not in version control)
    docs/             notes, and superseded code kept for the record

## Running it

Four stages, in order. Each depends on what came before.

**1. The single-cell atlas.** Downloads 30 GB from GEO, verifies it, and
splits it into chunks both pipelines read.

    cd reference
    snakemake -j 1
    snakemake -j 1 check      # what the chunks contain

The check reports the annotation rate, how many patients are
represented, and epithelial cells per patient. Worth reading: if the
patient count is well below 41, the seeded shuffle did not take effect
and everything downstream is built on a handful of patients.

**2. The primary cohorts.** Ten of them, ending at `merged_ALL.csv`,
which is the one file every figure reads.

    cd deconvolution
    snakemake -j 4

**3. The simulated designs.** Ten designs where composition is counted or
set rather than inferred.

    cd simulation/snakemake
    snakemake -j 1

One core. Every design holds the whole annotated matrix in memory, so
two at once exhausts RAM and the job is killed with no traceback, which
looks like a code error and is not one.

Note the order: the simulation pipeline runs **after** deconvolution,
because three of its designs take their background composition from
`merged_ALL.csv`, using its median and its quantiles. Changing the
cohort set therefore changes the designs.

**4. The figures.** From the repository root, in order. Figures 3, 4 and
5 read what the ones before them wrote.

    Rscript scripts/fig1/99_run_Fig1.R results/Fig1_mixture \
      data_local/deconvolution/merged/merged_ALL.csv

    Rscript scripts/fig2/99_run_Fig2.R results/Fig2_designs

    Rscript scripts/fig3/99_run_Fig3.R results/Fig3_composition

    Rscript scripts/fig4/99_run_Fig4.R \
      data_local/deconvolution/deconvolution_input \
      data_local/deconvolution/merged \
      results/Fig4_PCA_expression 5000 10

    Rscript scripts/fig5/99_run_Fig5.R \
      data_local/deconvolution/merged/merged_ALL.csv \
      data_local/deconvolution/deconvolution_input \
      results/Fig4_PCA_expression \
      results/Fig5_prediction 10 \
      data_local/deconvolution/0_data/sce_objects \
      data_local/deconvolution/tissuegrant_epidata_07212023.csv

Figure 2 must run before Figure 3, which marks the crossover positions
Figure 2 computes. Figure 4 must run before Figure 5, which uses the
same 5,000-gene feature set rather than selecting its own.

Each driver checks its inputs and names what is missing, so a wrong
order fails with an explanation rather than partway through.

## Data you have to obtain

Most of it downloads. Three things do not.

**Schildkraut RNA-seq.** Controlled access through dbGaP under accession
phs002262.v3.p1. Two SummarizedExperiment objects, one per self-reported
race group. Request them, then point `nonpublic_paths` in
`deconvolution/config.yml` at your copy. If they are absent the pipeline
drops that cohort, reports which nine it is running, and continues.

**Schildkraut clinical data**, `tissuegrant_epidata_07212023.csv`, which
carries survival, stage and age. Figure 5's survival panels read it
directly. It comes with the dbGaP request.

**The expanded reference**,
`instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx`. The
Schildkraut cohort deconvolved against the fourteen-population reference
of Ivich et al. (2026) bioRxiv, which combines GSE217517 with adipocytes from
GSE176171. Provided by those authors rather than derived here. Figure 3G and
Supp Figure S10 reads it.

Put the last two in `data_local/deconvolution/`.

## What the nine public cohorts do and do not cover

Without Schildkraut you get 1,590 tumors and every analysis except the
ones that cohort carries: Figure 3F and 3G, the expanded-reference
comparison in Figure S10, and the survival analysis, where Schildkraut
contributes 571 of 1,600 tumors and 445 of the events.

The published results use all ten cohorts.

## Environment

Everything runs in one container:

    docker run --rm -it \
      --user $(id -u):$(id -g) \
      -e HOME=/work/.dockerhome \
      -e R_LIBS_USER=/work/.Rlib \
      -e RETICULATE_PYTHON=/usr/bin/python3 \
      -v <repo>:/work \
      -v <path to>/.dockerhome:/work/.dockerhome \
      -v <path to>/Schildkraut:/data/Schildkraut:ro \
      -w /work \
      biohpc_slt97/instaprism_updated:2026-02-12 bash

`HOME` matters more than it looks. `zellkonverter` writes the h5ad
through basilisk, which builds its own Python environment and ignores
`RETICULATE_PYTHON`. That environment is cached under `HOME`, so
pointing `HOME` somewhere new sends it to compile CPython from source.
Mount the directory that already holds the cache.

## Reproducibility

Seeded throughout: the chunk shuffle, the design sampling and the PCA
all use seed 302. The same run twice gives the same numbers.

`data_local/` is outside version control. It holds about 70 GB of
downloaded inputs and intermediates, all of which the pipelines rebuild.

## Notes

The figures read one file per design or cohort. Each carries the
composition every sample was built at or inferred to have, what was
varied to build it, and the subtype it was called, so no analysis joins
two tables on row order.

TCGA is profiled on two platforms and 226 patients appear on both. They
are deduplicated once, in `scripts/fig5/01_build_inputs.R`, keeping the
RNA-seq profile, which is why the expression analyses use 1,935 tumors
where the compositional ones use 2,161.
