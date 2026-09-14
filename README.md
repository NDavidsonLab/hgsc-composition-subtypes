# Bulk transcriptomic subtypes in high-grade serous ovarian carcinoma are readouts of tumor cellular composition

Stephanie Tanis, Manoel Lixandrão, Adriana Ivich, Laurie Grieshober,
Katherine A. Lawson-Michod, Lindsay J. Collin, Lauren C. Peres,
Lucas A. Salas, Jeffrey R. Marks, Benjamin G. Bitler, Casey S. Greene,
Joellen M. Schildkraut, Jennifer Anne Doherty, Natalie R. Davidson

Code and analysis for the manuscript. An earlier version was posted as
[bioRxiv 2026.04.16.719000](https://doi.org/10.64898/2026.04.16.719000)
under the title "Transcriptomic subtypes in high-grade serous ovarian
cancer are driven by tumor cellular composition"; this repository
reflects the revised manuscript, which expands the cohort from 1,834 to
2,161 tumors.

Two claims and the analyses behind them: that the consensusOV subtype
labels track how much of each cell type a tumor contains, and that
setting composition while holding the malignant cells fixed moves the
label.

## Layout

    docker/           the image everything runs in
    reference/        GSE180661, fetched and split once for both pipelines
    simulation/       pseudobulk tumors of known composition
    deconvolution/    ten primary cohorts, deconvolved and subtyped
    scripts/          figures, one directory per figure
    results/          panels and the tables behind them
    data_local/       inputs and intermediates (not in version control)

Each directory has its own README covering what it does and what it
needs.

## Before you start

**The container.** Build it once, from the repository root:

    docker build -t biohpc_slt97/instaprism_updated:2026-09-14 \
      -f docker/Dockerfile .

Twenty to forty minutes. It carries R 4.5.2, Bioconductor 3.22,
InstaPrism, consensusOV and everything the figure scripts need;
`docker/packages.csv` records the exact version of each. See
`docker/README.md` for what it contains and why.

Then start it:

    docker run --rm -it \
      --user $(id -u):$(id -g) \
      -e HOME=/work/.dockerhome \
      -v <your clone>:/work \
      -v <your Schildkraut directory>:/data/Schildkraut:ro \
      -w /work \
      biohpc_slt97/instaprism_updated:2026-09-14 bash

The second mount is only needed for the Schildkraut cohort. `HOME` has
to point somewhere writable inside the container, which is why it is set
to a directory inside the mounted repository.

**Four files you have to obtain.** Everything else downloads. All four
come with the dbGaP request, and all are copied in on the host rather
than from inside the container, which only sees the repository and the
Schildkraut mount.

*Schildkraut RNA-seq*, controlled access through dbGaP under accession
phs002262.v3.p1. Two SummarizedExperiment objects, one per self-reported
race group. Request them, keep them outside the repository, and mount
them at `/data/Schildkraut` as above; `nonpublic_paths` in
`deconvolution/config.yml` points at that mount.

*Schildkraut clinical data*, `tissuegrant_epidata_07212023.csv`, which
carries survival, stage and age. Figure 5's survival panels read it.
Comes with the dbGaP request.

*The Schildkraut sample manifest*, `schildkraut_samples_final.tsv`,
which defines the cohort: the 571 samples of the 588 profiled that pass
that study's QC, with the exclusion flags behind the decision.
Everything downstream filters against it, and the deconvolution pipeline
will not run without it. It is built by `make_schildkraut_manifest.R`
from two supplementary metadata tables that are not in this repository,
so for now it is supplied rather than derived.

*The expanded reference*,
`instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx`. The
Schildkraut cohort deconvolved against the fourteen-population reference
of Ivich et al. (bioRxiv 2026), which combines GSE217517 with adipocytes
from GSE176171. Provided by those authors rather than derived here.
Figure 3G and Figure S10 read it.

Put the last three in `data_local/deconvolution/`, which has a README
saying the same thing.

**Space and time.** About 70 GB, most of it the single-cell matrix.
Downloading it takes an hour or two and the deconvolution pipeline a few
hours, so the first three stages are best started and left.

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

**4. The figures.** From the repository root.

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

**5. The supplementary figures.** One driver, in the same shape as the
figure drivers above.

    Rscript scripts/supp_fig/99_run_SuppFigs.R

It checks its inputs first and names anything missing, then runs the
fourteen figures in order. Three flags are worth knowing about:

    --only 1,4,5          plot only these figures, and only the prep
                          steps they need
    --force               rerun the two preparation steps even if their
                          outputs are current
    --build_gse217517     build the independent-reference comparison in
                          Fig. S5, which takes hours and is skipped by
                          default

Without `--build_gse217517` the run reports

    [SKIP] 01: GSE217517 row not built; pass --build_gse217517 to build it

and carries on. Figure S5 is then drawn without the independent-reference
row, so it has fewer bars than the published version. That is the flag,
not a fault. Passing it reproduces the figure as published and takes
several hours, since it builds a second single-cell reference from
GSE217517 and titrates against it.

**6. The supplementary tables.** Collected from what the figures wrote:

    Rscript scripts/supp_table/build_supp_tables.R

Nothing is recomputed there, so a table cannot disagree with the figure
it came from. Any source that is missing is named at the end rather than
producing a shorter table quietly, which makes the run double as a check
that every supplementary figure has been made.

## What the nine public cohorts do and do not cover

Without the two Schildkraut RNA-seq objects the pipeline runs on nine
cohorts and 1,590 tumors, and reports which ones it used rather than
failing. The sample manifest is only needed when that cohort is present. That covers every
analysis except the ones that cohort carries: Figure 3F and 3G, the
expanded-reference comparison in Figure S10, and the survival analysis,
where Schildkraut contributes 571 of 1,600 tumors and 445 of the events.

The published results use all ten cohorts.

## Reproducibility

Seeded throughout: the chunk shuffle, the design sampling and the PCA
all use seed 302, so the same run twice gives the same numbers.

`docker/packages.csv` records the version of every R package in the
image, which is what the Methods refer to. Bioconductor resolves
versions at build time, so the Dockerfile alone does not pin them.

`data_local/` and `results/` are outside version control. Both are
rebuilt by the pipelines.

## Notes

Every panel has a companion `.tsv` or `.csv` carrying the values it
plots, so a number in the paper can be checked without rerunning
anything.

The figures read one file per design or cohort. Each carries the
composition every sample was built at or inferred to have, what was
varied to build it, and the subtype it was called, so no analysis joins
two tables on row order.

TCGA is profiled on two platforms and 226 patients appear on both. They
are deduplicated once, in `scripts/fig5/01_build_inputs.R`, keeping the
RNA-seq profile, which is why the expression analyses use 1,935 tumors
where the compositional ones use 2,161.