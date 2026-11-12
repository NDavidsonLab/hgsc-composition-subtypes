# Bulk transcriptomic subtypes in high-grade serous ovarian carcinoma are readouts of tumor cellular composition

Stephanie Tanis, Manoel Lixandrão, Adriana Ivich, Laurie Grieshober,
Katherine A. Lawson-Michod, Lindsay J. Collin, Lauren C. Peres,
Lucas A. Salas, Jeffrey R. Marks, Benjamin G. Bitler, Casey S. Greene,
Joellen M. Schildkraut, Jennifer Anne Doherty, Natalie R. Davidson

Code and analysis for the manuscript. An earlier version was posted as
[bioRxiv 2026.04.16.719000](https://doi.org/10.64898/2026.04.16.719000)
under the title "Transcriptomic subtypes in high-grade serous ovarian
cancer are driven by tumor cellular composition". This repository
reflects the revised manuscript, which expands the cohort from 1,834 to
2,161 tumors.

The analyses test two things: whether the consensusOV subtype calls
track how much of each cell type a tumor contains, and whether changing
composition while holding the malignant cells fixed changes the call.

## Layout

    docker/           the image everything runs in
    reference/        GSE180661, fetched and split once for both pipelines
    simulation/       pseudobulk tumors of known composition
    deconvolution/    ten primary cohorts, deconvolved and subtyped
    scripts/          one directory per figure (fig1 to fig5, supp_fig)
                      and supp_table
    results/          panels and the tables behind them
    data_local/       inputs and intermediates (not in version control)

`docker/`, `reference/`, `simulation/` and `deconvolution/` each have a
README covering what they do and what they need. Each figure directory
in `scripts/` has a run file (`fig1_run.txt` and so on) with its
arguments, inputs and outputs, and every script states the same in its
header.

## Before you start

**The container.** Build it once, from the repository root:

    docker build -t biohpc_slt97/instaprism_updated:2026-09-14 \
      -f docker/Dockerfile .

This takes twenty to forty minutes. The image carries R 4.5.2,
Bioconductor 3.22, InstaPrism, consensusOV and everything the figure
scripts need; `docker/packages.csv` records the exact version of each
package. See `docker/README.md` for details.

Then start it:

    docker run --rm -it \
      --user $(id -u):$(id -g) \
      -e HOME=/work/.dockerhome \
      -v <your clone>:/work \
      -v <your Schildkraut directory>:/data/Schildkraut:ro \
      -w /work \
      biohpc_slt97/instaprism_updated:2026-09-14 bash

The second mount is only needed for the Schildkraut cohort. `HOME` is
set to a directory inside the mounted repository because it has to be
writable inside the container.

**Four files you have to obtain.** Everything else downloads. All four
come with the dbGaP request. Copy them in on the host, not from inside
the container, which only sees the repository and the Schildkraut mount.

1. *Schildkraut RNA-seq*, controlled access through dbGaP under
   accession phs002262.v3.p1: two SummarizedExperiment objects, one per
   self-reported race group. Keep them outside the repository and mount
   them at `/data/Schildkraut` as above; `nonpublic_paths` in
   `deconvolution/config.yml` points at that mount.
2. *Schildkraut clinical data*, `tissuegrant_epidata_07212023.csv`, with
   survival, stage and age. Read by the Figure 5 survival panels.
3. *The Schildkraut sample manifest*, `schildkraut_samples_final.tsv`,
   which defines the cohort: the 571 of 588 profiled samples that pass
   that study's QC, with the exclusion flags behind each decision. The
   deconvolution pipeline will not run without it. It is built by
   `make_schildkraut_manifest.R` from two supplementary metadata tables
   that are not in this repository, so for now it is supplied rather
   than derived.
4. *The expanded reference*,
   `instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx`: the
   Schildkraut cohort deconvolved against the 14-population reference of
   Ivich et al. (bioRxiv 2026), which combines GSE217517 with adipocytes
   from GSE176171. Provided by those authors. Read by Figure 3G and Fig.
   S10.

Put files 2 to 4 in `data_local/deconvolution/`, whose README says the
same.

**Space and time.** About 70 GB, most of it the single-cell matrix.
The download takes an hour or two and the deconvolution pipeline a few
hours, so the first three stages are best started and left.

## Running it

Six stages, in order. Each depends on the ones before it.

**1. The single-cell atlas.** Downloads 30 GB from GEO, verifies it, and
splits it into chunks both pipelines read.

    cd reference
    snakemake -j 1
    snakemake -j 1 check      # what the chunks contain

The check reports the annotation rate, the number of patients and the
epithelial cells per patient. If the patient count is well below 41,
the seeded shuffle did not take effect and everything downstream is
built on a handful of patients.

**2. The primary cohorts.** Ten cohorts, ending at `merged_ALL.csv`, the
file every figure reads.

    cd deconvolution
    snakemake -j 4

**3. The simulated designs.** Ten designs in which composition is
counted or set rather than inferred.

    cd simulation/snakemake
    snakemake -j 1

Use one core. Every design holds the whole annotated matrix in memory,
so two at once exhaust RAM and the job is killed with no traceback.

This stage runs after deconvolution because three designs take their
background composition from the median and quantiles of
`merged_ALL.csv`. Changing the cohort set therefore changes the designs.

**4. The figures.** From the repository root, in this order:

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

Figure 3 reads the crossover positions Figure 2 computes, and Figure 5
reads the PCA scores and the 5,000 feature genes Figure 4 selects, so
those pairs run in that order. Figures 4E, 4F and 5E also read simulated
designs. Inputs outside the default locations are set by environment
variable (`FIG4_SIM_DIR`, `FIG4_GENE_MAP`, `FIG5_SIM`, `FIG5_GSE140082`;
see `fig4_run.txt` and `fig5_run.txt`).

Each driver checks its inputs before running anything and names what is
missing.

**5. The supplementary figures.**

    Rscript scripts/supp_fig/99_run_SuppFigs.R

This checks its inputs, runs the preparation steps that are missing or
out of date, then draws Figs. S1 to S14. Useful flags:

    --only 1,4,5          plot only these figures, and only the
                          preparation steps they need
    --force               rerun the preparation steps even if their
                          outputs are current
    --build_gse217517     build the second-reference titration for
                          Fig. S5A (several hours; skipped by default)

Without `--build_gse217517` the run reports

    [SKIP] 01: GSE217517 row not built; pass --build_gse217517 to build it

and carries on. Fig. S5A is then drawn without the GSE217517 row of its
strips. Passing the flag reproduces the published figure; it builds a
second single-cell reference from GSE217517 and titrates against it.
The GSE217517 data have to be mounted at `/refs/GSE217517` (or passed
with `--gse217517_dir`). See `scripts/supp_fig/supp_fig_run.txt`.

**6. The supplementary tables.** Collected from what the figures wrote:

    Rscript scripts/supp_table/build_supp_tables.R

Nothing is recomputed, so a table cannot disagree with the figure it
came from. A missing source is named at the end of the run, which also
makes the run a check that every supplementary figure has been made.

## Without the Schildkraut cohort

Without the two Schildkraut RNA-seq objects the pipeline runs on the
nine public cohorts (1,590 tumors) and reports which cohorts it used.
The sample manifest is only needed when the Schildkraut cohort is
present. Every analysis runs except those that depend on that cohort:
Figure 3F and 3G, Fig. S10, and the survival analysis, where Schildkraut
contributes 571 of 1,600 tumors and 445 of the events.

The published results use all ten cohorts.

## Reproducibility

Every random step is seeded. The chunk shuffle, the design sampling and
the supplementary figures use seed 302; the main figure scripts set
their own (the PCA, model fits, bootstraps and point jitter), noted
where each is set. The same run twice gives the same numbers.

`docker/packages.csv` records the version of every R package in the
image, which is what the Methods cite. Bioconductor resolves versions
at build time, so the Dockerfile alone does not pin them.

`data_local/` and `results/` are not in version control; the pipelines
rebuild both.

## Notes

Every panel is written with a `.tsv` or `.csv` of the values it plots,
so a number in the paper can be checked without rerunning anything.

The figures read one file per design or cohort. Each carries the
composition every sample was built at or inferred to have, what was
varied to build it, and the subtype it was called, so no analysis joins
two tables on row order.

TCGA is profiled on two platforms and 226 patients appear on both. They
are deduplicated once, in `scripts/fig4/01_pca.R`, keeping the RNA-seq
profile, and Figure 5 inherits that tumor set. This is why the
expression analyses (PCA, prediction, survival) start from 1,935
tumors and the compositional ones from 2,161.