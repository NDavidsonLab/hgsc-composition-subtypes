# data_local/deconvolution

Inputs and intermediates for the deconvolution pipeline. Nothing here is
in version control: most of it downloads, and the rest cannot be
redistributed.

## What you have to put here

Three files. The first two come with the dbGaP request for the Schildkraut cohort
(phs002262.v3.p1); neither can be downloaded.

    tissuegrant_epidata_07212023.csv
        Schildkraut clinical data: survival time, vital status, stage
        and age. Figure 5's survival panels read it directly.

    instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx
        The Schildkraut cohort deconvolved against the fourteen-
        population reference of Ivich et al., which combines GSE217517
        with adipocytes from GSE176171. Provided by those authors
        rather than derived here. Figure 3G and Figure S10 read it.
    
    schildkraut_samples_final.tsv
        The 571 samples of the 588 profiled that pass the Schildkraut
        QC pipeline, with the exclusion flags behind that decision. It
        defines the cohort: everything downstream filters against it,
        which is where 571 comes from.

        Built by make_schildkraut_manifest.R from two supplementary
        metadata tables that are not in this repository, so for now it
        is supplied rather than derived. It comes with the dbGaP
        request.

The two Schildkraut RNA-seq objects are not put here. Controlled-access
data should not sit inside the repository, even in a gitignored
directory, so they stay wherever you keep them and are mounted read-only
at `/data/Schildkraut`:

    -v /path/to/your/Schildkraut:/data/Schildkraut:ro

`nonpublic_paths` in `deconvolution/config.yml` points at that mount
rather than at a path inside the repository. The full run command is in
`docker/README.md`.

Without any of these the pipeline runs on the nine public cohorts and
reports which ones it used.

## What appears here on its own

    0_data/sce_objects/      curatedOvarianData objects, fetched
    geo_cache/               GEO downloads
    deconvolution_input/     one expression matrix per cohort
    consensusov_output/      subtype calls per cohort
    deconvolution_output/    InstaPrism proportions per cohort
    merged/merged_ALL.csv    the one file every figure reads
    master_gene_list.tsv     the gene set every cohort is put on