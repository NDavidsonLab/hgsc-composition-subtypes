# deconvolution

Ten primary HGSC cohorts, deconvolved and subtyped, producing the one
table the figures read.

    snakemake -j 4

`-j 4` lets Snakemake use up to four cores, so several cohorts can run
at once. Raise or lower it to suit your machine; it does not affect the
results.

## What it does

`merged_ALL.csv` is the output that matters: one row per tumor per
compartment, carrying the inferred cell type proportion, the consensusOV
call and the four subtype probabilities, for 2,161 tumors across ten
cohorts. Figures 3, 4 and 5 read it, and so do three of the simulation
designs, which take their background composition from its median and
their epithelial fraction from its quantiles.

Five stages.

**The reference.** `prepare_singlecell.R` reads `part_1` of the
GSE180661 chunks and builds a deconvolution reference;
`make_master_gene_list.R` turns it into the gene list every cohort is put
on. That list is where mitochondrial, ribosomal, MALAT1 and NEAT1 genes
are excluded, so they are absent from every bulk matrix downstream.

**The cohorts.** Three routes in: curatedOvarianData cohorts are fetched
as RDS objects, RNA-seq is loaded from local files, and GEO series
matrices are downloaded. All three end as one matrix per cohort on the
shared gene list.

**Subtypes.** consensusOV per cohort, from HGNC symbols mapped to Entrez.

**Proportions.** InstaPrism per cohort, against its built-in HGSC
reference restricted to the genes shared with that cohort.

**Merge.** The two joined per cohort, then stacked, with the Schildkraut
cohort filtered to its QC-passing samples.

## What it needs first

`reference/`, which fetches GSE180661 and splits it into chunks. This
pipeline reads `part_1`; the simulation pipeline reads the first five.

## Data availability

Nine of the ten cohorts are downloaded by the pipeline: five from
curatedOvarianData, two from GEO as series matrices or raw archives, and
TCGA on both platforms.

**Schildkraut is not.** It is controlled access through dbGaP under
accession phs002262.v3.p1, and cannot be redistributed. Three things
come with that request.

The two RNA-seq objects, one per self-reported race group. Keep them
outside the repository and mount them read-only:

    -v /path/to/your/Schildkraut:/data/Schildkraut:ro

then point `nonpublic_paths` in `config.yml` at the mount:

    nonpublic_paths:
      SCHILDKRAUT_white_rds: "/data/Schildkraut/rna_seq_salmon_gene_quant_full_annotated.RDS"
      SCHILDKRAUT_black_rds: "/data/Schildkraut/rna_seq_full_salmon_gene_quant_full_annotated.RDS"

And `schildkraut_samples_final.tsv`, which goes in
`../data_local/deconvolution/`. It defines the cohort: the 571 samples
of the 588 profiled that pass that study's QC pipeline, with the
exclusion flags behind the decision. `make_merged_ALL.R` filters against
it, which is where 571 comes from, and the pipeline will not run without
it. It is built by `make_schildkraut_manifest.R` from two supplementary
metadata tables that are not in this repository, so for now it is
supplied rather than derived.

Without the two RNA-seq objects the pipeline drops Schildkraut and
reports which cohorts it is running, rather than failing. That is what
someone without dbGaP access gets: nine cohorts, 1,590 tumors, and every
analysis in the paper except the ones Schildkraut carries. Those are
Figure 3F and 3G, the expanded-reference comparison in Figure S10, and
the survival analysis, where Schildkraut contributes 571 of the 1,600
tumors and 445 of the events.

The published results use all ten.

## Datasets excluded, and why

`config.yml` records the cohorts that were screened and rejected, with
the reason for each. Two failed on scale: GSE32062 is a two-colour
Agilent array whose values are log ratios against a reference pool
rather than abundances, and GSE49997 is per-gene centred. Both would
have entered the pipeline looking like ordinary expression. The
`scale_guard` block is the check that stops that happening again.

## Outputs

    data_local/deconvolution/deconvolution_input/     one matrix per cohort
    data_local/deconvolution/consensusov_output/      subtype calls
    data_local/deconvolution/deconvolution_output/    proportions
    data_local/deconvolution/merged/merged_<name>.csv per cohort
    data_local/deconvolution/merged/merged_ALL.csv    all ten stacked

Only the last is read outside this pipeline.

## Figures

None are drawn here. The plotting rules that used to end this file are
in `scripts/fig3` and `scripts/supp_fig`, so a panel can be redrawn
without re-running deconvolution, which takes hours.

## Files

    Snakefile
    config.yml
    scripts/
      prepare_singlecell.R                  part_1 -> deconvolution reference
      make_master_gene_list.R               reference -> gene list
      fetch_curatedOD_export.R              curatedOvarianData -> RDS
      prepare_curatedOD_microarray_local.R  RDS -> bulk_data_<name>.tsv
      prepare_rnaseq.R                      RDS or GEO -> expression_<name>.tsv
      prepare_geo_series.R                  GEO series matrix -> the same
      run_consensusOV_local.R               subtype calls
      instamake_inbuilt.R                   InstaPrism proportions
      merge_consensus_instaprism.R          the two joined, per cohort
      stack_merged.R                        all cohorts stacked
      make_merged_ALL.R                     the Schildkraut manifest applied
      make_schildkraut_manifest.R           builds that manifest, when its
                                            source tables are available