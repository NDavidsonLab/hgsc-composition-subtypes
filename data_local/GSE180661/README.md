# data_local/GSE180661

Written by `reference/`. Do not populate this by hand.

    cd reference
    snakemake -j 1

That downloads the 30 GB matrix from GEO, verifies it, and splits it
into five chunks of 100,000 droplets in a seeded random order. The
shuffle matters: GEO deposits this atlas sample by sample, so an
unshuffled first chunk would be a handful of patients rather than a
cross-section of all 41.

Both pipelines read from here. The simulation pipeline takes all five
chunks, giving the 500,000 droplets the paper draws on; the
deconvolution pipeline takes the first, to build its reference and the
master gene list.

To use a copy you already have, point `chunks_dir` in
`reference/config.yml` at it rather than copying files in.

After a run, `snakemake -j 1 check` reports the annotation rate, how
many patients are represented, and epithelial cells per patient.