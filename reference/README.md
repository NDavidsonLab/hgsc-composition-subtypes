# reference

GSE180661, fetched and split once for both pipelines.

    snakemake -j 1

    Snakefile
    config.yml
    scripts/
      split_hdf5_to_mtx.py       fetch, verify and chunk the matrix
      check_reference.R          confirm the chunks are usable

Writes to `data_local/GSE180661`:

    GSE180661_matrix.h5          30 GB, downloaded and verified
    GSE180661_GEO_cells.tsv      per-cell annotations
    part_1 ... part_5            100,000 droplets each, 10x MTX format

`simulation/` reads all five chunks, giving the 500,000 droplets the
paper draws on. `deconvolution/` reads `part_1` to build its
deconvolution reference and the master gene list.

The chunks are in a seeded random order (`shuffle_seed: 302`). GEO
deposits this atlas sample by sample, so without the shuffle `part_1`
would be a handful of patients rather than a cross-section of all 41.
Changing the seed changes which cells everything downstream is built on.

Nothing here is under version control: `data_local/` is gitignored, and
the download is skipped if the files are already present. To use a copy
you already have, point `chunks_dir` in `config.yml` at it.

After a run, `snakemake -j 1 check` reports how many droplets carry an
annotation, how many patients and supersites they span, and the malignant
cells available per patient. That last number is what decides how many
donors can support the specificity and site designs, so it is worth
reading before the simulation pipeline runs.