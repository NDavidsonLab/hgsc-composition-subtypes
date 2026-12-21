# reference/scripts

Two scripts, both called by the Snakefile rather than run directly,
though either works on its own.

## split_hdf5_to_mtx.py

Fetches `GSE180661_matrix.h5` if it is absent, verifies it, and splits it
into 10x MTX chunks.

    python3 scripts/split_hdf5_to_mtx.py config.yml GSE180661

Four things it handles that a plain download does not. The transfer
resumes from a `.part` file rather than restarting, which matters for
30 GB. The file is verified as readable HDF5 with the expected layout
before it is moved into place, so a truncated download is deleted rather
than left looking valid. An existing file is checked the same way, so a
corrupt copy from an earlier run is detected. And cell order is permuted
with a seed before chunking, so `part_1` is a random draw across all 41
patients rather than whichever samples sit at the front of the deposit.

That last one is not cosmetic. GEO deposits this atlas sample by sample,
and `part_1` is what builds the deconvolution reference and the master
gene list, so without the shuffle both would come from a handful of
patients.

## check_reference.R

Reports what the chunks contain, after the split.

    Rscript scripts/check_reference.R \
      --parts_dir ../data_local/GSE180661 \
      --n_parts 5 \
      --meta ../data_local/GSE180661/GSE180661_GEO_cells.tsv \
      --out ../data_local/GSE180661/reference_summary.tsv

Reads only the barcode files, so it takes seconds. Three numbers are
worth reading before either pipeline runs: the annotation rate, which
should be well above zero and is a barcode-format check rather than a
quality one; the number of patients, which should be close to 41 and
indicates the shuffle worked if it is; and epithelial cells per patient,
which decides how many donors the specificity and site designs can draw
on.