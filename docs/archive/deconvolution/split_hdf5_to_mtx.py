#!/usr/bin/env python3
# ============================================================
# Split single-cell HDF5 into 10X-style MTX chunks
#
# Usage:
#   split_hdf5_to_mtx.py config.yml dataset_name [out_dir]
#
# Required config fields (config.yml datasets[dataset_name]):
#   - h5_file      : name of HDF5 file to split
#   - chunks_dir   : permanent home of the HDF5; default chunk output dir
#   - chunk_size   : cells per chunk (default: 100000)
# Optional:
#   - h5_url       : download URL (defaults to the GSE180661 GEO path)
#   - shuffle_seed : if set, permute cell order before chunking so that
#                    part_1 is a RANDOM sample of the dataset
#
# ------------------------------------------------------------
# CHANGELOG (this revision)
#   FIXED: the HDF5 source path was resolved against `dataset_dir`, which
#     is the *staging* directory when out_dir is passed. The script
#     therefore never found an existing HDF5, re-downloaded ~30 GB into a
#     throwaway directory on every run, and lost it whenever the run
#     failed. Four abandoned .split_stage_* dirs, each holding a
#     differently-truncated copy, were the result. The HDF5 now always
#     resolves to chunks_dir; only part_* chunk output honours out_dir.
#   ADDED: resumable download (HTTP Range) so an interrupted transfer
#     continues rather than restarting.
#   ADDED: integrity verification before the file is moved into place. A
#     truncated download is deleted rather than left looking valid.
#   ADDED: pre-flight check on an existing HDF5, so a corrupt file left
#     by an earlier run is detected and re-fetched.
#   ADDED: optional seeded shuffle of cell order before chunking.
#     Without it, part_1 is the first N droplets in file order. GEO
#     deposits are commonly ordered by sample, so part_1 would be a
#     handful of patients rather than a cross-section of all of them —
#     and part_1 is what builds the deconvolution reference and the
#     master gene list.
# ============================================================

import numpy as np
import h5py
import yaml
import os
import sys
import requests
from tqdm import tqdm


def usage():
    print("Usage: split_hdf5_to_mtx.py config.yml dataset_name [out_dir]")
    sys.exit(1)


# ------------------------------------------------------------
# Parse command-line arguments
# ------------------------------------------------------------
if len(sys.argv) not in (3, 4):
    usage()

config_file, dataset_name = sys.argv[1], sys.argv[2]
out_dir_override = sys.argv[3] if len(sys.argv) == 4 else None

# ------------------------------------------------------------
# Load config and dataset entry
# ------------------------------------------------------------
with open(config_file, "r") as cfg:
    params = yaml.safe_load(cfg)

if "datasets" not in params or dataset_name not in params["datasets"]:
    raise KeyError(f"Dataset '{dataset_name}' not found under config['datasets'].")

dataset = params["datasets"][dataset_name]

# ------------------------------------------------------------
# Resolve directories
#
# Two DIFFERENT directories, and conflating them was the original bug:
#   h5_dir      - permanent home of the source HDF5. Always chunks_dir.
#   dataset_dir - where part_* chunks are written. The staging dir when
#                 the Snakefile passes one, so a failed run leaves no
#                 half-written chunks in the real output directory.
# ------------------------------------------------------------
h5_dir = dataset.get("chunks_dir")
if not h5_dir:
    raise ValueError(f"chunks_dir is missing for dataset '{dataset_name}' in config.yml.")
os.makedirs(h5_dir, exist_ok=True)

dataset_dir = out_dir_override or h5_dir
os.makedirs(dataset_dir, exist_ok=True)

h5_file_name = dataset.get("h5_file")
if not h5_file_name:
    raise ValueError(f"h5_file is missing for dataset '{dataset_name}' in config.yml.")

infile = os.path.join(h5_dir, h5_file_name)
chunk_size = int(dataset.get("chunk_size", 100000))
shuffle_seed = dataset.get("shuffle_seed")

h5_url = dataset.get(
    "h5_url",
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180661/suppl/GSE180661_matrix.h5",
)

print(f"[PATH] HDF5 source : {infile}")
print(f"[PATH] chunk output: {dataset_dir}")


# ------------------------------------------------------------
# Integrity helper
# ------------------------------------------------------------
def h5_is_valid(path):
    """True if the file opens as HDF5 and carries the expected layout.

    A truncated download often still has a plausible size, so checking
    existence alone is not enough - that is how four corrupt copies
    accumulated previously.
    """
    if not os.path.exists(path):
        return False
    try:
        with h5py.File(path, "r") as f:
            if "X" not in f:
                print("[CHECK] File opens but has no 'X' group.")
                return False
            for key in ("data", "indices", "indptr"):
                if key not in f["X"]:
                    print(f"[CHECK] 'X' group is missing '{key}'.")
                    return False
        return True
    except Exception as exc:
        print(f"[CHECK] Not a readable HDF5: {type(exc).__name__}: {exc}")
        return False


def download_h5(url, dest):
    """Download with resume. Verifies before committing to the final path."""
    tmp = dest + ".part"
    existing = os.path.getsize(tmp) if os.path.exists(tmp) else 0

    headers = {}
    if existing:
        headers["Range"] = f"bytes={existing}-"
        print(f"[DOWNLOAD] Resuming from {existing / 1e9:.2f} GB")

    response = requests.get(url, stream=True, headers=headers, timeout=60)

    # 206 = partial content (resume accepted); 200 = full transfer
    if existing and response.status_code == 200:
        print("[DOWNLOAD] Server ignored the Range request; restarting from zero.")
        existing = 0
    elif existing and response.status_code != 206:
        response.raise_for_status()

    response.raise_for_status()

    total = int(response.headers.get("content-length", 0)) + existing
    mode = "ab" if existing else "wb"

    with open(tmp, mode) as fh, tqdm(
        desc=f"Downloading {os.path.basename(dest)}",
        total=total or None,
        initial=existing,
        unit="B",
        unit_scale=True,
        unit_divisor=1024,
    ) as bar:
        for chunk in response.iter_content(chunk_size=1024 * 1024):
            if chunk:
                fh.write(chunk)
                bar.update(len(chunk))

    # Verify the .part file BEFORE moving it into place, so a bad transfer
    # never lands somewhere the next run will trust.
    print("[CHECK] Verifying downloaded file (this takes a few minutes for a large file)...")
    if not h5_is_valid(tmp):
        size_gb = os.path.getsize(tmp) / 1e9
        os.remove(tmp)
        raise RuntimeError(
            f"Downloaded file failed the HDF5 integrity check "
            f"({size_gb:.2f} GB) and was deleted. The transfer was probably "
            f"interrupted. Re-run to try again - the download resumes from a "
            f".part file, so repeated attempts make progress rather than "
            f"starting over."
        )

    os.replace(tmp, dest)
    print(f"[DOWNLOAD] Saved and verified: {dest} ({os.path.getsize(dest) / 1e9:.2f} GB)")


# ------------------------------------------------------------
# STEP 1 - Ensure a valid HDF5 is present
# ------------------------------------------------------------
if os.path.exists(infile):
    print(f"[CHECK] Found existing HDF5: {infile} "
          f"({os.path.getsize(infile) / 1e9:.2f} GB)")
    if h5_is_valid(infile):
        print("[CHECK] Integrity check passed.")
    else:
        print("[CHECK] Existing file is corrupt - removing and re-downloading.")
        os.remove(infile)
        download_h5(h5_url, infile)
else:
    print(f"[DOWNLOAD] {infile} not found - fetching from GEO...")
    download_h5(h5_url, infile)

# ------------------------------------------------------------
# STEP 2 - Read sparse CSC matrix and metadata from HDF5
# ------------------------------------------------------------
print(f"[INFO] Splitting {infile} into {chunk_size}-cell chunks...")

with h5py.File(infile, "r") as f:
    # Expect CSC-like storage under group 'X'
    data = f["X"]["data"][:]
    indices = f["X"]["indices"][:]
    indptr = f["X"]["indptr"][:]

    # Extract gene names
    genes = None
    if "var" in f and hasattr(f["var"], "dtype") and f["var"].dtype.names:
        if "gene_ids" in f["var"].dtype.names:
            genes = np.array(
                [g.decode() if isinstance(g, (bytes, bytearray)) else g for g in f["var"]["gene_ids"]]
            )
        elif "index" in f["var"].dtype.names:
            genes = np.array(
                [g.decode() if isinstance(g, (bytes, bytearray)) else g for g in f["var"]["index"]]
            )

    if genes is None:
        # Fallback: numeric gene indices
        genes = np.array([str(i) for i in range(int(indices.max()) + 1)])

    # Extract cell barcodes
    cells = None
    if "obs" in f and hasattr(f["obs"], "dtype") and f["obs"].dtype.names:
        if "index" in f["obs"].dtype.names:
            cells = np.array(
                [c.decode() if isinstance(c, (bytes, bytearray)) else c for c in f["obs"]["index"]]
            )

    if cells is None:
        cells = np.array([str(i) for i in range(len(indptr) - 1)])

n_cells = len(cells)
n_genes = len(genes)
n_chunks = int(np.ceil(n_cells / chunk_size))
print(f"[INFO] Found {n_cells:,} cells x {n_genes:,} genes across {n_chunks} chunks")

# ------------------------------------------------------------
# STEP 2b - Optional seeded shuffle of cell order
#
# Without this, part_1 is simply the first `chunk_size` columns of the
# file. If the deposit is ordered by sample (usual for GEO), part_1 is a
# few patients rather than a cross-section - and part_1 is what builds
# the deconvolution reference and the master gene list.
# ------------------------------------------------------------
if shuffle_seed is not None:
    rng = np.random.default_rng(int(shuffle_seed))
    perm = rng.permutation(n_cells)
    print(f"[SHUFFLE] Permuted cell order with seed {shuffle_seed}; "
          f"part_1 is a random sample of all {n_cells:,} cells.")
else:
    perm = np.arange(n_cells)
    print("[SHUFFLE] No shuffle_seed in config - keeping original file order. "
          "part_1 will be the first cells in the file, which may not be "
          "representative.")

# ------------------------------------------------------------
# STEP 3 - Write each chunk as 10X-style MTX triplets
#
# Notes:
#   - MatrixMarket format uses 1-based indexing.
#   - Values are written as 'real' to support non-integer data.
#   - With a shuffle, columns are gathered by permuted index rather than
#     sliced contiguously, so the nonzeros for each cell are collected
#     explicitly. The vectorised gather below avoids a Python loop over
#     100,000 columns.
# ------------------------------------------------------------
for part_idx in range(n_chunks):
    start = part_idx * chunk_size
    end = min((part_idx + 1) * chunk_size, n_cells)
    chunk_ncells = end - start

    cols = perm[start:end]                       # original column indices
    col_starts = indptr[cols].astype(np.int64)   # nnz start per column
    col_lens = (indptr[cols + 1] - indptr[cols]).astype(np.int64)
    total_nnz = int(col_lens.sum())

    if total_nnz:
        # Build a flat index into data/indices for every nonzero in this
        # chunk. For column i we want col_starts[i] .. +col_lens[i]-1.
        offsets = np.concatenate(([0], np.cumsum(col_lens)[:-1]))
        gather = np.arange(total_nnz) + np.repeat(col_starts - offsets, col_lens)
        local_indices = indices[gather]
        local_data = data[gather]
        col_ids = np.repeat(np.arange(1, chunk_ncells + 1, dtype=np.int64), col_lens)
    else:
        local_indices = np.array([], dtype=indices.dtype)
        local_data = np.array([], dtype=data.dtype)
        col_ids = np.array([], dtype=np.int64)

    # MatrixMarket triplets: (row, col, value), 1-based
    mtx_chunk = np.column_stack((local_indices + 1, col_ids, local_data))
    nnz = mtx_chunk.shape[0]

    partdir = os.path.join(dataset_dir, f"part_{part_idx + 1}")
    os.makedirs(partdir, exist_ok=True)

    # Write matrix.mtx atomically
    mtx_path = os.path.join(partdir, "matrix.mtx")
    tmp_mtx_path = mtx_path + ".tmp"
    with open(tmp_mtx_path, "w") as o:
        o.write("%%MatrixMarket matrix coordinate real general\n")
        o.write(f"{n_genes} {chunk_ncells} {nnz}\n")
        np.savetxt(o, mtx_chunk, fmt=["%i", "%i", "%.6g"])
    os.replace(tmp_mtx_path, mtx_path)

    # Write features.tsv and barcodes.tsv atomically
    feat_path = os.path.join(partdir, "features.tsv")
    bc_path = os.path.join(partdir, "barcodes.tsv")

    tmp_feat = feat_path + ".tmp"
    tmp_bc = bc_path + ".tmp"

    # features.tsv: one gene identifier per line
    np.savetxt(tmp_feat, genes, fmt="%s", delimiter="\t")
    os.replace(tmp_feat, feat_path)

    # barcodes.tsv: one cell barcode per line, in the SAME permuted order
    # as the matrix columns
    np.savetxt(tmp_bc, cells[cols], fmt="%s")
    os.replace(tmp_bc, bc_path)

    print(f"[OK] Wrote {partdir} ({chunk_ncells} cells, {nnz:,} nonzeros)")

print("[DONE] HDF5 successfully split into valid .mtx chunks.")