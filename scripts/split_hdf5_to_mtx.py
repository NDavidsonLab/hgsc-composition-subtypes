#!/usr/bin/env python3
# ============================================================
# Split single-cell HDF5 into 10X-style MTX chunks
#
# Purpose:
#   Split a large single-cell expression matrix stored in HDF5
#   format (AnnData-style sparse CSC) into multiple 10X-style
#   Matrix Market (MTX) chunks suitable for downstream loading
#   by DropletUtils / read10xCounts.
#
#   If the input HDF5 file is not present locally, it will be
#   automatically downloaded from GEO (currently hardcoded for
#   GSE180661).
#
# Usage:
#   split_hdf5_to_mtx.py config.yml dataset_name [out_dir]
#
# Inputs:
#   - config.yml     : pipeline configuration file
#   - dataset_name  : dataset key under config['datasets']
#   - out_dir       : optional override for chunk output directory
#
# Required config fields (config.yml datasets[dataset_name]):
#   - h5_file    : name of HDF5 file to split
#   - chunks_dir: directory where part_* subdirectories will be written
#   - chunk_size: number of cells per chunk (default: 100000)
#
# Outputs:
#   - part_1/, part_2/, ... directories under chunks_dir or out_dir
#     Each containing:
#       - matrix.mtx
#       - features.tsv
#       - barcodes.tsv
# ============================================================

import numpy as np
import h5py
import yaml
import os
import sys
import requests
from tqdm import tqdm

# ------------------------------------------------------------
# Helper: usage
# ------------------------------------------------------------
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
# Determine output directory for chunked MTX files
#   Priority: CLI out_dir > config datasets[dataset]['chunks_dir']
# ------------------------------------------------------------
dataset_dir = out_dir_override or dataset.get("chunks_dir")
if not dataset_dir:
    raise ValueError(
        f"chunks_dir is missing for dataset '{dataset_name}', and no out_dir was provided."
    )

os.makedirs(dataset_dir, exist_ok=True)

# ------------------------------------------------------------
# Resolve input HDF5 file and chunk size
# ------------------------------------------------------------
h5_file_name = dataset.get("h5_file")
if not h5_file_name:
    raise ValueError(f"h5_file is missing for dataset '{dataset_name}' in config.yml.")

infile = os.path.join(dataset_dir, h5_file_name)
chunk_size = int(dataset.get("chunk_size", 100000))

# ------------------------------------------------------------
# STEP 1 — Download HDF5 file from GEO if missing
# ------------------------------------------------------------
if not os.path.exists(infile):
    print(f"[DOWNLOAD] {infile} not found — fetching from GEO...")

    # Direct GEO link for GSE180661 HDF5 file (public)
    # NOTE: if generalizing beyond GSE180661, move URL into config.yml.
    geo_url = (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180661/suppl/"
        "GSE180661_matrix.h5"
    )

    response = requests.get(geo_url, stream=True)
    response.raise_for_status()
    total_size = int(response.headers.get("content-length", 0))

    tmp_infile = infile + ".tmp"
    with open(tmp_infile, "wb") as f, tqdm(
        desc=f"Downloading {os.path.basename(infile)}",
        total=total_size,
        unit="B",
        unit_scale=True,
        unit_divisor=1024,
    ) as bar:
        for chunk in response.iter_content(chunk_size=8192):
            if chunk:
                f.write(chunk)
                bar.update(len(chunk))

    os.replace(tmp_infile, infile)
    print(f"[DOWNLOAD] File saved to {infile}")
else:
    print(f"[CHECK] Found existing HDF5 file: {infile}")

# ------------------------------------------------------------
# STEP 2 — Read sparse CSC matrix and metadata from HDF5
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
print(f"[INFO] Found {n_cells:,} cells × {n_genes:,} genes across {n_chunks} chunks")

# ------------------------------------------------------------
# STEP 3 — Write each chunk as 10X-style MTX triplets
#
# Notes:
#   - MatrixMarket format uses 1-based indexing.
#   - Values are written as 'real' to support non-integer data.
# ------------------------------------------------------------
for part_idx in range(n_chunks):
    start = part_idx * chunk_size
    end = min((part_idx + 1) * chunk_size, n_cells)

    start_ptr = indptr[start]
    end_ptr = indptr[end]

    local_indices = indices[start_ptr:end_ptr]
    local_data = data[start_ptr:end_ptr]

    # Build column IDs (1..chunk_ncells) for each nonzero entry
    cell_offsets = indptr[start : end + 1] - start_ptr
    col_ids = np.zeros_like(local_data, dtype=np.int64)

    # Assign each nonzero to its cell (column)
    for i in range(end - start):
        col_ids[cell_offsets[i] : cell_offsets[i + 1]] = i + 1

    # MatrixMarket triplets: (row, col, value), 1-based
    mtx_chunk = np.column_stack((local_indices + 1, col_ids, local_data))
    chunk_ncells = end - start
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

    # barcodes.tsv: one cell barcode per line
    np.savetxt(tmp_bc, cells[start:end], fmt="%s")
    os.replace(tmp_bc, bc_path)

    print(f"[OK] Wrote {partdir} ({chunk_ncells} cells, {nnz:,} nonzeros)")

print("[DONE] HDF5 successfully split into valid .mtx chunks.")
