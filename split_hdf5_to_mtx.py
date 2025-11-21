#!/usr/bin/env python3
import numpy as np
import h5py
import yaml
import os
import sys
import requests
from tqdm import tqdm

# ============================================================
# Split single-cell HDF5 into 10X-style MTX chunks
# Automatically downloads file from GEO if missing
# ============================================================

if len(sys.argv) != 3:
    print("Usage: split_hdf5_to_mtx.py config.yml dataset_name")
    sys.exit(1)

config_file, dataset_name = sys.argv[1], sys.argv[2]
with open(config_file, "r") as cfg:
    params = yaml.safe_load(cfg)

dataset = params["datasets"][dataset_name]
dataset_dir = dataset["chunks_dir"]
os.makedirs(dataset_dir, exist_ok=True)

infile = os.path.join(dataset_dir, dataset["h5_file"])
chunk_size = dataset.get("chunk_size", 100000)

# ------------------------------------------------------------
# STEP 1 — Download if missing
# ------------------------------------------------------------
if not os.path.exists(infile):
    print(f"[DOWNLOAD] {infile} not found — fetching from GEO...")

    # Direct GEO link for GSE180661 HDF5 file (public)
    # You can change this if you later mirror to a faster source.
    geo_url = (
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180661/suppl/"
        "GSE180661_matrix.h5"
    )

    response = requests.get(geo_url, stream=True)
    response.raise_for_status()
    total_size = int(response.headers.get("content-length", 0))

    with open(infile, "wb") as f, tqdm(
        desc="Downloading GSE180661_matrix.h5",
        total=total_size,
        unit="B",
        unit_scale=True,
        unit_divisor=1024,
    ) as bar:
        for chunk in response.iter_content(chunk_size=8192):
            f.write(chunk)
            bar.update(len(chunk))

    print(f"[DOWNLOAD] File saved to {infile}")
else:
    print(f"[CHECK] Found existing HDF5 file: {infile}")

# ------------------------------------------------------------
# STEP 2 — Split into MTX chunks
# ------------------------------------------------------------
print(f"[INFO] Splitting {infile} into {chunk_size}-cell chunks...")

with h5py.File(infile, "r") as f:
    data = f["X"]["data"][:]
    indices = f["X"]["indices"][:]
    indptr = f["X"]["indptr"][:]

    # Extract gene and cell names safely
    if "var" in f and "gene_ids" in f["var"].dtype.names:
        genes = np.array(
            [g.decode() if isinstance(g, bytes) else g for g in f["var"]["gene_ids"]]
        )
    elif "var" in f and "index" in f["var"].dtype.names:
        genes = np.array(
            [g.decode() if isinstance(g, bytes) else g for g in f["var"]["index"]]
        )
    else:
        genes = np.arange(len(f["X"]["indices"]))

    if "obs" in f and "index" in f["obs"].dtype.names:
        cells = np.array(
            [c.decode() if isinstance(c, bytes) else c for c in f["obs"]["index"]]
        )
    else:
        cells = np.arange(len(f["X"]["indptr"]) - 1)

n_cells = len(cells)
n_genes = len(genes)
n_chunks = int(np.ceil(n_cells / chunk_size))
print(f"[INFO] Found {n_cells:,} cells × {n_genes:,} genes across {n_chunks} chunks")

# ------------------------------------------------------------
# STEP 3 — Write each chunk independently
# ------------------------------------------------------------
for part_idx in range(n_chunks):
    start = part_idx * chunk_size
    end = min((part_idx + 1) * chunk_size, n_cells)

    start_ptr = indptr[start]
    end_ptr = indptr[end]
    local_indices = indices[start_ptr:end_ptr]
    local_data = data[start_ptr:end_ptr]

    cell_offsets = indptr[start:end + 1] - start_ptr
    col_ids = np.zeros_like(local_data, dtype=np.int64)
    for i in range(end - start):
        col_ids[cell_offsets[i]:cell_offsets[i + 1]] = i + 1

    mtx_chunk = np.column_stack((local_indices + 1, col_ids, local_data))
    chunk_ncells = end - start
    nnz = mtx_chunk.shape[0]

    partdir = os.path.join(dataset_dir, f"part_{part_idx + 1}")
    os.makedirs(partdir, exist_ok=True)
    with open(os.path.join(partdir, "matrix.mtx"), "w") as o:
        o.write("%%MatrixMarket matrix coordinate integer general\n")
        o.write(f"{n_genes} {chunk_ncells} {nnz}\n")
        np.savetxt(o, mtx_chunk, fmt="%i")

    np.savetxt(os.path.join(partdir, "features.tsv"), genes, fmt="%s", delimiter="\t")
    np.savetxt(os.path.join(partdir, "barcodes.tsv"), cells[start:end], fmt="%s")

    print(f"[OK] Wrote {partdir} ({chunk_ncells} cells, {nnz:,} nonzeros)")

print("[DONE] HDF5 successfully split into valid .mtx chunks.")
