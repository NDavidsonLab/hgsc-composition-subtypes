#!/usr/bin/env python3
# ============================================================
# 02  Cell-level metadata from the primary single-cell reference
#
# Writes one row per cell (label, patient, site, and the embedding if the
# object has one) so the Fig. S1 script never opens an h5ad and reruns in
# seconds while the aesthetics are iterated.
#
# The object is opened backed, so only obs and obsm are read. The count
# matrix of the 337,765-cell reference is never loaded into memory.
#
# Input, built by the simulation pipeline:
#   data_local/simulation/SingleCell.h5ad
# Output, read by the S1 plotting script:
#   data_local/simulation/sc_cells.tsv
#
# Usage (from the repo root):
#   python3 scripts/supp_fig/02_extract_sc_metadata.py --inspect
#   python3 scripts/supp_fig/02_extract_sc_metadata.py \
#     [--h5ad data_local/simulation/SingleCell.h5ad] \
#     [--out  data_local/simulation/sc_cells.tsv] \
#     [--label_col labels] [--patient_col patient_id] \
#     [--site_col tumor_supersite] [--embedding X_umap]
#
# --inspect prints obs columns, obsm keys and label counts, then stops.
# The column names and whether an embedding exists decide what S1 can
# show, so it is worth running once on a new object.
#
# Nothing here is random, so no seed is set.
# ============================================================

import argparse
import os
import sys

import numpy as np
import pandas as pd
import anndata as ad

DEFAULT_H5AD = "data_local/simulation/SingleCell.h5ad"
DEFAULT_OUT = "data_local/simulation/sc_cells.tsv"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", default=DEFAULT_H5AD)
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--inspect", action="store_true",
                    help="print obs columns, obsm keys and label counts, "
                         "then stop")
    ap.add_argument("--label_col", default="labels")
    ap.add_argument("--patient_col", default="patient_id")
    ap.add_argument("--site_col", default="tumor_supersite")
    ap.add_argument("--embedding", default="X_umap",
                    help="key in .obsm; ignored if absent")
    args = ap.parse_args()

    if not os.path.exists(args.h5ad):
        sys.exit(f"Not found: {args.h5ad}. It is built by the simulation "
                 f"pipeline (simulation/snakemake, rule sc_process).")

    adata = ad.read_h5ad(args.h5ad, backed="r")
    try:
        print(f"[LOAD] {adata.shape[0]:,} cells x {adata.shape[1]:,} genes "
              f"(backed; matrix not read)\n")
        obs = adata.obs.copy()
        obs_names = adata.obs_names.astype(str).to_numpy()
        emb = (np.asarray(adata.obsm[args.embedding])
               if args.embedding in adata.obsm else None)
        obsm_keys = list(adata.obsm.keys())
    finally:
        adata.file.close()

    print("obs columns:")
    for c in obs.columns:
        n = obs[c].nunique(dropna=True)
        print(f"   {c:28s} {n:>8,} unique")
    print("\nobsm keys:", obsm_keys or "(none)")

    if args.label_col in obs.columns:
        print(f"\n{args.label_col} counts:")
        print(obs[args.label_col].value_counts(dropna=False).to_string())

    if args.inspect:
        return

    if args.label_col not in obs.columns:
        sys.exit(f"Missing obs column: {args.label_col}. Re-run with --inspect "
                 f"and pass the right --label_col / --patient_col / --site_col.")

    out = pd.DataFrame({"cell_id": obs_names})
    out["label"] = obs[args.label_col].astype(str).to_numpy()

    for src, dest in ((args.patient_col, "patient"), (args.site_col, "site")):
        if src in obs.columns:
            out[dest] = obs[src].astype(str).to_numpy()
        else:
            print(f"[WARN] no '{src}' column; '{dest}' left empty")
            out[dest] = ""

    if emb is None:
        print(f"[WARN] no '{args.embedding}' in obsm. S1 is built without an "
              f"embedding panel; the counts panels do not need one.")
    elif emb.shape[1] < 2:
        print(f"[WARN] {args.embedding} has {emb.shape[1]} dimension(s); "
              f"no embedding written")
    else:
        out["dim1"] = emb[:, 0]
        out["dim2"] = emb[:, 1]
        print(f"[EMB] wrote {args.embedding}, {emb.shape[0]:,} cells")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    out.to_csv(args.out, sep="\t", index=False)
    print(f"\n[SAVE] {args.out}  ({len(out):,} rows)")


if __name__ == "__main__":
    main()
