#!/usr/bin/env python3
# ============================================================
# Pull cell-level metadata (and the UMAP embedding, if present) out of
# the single-cell reference so the S1 plotting script does not have to
# open an h5ad.
#
# Run with no arguments except --h5ad to print what the object contains
# and stop. That is the first thing to do, because the obs column names
# and whether an embedding exists decide what S1 can show.
#
# Usage:
#   python3 extract_sc_metadata.py --h5ad 2_outputs/SingleCell.h5ad --inspect
#
#   python3 extract_sc_metadata.py \
#     --h5ad 2_outputs/SingleCell.h5ad \
#     --out  2_outputs/sc_cells.tsv \
#     [--label_col labels] [--patient_col patient_id] \
#     [--site_col tumor_supersite] [--embedding X_umap]
# ============================================================

import argparse
import sys

import numpy as np
import pandas as pd
import anndata as ad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--inspect", action="store_true",
                    help="print obs columns, obsm keys and label counts, "
                         "then stop")
    ap.add_argument("--label_col", default="labels")
    ap.add_argument("--patient_col", default="patient_id")
    ap.add_argument("--site_col", default="tumor_supersite")
    ap.add_argument("--embedding", default="X_umap",
                    help="key in .obsm; ignored if absent")
    args = ap.parse_args()

    adata = ad.read_h5ad(args.h5ad)
    print(f"[LOAD] {adata.shape[0]:,} cells x {adata.shape[1]:,} genes\n")

    print("obs columns:")
    for c in adata.obs.columns:
        n = adata.obs[c].nunique(dropna=True)
        print(f"   {c:28s} {n:>8,} unique")
    print("\nobsm keys:", list(adata.obsm.keys()) or "(none)")

    if args.label_col in adata.obs.columns:
        print(f"\n{args.label_col} counts:")
        print(adata.obs[args.label_col].value_counts().to_string())

    if args.inspect:
        return

    if args.out is None:
        sys.exit("--out is required unless --inspect is given")

    need = [args.label_col]
    missing = [c for c in need if c not in adata.obs.columns]
    if missing:
        sys.exit(f"Missing obs column(s): {missing}. Re-run with --inspect "
                 f"and pass the right --label_col / --patient_col / --site_col.")

    out = pd.DataFrame({"cell_id": adata.obs_names.astype(str)})
    out["label"] = adata.obs[args.label_col].astype(str).values

    for src, dest in ((args.patient_col, "patient"), (args.site_col, "site")):
        if src in adata.obs.columns:
            out[dest] = adata.obs[src].astype(str).values
        else:
            print(f"[WARN] no '{src}' column; '{dest}' left empty")
            out[dest] = ""

    if args.embedding in adata.obsm:
        emb = np.asarray(adata.obsm[args.embedding])
        if emb.shape[1] < 2:
            print(f"[WARN] {args.embedding} has {emb.shape[1]} dimension(s); "
                  f"no embedding written")
        else:
            out["dim1"] = emb[:, 0]
            out["dim2"] = emb[:, 1]
            print(f"[EMB] wrote {args.embedding}, {emb.shape[0]:,} cells")
    else:
        print(f"[WARN] no '{args.embedding}' in obsm. S1 will be built "
              f"without an embedding panel; the counts panels do not need one.")

    out.to_csv(args.out, sep="\t", index=False)
    print(f"\n[SAVE] {args.out}  ({len(out):,} rows)")


if __name__ == "__main__":
    main()