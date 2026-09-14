#!/usr/bin/env python3
# ============================================================
# 01  Build an annotated h5ad from the GSE217517 single-cell data
#
# The second-reference titration needs an h5ad whose `labels` column uses
# the same nine compartment names as the primary reference, so that
# simulate_designs.py runs on both without special cases.
#
# Loading and label mapping follow 01_make_pseudobulks_GSE217517.R: a
# per-sample matrix, barcodes and features, a per-sample
# <sample>_labels.txt with Barcode and cellType, and a top-level
# simplified_labels.tsv giving Simplified and Original. The nine
# standardised labels are then renamed into the vocabulary
# simulate_designs.py expects. The exact lookup matches that script; the
# fuzzy fallback is reordered so compound labels land correctly (see
# FUZZY), which changes nothing for labels the exact lookup already hits.
#
# Input is not produced by any pipeline in this repository. The data sit
# outside the repo and are mounted into the container, e.g.
#   -v /local/storage/projects/identifiability/data/GSE217517_CTSE:/refs/GSE217517:ro
#
# Output sits beside the primary reference, so the titration reads both
# from the same place:
#   data_local/simulation/SingleCell_GSE217517.h5ad
#
# Usage (from the repo root):
#   python3 scripts/supp_fig/01_build_h5ad_GSE217517.py \
#     --data_dir /refs/GSE217517 [--inspect]
#
# --inspect stops after reporting how every original label mapped. Read
# it before building: a label that falls through to NA is a compartment
# silently missing from the titration.
#
# Nothing here is random, so no seed is set.
# ============================================================

import argparse
import gzip
import os
import re
import sys

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp
import anndata as ad

DEFAULT_OUT = "data_local/simulation/SingleCell_GSE217517.h5ad"

# the nine standardised labels, renamed into the primary reference's
# vocabulary so simulate_designs.py needs no changes
STD_TO_BUDDI = {
    "malignant":   "Ovarian.cancer.cell",
    "fibroblast":  "Fibroblast",
    "monocyte":    "Myeloid.cell",
    "T_cell":      "T.cell",
    "B_cell":      "B.cell",
    "endothelial": "Endothelial.cell",
    "plasma":      "Plasma.cell",
    "dendritic":   "Dendritic.cell",
    "mast":        "Mast.cell",
}

EXACT = {
    "Epithelial cells": "malignant", "Malignant": "malignant",
    "Cancer cells": "malignant", "Tumor cells": "malignant",
    "Fibroblasts": "fibroblast", "CAFs": "fibroblast",
    "Stromal cells": "fibroblast", "Pericytes": "fibroblast",
    "Mesothelial cells": "fibroblast", "Smooth muscle cells": "fibroblast",
    "Endothelial cells": "endothelial",
    "T cells": "T_cell", "NK cells": "T_cell", "ILC": "T_cell",
    "B cells": "B_cell", "Plasma cells": "plasma",
    "DC": "dendritic", "pDC": "dendritic", "Dendritic cells": "dendritic",
    "Mast cells": "mast",
    "Monocytes": "monocyte", "Macrophages": "monocyte",
    "Myeloid cells": "monocyte", "Neutrophils": "monocyte",
}

# First match wins, so order carries meaning. Malignant is tested last
# because its pattern is the broadest: "Cancer-associated fibroblasts" and
# "Tumor-associated macrophages" would otherwise be caught by "cancer" and
# "tumor". Dendritic is tested before plasma so "Plasmacytoid dendritic
# cells" is not caught by "plasma". T and B cell patterns need word
# boundaries, because "mast cell" contains "t cell".
FUZZY = [
    (r"fibro|stromal|pericyte|mesothelial|smooth muscle|\bcafs?\b", "fibroblast"),
    (r"endothelial", "endothelial"),
    (r"mast", "mast"),
    (r"\bt cells?\b|\bnk cells?\b|\bilc\b", "T_cell"),
    (r"\bdc\b|pdc|dendritic|plasmacytoid|cdc|mdc", "dendritic"),
    (r"plasma", "plasma"),
    (r"\bb cells?\b", "B_cell"),
    (r"monocyte|macrophage|myeloid|neutrophil", "monocyte"),
    (r"epithelial|malignant|tumou?r|cancer|neoplastic|hgsc", "malignant"),
]


def clean_label(x):
    if pd.isna(x):
        return None
    return re.sub(r"\s+", " ", str(x)).strip()


def map_9(label):
    lbl = clean_label(label)
    if lbl is None:
        return None
    if lbl in EXACT:
        return EXACT[lbl]
    lx = lbl.lower()
    for pat, out in FUZZY:
        if re.search(pat, lx):
            return out
    return None


def find_one(files, pattern, sample, what):
    hits = sorted(f for f in files if re.search(pattern, f))
    if not hits:
        print(f"  [SKIP] {sample}: no {what}")
        return None
    if len(hits) > 1:
        print(f"  [WARN] {sample}: {len(hits)} {what} files, using {hits[0]}")
    return hits[0]


def read_matrix(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rb") as fh:
        return scipy.io.mmread(fh).tocsc()


def collapse_duplicate_genes(a):
    """Sum counts over repeated var_names. Pseudobulks are sums, so summing
    keeps the per-cell total intact where keeping the first would discard
    reads. With ENSEMBL ids this rarely triggers; with symbols it does."""
    g = pd.Series(a.var_names)
    idx = pd.factorize(g)[0]
    uniq = pd.Index(pd.unique(g))
    M = sp.csr_matrix((np.ones(len(idx), dtype=np.float32),
                       (np.arange(len(idx)), idx)),
                      shape=(len(idx), len(uniq)))
    b = ad.AnnData(X=sp.csr_matrix(a.X @ M, dtype=np.float32))
    b.var_names = uniq
    return b


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data_dir", required=True,
                    help="GSE217517 directory with one subdirectory per sample "
                         "and simplified_labels.tsv at the top level")
    ap.add_argument("--out", default=DEFAULT_OUT)
    ap.add_argument("--inspect", action="store_true")
    ap.add_argument("--gene_col", default="ensembl",
                    choices=["ensembl", "symbol"],
                    help="which column of the features file becomes var_names. "
                         "run_consensusov.R maps from ENSEMBL and the primary "
                         "reference is in ENSEMBL, so both titrations stay in "
                         "the same identifier space.")
    args = ap.parse_args()

    root = os.path.abspath(args.data_dir)
    if not os.path.isdir(root):
        sys.exit(f"Not a directory: {root}. Is the GSE217517 data mounted?")

    simp_path = os.path.join(root, "simplified_labels.tsv")
    simplified = {}
    if os.path.exists(simp_path):
        sm = pd.read_csv(simp_path, sep="\t")
        if sm.shape[1] < 2:
            sys.exit("simplified_labels.tsv needs at least two columns")
        sm.columns = ["Simplified", "Original"] + list(sm.columns[2:])
        simplified = {clean_label(o): clean_label(s)
                      for o, s in zip(sm["Original"], sm["Simplified"])}
        print(f"[LOAD] {len(simplified)} simplified label mappings")
    else:
        print("[WARN] no simplified_labels.tsv; using cellType directly")

    samples = sorted(d for d in os.listdir(root)
                     if os.path.isdir(os.path.join(root, d)))
    print(f"[SCAN] {len(samples)} sample directories")

    audit, blocks = [], []
    for s in samples:
        sd = os.path.join(root, s)
        files = os.listdir(sd)

        lab = os.path.join(sd, f"{s}_labels.txt")
        if not os.path.exists(lab):
            print(f"  [SKIP] {s}: no {s}_labels.txt")
            continue
        bc = find_one(files, rf"single_cell_barcodes_{re.escape(s)}\.tsv\.gz$", s, "barcodes")
        ft = find_one(files, rf"single_cell_features_{re.escape(s)}\.tsv\.gz$", s, "features")
        mx = find_one(files, rf"single_cell_matrix_{re.escape(s)}\.mtx\.gz$", s, "matrix")
        if not all([bc, ft, mx]):
            continue

        labels = pd.read_csv(lab, sep=None, engine="python")
        if not {"Barcode", "cellType"}.issubset(labels.columns):
            print(f"  [SKIP] {s}: labels file needs Barcode and cellType, "
                  f"has {list(labels.columns)}")
            continue
        # A barcode listed twice would duplicate a row in the merge below and
        # shift every later label onto the wrong column of the matrix.
        labels["Barcode"] = labels["Barcode"].astype(str)
        n_dup = int(labels["Barcode"].duplicated().sum())
        if n_dup:
            print(f"  [WARN] {s}: {n_dup:,} repeated barcodes in the labels "
                  f"file; keeping the first of each")
            labels = labels.drop_duplicates("Barcode", keep="first")

        barcodes = pd.read_csv(os.path.join(sd, bc), header=None)[0].astype(str)
        feats = pd.read_csv(os.path.join(sd, ft), header=None, sep="\t")
        # 10x features files are id then symbol; column 0 is the ENSEMBL id
        col = 0 if (args.gene_col == "ensembl" or feats.shape[1] == 1) else 1
        genes = feats[col].astype(str)

        counts = read_matrix(os.path.join(sd, mx))
        if counts.shape[1] != len(barcodes):
            counts = counts.T
        if counts.shape[1] != len(barcodes):
            print(f"  [SKIP] {s}: matrix is {counts.shape}, "
                  f"{len(barcodes)} barcodes")
            continue
        if counts.shape[0] != len(genes):
            print(f"  [SKIP] {s}: matrix has {counts.shape[0]} rows, "
                  f"{len(genes)} features")
            continue

        m = pd.DataFrame({"cell_id": barcodes}).merge(
            labels[["Barcode", "cellType"]].rename(columns={"Barcode": "cell_id"}),
            on="cell_id", how="left")
        if len(m) != len(barcodes):
            sys.exit(f"{s}: label merge changed the row count "
                     f"({len(barcodes)} -> {len(m)})")
        m["simplified"] = [simplified.get(clean_label(c), clean_label(c))
                           for c in m["cellType"]]
        m["std9"] = [map_9(x) for x in m["simplified"]]

        audit.append(m.groupby(["cellType", "simplified", "std9"],
                               dropna=False).size()
                      .reset_index(name="n").assign(sample=s))

        keep = m["std9"].notna().values
        print(f"  [{s}] {counts.shape[1]:,} cells, {keep.sum():,} mapped, "
              f"{(~keep).sum():,} dropped")
        if keep.sum() == 0 or args.inspect:
            continue

        a = ad.AnnData(X=sp.csr_matrix(counts[:, keep].T.astype(np.float32)))
        # the features file has integer column names, so the Series carries
        # an integer name that AnnData refuses as an index name
        a.var_names = pd.Index(genes.to_numpy(dtype=str))
        if a.var_names.duplicated().any():
            n_dup = int(a.var_names.duplicated().sum())
            a = collapse_duplicate_genes(a)
            print(f"    collapsed {n_dup:,} duplicate gene ids "
                  f"-> {a.n_vars:,} genes")
        a.obs_names = pd.Index([f"{s}|{b}" for b in barcodes[keep]])
        a.obs["labels"] = [STD_TO_BUDDI[v] for v in m.loc[keep, "std9"]]
        a.obs["patient_id"] = s
        a.obs["orig.ident"] = s
        a.obs["tumor_supersite"] = "tumor"
        blocks.append(a)

    if not audit:
        sys.exit("Nothing loaded. Check --data_dir against the expected layout.")

    aud = pd.concat(audit, ignore_index=True)
    print("\n=== LABEL MAPPING ===")
    print(aud.groupby(["cellType", "std9"], dropna=False)["n"].sum()
             .reset_index().to_string(index=False))
    unmapped = aud[aud["std9"].isna()]
    if len(unmapped):
        print("\n[WARN] unmapped labels, these cells are dropped:")
        print(unmapped.groupby("cellType", dropna=False)["n"].sum().to_string())

    n_all = int(aud["n"].sum())
    n_mapped = int(aud.loc[aud["std9"].notna(), "n"].sum())
    print(f"\n[TOTAL] {n_mapped:,} of {n_all:,} cells mapped "
          f"({100 * n_mapped / n_all:.1f}%)")

    if args.inspect:
        return
    if not blocks:
        sys.exit("No sample produced usable cells.")

    # An outer join would fill genes missing from a sample with zeros that
    # are not measurements, so the join is inner and the loss is reported.
    adata = ad.concat(blocks, join="inner", index_unique=None)
    n_union = len(set().union(*[set(b.var_names) for b in blocks]))
    print(f"\n[MERGE] {adata.n_obs:,} cells x {adata.n_vars:,} genes "
          f"shared by all samples, of {n_union:,} in any ({args.gene_col})")
    looks_ensembl = str(adata.var_names[0]).upper().startswith("ENSG")
    if args.gene_col == "ensembl" and not looks_ensembl:
        print(f"[WARN] var_names look like '{adata.var_names[0]}', not ENSEMBL "
              f"ids. run_consensusov.R maps from ENSEMBL and will fail; "
              f"re-run with --gene_col symbol and map from SYMBOL instead.")
    print(adata.obs["labels"].value_counts().to_string())

    missing = set(STD_TO_BUDDI.values()) - set(adata.obs["labels"].unique())
    if missing:
        print(f"\n[WARN] compartments absent from this reference: "
              f"{sorted(missing)}. simulate_designs.py titrates whatever is "
              f"present, but the comparison with the primary reference will "
              f"cover fewer compartments.")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    adata.write_h5ad(args.out)
    print(f"\n[SAVE] {args.out}")


if __name__ == "__main__":
    main()
