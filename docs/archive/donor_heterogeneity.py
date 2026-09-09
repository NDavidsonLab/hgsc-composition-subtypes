#!/usr/bin/env python3
# ============================================================
# Does malignant-cell heterogeneity explain subtype call confidence?
#
# The specificity panel shows some donors with a dominant subtype (OV-083
# at ~0.92 PRO) and others with no clear call (three probabilities between
# 0.2 and 0.5). Two readings:
#
#   (1) real signal — those donors' malignant cells genuinely resemble a
#       subtype archetype, and others do not
#   (2) averaging artifact — donors whose malignant cells are internally
#       heterogeneous average toward the middle of the subtype space
#
# These are distinguishable. Compute, per donor, how spread out that
# donor's malignant cells are in expression space, then correlate that
# spread against the confidence of the subtype call (max probability, or
# entropy across the four subtypes).
#
#   heterogeneity predicts ambiguity  -> reading (2), an artifact
#   no relationship                   -> reading (1), a real property
#
# Usage:
#   python3 donor_heterogeneity.py \
#     --h5ad 2_outputs/SingleCell.h5ad \
#     --merged results/merged_specificity_eq.csv \
#     --meta 2_outputs/specificity_eq/metadata_df.csv \
#     --out results/donor_heterogeneity.tsv \
#     [--n_pcs 20] [--donor_col orig.ident]
# ============================================================

import argparse
import numpy as np
import pandas as pd
import anndata as ad
from scipy import sparse

MALIGNANT_LABEL = "Ovarian.cancer.cell"

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True)
ap.add_argument("--merged", required=True)
ap.add_argument("--meta", required=True)
ap.add_argument("--out", default="donor_heterogeneity.tsv")
ap.add_argument("--n_pcs", type=int, default=20)
ap.add_argument("--donor_col", default="orig.ident")
ap.add_argument("--n_hvg", type=int, default=2000)
args = ap.parse_args()

# ------------------------------------------------------------
# 1. Per-donor heterogeneity of the malignant compartment
# ------------------------------------------------------------
print(f"[LOAD] {args.h5ad}")
adata = ad.read_h5ad(args.h5ad)
adata.obs["labels"] = adata.obs["labels"].astype(str)
mal = adata[adata.obs["labels"] == MALIGNANT_LABEL].copy()
print(f"[INFO] {mal.n_obs:,} malignant cells across "
      f"{mal.obs[args.donor_col].nunique()} donors")

# Subsample per donor before densifying: 91k cells x 32k genes as float64
# is ~24 GB. A few hundred cells per donor is plenty to estimate spread,
# and equal caps also stop deeper donors from looking more heterogeneous
# simply because they have more cells.
CAP = 300
rng = np.random.default_rng(0)
don_all = mal.obs[args.donor_col].astype(str).values
pick = np.concatenate([
    rng.choice(np.where(don_all == d)[0],
               size=min(CAP, (don_all == d).sum()), replace=False)
    for d in pd.unique(don_all)
])
mal = mal[np.sort(pick)].copy()
print(f"[SUBSAMPLE] {mal.n_obs:,} cells (<= {CAP} per donor)")

X = mal.X
if sparse.issparse(X):
    X = X.toarray()
X = np.asarray(X, dtype=np.float64)

# CPM + log1p, so library size does not dominate the spread
lib = X.sum(axis=1, keepdims=True)
lib[lib == 0] = 1
X = np.log1p(X / lib * 1e4)

# restrict to highly variable genes; distances over 28k mostly-zero genes
# are dominated by dropout rather than by biology
v = X.var(axis=0)
hvg = np.argsort(v)[::-1][:args.n_hvg]
X = X[:, hvg]
print(f"[FILTER] {X.shape[1]} highly variable genes")

# shared PCA space, so donors are compared on the same axes
Xc = X - X.mean(axis=0)
U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
pcs = (U[:, :args.n_pcs] * S[:args.n_pcs])
print(f"[PCA] {args.n_pcs} components; "
      f"{100 * (S[:args.n_pcs]**2).sum() / (S**2).sum():.1f}% of variance")

donors = mal.obs[args.donor_col].astype(str).values
rows = []
for d in pd.unique(donors):
    idx = np.where(donors == d)[0]
    if len(idx) < 10:
        continue
    P = pcs[idx]
    centroid = P.mean(axis=0)
    dists = np.linalg.norm(P - centroid, axis=1)
    rows.append({
        "donor": d,
        "n_cells": len(idx),
        # mean distance to the donor's own centroid: how spread out that
        # donor's malignant cells are
        "mean_dist_to_centroid": dists.mean(),
        "median_dist_to_centroid": np.median(dists),
        # total variance across the retained PCs
        "total_variance": P.var(axis=0).sum(),
    })

het = pd.DataFrame(rows)
print(f"[HET] computed for {len(het)} donors")

# ------------------------------------------------------------
# 2. Subtype call confidence per donor
# ------------------------------------------------------------
merged = pd.read_csv(args.merged)
meta = pd.read_csv(args.meta)
meta["id"] = np.arange(1, len(meta) + 1)

if merged["id"].nunique() != len(meta):
    raise SystemExit(f"{merged['id'].nunique()} pseudobulks vs {len(meta)} "
                     "metadata rows — positional join is not safe.")

m = merged.merge(meta[["id", "donor"]], on="id", how="left")
# one row per pseudobulk per subtype
m = m.drop_duplicates(subset=["id", "subtype"])

wide = m.pivot_table(index=["id", "donor"], columns="subtype",
                     values="values_ov").reset_index()
sub_cols = [c for c in ["IMR", "DIF", "PRO", "MES"] if c in wide.columns]

def entropy(p):
    p = np.clip(np.asarray(p, dtype=float), 1e-12, 1)
    p = p / p.sum()
    return float(-(p * np.log(p)).sum())

wide["max_prob"] = wide[sub_cols].max(axis=1)
wide["entropy"] = wide[sub_cols].apply(entropy, axis=1)
wide["top_subtype"] = wide[sub_cols].idxmax(axis=1)

conf = wide.groupby("donor").agg(
    max_prob=("max_prob", "mean"),
    entropy=("entropy", "mean"),
    top_subtype=("top_subtype", lambda s: s.mode().iloc[0]),
).reset_index()

# ------------------------------------------------------------
# 3. Join and test
# ------------------------------------------------------------
out = conf.merge(het, on="donor", how="inner")
out = out.sort_values("max_prob", ascending=False)

print("\n=== PER DONOR ===")
print(out[["donor", "n_cells", "top_subtype", "max_prob", "entropy",
           "mean_dist_to_centroid", "total_variance"]]
      .to_string(index=False, float_format=lambda x: f"{x:.3f}"))

from scipy.stats import spearmanr
print("\n=== DOES HETEROGENEITY EXPLAIN AMBIGUITY? ===")
for het_col in ["mean_dist_to_centroid", "median_dist_to_centroid",
                "total_variance"]:
    for conf_col in ["max_prob", "entropy"]:
        r, p = spearmanr(out[het_col], out[conf_col])
        print(f"  {het_col:26s} vs {conf_col:9s}  rho = {r:+.3f}  p = {p:.3f}")

print("\nInterpretation:")
print("  max_prob NEGATIVE with heterogeneity (or entropy POSITIVE) means")
print("  heterogeneous donors get ambiguous calls — the averaging artifact.")
print("  No relationship means confidence is a real property of the donor's")
print("  malignant cells, not a consequence of how mixed they are.")
print("\n  n is small (~12 donors), so treat rho as descriptive; a null here")
print("  is weak evidence, not evidence of absence.")

out.to_csv(args.out, sep="\t", index=False)
print(f"\n[SAVE] {args.out}")