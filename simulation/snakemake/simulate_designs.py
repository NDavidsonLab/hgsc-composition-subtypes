#!/usr/bin/env python3
# ============================================================
# Controlled simulation designs for Figures 1 and 2
#
# The baseline notebook (buddi_version4.ipynb) generates pseudobulks with
# RANDOM compositions: every compartment varies at once. That supports a
# marginal claim ("subtype probability is associated with fibroblast
# fraction") but not a controlled one.
#
# This script adds designs that do:
#
#   titration    One compartment steps across its range; the others are
#                rescaled proportionally so their ratios to each other are
#                held constant. n replicates per step, differing only in
#                which cells were drawn. This is the dose-response
#                experiment: the phrase "holding all other compartments in
#                fixed ratio" is accurate here and nowhere else.
#
#   specificity  Composition FIXED at one realistic profile; the malignant
#                compartment is drawn from a single donor at a time. If
#                subtype probability barely moves across donors while the
#                titration moves it a lot, the classifier is responding to
#                composition specifically, not to perturbation generally.
#                That is the negative control the causal claim needs.
#
#   site         Same patient, same composition, different anatomical site.
#
#   empirical    Random mixtures with compositions resampled from real
#                tumours rather than drawn uniformly over the simplex.
#
#   native       FIGURE 1. Each patient's tumour rebuilt from that
#                patient's own cells, at that patient's own counted
#                composition. Nothing is set by design and nothing is
#                inferred, so prop_df carries the observed composition of
#                each tumour.
#
#   epithelial   FIGURE 1. The same patients rebuilt from their epithelial
#                cells alone. Composition is 100% epithelial by
#                construction. Paired with `native` patient by patient.
#
# All designs write prop_df.csv / pseudobulks_df.csv / metadata_df.csv in
# exactly the baseline format, so consensous_snake.Rmd consumes them
# unchanged.
#
# Usage:
#   python3 simulate_designs.py --design titration \
#       --h5ad 2_outputs/SingleCell.h5ad \
#       --outdir 2_outputs/titration \
#       [--cell_types Fibroblast,Myeloid.cell,Ovarian.cancer.cell] \
#       [--n_steps 20] [--n_reps 30] [--num_cells 5000] \
#       [--base_composition 2_outputs/real_tumor_median.csv]
#
#   python3 simulate_designs.py --design specificity \
#       --h5ad 2_outputs/SingleCell.h5ad \
#       --outdir 2_outputs/specificity \
#       [--n_reps 30] [--min_donor_cells 200]
#
#   python3 simulate_designs.py --design native \
#       --h5ad 2_outputs/SingleCell.h5ad \
#       --outdir 2_outputs/native \
#       [--patient_col patient_id] [--n_reps 10] \
#       [--min_patient_cells 500] [--min_patient_malignant 200]
#
#   python3 simulate_designs.py --design epithelial \
#       --h5ad 2_outputs/SingleCell.h5ad \
#       --outdir 2_outputs/epithelial \
#       (same flags as native; they must match exactly)
# ============================================================

import argparse
import os
import sys

import numpy as np
import pandas as pd
import anndata as ad

sys.path.insert(0, os.getcwd())
from buddi.preprocessing import sc_preprocess


# ------------------------------------------------------------
# Label mapping: BuDDI reference labels <-> merged_ALL.csv columns
# ------------------------------------------------------------
# The single-cell reference and the InstaPrism output name the same
# compartments differently. Kept explicit so a rename in either place
# fails loudly instead of silently dropping a compartment.
SC_TO_BULK = {
    "Ovarian.cancer.cell": "malignant",
    "Fibroblast":          "fibroblast",
    "T.cell":              "T cell",
    "Endothelial.cell":    "endothelial cell",
    "Plasma.cell":         "plasma cell",
    "B.cell":              "B cell",
    "Dendritic.cell":      "dendritic cell",
    "Mast.cell":           "mast cell",
    "Myeloid.cell":        "monocyte",
}

MALIGNANT_LABEL = "Ovarian.cancer.cell"


def load_reference(h5ad_path):
    adata = ad.read_h5ad(h5ad_path)
    adata.var_names_make_unique()

    drop = adata.obs["labels"].isna() | adata.obs["labels"].isin(["Other"])
    if drop.any():
        print(f"[FILTER] Dropping {int(drop.sum())} cells "
              f"(unlabelled or 'Other').")
        adata = adata[~drop].copy()

    adata.obs["labels"] = adata.obs["labels"].astype(str)
    adata.obs["scpred_CellType"] = adata.obs["labels"].tolist()
    adata.var["gene_ids"] = adata.var.index.tolist()

    # BuDDI reads isTraining; every cell participates in these designs
    adata.obs["isTraining"] = "Train"

    print(f"[LOAD] {adata.shape[0]:,} cells x {adata.shape[1]:,} genes")
    print(adata.obs["labels"].value_counts().to_string())
    return adata


def base_composition(cell_order, path=None):
    """Baseline proportions for the non-focal compartments.

    From the real-tumour median when given a merged_ALL.csv, otherwise
    uniform. The real-tumour version is preferable: it places the sweep
    through compositional space that actual tumours occupy, which is what
    makes a crossover point interpretable against real data.
    """
    if path and os.path.exists(path):
        m = pd.read_csv(path)
        vals = {}
        for sc_label in cell_order:
            bulk = SC_TO_BULK.get(sc_label)
            if bulk is None or bulk not in m.columns:
                print(f"[BASE] {sc_label}: no match in {path}; using uniform share")
                vals[sc_label] = np.nan
            else:
                vals[sc_label] = float(np.median(m[bulk].dropna()))
        s = pd.Series(vals)
        if s.isna().all():
            raise SystemExit(f"No cell types matched columns in {path}")
        s = s.fillna(s.mean(skipna=True))
        s = s / s.sum()
        print(f"[BASE] Real-tumour median composition from {path}:")
    else:
        s = pd.Series(1.0 / len(cell_order), index=cell_order)
        print("[BASE] Uniform composition (no --base_composition given):")

    for k, v in s.items():
        print(f"   {k:24s} {v:.4f}")
    return s


def make_titration_props(cell_order, focal, base, n_steps, n_reps, max_frac):
    """Focal compartment stepped 0..max_frac; others rescaled proportionally.

    Rescaling the remainder keeps every non-focal ratio fixed, which is
    what licenses "holding all other compartments constant" — the other
    compartments change in absolute terms (they must, since proportions
    sum to one) but not relative to each other.
    """
    others = [c for c in cell_order if c != focal]
    other_base = base[others]
    other_base = other_base / other_base.sum()

    rows, steps = [], []
    for f in np.linspace(0.0, max_frac, n_steps):
        vec = pd.Series(0.0, index=cell_order)
        vec[focal] = f
        vec[others] = other_base * (1.0 - f)
        # BuDDI resamples each compartment in turn and cannot draw zero
        # cells, so no compartment is allowed to be exactly absent. The
        # floor is the one the empirical design already uses. step_value
        # still records the requested fraction, so the x axis is unchanged.
        vec = vec.clip(lower=0.002)
        vec = vec / vec.sum()
        for _ in range(n_reps):
            rows.append(vec.values.copy())
            steps.append(f)

    props = pd.DataFrame(rows, columns=cell_order)
    return props, np.array(steps)


def run_use_prop(adata, props, num_cells, cell_noise):
    prop_out, pseudo_out, _ = sc_preprocess.use_prop_make_sum(
        adata,
        num_cells=num_cells,
        props_vec=props,
        cell_noise=cell_noise,
        sample_noise=None,
        useSampleNoise=False,
    )
    return prop_out, pseudo_out


def make_pseudobulk_direct(sub, props, cell_order, num_cells, rng):
    """Draw num_cells in the requested proportions and sum expression.

    Used by the `native` and `epithelial` designs only.

    The epithelial design needs a proportion vector that is zero for eight
    of the nine compartments. BuDDI's get_cell_type_sum resamples each
    compartment in turn and the existing designs guard against a
    compartment being absent by skipping the donor, so passing zeros
    through use_prop_make_sum is asking it to do something it was not
    written for.

    This does what use_prop_make_sum does for the settings actually in use:
    draw num_cells with replacement in the requested proportions and sum.
    cell_noise in every design here is lognormal(0, 0), a vector of ones,
    so the two are equivalent for these runs and this version tolerates
    zeros.

    sub          AnnData for one patient
    props        pd.Series over cell_order, sums to 1, zeros allowed
    returns      (realised_proportions, summed_expression_vector)

    The realised proportions are returned rather than the requested ones
    because rounding to whole cells moves them slightly, and prop_df
    should record what was actually drawn.
    """
    from scipy import sparse

    labels = sub.obs["scpred_CellType"].values
    counts = pd.Series(0.0, index=cell_order)
    picked = []

    for ct in cell_order:
        want = int(round(float(props.get(ct, 0.0)) * num_cells))
        if want <= 0:
            continue
        pool = np.where(labels == ct)[0]
        if len(pool) == 0:
            continue
        picked.append(rng.choice(pool, size=want, replace=True))
        counts[ct] = want

    if not picked or counts.sum() == 0:
        return None, None

    idx = np.concatenate(picked)
    X = sub.X[idx]
    vec = np.asarray(X.sum(axis=0)).ravel() if sparse.issparse(X) else np.asarray(X.sum(axis=0)).ravel()

    return counts / counts.sum(), vec


def report_oversampling(label, pool_size, n_draws):
    """BuDDI's get_cell_type_sum uses sk.utils.resample(..., replace=True).
    When n_draws greatly exceeds the pool, each cell is repeated many times
    and the pseudobulk reflects a handful of cells rather than the
    compartment. Print the ratio so it is never invisible."""
    ratio = n_draws / max(pool_size, 1)
    flag = "  <-- HIGH" if ratio > 5 else ""
    print(f"[SAMPLING] {label}: {n_draws:,} draws from {pool_size:,} cells "
          f"= {ratio:.1f}x oversampling{flag}")
    return ratio


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--design", required=True,
                    choices=["titration", "specificity", "site", "empirical",
                             "native", "epithelial"])
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--num_cells", type=int, default=5000)
    ap.add_argument("--n_reps", type=int, default=30)
    ap.add_argument("--seed", type=int, default=123)
    # titration
    ap.add_argument("--cell_types", default=None,
                    help="comma-separated; default = all in the reference")
    ap.add_argument("--n_steps", type=int, default=20)
    ap.add_argument("--max_frac", type=float, default=1.0)
    ap.add_argument("--base_composition", default=None,
                    help="path to merged_ALL.csv; median used as the base")
    # specificity
    ap.add_argument("--min_donor_cells", type=int, default=200,
                    help="minimum malignant cells for a donor to be included")
    ap.add_argument("--donor_col", default="orig.ident")
    # site design
    ap.add_argument("--n_mixtures", type=int, default=1900,
                    help="how many pseudobulks the empirical design generates")
    ap.add_argument("--site_col", default="tumor_supersite")
    ap.add_argument("--patient_col", default="patient_id")
    ap.add_argument("--min_site_cells", type=int, default=300,
                    help="minimum malignant cells for a patient-site to be used")
    ap.add_argument("--equalize_sites", type=int, default=0,
                    help="subsample every patient-site's malignant pool to this "
                         "many cells, so depth is not confounded with site")
    ap.add_argument("--site_nonmalignant", default="pool",
                    choices=["pool", "site"],
                    help="'pool' draws non-malignant cells from the whole "
                         "reference, isolating the malignant-cell contribution; "
                         "'site' draws them from the same anatomical site, which "
                         "is more realistic but reintroduces site differences in "
                         "the other compartments")
    ap.add_argument("--equalize_donors", type=int, default=0,
                    help="subsample every donor's malignant pool to exactly "
                         "this many cells, so pool DEPTH is not confounded "
                         "with donor IDENTITY. 0 = off (pools differ in size).")
    ap.add_argument("--malignant_frac", default=None,
                    help="override the malignant fraction of the base "
                         "composition: a number (0.55), or q25 / q50 / q75 to "
                         "take that quantile of the malignant column in "
                         "--base_composition. The other compartments are "
                         "rescaled proportionally, so this isolates malignant "
                         "content as the only thing that changes between runs.")
    ap.add_argument("--max_oversample", type=float, default=0.0,
                    help="if > 0, cap num_cells so the malignant draw does not "
                         "exceed this multiple of the smallest donor pool. "
                         "BuDDI samples WITH replacement, so a 200-cell pool "
                         "filling 3,700 draws repeats each cell ~18x.")
    # native / epithelial designs (Figure 1)
    ap.add_argument("--min_patient_cells", type=int, default=500,
                    help="minimum total annotated cells for a patient to be "
                         "reconstituted")
    ap.add_argument("--min_patient_malignant", type=int, default=200,
                    help="minimum malignant cells for the same patient to "
                         "appear in the epithelial-only design. BOTH "
                         "thresholds are applied to BOTH designs so the two "
                         "runs contain the same patients and Figure 1B pairs "
                         "cleanly.")
    args = ap.parse_args()

    np.random.seed(args.seed)
    os.makedirs(args.outdir, exist_ok=True)

    adata = load_reference(args.h5ad)
    cell_order = list(pd.unique(adata.obs["scpred_CellType"]))
    print(f"[ORDER] {cell_order}")

    # zero cell noise, as in the baseline notebook
    cell_noise = [np.random.lognormal(0, 0, adata.var["gene_ids"].shape[0])
                  for _ in range(len(cell_order))]

    base = base_composition(cell_order, args.base_composition)

    # Optionally reset the malignant fraction and rescale the rest. Running
    # the same design at several malignant fractions separates two
    # explanations for a donor effect: if the same subtypes dominate at
    # every fraction it is malignant-intrinsic, and if the dominant
    # subtypes shift with composition it is positional.
    if args.malignant_frac is not None:
        mf = args.malignant_frac
        if str(mf).lower().startswith("q"):
            if not (args.base_composition and os.path.exists(args.base_composition)):
                raise SystemExit("--malignant_frac qNN needs --base_composition")
            q = float(str(mf)[1:]) / 100.0
            mm = pd.read_csv(args.base_composition)
            bulk = SC_TO_BULK[MALIGNANT_LABEL]
            if bulk not in mm.columns:
                raise SystemExit(f"no '{bulk}' column in {args.base_composition}")
            target = float(np.quantile(mm[bulk].dropna(), q))
            print(f"[BASE] malignant fraction set to the {q:.0%} quantile of "
                  f"real tumours: {target:.4f}")
        else:
            target = float(mf)
            print(f"[BASE] malignant fraction set to {target:.4f}")

        if not (0 < target < 1):
            raise SystemExit(f"malignant fraction {target} is out of range")

        others = [c for c in cell_order if c != MALIGNANT_LABEL]
        ob = base[others] / base[others].sum()
        base = pd.Series(0.0, index=cell_order)
        base[MALIGNANT_LABEL] = target
        base[others] = ob * (1.0 - target)
        print("[BASE] rescaled composition:")
        for k, v in base.items():
            print(f"   {k:24s} {v:.4f}")

    all_prop, all_pseudo, all_meta = [], [], []

    if args.design == "titration":
        focals = ([c.strip() for c in args.cell_types.split(",")]
                  if args.cell_types else cell_order)
        unknown = [c for c in focals if c not in cell_order]
        if unknown:
            raise SystemExit(f"Unknown cell type(s): {unknown}\nAvailable: {cell_order}")

        for focal in focals:
            print(f"\n[TITRATION] {focal}: {args.n_steps} steps x "
                  f"{args.n_reps} replicates")
            props, steps = make_titration_props(
                cell_order, focal, base, args.n_steps, args.n_reps, args.max_frac)

            prop_out, pseudo_out = run_use_prop(
                adata, props, args.num_cells, cell_noise)

            n = pseudo_out.shape[0]
            all_prop.append(prop_out)
            all_pseudo.append(pseudo_out)
            all_meta.append(pd.DataFrame({
                "isTraining": ["Train"] * n,
                "cell_prop_type": ["titration"] * n,
                "samp_type": ["sc_ref"] * n,
                "design": ["titration"] * n,
                "focal_cell_type": [focal] * n,
                "step_value": steps[:n],
                "donor": [np.nan] * n,
            }))

    elif args.design == "specificity":
        mal = adata.obs["scpred_CellType"] == MALIGNANT_LABEL
        if not mal.any():
            raise SystemExit(f"No cells labelled {MALIGNANT_LABEL}")
        if args.donor_col not in adata.obs.columns:
            raise SystemExit(f"No column '{args.donor_col}'. "
                             f"Have: {list(adata.obs.columns)}")

        counts = adata.obs.loc[mal, args.donor_col].value_counts()
        donors = counts[counts >= args.min_donor_cells].index.tolist()
        print(f"\n[SPECIFICITY] {len(counts)} donors with malignant cells; "
              f"{len(donors)} have >= {args.min_donor_cells}")
        print(counts.head(15).to_string())
        if len(donors) < 3:
            raise SystemExit("Fewer than 3 usable donors; lower --min_donor_cells")

        fixed = (base / base.sum()).values
        mal_frac = float(base[MALIGNANT_LABEL] / base.sum())

        # Equalize pool depth across donors. Without this, a donor with 655
        # malignant cells and one with 202 differ in BOTH identity and how
        # heavily their pool is resampled - two explanations for any spread
        # in the panel, and no way to tell them apart.
        num_cells = args.num_cells
        smallest = int(min(counts[donors]))
        if args.equalize_donors > 0:
            if args.equalize_donors > smallest:
                raise SystemExit(
                    f"--equalize_donors {args.equalize_donors} exceeds the "
                    f"smallest usable pool ({smallest}). Lower it, or raise "
                    f"--min_donor_cells to drop the thin donors.")
            print(f"[SPECIFICITY] Equalizing every donor's malignant pool to "
                  f"{args.equalize_donors} cells.")
            smallest = args.equalize_donors

        # Cap num_cells so the malignant draw stays within reach of the pool
        if args.max_oversample > 0:
            cap = int(args.max_oversample * smallest / mal_frac)
            if cap < num_cells:
                print(f"[SPECIFICITY] num_cells {num_cells} -> {cap} to keep "
                      f"malignant oversampling at or below "
                      f"{args.max_oversample}x.")
                num_cells = max(cap, 100)

        report_oversampling("malignant compartment",
                            smallest, int(round(mal_frac * num_cells)))

        props = pd.DataFrame([fixed] * args.n_reps, columns=cell_order)
        print(f"[SPECIFICITY] Composition fixed ({mal_frac:.1%} malignant); "
              f"only the malignant donor varies. num_cells = {num_cells}")

        rng = np.random.default_rng(args.seed)

        # Cap the non-malignant pool ONCE. It is identical across donors and
        # a 5,000-cell pseudobulk needs only a few thousand of these cells,
        # so copying all ~246,000 of them on every iteration is what
        # exhausts memory after four or five donors.
        NONMAL_CAP = 4000
        _keep_nm = []
        for _ct in cell_order:
            if _ct == MALIGNANT_LABEL:
                continue
            _i = np.where((adata.obs["scpred_CellType"] == _ct).values)[0]
            if len(_i) > NONMAL_CAP:
                _i = rng.choice(_i, size=NONMAL_CAP, replace=False)
            _keep_nm.append(_i)
        nonmal_pool = adata[np.sort(np.concatenate(_keep_nm))].copy()
        print(f"[SPECIFICITY] non-malignant pool capped at {NONMAL_CAP} per "
              f"type: {nonmal_pool.n_obs:,} cells")

        import gc
        import anndata as _ad


        for donor in donors:
            # malignant cells from this donor only; all other compartments
            # drawn from the full pool, so the ONLY thing changing between
            # runs is malignant cell identity
            idx = np.where((mal & (adata.obs[args.donor_col] == donor)).values)[0]
            if args.equalize_donors > 0:
                idx = rng.choice(idx, size=args.equalize_donors, replace=False)

            # Build from the capped non-malignant pool rather than slicing
            # the full object; anndata.concat drops var, so restore it.
            sub = _ad.concat([nonmal_pool, adata[np.sort(idx)].copy()],
                             join="outer", index_unique=None)
            sub.var = adata.var.loc[sub.var_names].copy()

            present = set(pd.unique(sub.obs["scpred_CellType"]))
            if not set(cell_order).issubset(present):
                missing = set(cell_order) - present
                print(f"[SKIP] donor {donor}: missing {missing}")
                continue

            print(f"[SPECIFICITY] donor {donor}: "
                  f"{int((sub.obs['scpred_CellType'] == MALIGNANT_LABEL).sum())} "
                  f"malignant cells")

            sub = sub[sub.obs["scpred_CellType"].isin(cell_order)].copy()
            prop_out, pseudo_out = run_use_prop(
                sub, props, num_cells, cell_noise)

            n = pseudo_out.shape[0]
            del sub
            gc.collect()
            all_prop.append(prop_out)
            all_pseudo.append(pseudo_out)
            all_meta.append(pd.DataFrame({
                "isTraining": ["Train"] * n,
                "cell_prop_type": ["specificity"] * n,
                "samp_type": ["sc_ref"] * n,
                "design": ["specificity"] * n,
                "focal_cell_type": [MALIGNANT_LABEL] * n,
                "step_value": [np.nan] * n,
                "donor": [donor] * n,
                "n_donor_cells": [args.equalize_donors if args.equalize_donors > 0
                                  else int(counts[donor])] * n,
                "num_cells": [num_cells] * n,
                "malignant_frac": [round(mal_frac, 4)] * n,
            }))

    if args.design == "empirical":
        # Random mixtures, but with compositions RESAMPLED FROM REAL TUMOURS
        # rather than drawn uniformly over the simplex. BuDDI's uniform
        # draw puts a typical mixture at ~20% malignant; real HGSC is ~74%,
        # and only about 6 in 1,000 uniform mixtures fall inside the range
        # primary tumours occupy.
        if not (args.base_composition and os.path.exists(args.base_composition)):
            raise SystemExit("--base_composition (merged_ALL.csv) is required")

        mm = pd.read_csv(args.base_composition)
        bulk_cols, sc_for = [], {}
        for sc_label in cell_order:
            b = SC_TO_BULK.get(sc_label)
            if b and b in mm.columns:
                bulk_cols.append(b); sc_for[b] = sc_label

        obs = mm[bulk_cols].dropna()
        obs = obs.div(obs.sum(axis=1), axis=0)
        print(f"[EMPIRICAL] resampling from {len(obs):,} real tumours")

        rng = np.random.default_rng(args.seed)
        drawn = obs.iloc[rng.choice(len(obs), size=args.n_mixtures,
                                    replace=True)].reset_index(drop=True)

        rows = []
        for i in range(args.n_mixtures):
            vec = pd.Series(0.0, index=cell_order)
            for b in bulk_cols:
                vec[sc_for[b]] = float(drawn.iloc[i][b])
            vec = vec.clip(lower=0.002)
            vec = vec / vec.sum()
            rows.append(vec.values.copy())

        props = pd.DataFrame(rows, columns=cell_order)
        print(f"[EMPIRICAL] {args.n_mixtures} mixtures; malignant "
              f"{props[MALIGNANT_LABEL].min():.3f}-"
              f"{props[MALIGNANT_LABEL].max():.3f} "
              f"(median {props[MALIGNANT_LABEL].median():.3f})")

        prop_out, pseudo_out = run_use_prop(adata, props, args.num_cells,
                                            cell_noise)
        n = pseudo_out.shape[0]
        all_prop.append(prop_out)
        all_pseudo.append(pseudo_out)
        all_meta.append(pd.DataFrame({
            "isTraining": ["Train"] * n,
            "cell_prop_type": ["empirical"] * n,
            "samp_type": ["sc_ref"] * n,
            "design": ["empirical"] * n,
            "focal_cell_type": [np.nan] * n,
            "step_value": [np.nan] * n,
            "donor": [np.nan] * n,
        }))

    if args.design == "site":
        # Same patient, same composition, different anatomical site.
        #
        # The specificity design varies malignant identity BETWEEN patients,
        # where genetic background differs too. This varies it WITHIN a
        # patient, where the malignant clone is largely shared, so any shift
        # in subtype call is spatial rather than genetic. That is the
        # simulated counterpart of the intratumoral subtype discordance
        # reported in HGSC, which is usually attributed to sampling noise or
        # clonal heterogeneity.
        for col in (args.site_col, args.patient_col):
            if col not in adata.obs.columns:
                raise SystemExit(
                    f"No column '{col}' in the reference. Available: "
                    f"{list(adata.obs.columns)}\nRe-run SingleCell_process.Rmd "
                    f"with the metadata columns carried through.")

        mal = adata.obs["scpred_CellType"] == MALIGNANT_LABEL
        key = (adata.obs[args.patient_col].astype(str) + " | " +
               adata.obs[args.site_col].astype(str))

        counts = key[mal.values].value_counts()
        usable = counts[counts >= args.min_site_cells]

        # keep only patients contributing at least two sites - the whole
        # point is the within-patient comparison
        pat_of = {k: k.split(" | ")[0] for k in usable.index}
        per_pat = pd.Series(list(pat_of.values())).value_counts()
        multi = set(per_pat[per_pat >= 2].index)
        usable = usable[[pat_of[k] in multi for k in usable.index]]

        print(f"\n[SITE] {len(counts)} patient-site combinations; "
              f"{len(usable)} have >= {args.min_site_cells} malignant cells "
              f"and come from a patient with >= 2 usable sites")
        print(usable.head(20).to_string())
        if len(usable) < 4:
            raise SystemExit("Too few patient-sites; lower --min_site_cells")

        print(f"[SITE] patients represented: {len(multi)}")
        print("[SITE] sites: " +
              ", ".join(sorted(set(k.split(' | ')[1] for k in usable.index))))

        fixed = (base / base.sum()).values
        mal_frac = float(base[MALIGNANT_LABEL] / base.sum())

        num_cells = args.num_cells
        smallest = int(usable.min())
        if args.equalize_sites > 0:
            if args.equalize_sites > smallest:
                raise SystemExit(
                    f"--equalize_sites {args.equalize_sites} exceeds the "
                    f"smallest usable pool ({smallest})")
            smallest = args.equalize_sites
            print(f"[SITE] equalizing every patient-site pool to "
                  f"{args.equalize_sites} cells")
        report_oversampling("malignant compartment", smallest,
                            int(round(mal_frac * num_cells)))

        props = pd.DataFrame([fixed] * args.n_reps, columns=cell_order)
        rng = np.random.default_rng(args.seed)

        # capped non-malignant pool, reused across iterations
        NONMAL_CAP = 4000
        keep_nm = []
        for ct in cell_order:
            if ct == MALIGNANT_LABEL:
                continue
            i = np.where((adata.obs["scpred_CellType"] == ct).values)[0]
            if args.site_nonmalignant == "pool" and len(i) > NONMAL_CAP:
                i = rng.choice(i, size=NONMAL_CAP, replace=False)
            keep_nm.append(i)
        nonmal_pool = adata[np.sort(np.concatenate(keep_nm))].copy()

        import gc
        import anndata as _ad

        for ps in usable.index:
            patient, site = ps.split(" | ")
            idx = np.where((mal.values) & (key.values == ps))[0]
            if args.equalize_sites > 0:
                idx = rng.choice(idx, size=args.equalize_sites, replace=False)

            if args.site_nonmalignant == "site":
                nm_idx = np.where((~mal.values) & (key.values == ps))[0]
                if len(nm_idx) < 200:
                    print(f"[SKIP] {ps}: only {len(nm_idx)} non-malignant cells")
                    continue
                nm = adata[np.sort(nm_idx)].copy()
            else:
                nm = nonmal_pool

            sub = _ad.concat([nm, adata[np.sort(idx)].copy()],
                             join="outer", index_unique=None)
            sub.var = adata.var.loc[sub.var_names].copy()

            present = set(pd.unique(sub.obs["scpred_CellType"]))
            if not set(cell_order).issubset(present):
                print(f"[SKIP] {ps}: missing {set(cell_order) - present}")
                del sub; gc.collect()
                continue

            print(f"[SITE] {patient} / {site}: {len(idx)} malignant cells")
            prop_out, pseudo_out = run_use_prop(sub, props, num_cells, cell_noise)

            n = pseudo_out.shape[0]
            del sub; gc.collect()
            all_prop.append(prop_out)
            all_pseudo.append(pseudo_out)
            all_meta.append(pd.DataFrame({
                "isTraining": ["Train"] * n,
                "cell_prop_type": ["site"] * n,
                "samp_type": ["sc_ref"] * n,
                "design": ["site"] * n,
                "focal_cell_type": [MALIGNANT_LABEL] * n,
                "step_value": [np.nan] * n,
                "donor": [patient] * n,
                "site": [site] * n,
                "patient_site": [ps] * n,
                "n_donor_cells": [len(idx)] * n,
                "num_cells": [num_cells] * n,
                "malignant_frac": [round(mal_frac, 4)] * n,
            }))

    if args.design in ("native", "epithelial"):
        # FIGURE 1. Each patient reconstituted from their own cells, first
        # whole and then epithelial only. Composition is counted from the
        # annotation rather than set or inferred.
        #
        # The two runs must contain the same patients, because Figure 1B
        # pairs them donor by donor, so BOTH thresholds are applied to BOTH
        # designs. Keep every shared flag identical between the two calls.
        if args.patient_col not in adata.obs.columns:
            raise SystemExit(
                f"No column '{args.patient_col}'. Have: "
                f"{list(adata.obs.columns)}")

        pat = adata.obs[args.patient_col].astype(str)
        mal = (adata.obs["scpred_CellType"] == MALIGNANT_LABEL).values

        total_by_pat = pat.value_counts()
        mal_by_pat = pat[mal].value_counts().reindex(total_by_pat.index,
                                                     fill_value=0)

        keep = [p for p in total_by_pat.index
                if total_by_pat[p] >= args.min_patient_cells
                and mal_by_pat[p] >= args.min_patient_malignant]
        keep = sorted(keep)

        print(f"\n[{args.design.upper()}] {len(total_by_pat)} patients; "
              f"{len(keep)} pass >= {args.min_patient_cells} total cells and "
              f">= {args.min_patient_malignant} malignant cells")
        if len(keep) < 5:
            raise SystemExit("Too few patients; lower the thresholds.")

        rng = np.random.default_rng(args.seed)
        gene_names = list(adata.var["gene_ids"])

        import gc

        for p in keep:
            sub = adata[(pat == p).values].copy()
            labs = sub.obs["scpred_CellType"].value_counts()

            if args.design == "native":
                # counted composition of this patient's own cells
                want = labs.reindex(cell_order, fill_value=0).astype(float)
                want = want / want.sum()
            else:
                want = pd.Series(0.0, index=cell_order)
                want[MALIGNANT_LABEL] = 1.0

            n_mal = int(labs.get(MALIGNANT_LABEL, 0))
            if args.design == "epithelial":
                report_oversampling(f"{p} malignant pool", n_mal, args.num_cells)

            rows_p, props_p = [], []
            for _ in range(args.n_reps):
                realised, vec = make_pseudobulk_direct(
                    sub, want, cell_order, args.num_cells, rng)
                if realised is None:
                    print(f"[SKIP] {p}: nothing drawn")
                    break
                props_p.append(realised.values)
                rows_p.append(vec)

            if not rows_p:
                del sub
                gc.collect()
                continue

            n = len(rows_p)
            all_prop.append(pd.DataFrame(props_p, columns=cell_order))
            all_pseudo.append(pd.DataFrame(rows_p, columns=gene_names))
            all_meta.append(pd.DataFrame({
                "isTraining": ["Train"] * n,
                "cell_prop_type": [args.design] * n,
                "samp_type": ["sc_ref"] * n,
                "design": [args.design] * n,
                "focal_cell_type": [np.nan] * n,
                "step_value": [np.nan] * n,
                "donor": [p] * n,
                "n_patient_cells": [int(labs.sum())] * n,
                "n_malignant_cells": [n_mal] * n,
                "num_cells": [args.num_cells] * n,
            }))

            print(f"[{args.design.upper()}] {p}: {int(labs.sum())} cells "
                  f"({n_mal} malignant), {n} replicates")

            del sub
            gc.collect()

    if not all_prop:
        raise SystemExit("Nothing generated.")

    prop_df = pd.concat(all_prop, ignore_index=True)
    pseudobulks_df = pd.concat(all_pseudo, ignore_index=True)
    metadata_df = pd.concat(all_meta, ignore_index=True)

    # counts -> proportions, as the baseline notebook does
    prop_df = prop_df.div(prop_df.sum(axis=1), axis=0)

    prop_df.to_csv(os.path.join(args.outdir, "prop_df.csv"), index=False)
    pseudobulks_df.to_csv(os.path.join(args.outdir, "pseudobulks_df.csv"), index=False)
    metadata_df.to_csv(os.path.join(args.outdir, "metadata_df.csv"), index=False)

    print(f"\n[DONE] {pseudobulks_df.shape[0]:,} pseudobulks x "
          f"{pseudobulks_df.shape[1]:,} genes")
    print(f"[SAVE] {args.outdir}/prop_df.csv")
    print(f"[SAVE] {args.outdir}/pseudobulks_df.csv")
    print(f"[SAVE] {args.outdir}/metadata_df.csv")
    print("\nmetadata_df carries design / focal_cell_type / step_value / donor,")
    print("which the plotting scripts need. consensous_snake.Rmd ignores them.")


if __name__ == "__main__":
    main()