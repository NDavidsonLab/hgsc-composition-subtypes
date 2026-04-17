# Overview

This repository contains a reproducible analysis framework for studying the relationship between tumor cellular composition and transcriptomic subtype structure in high-grade serous carcinoma (HGSC).

**Transcriptomic subtypes in high-grade serous ovarian cancer are driven by tumor cellular composition**  

**Authors:**  
Stephanie Tanis, Manoel Lixandrao, Adriana Ivich, Laurie Grieshober, Katherine Anne Lawson-Michod, Lindsay J. Collin, Lauren C. Peres, Lucas A. Salas, Jeffrey R. Marks, Benjamin G. Bitler, Casey S. Greene, Joellen M. Schildkraut, Jennifer A. Doherty, Natalie R. Davidson  

**Preprint:**  
bioRxiv (DOI/link to be updated)  

**Manuscript:**  
(DOI/link to be updated)

---

## Scope

This repository contains the **complete analysis framework for the manuscript**, including:

- Acquisition and harmonization of real-world tumor datasets  
- Subtype assignment and deconvolution  
- Integrated analyses linking composition to transcriptomic structure  
- Generation of all main manuscript figures  

Simulation data used in selected analyses (e.g., BuDDI-derived datasets) are **consumed as inputs but not generated here**.

Simulation generation is handled in a separate repository:

- **HGSC_subtype_deconvolution (NDavidsonLab)** — upstream simulation framework

---

## What This Repository Contains

1. A **Snakemake pipeline** for data download, harmonization, subtyping, deconvolution, and merging of bulk tumor datasets  
2. Standalone **figure drivers** that fully reproduce manuscript Figures 4 and 5 from processed outputs  
3. Additional **standalone plotting scripts** (`figure_scripts/misc/`) for analyses using external datasets (e.g., BuDDI simulations and Ivich et al., 2026 cell type proportions)

The workflow separates **data processing and integration** from **figure generation**, while allowing incorporation of external datasets.

---

## Quick Start

```bash
# 1. Run the full data pipeline (real-world tumor data)
snakemake --cores 8

# 2. Reproduce manuscript figures
Rscript figure_scripts/fig4/99_run_Fig4_ALL.R ...
Rscript figure_scripts/fig5/99_run_Fig5_ALL.R ...

---

# Repository Structure

## Core Workflow

- `Snakefile` — Orchestrates the full workflow
- `config.yml` — Dataset and path configuration
- `scripts/` — R and Python scripts used by Snakemake

This layer performs:

- Bulk dataset preparation (RNA-seq and microarray)
- ConsensusOV subtype assignment
- InstaPrism deconvolution (ovarian Φ reference)
- Gene harmonization
- Merging subtype + cell-type proportions
- Generation of pooled dataset (`merged_ALL.csv`)
- Core QC and summary plots

---

## Manuscript Figures

- `figure_scripts/fig4/`
- `figure_scripts/fig5/`

Each folder contains modular scripts plus a single driver:

- `99_run_Fig4_ALL.R`
- `99_run_Fig5_ALL.R`

These drivers consume pipeline outputs and regenerate:

- Main manuscript figures
- Supplementary figures
- Export tables

---

# Data Flow

Run Snakemake first. Key outputs are written to:
- `data_local/`
- `deconvolution_input/`
- `deconvolution_output/`
- `merged/`

## Execute

```bash
snakemake --cores 8
```

Adjust `--cores` as appropriate.

---

## Figure 4 — PCA and Expression Structure

### Driver

```bash
Rscript scripts/fig4/99_run_Fig4_ALL.R \
  data_local/deconvolution_input \
  data_local/merged \
  results/Fig4_PCA_expression \
  5000 10 10 6 25
```

### Arguments

- `5000` — Top MAD genes per dataset  
- `10` — Number of PCs  
- `10` — Lollipop `k` (top 10 + bottom 10 genes per PC)  
- `6` — Top pathways per sign in dotplots  
- `25` — Top pathways per sign in exported enrichment tables  

Generates PCA loadings, variance tables, lollipop plots, enrichment plots, and supplementary outputs.

---

## Figure 5 — Predictive Modeling and Residualization

### Driver

```bash
Rscript scripts/fig5/99_run_Fig5_ALL.R \
  data_local/merged/merged_ALL.csv \
  data_local/deconvolution_input \
  results/Fig5_prediction \
  5000 \
  10 \
  "T cell,B cell,monocyte,dendritic cell,mast cell,plasma cell,endothelial cell,fibroblast,malignant"
```

### Arguments

- `5000` — Top MAD genes  
- `10` — Number of PCs  
- Comma-separated cell-type list (must match column names in `merged_ALL.csv`)  

Generates composition-only models, PC-based models, leave-one-dataset-out (LODO) performance tables, AUC summaries, density plots, residualized PCA scatterplots, and supplementary tables.

## Additional Standalone Scripts (Not in Snakemake)

The repository also includes a small set of **standalone plotting scripts** located in:

- `figure_scripts/misc/`

These scripts are **not part of the Snakemake workflow** and instead generate figures from external or precomputed datasets.

### Scripts

- `plot_CellProp_vs_ConsensusOV_fromExcel.R`  
- `plot_SpearmanHeatmap_from_MergedLong.R`  
  - Both scripts use output from BuDDI simulations:  
    - `BuDDI_ConsensusOV_merged.csv`

- `plot_Schildkraut_CellProp_vs_ConsensusOV_Ivich.R`  
  - Uses cell type proportions derived from Ivich et al., 2026:  
    - `instaprism_output_Schildkraut_with_adipocytes_Ivich.xlsx`

### Notes

- Inputs are **not generated by this repository’s Snakemake pipeline**.
- They should be run manually once the required input files are available.
---

## Design

| Layer | Purpose |
|-------|---------|
| Snakemake | Deterministic data generation and harmonization |
| Fig4 / Fig5 drivers | Reproducible manuscript figures from processed data |
| misc scripts | External validation and exploratory analyses |

## Environment

Key dependencies:
- R (≥ 4.x)
- Snakemake
- InstaPrism
- Required R packages listed within scripts

Containerized execution is recommended for large datasets.

All manuscript figures can be regenerated by running Snakemake followed by the two figure driver scripts and the three miscellaneous scripts.

