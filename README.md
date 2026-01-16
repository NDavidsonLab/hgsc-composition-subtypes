# HGSC cell-type proportions + ConsensusOV subtyping (Snakemake pipeline)

End-to-end pipeline to (i) download/prepare HGSC bulk expression datasets, (ii) run ConsensusOV subtyping, (iii) run InstaPrism deconvolution (inbuilt ovarian Φ reference), (iv) merge subtype + composition outputs, and (v) generate core QC/summary plots.

## Repository structure

- `Snakefile`  
  Orchestrates the full workflow (download → prep → subtyping → deconvolution → merge → plots).

- `config.yml`  
  Single source of truth for paths and dataset configuration (which datasets to run, where to store local data, etc.).

- `scripts/`  
  Pipeline scripts called by Snakemake (R + Python). This folder (plus `Snakefile` + `config.yml`) is sufficient to run the workflow end-to-end.

- `figure_scripts/`  
  Standalone R scripts for generating manuscript main-text and supplementary figures. These typically consume merged outputs produced by the pipeline (e.g., `merged_ALL.csv` and per-dataset `merged_{name}.csv`).

- Data directories (ignored by git)
  - `0_data/`: raw/reference inputs (e.g., curatedOvarianData exports, downloaded GEO files, etc.)
  - `data_local/`: intermediate and derived data products (deconvolution inputs/outputs, merged tables, ConsensusOV results, etc.)

> **Note:** `0_data/` and `data_local/` are intentionally excluded from version control because they may contain large datasets and/or data with restricted redistribution.

## What the pipeline does

### Inputs prepared

- **Single-cell reference (GSE180661; HGSC scRNA-seq)**
  - Splits large HDF5 to MatrixMarket chunks
  - Downloads GEO cell metadata (if missing)
  - Builds a processed single-cell reference `.rds`

- **Bulk expression datasets**
  - **RNA-seq** datasets: prepared into `expression_{name}.tsv` and `expression_meta_{name}.tsv`
  - **Microarray** datasets (curatedOvarianData): exported to `{name}.rds`, then converted into `bulk_data_{name}.tsv`

- **Master gene list**
  - Harmonized across reference + bulk datasets, saved as `master_gene_list.tsv`

### Analyses

- **ConsensusOV subtyping**  
  Produces `subtypes_{name}.tsv` per dataset.

- **InstaPrism (inbuilt ovarian Φ)**  
  Produces per dataset:
  - `prop_df_{name}.csv` (cell-type proportions)
  - `counts_insta_{name}.csv`
  - `meta_insta_{name}.csv`
  - `instaprism_{name}.h5ad`

### Merge + plots

- Merge `prop_df_{name}.csv` with `subtypes_{name}.tsv` → `merged_{name}.csv`
- Generate per-dataset plots:
  - `Fig3_InstaPrism_vs_ConsensusOV_Scatter_{name}.pdf/.tiff/.png`
  - `Fig3_CellType_by_Subtype_Boxplot_{name}.pdf/.tiff/.png`
- Generate pooled outputs:
  - `merged_ALL.csv`
  - `Fig3_*_ALL.pdf/.tiff/.png`

## Requirements

- Snakemake (recommended: run in a dedicated conda environment)
- R with required packages (installed via your Docker image or local R)
- Python 3 (for the HDF5 split script)
- `wget` (for downloading GEO metadata)

If you are using Docker for R dependencies, make sure your environment matches how `Rscript` is executed on your system (e.g., `Rscript` available inside the container or on the host).

## Quick start

### 1) Configure paths + datasets

Edit `config.yml`:

- `data_path`: repo root (or where results should be written)
- `local_data_path`: where intermediate outputs should go (typically `data_local/`)
- `datasets`: list of dataset names with `type` and `mode`

### 2) Dry run

From the repo root:

```bash
snakemake -n
