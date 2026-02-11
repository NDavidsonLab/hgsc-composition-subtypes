# ============================================================
# HGSC Deconvolution – End-to-End Pipeline
#   - cleaned syntax + consistent paths
#   - no "rules.<name>" references
#   - no named-input parsing issues: use plain "config.yml" file dependency
#   - correct mkdir usage (no $(dirname {output}) on dict outputs)
#   - ConsensusOV now runs inside Docker and writes subtypes_{name}.tsv
# ============================================================

configfile: "config.yml"
latency_wait: 20

# ------------------------------------------------------------
# Paths (single source of truth: config.yml)
# ------------------------------------------------------------
data_path       = config["data_path"]
local_data_path = config["local_data_path"]

sc_dir = config["datasets"]["GSE180661"]["chunks_dir"]
out_dir_inputs  = f"{local_data_path}/deconvolution_input"
out_dir_outputs = f"{local_data_path}/deconvolution_output"
out_dir_merged  = f"{local_data_path}/merged"
out_dir_results = f"{data_path}/results"
consensus_outdir = f"{local_data_path}/consensusov_output"
curatedod_rds_dir = f"{data_path}/0_data/sce_objects"

split_done       = f"{sc_dir}/split_GSE180661.done"
split_part1 	 = f"{sc_dir}/part_1"
sc_ref_rds       = f"{out_dir_inputs}/single_cell_GSE180661.rds"
master_gene_list = f"{local_data_path}/master_gene_list.tsv"

# Dataset selectors (centralized)
# ------------------------------------------------------------
DATASETS = config.get("datasets", {})

# Anything that should get: ConsensusOV + InstaPrism + merged_{name}.csv + per-dataset plots
# Define by MODE (how we ingest it), not by TYPE (which is often inconsistently labeled).
BULKISH = [
    k for k, v in DATASETS.items()
    if v.get("mode") in [
        "curatedOD_microarray_local",
        "rna_seq",
        "geo_raw_tar",
        "local_rnaseq_summarizedexperiment_multi",
    ]
]

# Only curatedOvarianData microarrays should go through curatedOD RDS rules
MICROARRAY_LOCAL = [
    k for k, v in DATASETS.items()
    if v.get("mode") == "curatedOD_microarray_local"
]

# Expression-matrix inputs that should be prepared via prepare_rnaseq
# (includes GEO-derived processed matrices created by prepare_rnaseq.R)
RNASEQ = [
    k for k, v in DATASETS.items()
    if v.get("mode") in [
        "rna_seq",
        "geo_raw_tar",
        "local_rnaseq_summarizedexperiment_multi",
    ]
]


# ------------------------------------------------------------
# Helper functions for bulk inputs
# ------------------------------------------------------------
def _bulk_input_for_instaprism(wc):
    mode = DATASETS[wc.name].get("mode")

    # RNA-seq-like inputs: prepared by prepare_rnaseq.R -> expression_{name}.tsv
    if mode in ["rna_seq", "geo_raw_tar", "local_rnaseq_summarizedexperiment_multi"]:
        return f"{out_dir_inputs}/expression_{wc.name}.tsv"

    # Microarray inputs: prepared by prepare_curatedOD_microarray_local.R -> bulk_data_{name}.tsv
    elif mode == "curatedOD_microarray_local":
        return f"{out_dir_inputs}/bulk_data_{wc.name}.tsv"

    else:
        raise ValueError(
            f"Unknown/unsupported mode for InstaPrism: {wc.name} mode={mode}. "
            "Expected 'rna_seq', 'geo_raw_tar', 'local_rnaseq_summarizedexperiment_multi', or "
            "'curatedOD_microarray_local'."
        )

# ------------------------------------------------------------
# Rule preferences
# ------------------------------------------------------------
ruleorder: prepare_singlecell > prepare_rnaseq > prepare_curatedOD_microarray


# ------------------------------------------------------------
# Targets
# ------------------------------------------------------------
DATA_PREP_TARGETS = (
    [split_done, sc_ref_rds, master_gene_list]
    + expand(f"{out_dir_inputs}/bulk_data_{{name}}.tsv", name=MICROARRAY_LOCAL)
    + expand(f"{out_dir_inputs}/expression_{{name}}.tsv", name=RNASEQ)
    + expand(f"{out_dir_inputs}/expression_meta_{{name}}.tsv", name=RNASEQ)
)

CONSENSUS_TARGETS = expand(f"{consensus_outdir}/subtypes_{{name}}.tsv", name=BULKISH)

INSTAPRISM_TARGETS = (
    expand(f"{out_dir_outputs}/prop_df_{{name}}.csv", name=BULKISH)
    + expand(f"{out_dir_outputs}/counts_insta_{{name}}.csv", name=BULKISH)
    + expand(f"{out_dir_outputs}/meta_insta_{{name}}.csv", name=BULKISH)
    + expand(f"{out_dir_outputs}/instaprism_{{name}}.h5ad", name=BULKISH)
)

MERGED_PER_DATASET = expand(f"{out_dir_merged}/merged_{{name}}.csv", name=BULKISH)

PLOTS_PER_DATASET = (
    expand(f"{out_dir_results}/Fig3_InstaPrism_vs_ConsensusOV_Scatter_{{name}}.pdf", name=BULKISH) +
    expand(f"{out_dir_results}/Fig3_CellType_by_Subtype_Boxplot_{{name}}.pdf", name=BULKISH)
)

ALL_ARTIFACTS = [
    f"{out_dir_merged}/merged_ALL.csv",
    f"{out_dir_results}/Fig3_InstaPrism_vs_ConsensusOV_Scatter_ALL.pdf",
    f"{out_dir_results}/Fig3_CellType_by_Subtype_Boxplot_ALL.pdf"
]

ANALYSIS_TARGETS = DATA_PREP_TARGETS + CONSENSUS_TARGETS + INSTAPRISM_TARGETS + MERGED_PER_DATASET


rule all:
    input:
        ANALYSIS_TARGETS

rule data_prep:
    input:
        DATA_PREP_TARGETS

rule analysis:
    input:
        ANALYSIS_TARGETS

rule plot:
    input:
        PLOTS_PER_DATASET + ALL_ARTIFACTS

# ------------------------------------------------------------
# STEP 1 – Split single-cell HDF5
# ------------------------------------------------------------
rule split_hdf5_to_mtx:
    input:
        "config.yml"
    output:
        part1=directory(split_part1),
        done=protected(split_done)
    params:
        outdir=sc_dir
    shell:
        r"""
        set -euo pipefail

        mkdir -p {params.outdir}
        STAGE="{params.outdir}/.split_stage_$RANDOM"
        mkdir -p "$STAGE"

        python3 scripts/split_hdf5_to_mtx.py config.yml GSE180661 "$STAGE"

        test -d "$STAGE/part_1"
        test -f "$STAGE/part_1/barcodes.tsv" -o -f "$STAGE/part_1/barcodes.tsv.gz"
        test -f "$STAGE/part_1/features.tsv" -o -f "$STAGE/part_1/features.tsv.gz" -o -f "$STAGE/part_1/genes.tsv.gz" -o -f "$STAGE/part_1/genes.tsv"
        test -f "$STAGE/part_1/matrix.mtx" -o -f "$STAGE/part_1/matrix.mtx.gz"

        rm -rf {params.outdir}/part_*
        mv "$STAGE"/part_* {params.outdir}/
        rmdir "$STAGE" || true

        touch {output.done}
        """
# ------------------------------------------------------------
# STEP 2 – Prepare single-cell reference
#   - ensure GEO cell metadata exists (download if missing)
# ------------------------------------------------------------
SC_META = config["datasets"]["GSE180661"]["meta_file"]

rule download_sc_metadata:
    output:
        meta=SC_META
    shell:
        r"""
        mkdir -p $(dirname {output.meta})
        wget -O {output.meta} \
          https://ftp.ncbi.nlm.nih.gov/geo/series/GSE180nnn/GSE180661/suppl/GSE180661_GEO_cells.tsv.gz
        gzip -t {output.meta}
        """

rule prepare_singlecell:
    input:
        "config.yml",
        split_done,
        meta=SC_META
    output:
        rds=sc_ref_rds
    params:
        outdir=out_dir_inputs
    shell:
        r"""
        mkdir -p {params.outdir}
        echo "[SC] Preparing single-cell reference for GSE180661"
        Rscript scripts/prepare_singlecell.R config.yml GSE180661
        """

# ------------------------------------------------------------
# STEP 3 – Make master gene list
# ------------------------------------------------------------
rule make_master_gene_list:
    input:
        "config.yml",
        reference=sc_ref_rds
    output:
        master=master_gene_list
    params:
        outdir=local_data_path
    shell:
        r"""
        mkdir -p {params.outdir}
        echo "[Master] Generating master gene list..."
        Rscript scripts/make_master_gene_list.R config.yml
        echo "[Master] Done."
        """

# ------------------------------------------------------------
# STEP 4 – RNA-seq input prep
# ------------------------------------------------------------
rule fetch_curatedOD_rds:
    input:
        "config.yml"
    output:
        rds=f"{curatedod_rds_dir}/{{name}}.rds"
    wildcard_constraints:
        name="|".join(MICROARRAY_LOCAL) if MICROARRAY_LOCAL else "a^"  # match nothing if empty
    params:
        dataset=lambda wc: wc.name
    shell:
        r"""
        mkdir -p $(dirname {output.rds})
        echo "[curatedOD] Fetching {params.dataset} -> {output.rds}"
        Rscript scripts/fetch_curatedOD_export.R {input} {params.dataset} {output.rds}
        """


rule prepare_rnaseq:
    input:
        "config.yml",
        reference=sc_ref_rds,
        master=master_gene_list
    output:
        expr=f"{out_dir_inputs}/expression_{{name}}.tsv",
        meta=f"{out_dir_inputs}/expression_meta_{{name}}.tsv"
    params:
        outdir=out_dir_inputs
    shell:
        r"""
        mkdir -p {params.outdir}
        echo "[RNA-seq] Preparing dataset {wildcards.name}"
        Rscript scripts/prepare_rnaseq.R config.yml {wildcards.name}
        """

# ------------------------------------------------------------
# STEP 5 – Prepare curatedOvarianData microarray datasets
# ------------------------------------------------------------
rule prepare_curatedOD_microarray:
    input:
        "config.yml",
        rds=f"{curatedod_rds_dir}/{{name}}.rds"
    output:
        bulk=f"{out_dir_inputs}/bulk_data_{{name}}.tsv"
    params:
        outdir=out_dir_inputs
    shell:
        r"""
        mkdir -p {params.outdir}
        echo "[Microarray] Processing dataset {wildcards.name}"
        Rscript scripts/prepare_curatedOD_microarray_local.R {input[0]} {wildcards.name} {input.rds}
        """
# ------------------------------------------------------------
# STEP 6 helper – wildcard-free target to run consensusOV on all BULKISH datasets
# ------------------------------------------------------------
def _bulk_input_for_consensusov(wc):
    mode = DATASETS[wc.name].get("mode")

    # RNA-seq-like inputs: prepared by prepare_rnaseq.R -> expression_{name}.tsv
    if mode in ["rna_seq", "geo_raw_tar", "local_rnaseq_summarizedexperiment_multi"]:
        return f"{out_dir_inputs}/expression_{wc.name}.tsv"

    # Microarray inputs: prepared by prepare_curatedOD_microarray_local.R -> bulk_data_{name}.tsv
    elif mode == "curatedOD_microarray_local":
        return f"{out_dir_inputs}/bulk_data_{wc.name}.tsv"

    else:
        raise ValueError(
            f"Unknown/unsupported mode for consensusOV: {wc.name} mode={mode}. "
            "Expected 'rna_seq', 'geo_raw_tar', 'local_rnaseq_summarizedexperiment_multi', or "
            "'curatedOD_microarray_local'."
        )

# ------------------------------------------------------------
# STEP 6 – ConsensusOV subtyping
#   Writes: {consensus_outdir}/subtypes_{name}.tsv
# ------------------------------------------------------------
rule run_consensusov:
    input:
        expr=_bulk_input_for_consensusov
    output:
        subtypes=f"{consensus_outdir}/subtypes_{{name}}.tsv"
    params:
        outdir=consensus_outdir
    shell:
        r"""
        mkdir -p {params.outdir}
        echo "[ConsensusOV] {wildcards.name}"
        Rscript scripts/run_consensusOV_local.R \
          --dataset {wildcards.name} \
          --in_tsv {input.expr} \
          --out_tsv {output.subtypes} \
          --id_type SYMBOL
        """

# ------------------------------------------------------------
# STEP 7 – InstaPrism (inbuilt ovarian Φ reference)
# ------------------------------------------------------------
rule run_instaprism:
    input:
        bulk=_bulk_input_for_instaprism
    output:
        meta=f"{out_dir_outputs}/meta_insta_{{name}}.csv",
        counts=f"{out_dir_outputs}/counts_insta_{{name}}.csv",
        prop=f"{out_dir_outputs}/prop_df_{{name}}.csv",
        h5ad=f"{out_dir_outputs}/instaprism_{{name}}.h5ad"
    params:
        outdir=out_dir_outputs
    shell:
        r"""
        mkdir -p {params.outdir}
        echo "[InstaPrism Inbuilt Φ] Running model for {wildcards.name}"
        Rscript scripts/instamake_inbuilt.R \
          --bulkmatrix {input.bulk} \
          --meta_insta {output.meta} \
          --counts_insta {output.counts} \
          --prop_df {output.prop} \
          --h5ad_out {output.h5ad}
        """

# ------------------------------------------------------------
# STEP 8 – Merge + plot per dataset
#   - merge: prop_df + consensusOV subtypes -> merged_{name}.csv
#   - plots: produce PDF + TIFF, and depend on plot_helpers.R
# ------------------------------------------------------------

PLOT_HELPERS = "scripts/plot_helpers.R"

def _ensure_dir(path):
    """Return parent dir for mkdir -p (works for files)."""
    import os
    return os.path.dirname(path)

rule merge_consensus_instaprism:
    input:
        prop_df = f"{out_dir_outputs}/prop_df_{{name}}.csv",
        subtypes = f"{consensus_outdir}/subtypes_{{name}}.tsv"
    output:
        merged = f"{out_dir_merged}/merged_{{name}}.csv"
    params:
        outdir = out_dir_merged
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.outdir}
        echo "[Merge] {wildcards.name}"
        Rscript scripts/merge_consensus_instaprism.R \
          {wildcards.name} \
          {input.prop_df} \
          {input.subtypes} \
          {output.merged}
        """

rule plot_instaprism_vs_consensusov:
    input:
        merged = f"{out_dir_merged}/merged_{{name}}.csv",
        helpers = PLOT_HELPERS
    output:
        pdf  = f"{out_dir_results}/Fig3_InstaPrism_vs_ConsensusOV_Scatter_{{name}}.pdf",
        tiff = f"{out_dir_results}/Fig3_InstaPrism_vs_ConsensusOV_Scatter_{{name}}.tiff",
        png  = f"{out_dir_results}/Fig3_InstaPrism_vs_ConsensusOV_Scatter_{{name}}.png"
    params:
        outdir = out_dir_results
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.outdir}
        echo "[Plot scatter] {wildcards.name}"
        Rscript scripts/plot_InstaPrism_vs_ConsensusOV.R \
          {wildcards.name} \
          {input.merged} \
          {output.pdf} \
          {output.tiff} \
          {output.png}
        """

rule plot_celltype_by_subtype:
    input:
        merged = f"{out_dir_merged}/merged_{{name}}.csv",
        helpers = PLOT_HELPERS
    output:
        pdf  = f"{out_dir_results}/Fig3_CellType_by_Subtype_Boxplot_{{name}}.pdf",
        tiff = f"{out_dir_results}/Fig3_CellType_by_Subtype_Boxplot_{{name}}.tiff",
        png  = f"{out_dir_results}/Fig3_CellType_by_Subtype_Boxplot_{{name}}.png"
    params:
        outdir = out_dir_results
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.outdir}
        echo "[Plot box] {wildcards.name}"
        Rscript scripts/plot_CellType_by_Subtype_Boxplot_inbuilt.R \
          {wildcards.name} \
          {input.merged} \
          {output.pdf} \
          {output.tiff} \
          {output.png}
        """

rule make_merged_all:
    input:
        merged=expand(f"{out_dir_merged}/merged_{{name}}.csv", name=BULKISH)
    output:
        f"{out_dir_merged}/merged_ALL.csv"
    params:
        config="config.yml"
    shell:
        r"""
        Rscript scripts/make_merged_ALL.R {params.config}
        """

rule plot_scatter_all:
    input:
        merged=f"{out_dir_merged}/merged_ALL.csv"
    output:
        pdf=f"{out_dir_results}/Fig3_InstaPrism_vs_ConsensusOV_Scatter_ALL.pdf",
        tiff=f"{out_dir_results}/Fig3_InstaPrism_vs_ConsensusOV_Scatter_ALL.tiff",
        png=f"{out_dir_results}/Fig3_InstaPrism_vs_ConsensusOV_Scatter_ALL.png"
    params:
        outdir=out_dir_results
    shell:
        r"""

        Rscript scripts/plot_InstaPrism_vs_ConsensusOV.R ALL {input.merged} {output.pdf} {output.tiff} {output.png}
        """

rule plot_boxplot_all:
    input:
        merged=f"{out_dir_merged}/merged_ALL.csv"
    output:
        pdf=f"{out_dir_results}/Fig3_CellType_by_Subtype_Boxplot_ALL.pdf",
        tiff=f"{out_dir_results}/Fig3_CellType_by_Subtype_Boxplot_ALL.tiff",
        png=f"{out_dir_results}/Fig3_CellType_by_Subtype_Boxplot_ALL.png"
    params:
        outdir=out_dir_results
    shell:
        r"""
        set -euo pipefail
        mkdir -p {params.outdir}
        Rscript scripts/plot_CellType_by_Subtype_Boxplot_inbuilt.R ALL {input.merged} {output.pdf} {output.tiff} {output.png}
        """

