#!/usr/bin/env bash
# ============================================================
# Trim the deconvolution pipeline to what produces merged_ALL.csv.
#
# Everything the figures need from this pipeline is one file. The
# plotting rules were written when the figures lived inside it, and the
# single-cell split moved to reference/ so both pipelines share one copy
# of GSE180661.
#
#   bash archive_deconvolution.sh          # show what would happen
#   bash archive_deconvolution.sh --apply  # do it
# ============================================================
set -euo pipefail

ROOT=/local/storage/projects/hgsc-composition-subtypes
DIR="$ROOT/deconvolution/scripts"
ARCH="$ROOT/docs/archive/deconvolution"

APPLY=0
[[ "${1:-}" == "--apply" ]] && APPLY=1
run() { if [[ $APPLY -eq 1 ]]; then eval "$@"; else echo "  would: $*"; fi; }
false && have_git() { git -C "$ROOT" rev-parse --git-dir >/dev/null 2>&1; }

mv_arch() {
  local f="$DIR/$1" why="$2"
  if [[ ! -f "$f" ]]; then echo "  skip (absent): $1"; return; fi
  printf '  %-42s %s\n' "$1" "$why"
  if have_git; then run "git -C '$ROOT' mv '$f' '$ARCH/$1'"
  else run "mv '$f' '$ARCH/$1'"; fi
}

run "mkdir -p '$ARCH'"

echo
echo "=== superseded by reference/ ==="
mv_arch split_hdf5_to_mtx.py  "reference/ fetches and splits GSE180661"

echo
echo "=== plotting: the figures live in scripts/fig3 now ==="
mv_arch plot_InstaPrism_vs_ConsensusOV.R      "Fig 3 scatter, superseded"
mv_arch plot_CellType_by_Subtype_Boxplot_inbuilt.R "Fig 3 boxplot, superseded"
mv_arch plot_spearman_heatmap.R               "Fig 3D, superseded"

echo
echo "=== QC that is not in the paper ==="
mv_arch gene_saturation.R  "rarefaction curve; no figure cites it"

echo
echo "=== one-off tools, kept for the record ==="
mv_arch screen_curatedOD.R "dataset screen; its verdicts are in config.yml"

echo
echo "=== duplicates: the Snakefile calls the other one ==="
mv_arch merge_all_datasets.R                "make_merged_ALL.R is used"
mv_arch merge_consensus_instaprism_inbuilt.R "merge_consensus_instaprism.R is used"
mv_arch consensusOV_bulk.R                  "run_consensusOV_local.R is used"

echo
echo "=== what remains in deconvolution/scripts ==="
cat <<'NOTE'
  prepare_singlecell.R                  part_1 -> deconvolution reference
  make_master_gene_list.R               reference -> gene harmonization list
  fetch_curatedOD_export.R              curatedOvarianData -> RDS
  prepare_curatedOD_microarray_local.R  RDS -> bulk_data_<name>.tsv
  prepare_rnaseq.R                      RDS or GEO -> expression_<name>.tsv
  prepare_geo_series.R                  GEO series matrix -> the same
  run_consensusOV_local.R               subtype calls per cohort
  instamake_inbuilt.R                   InstaPrism proportions per cohort
  merge_consensus_instaprism.R          the two joined, per cohort
  make_merged_ALL.R                     all cohorts stacked
  make_schildkraut_manifest.R           run by hand, not in the workflow
  apply_schildkraut_manifest.R          run by hand, not in the workflow

The two Schildkraut scripts are not called by any rule. If they are part
of how that cohort was prepared, they belong in the workflow or in the
README; if they were exploratory, they belong in the archive.
NOTE

echo
echo "=== outputs to remove ==="
# the plot rules wrote into results/; those panels are drawn by
# scripts/fig3 now and a stale copy is worse than none
for pat in "Fig3_InstaPrism_vs_ConsensusOV_*" \
           "Fig3_CellType_by_Subtype_Boxplot_*" \
           "Fig3_Spearman_Heatmap_*" \
           "gene_saturation*"; do
  found=$(find "$ROOT/results" -maxdepth 2 -name "$pat" 2>/dev/null | head -30 || true)
  [[ -n "$found" ]] && echo "$found" | while read -r f; do run "rm -f '$f'"; done
done
[[ $APPLY -eq 0 ]] && echo "  (nothing listed means they are already gone)"
