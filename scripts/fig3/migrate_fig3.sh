#!/usr/bin/env bash
# ============================================================
# Figure 3: one script per panel, named for the panel it makes.
#
#   bash migrate_fig3.sh          # show what would happen
#   bash migrate_fig3.sh --apply  # do it
# ============================================================
set -euo pipefail

ROOT=${ROOT:-/work}
DIR="$ROOT/scripts/fig3"
ARCH="$ROOT/docs/archive"
APPLY=0
[[ "${1:-}" == "--apply" ]] && APPLY=1
run() { if [[ $APPLY -eq 1 ]]; then eval "$@"; else echo "  would: $*"; fi; }
have_git() { git -C "$ROOT" rev-parse --git-dir >/dev/null 2>&1; }

mv_to() {
  local from="$1" to="$2"
  if [[ ! -f "$from" ]]; then echo "  skip (absent): $(basename $from)"; return; fi
  if [[ -f "$to" ]]; then echo "  skip (exists): $(basename $to)"; return; fi
  if have_git; then run "git -C '$ROOT' mv '$from' '$to'"
  else run "mv '$from' '$to'"; fi
}

echo "=== 1. not in the figure ==="
# one compartment against another, coloured by subtype. A useful view
# while the compositional plane was being worked out, and not a panel.
run "mkdir -p '$ARCH'"
mv_to "$DIR/plot_Fig3_compspace.R" "$ARCH/plot_Fig3_compspace.R"

echo
echo "=== 2. rename for the panel each makes ==="
mv_to "$DIR/plot_Fig3_predictions.R"      "$DIR/01_fig3B_binned.R"
mv_to "$DIR/plot_Fig3_percohort.R"        "$DIR/02_fig3C_percohort.R"
mv_to "$DIR/plot_spearman_heatmap.R"      "$DIR/03_fig3D_heatmap.R"
mv_to "$DIR/plot_Fig3_scatter.R"          "$DIR/04_fig3EFG_scatter.R"
mv_to "$DIR/plot_Fig3_residual.R"         "$DIR/05_fig3H_residual.R"

echo
echo "=== 3. shared ==="
# prep_plot_data.R is sourced rather than run; it stays
echo "  prep_plot_data.R stays: sourced by the scripts above"
if [[ ! -f "$DIR/plot_helpers.R" && -f "$ROOT/scripts/plot_helpers.R" ]]; then
  run "cp '$ROOT/scripts/plot_helpers.R' '$DIR/plot_helpers.R'"
else
  echo "  plot_helpers.R already in place"
fi

echo
echo "=== 4. left to do ==="
cat <<'NOTE'
  - python3 patch_fig3_panels.py scripts/fig3
  - copy 99_run_Fig3.R and fig3_run.txt into scripts/fig3/
NOTE
