#!/usr/bin/env bash
# ============================================================
# Figure 2: one script per panel group, named for the panels.
#
# The internal B_, C_ and D_ names in plot_Fig2_designs.R are from an
# earlier layout: what it calls B_titration is now panels B and C, and
# what it calls C_specificity is panel D. Renaming the files without
# renaming the panels would have left that mismatch in place.
#
#   bash migrate_fig2.sh          # show what would happen
#   bash migrate_fig2.sh --apply  # do it
# ============================================================
set -euo pipefail

ROOT=/work
DIR="$ROOT/scripts/fig2"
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

echo "=== 1. superseded ==="
# 3x3 grids over all nine compartments: that is Fig S5, and
# plot_SuppFig5_titration_all.R draws it now, with the anchor comparison
# and the saturation curve this one never had.
run "mkdir -p '$ARCH'"
mv_to "$DIR/plot_Fig2B_titration.R" "$ARCH/plot_Fig2B_titration.R"

echo
echo "=== 2. rename for the panels each makes ==="
mv_to "$DIR/plot_Fig2_designs.R" "$DIR/01_fig2BCD_designs.R"
mv_to "$DIR/plot_Fig2_site.R"    "$DIR/02_fig2E_site.R"
mv_to "$DIR/plot_Fig2_scatter.R" "$DIR/03_fig2FG_unconstrained.R"

echo
echo "=== 3. helpers ==="
if [[ ! -f "$DIR/plot_helpers.R" && -f "$ROOT/scripts/plot_helpers.R" ]]; then
  run "cp '$ROOT/scripts/plot_helpers.R' '$DIR/plot_helpers.R'"
else
  echo "  already in place"
fi

echo
echo "=== 4. left to do ==="
cat <<'NOTE'
  - run patch_fig2_panels.py to rename the outputs by panel letter and
    drop the PDF and TIFF versions
  - copy 99_run_Fig2.R and fig2_run.txt into scripts/fig2/
  - 01_fig2BCD_designs.R also writes a D_projection panel from PCA
    loadings. That is Fig 4E, not Fig 2. Decide whether it moves to
    scripts/fig4 or comes out.
NOTE
