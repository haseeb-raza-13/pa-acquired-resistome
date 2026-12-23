#!/usr/bin/env bash
# Regenerate every figure with PA_BARE_FIGS=1.
#
# Journals want the panel only: the title, subtitle and explanatory caption belong in the
# manuscript text under the figure, not burned into the image. Running the figure stages
# with this flag set produces submission-ready output; the captions themselves are kept in
# manuscript/figure_captions.md and manuscript/asm_figure_legends.md.
#
#   bash stats/run_bare_figures.sh            # all figure stages
#   bash stats/run_bare_figures.sh 15 16      # selected stages

set -uo pipefail

PROJECT="${PA_PROJECT:-$(pwd)}"
OUT="$PROJECT/stats/outputs"
export PA_PROJECT="$PROJECT"
export PA_TAB_DIR="$OUT/tables"
export PA_FIG_DIR="$OUT/figures"
export PA_BARE_FIGS=1

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate pa_stats
set -u
cd "$PROJECT" || exit 1

declare -A SCRIPT=(
  [06]="06_figures_main.R"
  [07]="07_maps.R"
  [08]="08_supplementary.R"
  [11]="11_geospatial.R"
  [13]="13_spatial_units.R"
  [14]="14_spatial_statistics.R"
  [15]="15_chord_diagrams.R"
  [16]="16_composite_figures.R"
  [17]="17_multivariate_map.R"
)

STAGES=("$@")
[[ ${#STAGES[@]} -eq 0 ]] && STAGES=(06 07 08 11 13 14 15 16 17)

log() { echo "[$(date '+%H:%M:%S')] $*"; }
failed=()
for s in "${STAGES[@]}"; do
    f="${SCRIPT[$s]:-}"
    [[ -n "$f" ]] || { log "unknown stage '$s'"; continue; }
    log "=== stage $s : $f"
    t0=$(date +%s)
    if Rscript "stats/$f" > "$OUT/logs/bare_${s}.log" 2>&1; then
        log "    done in $(( $(date +%s) - t0 ))s"
    else
        log "    FAILED - $OUT/logs/bare_${s}.log"
        tail -6 "$OUT/logs/bare_${s}.log" | sed 's/^/      /'
        failed+=("$s")
    fi
done
log "figures: $(ls "$OUT/figures"/*.jpg 2>/dev/null | wc -l) jpg"
[[ ${#failed[@]} -gt 0 ]] && { log "FAILED: ${failed[*]}"; exit 1; }
log "all figure stages regenerated bare"
