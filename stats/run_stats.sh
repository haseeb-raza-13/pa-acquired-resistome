#!/usr/bin/env bash
# Run the statistical analysis stage end to end.
#
#   bash stats/run_stats.sh            # every stage in order
#   bash stats/run_stats.sh 04 05      # selected stages only
#
# Each stage writes its own log to stats/outputs/logs/. Stages are ordered by dependency:
# 01 produces the analysis dataset everything else reads, 05 produces the model table that
# figure 5 and supplementary figure S5 plot.

set -uo pipefail

PROJECT="${PA_PROJECT:-$(pwd)}"
OUT="$PROJECT/stats/outputs"
mkdir -p "$OUT"/{tables,figures,models,logs,data}

export PA_PROJECT="$PROJECT"
export PA_TAB_DIR="$OUT/tables"
export PA_FIG_DIR="$OUT/figures"

set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate pa_stats
set -u
cd "$PROJECT" || exit 1

STAGES=("$@")
if [[ ${#STAGES[@]} -eq 0 ]]; then
    STAGES=(01 02 03 04 05 06 07 08)
fi

declare -A SCRIPT=(
  [01]="01_clean_standardise.R"
  [02]="02_descriptives.R"
  [03]="03_amr_catalogue.R"
  [04]="04_associations.R"
  [05]="05_models.R"
  [06]="06_figures_main.R"
  [07]="07_maps.R"
  [08]="08_supplementary.R"
)

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
started=$(date +%s)
failed=()

for s in "${STAGES[@]}"; do
    f="${SCRIPT[$s]:-}"
    [[ -n "$f" ]] || { log "unknown stage '$s'"; continue; }
    log "=== stage $s : $f"
    t0=$(date +%s)
    if Rscript "stats/$f" > "$OUT/logs/${s}_$(basename "$f" .R).log" 2>&1; then
        log "    done in $(( ($(date +%s) - t0) / 60 )) min"
    else
        log "    FAILED - see $OUT/logs/${s}_$(basename "$f" .R).log"
        tail -5 "$OUT/logs/${s}_$(basename "$f" .R).log" | sed 's/^/      /'
        failed+=("$s")
    fi
done

# ---------------------------------------------------------------- provenance
Rscript -e '
  writeLines(c(
    paste("Analysis run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste("R:", R.version.string),
    "",
    "Package versions:",
    paste0("  ", sapply(c("dplyr","tidyr","ggplot2","lme4","broom.mixed","sf",
                          "rnaturalearth","flextable","countrycode"),
                        function(p) tryCatch(paste(p, as.character(packageVersion(p))),
                                             error = function(e) paste(p, "not installed")))),
    "",
    "Full sessionInfo:"),
    file.path(Sys.getenv("PA_PROJECT"), "stats/outputs/logs/session_provenance.txt"))
  cat(capture.output(sessionInfo()),
      file = file.path(Sys.getenv("PA_PROJECT"), "stats/outputs/logs/session_provenance.txt"),
      sep = "\n", append = TRUE)
' 2>/dev/null

log ""
log "tables : $(ls "$OUT/tables"/*.csv 2>/dev/null | wc -l) csv"
log "figures: $(ls "$OUT/figures"/*.pdf 2>/dev/null | wc -l) pdf / $(ls "$OUT/figures"/*.jpg 2>/dev/null | wc -l) jpg / $(ls "$OUT/figures"/*.tiff 2>/dev/null | wc -l) tiff"
log "total  : $(( ($(date +%s) - started) / 60 )) min"
if [[ ${#failed[@]} -gt 0 ]]; then
    log "FAILED stages: ${failed[*]}"
    exit 1
fi
log "all stages complete"
