#!/usr/bin/env bash
# P02 - IntegronFinder 2 over the 5,473-genome analysis set.
#
# Purpose. S12 inferred integron presence from the 3'-conserved-segment markers qacEdelta1,
# qacE and sul1. That is a well-established proxy, but it is a proxy: it cannot distinguish
# a complete integron carrying an integrase and attC sites from a truncated remnant, and it
# cannot locate the element. IntegronFinder detects the integrase directly, finds attC sites
# by covariance model, and classifies each element as complete, In0 (integrase, no cassette)
# or CALIN (cassettes, no integrase). Running it both validates the 82.9% marker figure
# against a direct method and upgrades the claim from co-occurrence to element typing.
#
# Mode. --local-max is the sensitive mode and is markedly slower. Timing is measured on a
# small sample first (see 00_timing_test.sh) and the mode is chosen from that measurement
# rather than assumed; whichever is used is recorded in the provenance file, because the
# two modes do not give the same counts.
#
# Resumable: a genome whose integrons file already exists is skipped.
#
#   bash plasmid/02_integron_finder.sh [n_parallel] [--local-max]

set -uo pipefail

PROJECT="${PA_PROJECT:-$(pwd)}"
WORK="${PA_WORK:-$HOME/pa_work}/plasmid"
MANIFEST="$PROJECT/plasmid/analysis_set_fasta.tsv"
FASTA="$PROJECT/fasta"
OUT="$WORK/integron"
TMP="$WORK/tmp_if"
LOG="$WORK/logs"
JOBS="${1:-16}"
MODE="${2:-}"                                   # pass --local-max to use the sensitive mode

mkdir -p "$OUT" "$TMP" "$LOG"

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate pa_integron || { echo "pa_integron env missing"; exit 1; }

run_one() {
    local id="$1" gz="$2"
    local res="$OUT/${id}.integrons.tsv"
    [[ -f "$res" ]] && return 0                 # may legitimately be empty: no integron found

    local work="$TMP/$id"
    rm -rf "$work"; mkdir -p "$work"
    # IntegronFinder names its output after the input file, so give every genome the same
    # input name inside its own directory and rename on the way out
    zcat "$FASTA/$gz" > "$work/seq.fna" 2>/dev/null || { echo "$id decompress_failed" >> "$LOG/if_failures.txt"; rm -rf "$work"; return 1; }

    if integron_finder $MODE --cpu 1 --outdir "$work" "$work/seq.fna" > "$work/if.log" 2>&1; then
        local r="$work/Results_Integron_Finder_seq"
        [[ -s "$r/seq.integrons" ]] && cp "$r/seq.integrons" "$res" || : > "$res"
        [[ -s "$r/seq.summary" ]]  && cp "$r/seq.summary"  "$OUT/${id}.summary.tsv"
    else
        echo "$id integron_finder_failed" >> "$LOG/if_failures.txt"
        tail -5 "$work/if.log" >> "$LOG/if_failures_detail.txt" 2>/dev/null
    fi
    rm -rf "$work"
}
export -f run_one
export OUT TMP LOG FASTA MODE

total=$(($(wc -l < "$MANIFEST") - 1))
done_before=$(ls "$OUT"/*.integrons.tsv 2>/dev/null | wc -l)
echo "[$(date '+%H:%M:%S')] integron_finder ${MODE:-default mode}: $total genomes, $done_before done, $JOBS parallel"

tail -n +2 "$MANIFEST" \
  | awk -F'\t' '{print $1, $2}' \
  | xargs -P "$JOBS" -n 2 bash -c 'run_one "$0" "$1"'

done_after=$(ls "$OUT"/*.integrons.tsv 2>/dev/null | wc -l)
fail=$( [[ -f "$LOG/if_failures.txt" ]] && wc -l < "$LOG/if_failures.txt" || echo 0 )
echo "[$(date '+%H:%M:%S')] complete: $done_after/$total results, $fail failures logged"
echo "mode=${MODE:-default}" > "$OUT/.mode"
