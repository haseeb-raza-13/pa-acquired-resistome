#!/usr/bin/env bash
# Run the whole pipeline, or a subset of stages, with resume support.
#
#   bash run_all.sh                # every stage, skipping those already finished
#   bash run_all.sh 02 03 04       # only these stages
#   bash run_all.sh --test 200     # dry run of the full chain on 200 genomes
#   bash run_all.sh --force 04     # re-run a stage that is already marked done
#
# Each stage writes its own log under $WORK/logs and drops a .done_NN marker, so an
# interrupted run picks up where it stopped rather than repeating hours of compute.

HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/config.sh"
need_dirs

FORCE=0
TEST_N=0
STAGES=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        --force) FORCE=1; shift ;;
        --test)  TEST_N="$2"; shift 2 ;;
        *)       STAGES+=("$1"); shift ;;
    esac
done
[[ ${#STAGES[@]} -eq 0 ]] && STAGES=(00 01 02 03 04 05 06 07 08 09 10)

# ---------------------------------------------------------------- test mode
# Runs the identical chain on a random subset, so the scripts, envs and databases are
# all exercised in minutes before committing the machine to an overnight run.
if [[ "$TEST_N" -gt 0 ]]; then
    export PA_WORK="${PA_WORK:-$HOME/pa_work_test}"
    log "TEST MODE: $TEST_N genomes in $PA_WORK"
    source "$HERE/config.sh"
    need_dirs
    bash "$HERE/00_setup.sh"
    PA_SUBSET_N="$TEST_N" bash "$HERE/01_stage_fasta.sh"
    log "subset: $(wc -l < "$WORK/genome_list.txt") genomes"
    for s in 02 03 04 05 06; do bash "$HERE/${s}"_*.sh; done
    python3 "$HERE/07_qc_filter.py" "$RESULTS"
    bash "$HERE/08_dereplicate.sh"
    bash "$HERE/09_reference_mapping.sh"
    python3 "$HERE/10_master_table.py" "$METADATA_CSV" "$RESULTS" "$RESULTS/master_metadata.csv"
    log "TEST COMPLETE - inspect $RESULTS"
    exit 0
fi

# ---------------------------------------------------------------- full run
started=$(date +%s)
for s in "${STAGES[@]}"; do
    if [[ $FORCE -eq 0 ]] && stage_is_done "$s"; then
        log "stage $s already done (use --force to repeat)"
        continue
    fi
    [[ $FORCE -eq 1 ]] && rm -f "$WORK/.done_$s"
    t0=$(date +%s)
    case "$s" in
        07) python3 "$HERE/07_qc_filter.py" "$RESULTS" | tee "$LOGS/07_qc_filter.log"
            stage_done 07 ;;
        10) python3 "$HERE/10_master_table.py" "$METADATA_CSV" "$RESULTS" \
                "$RESULTS/master_metadata.csv" | tee "$LOGS/10_master_table.log"
            stage_done 10 ;;
        *)  script=$(ls "$HERE/${s}"_*.sh 2>/dev/null | head -1)
            [[ -x "$script" || -f "$script" ]] || { log "no script for stage $s"; exit 1; }
            bash "$script" 2>&1 | tee "$LOGS/run_${s}.log" ;;
    esac
    log "stage $s took $(( ($(date +%s) - t0) / 60 )) min"
done

# ---------------------------------------------------------------- publish results
# Copy the small tables back to the Windows project; the bulk data stays on ext4.
if [[ -d "$RESULTS" ]]; then
    dest="$WIN_PROJECT/results"
    mkdir -p "$dest"
    cp -f "$RESULTS"/*.tsv "$RESULTS"/*.csv "$dest"/ 2>/dev/null || true
    log "results copied to $dest"
fi

log "TOTAL: $(( ($(date +%s) - started) / 60 )) min"
