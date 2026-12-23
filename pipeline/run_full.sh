#!/usr/bin/env bash
# Full-collection orchestrator.
#
# run_all.sh executes stages strictly in order, which wastes most of the machine:
# QUAST, the Mash/ANI screen and MLST are independent per-genome analyses that can
# share the 18 cores. This script runs them as concurrent waves and keeps the slowest
# stage (CheckM2, ~45 h for 16k) off the critical path entirely.
#
# Wave 1  stage 02 QUAST  +  stage 03 species  +  stage 05 MLST      (concurrent)
# Wave 2  stage 07 QC (provisional - CheckM2 not required yet)
# Wave 3  stage 06 AMRFinderPlus on QC-pass genomes                  (high fan-out)
# Wave 4  stage 08 dereplication
# Wave 5  stage 11 RGI on representatives  +  stage 04 CheckM2 representatives-first
# Wave 6  stage 14 phylogeny
# Wave 7  stages 07 (final) 10 12 13 16 - tables, summaries, concordance
#
# Every stage is individually resumable, so this can be interrupted and re-run.

HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/config.sh"
need_dirs

FROM_WAVE="${1:-1}"
log "=== FULL RUN starting at wave $FROM_WAVE  ($(wc -l < "$WORK/genome_list.txt" 2>/dev/null || echo 0) genomes staged)"

wave() { log ""; log "########## WAVE $1: $2"; }

# ---------------------------------------------------------------- wave 1
if [[ "$FROM_WAVE" -le 1 ]]; then
    wave 1 "QUAST + species ANI + MLST (concurrent)"
    # Core budget across the three concurrent stages (18 available). MLST is the long
    # pole - it is one blastn per genome, single-threaded - so it gets the largest share.
    PA_THREADS=5 bash "$HERE/02_assembly_stats.sh"  > "$LOGS/w1_quast.log"   2>&1 &
    p1=$!
    PA_THREADS=4 bash "$HERE/03_species_ani.sh"     > "$LOGS/w1_species.log" 2>&1 &
    p2=$!
    PA_PARALLEL=10 bash "$HERE/05_mlst.sh"          > "$LOGS/w1_mlst.log"    2>&1 &
    p3=$!
    fail=0
    wait $p1 || { log "QUAST FAILED - see w1_quast.log"; fail=1; }
    wait $p2 || { log "species FAILED - see w1_species.log"; fail=1; }
    wait $p3 || { log "MLST FAILED - see w1_mlst.log"; fail=1; }
    [[ $fail -eq 0 ]] || { log "wave 1 had failures; stopping"; exit 1; }
    log "wave 1 complete"
fi

# ---------------------------------------------------------------- wave 2
if [[ "$FROM_WAVE" -le 2 ]]; then
    wave 2 "provisional QC filter"
    python3 "$HERE/07_qc_filter.py" "$RESULTS" 2>&1 | tee "$LOGS/w2_qc.log"
fi

# ---------------------------------------------------------------- wave 3
if [[ "$FROM_WAVE" -le 3 ]]; then
    wave 3 "dereplication (before AMR calling)"
    # Dereplicating FIRST cuts the AMR workload by the clonal redundancy factor.
    # Within a Mash cluster at 99.95% ANI the gene content is effectively identical,
    # so calling AMR on every member buys almost no information for a lot of compute.
    bash "$HERE/08_dereplicate.sh" 2>&1 | tee "$LOGS/w3_derep.log"
fi

# ---------------------------------------------------------------- wave 4
if [[ "$FROM_WAVE" -le 4 ]]; then
    wave 4 "AMRFinderPlus on cluster representatives"
    # Results already computed for any genome are reused, so the genomes finished
    # before the reordering are not recomputed.
    PA_PARALLEL=16 bash "$HERE/06_amrfinder.sh" "$RESULTS/representative_genomes.txt"         2>&1 | tee "$LOGS/w4_amrfinder.log"
fi

# ---------------------------------------------------------------- wave 5
if [[ "$FROM_WAVE" -le 5 ]]; then
    wave 5 "RGI on representatives + CheckM2 (representatives first)"
    PA_PARALLEL=8 bash "$HERE/11_rgi.sh" > "$LOGS/w5_rgi.log" 2>&1 &
    p1=$!
    # CheckM2 gets the remaining cores. Representatives are scored first so the
    # AMR-ready subset is complete even if the full 16k is still running by morning.
    PA_THREADS=8 bash "$HERE/04_checkm2.sh" "$RESULTS/representative_genomes.txt" \
        > "$LOGS/w5_checkm2.log" 2>&1 &
    p2=$!
    wait $p1 || log "RGI reported failures - see w5_rgi.log"
    log "RGI finished; CheckM2 continues in the background"
    # CheckM2 is deliberately NOT waited on here - later waves do not depend on it.
    echo "$p2" > "$WORK/.checkm2_pid"
fi

# ---------------------------------------------------------------- wave 6
if [[ "$FROM_WAVE" -le 6 ]]; then
    wave 6 "phylogeny"
    bash "$HERE/14_phylogeny.sh" 2>&1 | tee "$LOGS/w6_tree.log" || log "phylogeny failed (non-fatal)"
fi

# ---------------------------------------------------------------- wave 7
if [[ "$FROM_WAVE" -le 7 ]]; then
    wave 7 "AMR tables, summaries, concordance, master table"
    python3 "$HERE/07_qc_filter.py" "$RESULTS"                     2>&1 | tee "$LOGS/w7_qc_final.log"
    python3 "$HERE/12_amr_tables.py" "$RESULTS" "$WORK/rgi" "$METADATA_CSV" \
                                                                    2>&1 | tee "$LOGS/w7_tables.log"
    python3 "$HERE/13_amr_summaries.py" "$RESULTS"                  2>&1 | tee "$LOGS/w7_summaries.log"
    python3 "$HERE/16_ast_concordance.py" "$RESULTS" "$PDG_RAW_TSV" 2>&1 | tee "$LOGS/w7_ast.log"
    python3 "$HERE/10_master_table.py" "$METADATA_CSV" "$RESULTS" \
            "$RESULTS/master_metadata.csv"                          2>&1 | tee "$LOGS/w7_master.log"

    dest="$WIN_PROJECT/results"
    mkdir -p "$dest"
    cp -f "$RESULTS"/*.tsv "$RESULTS"/*.csv "$dest"/ 2>/dev/null || true
    log "results copied to $dest"
fi

log "=== run_full.sh finished (CheckM2 may still be running: check $LOGS/w5_checkm2.log)"
