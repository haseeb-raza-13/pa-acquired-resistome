#!/usr/bin/env bash
# P05 - chain the remaining mobile element work so it completes unattended.
#
# Measured throughput, not estimated:
#   mob_recon        ~6 min per genome at 17-way parallel, about 160 genomes per hour
#   integron_finder  ~65 s per genome single threaded; --local-max costs nothing extra,
#                    so the sensitive mode is used
#
# The machine exposes 18 logical CPUs and both tools are CPU bound, so the two cannot be
# usefully overlapped: running them together splits the same cores and finishes no sooner.
# They are therefore chained.
#
# Scope. mob_recon runs in priority order: the 1,424 acquired-positive genomes first,
# because a genome with no acquired determinant has nothing to assign a vehicle to, then a
# seeded random sample of 400 acquired-negative genomes as a comparison group. That is
# 1,824 genomes and about 11 hours, against 34 hours for all 5,473. The remaining 3,649 are
# not needed for any claim in the paper and can be run later with the same resumable script.
# IntegronFinder is cheap enough to run on the whole set.
#
#   bash plasmid/05_run_all.sh

set -uo pipefail

PROJECT="${PA_PROJECT:-$(pwd)}"
WORK="${PA_WORK:-$HOME/pa_work}/plasmid"
TARGET=1824                      # acquired-positive (1,424) + comparison sample (400)
JOBS=17

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }

# ---------------------------------------------------- 1. wait out mob_recon priority work
log "waiting for mob_recon to reach $TARGET genomes"
while :; do
    n=$(ls "$WORK/mob"/*.contig_report.tsv 2>/dev/null | wc -l)
    running=$(ps -eo args | grep -c '[m]ob_recon --infile')
    if [[ "$n" -ge "$TARGET" ]]; then
        log "mob_recon reached $n genomes; stopping it here"
        pkill -f '01_mob_recon.s[h]' 2>/dev/null
        sleep 2
        pkill -f 'mob_recon --infil[e]' 2>/dev/null
        sleep 5
        break
    fi
    if [[ "$running" -eq 0 ]]; then
        log "mob_recon is no longer running; proceeding with $n genomes"
        break
    fi
    sleep 120
done
rm -rf "$WORK/tmp"
log "mob_recon output: $(ls "$WORK/mob"/*.contig_report.tsv 2>/dev/null | wc -l) contig reports"

# ---------------------------------------------------------------- 2. IntegronFinder
log "starting integron_finder --local-max on the full analysis set"
bash "$PROJECT/plasmid/02_integron_finder.sh" "$JOBS" --local-max
log "integron_finder output: $(ls "$WORK/integron"/*.integrons.tsv 2>/dev/null | wc -l) results"

# ------------------------------------------------------------------- 3. the join
log "joining vehicle assignments onto the determinant table"
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate pa_plasmid
python "$PROJECT/plasmid/03_assign_vehicles.py" 2>&1 | sed 's/^/    /'
conda deactivate

# ----------------------------------------------------------------- 4. the figures
log "drawing plasmid and integron figures"
conda activate pa_circos
python "$PROJECT/plasmid/04_figures_plasmid.py" 2>&1 | sed 's/^/    /'
conda deactivate

log "stage P complete"
