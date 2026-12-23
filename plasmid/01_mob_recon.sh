#!/usr/bin/env bash
# P01 - MOB-suite mob_recon over the 5,473-genome analysis set.
#
# Purpose. The manuscript currently says that class 1 integron markers accompany 82.9% of
# acquired-positive genomes and that the remaining 17% carry "at least one further vehicle",
# without being able to say what that vehicle is. mob_recon reconstructs plasmids from a
# draft assembly and assigns each contig to the chromosome or to a plasmid cluster, with a
# replicon family, a relaxase type and a predicted mobility. Because every AMRFinderPlus hit
# already carries its contig accession, and those accessions match the assembly headers
# exactly, the output joins directly onto the existing determinant table. That is what turns
# "another vehicle" into an assignment.
#
# What this does NOT establish. mob_recon operates on a draft assembly. A contig assigned to
# a plasmid cluster is a prediction, not an observation of a closed replicon, and
# fragmentation means an unassigned contig may still be plasmid-borne. Treat plasmid
# assignment as a lower bound in the same way contig co-location already is.
#
# Resumable: a genome whose contig report already exists is skipped, so the script can be
# interrupted and restarted freely.
#
#   bash plasmid/01_mob_recon.sh [n_parallel]

set -uo pipefail

PROJECT="${PA_PROJECT:-$(pwd)}"
WORK="${PA_WORK:-$HOME/pa_work}/plasmid"          # ext4: small files are slow on /mnt/c
MANIFEST="$PROJECT/plasmid/analysis_set_fasta.tsv"
FASTA="$PROJECT/fasta"
OUT="$WORK/mob"
TMP="$WORK/tmp"
LOG="$WORK/logs"
JOBS="${1:-16}"                                          # 18 cores present; leave 2 free

mkdir -p "$OUT" "$TMP" "$LOG"

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate pa_plasmid || { echo "pa_plasmid env missing"; exit 1; }

# --- database -------------------------------------------------------------
# mob_init downloads the clustering and replicon databases once (~2 GB). Without it every
# genome fails identically, so check before launching 5,473 jobs.
if [[ ! -s "$(python -c 'import mob_suite, os; print(os.path.join(os.path.dirname(mob_suite.__file__), "databases", "ncbi_plasmid_full_seqs.fas.msh"))' 2>/dev/null)" ]]; then
    echo "[$(date '+%H:%M:%S')] initialising MOB-suite databases (one time, ~2 GB)"
    mob_init 2>&1 | tail -3
fi

run_one() {
    local id="$1" gz="$2"
    local rep="$OUT/${id}.contig_report.tsv"
    [[ -s "$rep" ]] && return 0                          # already done

    local work="$TMP/$id"
    rm -rf "$work"; mkdir -p "$work"
    zcat "$FASTA/$gz" > "$work/in.fna" 2>/dev/null || { echo "$id decompress_failed" >> "$LOG/failures.txt"; rm -rf "$work"; return 1; }

    # mob_recon 3.1.x runs mob_typer itself and writes mobtyper_results.txt; the separate
    # --run_typer flag was removed in this version
    if mob_recon --infile "$work/in.fna" --outdir "$work/out" --num_threads 1 \
                 --force > "$work/mob.log" 2>&1; then
        # keep only the two tables that carry the assignment; the reconstructed sequence
        # files are large and are not needed for the join
        [[ -s "$work/out/contig_report.txt" ]] && cp "$work/out/contig_report.txt" "$rep"
        [[ -s "$work/out/mobtyper_results.txt" ]] && cp "$work/out/mobtyper_results.txt" "$OUT/${id}.mobtyper.tsv"
    else
        echo "$id mob_recon_failed" >> "$LOG/failures.txt"
        tail -5 "$work/mob.log" >> "$LOG/failures_detail.txt" 2>/dev/null
    fi
    rm -rf "$work"
}
export -f run_one
export OUT TMP LOG FASTA

total=$(($(wc -l < "$MANIFEST") - 1))
done_before=$(ls "$OUT"/*.contig_report.tsv 2>/dev/null | wc -l)
echo "[$(date '+%H:%M:%S')] mob_recon: $total genomes, $done_before already done, $JOBS parallel"

tail -n +2 "$MANIFEST" \
  | awk -F'\t' '{print $1, $2}' \
  | xargs -P "$JOBS" -n 2 bash -c 'run_one "$0" "$1"'

done_after=$(ls "$OUT"/*.contig_report.tsv 2>/dev/null | wc -l)
fail=$( [[ -f "$LOG/failures.txt" ]] && wc -l < "$LOG/failures.txt" || echo 0 )
echo "[$(date '+%H:%M:%S')] complete: $done_after/$total reports, $fail failures logged"
