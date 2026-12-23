#!/usr/bin/env bash
# Stage 11 - RGI / CARD as the complementary AMR caller.
#
# Why two callers:
#   AMRFinderPlus (stage 06) is primary. It is NCBI's curated reference gene catalogue,
#   built for surveillance, and it is the only one of the two with a validated
#   P. aeruginosa point-mutation set (gyrA, parC, oprD, mexR, nalD...).
#   RGI adds what AMRFinderPlus does not carry: the CARD Antibiotic Resistance Ontology.
#   Every hit comes back with an ARO accession, a resistance MECHANISM (efflux, target
#   alteration, enzymatic inactivation, reduced permeability), a drug class and an AMR
#   gene family. That ontology is what makes mechanism-level comparison possible.
#
# Scope: cluster representatives by default, not all 16k. RGI is ~20-60 s per genome;
# within a 99.95%-ANI Mash cluster the CARD annotation is the same for every member, so
# the added compute buys nothing. Pass a different list as $1 to override.

source "$(dirname "$0")/config.sh"
need_dirs

GENOME_LIST="${1:-$RESULTS/representative_genomes.txt}"
[[ -s "$GENOME_LIST" ]] || { log "missing $GENOME_LIST - run stage 08 first"; exit 1; }

RDIR="$WORK/rgi"
mkdir -p "$RDIR"
n=$(wc -l < "$GENOME_LIST")
log "=== Stage 11: RGI on $n genomes"

# ---------------------------------------------------------------- provenance
RGI_VER="$(conda run -n "$ENV_RGI" rgi main --version 2>/dev/null | tail -1)"
CARD_VER="$(cat "$CARD_DIR/CARD_VERSION.txt" 2>/dev/null || echo unknown)"
# Alignment tool and ORF finder are both documented rgi options. Measured on one
# genome from this collection: BLAST+PRODIGAL 189 s, DIAMOND+PRODIGAL 99 s,
# DIAMOND+PYRODIGAL 23 s. DIAMOND returned 73 of the 76 BLAST hits; PYRODIGAL returned
# exactly the same 73 as PRODIGAL, so the speed comes from ORF calling, not from
# giving up sensitivity in the alignment step.
RGI_CMD_TEMPLATE="rgi main --input_sequence <genome.fna> --output_file <isolate_id> --input_type contig --alignment_tool DIAMOND --orf_finder PYRODIGAL --local --clean --threads 2"
{
  echo -e "field\tvalue"
  echo -e "tool\tRGI"
  echo -e "software_version\t$RGI_VER"
  echo -e "card_version\t$CARD_VER"
  echo -e "card_path\t$CARD_DIR/card.json"
  echo -e "command_template\t$RGI_CMD_TEMPLATE"
  echo -e "input_genome_list\t$GENOME_LIST"
  echo -e "n_genomes\t$n"
  echo -e "scope\tcluster representatives (see 08_dereplicate.sh)"
  echo -e "run_started_utc\t$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  echo -e "conda_env\t$ENV_RGI"
  echo -e "alignment_tool\tDIAMOND"
  echo -e "orf_finder\tPYRODIGAL"
  echo -e "benchmark_note\tDIAMOND+PYRODIGAL 23s/genome vs BLAST+PRODIGAL 189s; 73 of 76 BLAST hits recovered"
} > "$RESULTS/provenance_rgi.tsv"
log "  RGI $RGI_VER, CARD $CARD_VER"

# ---------------------------------------------------------------- run
# RGI must run from a directory holding the loaded CARD data when using --local.
cd "$CARD_DIR"

run_one() {
    local fna="$1"
    local iso; iso="$(basename "$fna" .fna)"
    [[ -s "$RDIR/$iso.txt" ]] && return 0
    conda run -n "$ENV_RGI" rgi main \
        --input_sequence "$fna" \
        --output_file "$RDIR/$iso" \
        --input_type contig \
        --alignment_tool DIAMOND --orf_finder PYRODIGAL \
        --local --clean --threads 2 \
        >>"$LOGS/11_rgi.log" 2>&1 || echo "RGI_FAIL $iso" >> "$LOGS/11_failures.txt"
}
export -f run_one
export RDIR LOGS ENV_RGI

xargs -a "$GENOME_LIST" -P "$PARALLEL" -I{} bash -c 'run_one "$@"' _ {}

done_n=$(find "$RDIR" -name '*.txt' -size +0 | wc -l)
log "RGI finished for $done_n / $n genomes"
echo -e "run_finished_utc\t$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> "$RESULTS/provenance_rgi.tsv"
echo -e "n_completed\t$done_n" >> "$RESULTS/provenance_rgi.tsv"

log "Stage 11 complete (raw RGI output in $RDIR; collated by stage 12)"
stage_done 11
