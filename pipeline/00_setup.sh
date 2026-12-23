#!/usr/bin/env bash
# Stage 00 - check tooling, create the missing MLST env, fetch reference genomes.
# Everything else in the pipeline assumes this stage succeeded.

source "$(dirname "$0")/config.sh"
need_dirs

log "=== Stage 00: setup"

# ---------------------------------------------------------------- tool check
check_tool() {  # env, binary
    if conda run -n "$1" which "$2" >/dev/null 2>&1; then
        printf '  OK   %-10s %s\n' "$1" "$2"
    else
        printf '  MISS %-10s %s\n' "$1" "$2"
        return 1
    fi
}

# shellcheck disable=SC1090
source "$CONDA_SH"

missing=0
for pair in "$ENV_QC:quast.py" "$ENV_QC:seqkit" "$ENV_QC:fastANI" "$ENV_QC:minimap2" \
            "$ENV_CHECKM2:checkm2" "$ENV_TYPING:amrfinder" "$ENV_TYPING:mash" \
            "$ENV_SNIPPY:snippy"; do
    check_tool "${pair%%:*}" "${pair##*:}" || missing=1
done

# ---------------------------------------------------------------- mlst env
if conda env list | awk '{print $1}' | grep -qx "$ENV_MLST"; then
    log "mlst env '$ENV_MLST' already present"
else
    log "creating '$ENV_MLST' (mlst + any2fasta + blast) - a few minutes"
    conda create -y -n "$ENV_MLST" -c conda-forge -c bioconda mlst any2fasta blast \
        >"$LOGS/00_mlst_env.log" 2>&1
fi
check_tool "$ENV_MLST" mlst || missing=1

# ---------------------------------------------------------------- databases
if [[ -f "$CHECKM2DB" ]]; then
    log "CheckM2 DB: $CHECKM2DB ($(du -h "$CHECKM2DB" | cut -f1))"
else
    log "MISSING CheckM2 DB at $CHECKM2DB - run: checkm2 database --download"
    missing=1
fi

amr_db="$(conda run -n "$ENV_TYPING" amrfinder --database_version 2>/dev/null | head -2 | tr '\n' ' ' || true)"
log "AMRFinderPlus: ${amr_db:-unknown}"

# ---------------------------------------------------------------- references
# Downloaded from NCBI by accession; each is a complete, closed genome.
fetch_ref() {  # accession, output name
    local acc="$1" name="$2" out="$REFS/$2.fna"
    [[ -s "$out" ]] && { log "ref $name present"; return; }
    log "fetching $name ($acc)"
    local base="https://ftp.ncbi.nlm.nih.gov/genomes/all"
    local p="${acc:0:3}/${acc:4:3}/${acc:7:3}/${acc:10:3}"
    # resolve the versioned directory name, then pull the genomic FASTA
    local dir
    dir="$(curl -s "$base/$p/" | grep -o "${acc}_[^\"/]*" | head -1)"
    curl -s "$base/$p/$dir/${dir}_genomic.fna.gz" | gunzip > "$out"
    [[ -s "$out" ]] || { log "FAILED to fetch $name"; return 1; }
    log "  $name: $(grep -c '^>' "$out") sequences, $(grep -v '^>' "$out" | tr -d '\n' | wc -c) bp"
}

fetch_ref "$REF_PAO1_ACC" PAO1
fetch_ref "$REF_PA14_ACC" PA14
fetch_ref "$REF_PA7_ACC"  PA7
ls "$REFS"/*.fna > "$REFS/ref_list.txt"

if [[ $missing -ne 0 ]]; then
    log "SETUP INCOMPLETE - resolve the MISS lines above before continuing"
    exit 1
fi

log "Stage 00 complete: $(wc -l < "$REFS/ref_list.txt") references, all tools present"
stage_done 00
