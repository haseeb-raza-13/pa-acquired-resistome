#!/usr/bin/env bash
# Stage 06 - resistance genotype with AMRFinderPlus, the primary AMR caller.
#
# The dataset already carries NCBI's own AMRFinderPlus calls, but those accumulated over
# months against different database versions. Re-running every genome against ONE
# database version is what makes the resistance columns comparable across the collection.
#
# --organism Pseudomonas_aeruginosa enables the species point-mutation screen
# (gyrA/parC quinolone resistance, oprD loss, mexR/nalD efflux regulators) - without it
# only acquired genes are reported, which for this species misses much of the resistance.
# --plus adds stress-response and virulence determinants.
#
# Usage:  06_amrfinder.sh [genome_list]     (default: every staged genome)

source "$(dirname "$0")/config.sh"
need_dirs
activate "$ENV_TYPING"

GENOME_LIST="${1:-$WORK/genome_list.txt}"
[[ -s "$GENOME_LIST" ]] || { log "missing genome list $GENOME_LIST"; exit 1; }

ADIR="$WORK/amrfinder"
mkdir -p "$ADIR"
n_total=$(wc -l < "$GENOME_LIST")
log "=== Stage 06: AMRFinderPlus on $n_total genomes"

# ---------------------------------------------------------------- provenance
# Captured before any genome is processed: exact software version, exact database
# version and the exact command template, so every AMR number below is reproducible.
# '|| true' everywhere - a non-matching grep must not abort the run under pipefail.
AMR_SW_VER="$(amrfinder --version 2>&1 | tr -d '\r' | tail -1 || true)"
AMR_DB_RAW="$(amrfinder --database_version 2>&1 | tr -d '\r' || true)"
AMR_DB_VER="$(printf '%s\n' "$AMR_DB_RAW" | grep -i 'database version' | sed 's/.*: *//' || true)"
[[ -n "$AMR_DB_VER" ]] || AMR_DB_VER="$(printf '%s\n' "$AMR_DB_RAW" | tail -1 || true)"
AMR_CMD_TEMPLATE="amrfinder --nucleotide <genome.fna> --organism Pseudomonas_aeruginosa --plus --name <isolate_id> --threads 1 --output <isolate_id>.tsv"

{
  printf 'field\tvalue\n'
  printf 'tool\tAMRFinderPlus\n'
  printf 'software_version\t%s\n' "$AMR_SW_VER"
  printf 'database_version\t%s\n' "$AMR_DB_VER"
  printf 'organism_option\tPseudomonas_aeruginosa\n'
  printf 'extra_options\t--plus\n'
  printf 'command_template\t%s\n' "$AMR_CMD_TEMPLATE"
  printf 'input_genome_list\t%s\n' "$GENOME_LIST"
  printf 'n_genomes\t%s\n' "$n_total"
  printf 'conda_env\t%s\n' "$ENV_TYPING"
  printf 'run_started_utc\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
} > "$RESULTS/provenance_amrfinder.tsv"
log "  software: ${AMR_SW_VER:-unknown}"
log "  database: ${AMR_DB_VER:-unknown}"

# ---------------------------------------------------------------- run
run_one() {
    local fna="$1"
    local iso; iso="$(basename "$fna" .fna)"
    local out="$ADIR/$iso.tsv"
    [[ -s "$out" ]] && return 0
    if amrfinder --nucleotide "$fna" --organism Pseudomonas_aeruginosa --plus \
                 --name "$iso" --threads 1 --output "$out.part" \
                 >>"$LOGS/06_amrfinder.log" 2>&1; then
        mv "$out.part" "$out"
    else
        rm -f "$out.part"
        echo "AMRFINDER_FAIL $iso" >> "$LOGS/06_failures.txt"
    fi
}
export -f run_one
export ADIR LOGS

already=$(find "$ADIR" -name '*.tsv' -size +0 2>/dev/null | wc -l)
log "$already genomes already done; running with $PARALLEL parallel jobs"

xargs -a "$GENOME_LIST" -P "$PARALLEL" -I{} bash -c 'run_one "$@"' _ {}

done_n=$(find "$ADIR" -name '*.tsv' -size +0 2>/dev/null | wc -l)
log "AMRFinderPlus results: $done_n files"
{
  printf 'run_finished_utc\t%s\n' "$(date -u +%Y-%m-%dT%H:%M:%SZ)"
  printf 'n_completed\t%s\n' "$done_n"
} >> "$RESULTS/provenance_amrfinder.tsv"

# ---------------------------------------------------------------- collate
python3 - "$ADIR" "$RESULTS/amr_hits_long.tsv" "$RESULTS/amr_by_isolate.tsv" <<'PY'
import collections, csv, glob, os, sys
adir, long_out, wide_out = sys.argv[1], sys.argv[2], sys.argv[3]

CARB = ('blaVIM', 'blaIMP', 'blaNDM', 'blaKPC', 'blaGES', 'blaSPM', 'blaAIM', 'blaFIM')
ESBL = ('blaCTX-M', 'blaPER', 'blaVEB', 'blaSHV', 'blaTEM', 'blaGES')

def sym_of(r):
    return r.get('Element symbol') or r.get('Gene symbol') or ''

# AMRFinderPlus renamed these columns across versions: 4.x writes 'Type'/'Subtype',
# earlier releases wrote 'Element type'/'Element subtype'. Accept either.
def etype_of(r):
    return r.get('Type') or r.get('Element type') or ''

def esub_of(r):
    return r.get('Subtype') or r.get('Element subtype') or ''

per_iso = collections.defaultdict(list)
files = sorted(glob.glob(os.path.join(adir, '*.tsv')))
with open(long_out, 'w', newline='', encoding='utf-8') as lf:
    lw = None
    for f in files:
        iso = os.path.basename(f)[:-4]
        with open(f, encoding='utf-8') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                r['isolate_id'] = iso
                if lw is None:
                    lw = csv.DictWriter(lf, fieldnames=list(r), delimiter='\t',
                                        extrasaction='ignore')
                    lw.writeheader()
                lw.writerow(r)
                per_iso[iso].append(r)

with open(wide_out, 'w', newline='', encoding='utf-8') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['isolate_id', 'n_amr_genes', 'n_point_mutations', 'amr_genes',
                'point_mutations', 'carbapenemases', 'esbl_genes',
                'n_stress_genes', 'n_virulence_genes'])
    for iso in sorted(per_iso):
        rows = per_iso[iso]
        amr = [r for r in rows if etype_of(r) == 'AMR']
        genes = sorted({sym_of(r) for r in amr if esub_of(r) == 'AMR'})
        point = sorted({sym_of(r) for r in amr if esub_of(r) == 'POINT'})
        w.writerow([
            iso, len(genes), len(point), '; '.join(genes), '; '.join(point),
            '; '.join(g for g in genes if g.startswith(CARB)),
            '; '.join(g for g in genes if g.startswith(ESBL)),
            sum(1 for r in rows if etype_of(r) == 'STRESS'),
            sum(1 for r in rows if etype_of(r) == 'VIRULENCE'),
        ])
print(f'{len(files)} result files, {len(per_iso)} genomes collated -> {wide_out}')
carb_n = sum(1 for iso, rows in per_iso.items()
             if any(sym_of(r).startswith(CARB) for r in rows))
if per_iso:
    print(f'carbapenemase-positive: {carb_n} ({100 * carb_n / len(per_iso):.1f}%)')
PY

log "Stage 06 complete -> $RESULTS/amr_by_isolate.tsv"
stage_done 06
