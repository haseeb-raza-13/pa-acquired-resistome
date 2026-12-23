#!/usr/bin/env bash
# Stage 04 - completeness and contamination with CheckM2.
#
# CheckM2 predicts both from gene content with a DIAMOND search against UniRef100/KO,
# so it needs no lineage marker set and handles draft assemblies well. Run in chunks:
# one 16k-genome invocation would hold every prediction in memory and lose all progress
# if it died near the end.

source "$(dirname "$0")/config.sh"
need_dirs
activate "$ENV_CHECKM2"

# 200 rather than 1000: an unfinished chunk saves nothing, so smaller chunks mean an
# interrupted run keeps most of its progress. Costs one DIAMOND database load per chunk.
CHUNK="${CHECKM2_CHUNK:-200}"
CDIR="$WORK/checkm2"
mkdir -p "$CDIR" "$TMP/checkm2_chunks"
log "=== Stage 04: CheckM2 (DB: $CHECKM2DB)"

# CheckM2 is the slowest stage by far (DIAMOND against UniRef100). If a priority list
# is given, those genomes are scored first so the dereplicated AMR-ready subset has
# completeness values long before the full 16k finishes.
PRIORITY="${1:-}"
ORDER="$TMP/checkm2_order.txt"
if [[ -n "$PRIORITY" && -s "$PRIORITY" ]]; then
    log "priority first: $(wc -l < "$PRIORITY") genomes"
    cat "$PRIORITY" > "$ORDER"
    comm -23 <(sort "$WORK/genome_list.txt") <(sort "$PRIORITY") >> "$ORDER"
else
    cat "$WORK/genome_list.txt" > "$ORDER"
fi
split -l "$CHUNK" -d -a 3 "$ORDER" "$TMP/checkm2_chunks/c_"

for c in "$TMP"/checkm2_chunks/c_*; do
    name="$(basename "$c")"
    out="$CDIR/$name"
    [[ -s "$out/quality_report.tsv" ]] && continue
    log "  $name ($(wc -l < "$c") genomes)"
    # --input takes a file list via xargs-style expansion; --force allows re-run into a fresh dir
    checkm2 predict --threads "$THREADS" --input $(cat "$c") \
                    --output-directory "$out" --force --remove_intermediates \
                    >>"$LOGS/04_checkm2.log" 2>&1 || { log "CheckM2 failed on $name"; exit 1; }
done

# ---------------------------------------------------------------- merge
python3 - "$CDIR" "$RESULTS/checkm2.tsv" <<'PY'
import csv, glob, os, sys
cdir, out = sys.argv[1], sys.argv[2]
rows = []
for f in sorted(glob.glob(os.path.join(cdir, '*', 'quality_report.tsv'))):
    with open(f) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            rows.append({
                'isolate_id': r['Name'],
                'completeness': r['Completeness'],
                'contamination': r['Contamination'],
                'genome_size_checkm2': r.get('Genome_Size', ''),
                'gc_content_checkm2': r.get('GC_Content', ''),
                'coding_density': r.get('Coding_Density', ''),
                'total_coding_sequences': r.get('Total_Coding_Sequences', ''),
                'checkm2_model': r.get('Completeness_Model_Used', ''),
            })
with open(out, 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t')
    w.writeheader()
    w.writerows(rows)
comp = sorted(float(r['completeness']) for r in rows)
cont = sorted(float(r['contamination']) for r in rows)
print(f'{len(rows)} genomes -> {out}')
print(f'  completeness  median {comp[len(comp)//2]:.2f}  min {comp[0]:.2f}')
print(f'  contamination median {cont[len(cont)//2]:.2f}  max {cont[-1]:.2f}')
PY

log "Stage 04 complete -> $RESULTS/checkm2.tsv"
stage_done 04
