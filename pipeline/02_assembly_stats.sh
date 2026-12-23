#!/usr/bin/env bash
# Stage 02 - assembly statistics for every genome: QUAST (authoritative) + seqkit (cross-check).
#
# QUAST is run reference-free in batches; one invocation per genome would spend most of
# its time on Python start-up. Each batch writes a transposed_report.tsv which is then
# concatenated into one table. Batches already finished are skipped on re-run.

source "$(dirname "$0")/config.sh"
need_dirs
activate "$ENV_QC"

QDIR="$WORK/quast"
mkdir -p "$QDIR"
log "=== Stage 02: assembly stats for $(wc -l < "$WORK/genome_list.txt") genomes"

# ---------------------------------------------------------------- QUAST in batches
split -l "$QUAST_BATCH" -d -a 3 "$WORK/genome_list.txt" "$TMP/qbatch_"
batches=("$TMP"/qbatch_*)
log "${#batches[@]} QUAST batches of $QUAST_BATCH"

for b in "${batches[@]}"; do
    name="$(basename "$b")"
    out="$QDIR/$name"
    [[ -s "$out/transposed_report.tsv" ]] && continue
    quast.py --threads "$THREADS" --no-plots --no-html --no-icarus --silent \
             --min-contig 200 -o "$out" $(cat "$b") \
             >>"$LOGS/02_quast.log" 2>&1 || { log "QUAST failed on $name"; exit 1; }
    log "  $name done"
done

# ---------------------------------------------------------------- merge QUAST reports
python3 - "$QDIR" "$RESULTS/assembly_stats_quast.tsv" <<'PY'
import glob, os, sys
qdir, out = sys.argv[1], sys.argv[2]
header, rows = None, []
for f in sorted(glob.glob(os.path.join(qdir, '*', 'transposed_report.tsv'))):
    with open(f) as fh:
        h = fh.readline().rstrip('\n')
        header = header or h
        if h != header:
            sys.exit(f'QUAST column mismatch in {f}')
        rows += [ln.rstrip('\n') for ln in fh if ln.strip()]
with open(out, 'w') as fh:
    fh.write(header + '\n' + '\n'.join(rows) + '\n')
print(f'{len(rows)} assemblies -> {out}')
PY

# ---------------------------------------------------------------- seqkit cross-check
# Independent implementation of the same numbers; disagreement means something is wrong.
if [[ ! -s "$RESULTS/assembly_stats_seqkit.tsv" ]]; then
    log "seqkit stats cross-check"
    seqkit stats -a -T -j "$THREADS" --infile-list "$WORK/genome_list.txt" \
        > "$RESULTS/assembly_stats_seqkit.tsv" 2>>"$LOGS/02_seqkit.log"
fi

log "Stage 02 complete"
log "  $(($(wc -l < "$RESULTS/assembly_stats_quast.tsv") - 1)) rows in assembly_stats_quast.tsv"
log "  $(($(wc -l < "$RESULTS/assembly_stats_seqkit.tsv") - 1)) rows in assembly_stats_seqkit.tsv"
stage_done 02
