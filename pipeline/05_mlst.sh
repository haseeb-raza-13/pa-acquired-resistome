#!/usr/bin/env bash
# Stage 05 - seven-gene MLST (PubMLST paeruginosa scheme) for sequence types.
#
# ST is what turns 16k genomes into recognisable epidemiology: the high-risk clones
# ST235, ST111, ST175, ST244, ST357 and ST654 carry most of the acquired carbapenemase
# burden worldwide, and ST is the natural grouping for the phylogeny stage.
#
# mlst is one blastn per genome and single-threaded, so genomes are processed in chunks
# fanned out with xargs. Each chunk writes its own output file and is skipped if already
# present, which makes an interrupted run resume at genome level instead of restarting.

source "$(dirname "$0")/config.sh"
need_dirs
activate "$ENV_MLST"

CHUNK_SIZE="${MLST_CHUNK:-50}"
CDIR="$WORK/mlst_chunks"
mkdir -p "$CDIR"

n_total=$(wc -l < "$WORK/genome_list.txt")
log "=== Stage 05: MLST for $n_total genomes ($PARALLEL parallel, chunks of $CHUNK_SIZE)"

# Chunk the genome list deterministically so chunk N always holds the same genomes.
rm -f "$TMP"/mlst_batch_*
split -l "$CHUNK_SIZE" -d -a 4 "$WORK/genome_list.txt" "$TMP/mlst_batch_"

run_chunk() {
    local batch="$1"
    local name; name="$(basename "$batch")"
    local out="$CDIR/$name.tsv"
    [[ -s "$out" ]] && return 0        # chunk already typed
    # --scheme pins the P. aeruginosa scheme: a contaminated genome cannot be typed
    # against another species' scheme and still look plausible.
    if xargs -a "$batch" mlst --scheme paeruginosa --quiet --nopath \
           > "$out.part" 2>>"$LOGS/05_mlst.log"; then
        mv "$out.part" "$out"
    else
        rm -f "$out.part"
        echo "MLST_FAIL $name" >> "$LOGS/05_failures.txt"
    fi
}
export -f run_chunk
export CDIR LOGS

done_before=$(find "$CDIR" -name '*.tsv' -size +0 2>/dev/null | wc -l)
n_batches=$(find "$TMP" -name 'mlst_batch_*' | wc -l)
log "$done_before / $n_batches chunks already done"

find "$TMP" -name 'mlst_batch_*' | sort \
  | xargs -P "$PARALLEL" -I{} bash -c 'run_chunk "$@"' _ {}

cat "$CDIR"/*.tsv > "$RESULTS/mlst_raw.tsv"
log "typed $(wc -l < "$RESULTS/mlst_raw.tsv") / $n_total genomes"

python3 - "$RESULTS/mlst_raw.tsv" "$RESULTS/mlst.tsv" <<'PY'
import collections, sys
raw, out = sys.argv[1], sys.argv[2]
rows = []
for line in open(raw):
    p = line.rstrip('\n').split('\t')
    if len(p) < 3:
        continue
    iso = p[0].replace('.fna', '')
    st = p[2]
    rows.append((iso, st if st != '-' else 'unknown', ';'.join(p[3:])))
with open(out, 'w') as fh:
    fh.write('isolate_id\tmlst_st\tmlst_alleles\n')
    for r in rows:
        fh.write('\t'.join(r) + '\n')
c = collections.Counter(r[1] for r in rows)
print(f'{len(rows)} genomes typed -> {out}')
print('  top STs:', ', '.join(f'ST{k}:{v}' for k, v in c.most_common(12) if k != 'unknown'))
print(f'  untypeable: {c.get("unknown", 0)}')
PY

log "Stage 05 complete -> $RESULTS/mlst.tsv"
stage_done 05
