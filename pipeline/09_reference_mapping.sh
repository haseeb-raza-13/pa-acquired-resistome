#!/usr/bin/env bash
# Stage 09 - map cluster representatives to PAO1 and build a core-SNP alignment.
#
# Snippy in --ctgs mode aligns assembled contigs to the PAO1 reference and calls
# variants; snippy-core then reduces the set to the positions present in every genome.
# That core alignment is the input to a phylogeny, and the per-genome coverage figure
# doubles as a last sanity check - a genome that aligns poorly to PAO1 despite passing
# ANI is worth looking at by hand.
#
# Runs on representatives only. Mapping all 16k adds hours and, within a Mash cluster
# at 99.95% ANI, near-zero phylogenetic signal.

source "$(dirname "$0")/config.sh"
need_dirs
activate "$ENV_SNIPPY"

REP_LIST="${1:-$RESULTS/representative_genomes.txt}"
[[ -s "$REP_LIST" ]] || { log "missing $REP_LIST - run stage 08 first"; exit 1; }
[[ -s "$MAP_REF" ]] || { log "missing reference $MAP_REF - run stage 00"; exit 1; }

SDIR="$WORK/snippy"
mkdir -p "$SDIR"
n=$(wc -l < "$REP_LIST")
log "=== Stage 09: snippy --ctgs vs PAO1 for $n representatives"

map_one() {
    local fna="$1"
    local iso; iso="$(basename "$fna" .fna)"
    local out="$SDIR/$iso"
    [[ -s "$out/snps.tab" ]] && return 0
    rm -rf "$out"
    snippy --outdir "$out" --ref "$MAP_REF" --ctgs "$fna" --cpus 2 --force --quiet \
        >>"$LOGS/09_snippy.log" 2>&1 || echo "SNIPPY_FAIL $iso" >> "$LOGS/09_failures.txt"
}
export -f map_one
export SDIR MAP_REF LOGS

xargs -a "$REP_LIST" -P "$(( PARALLEL / 2 > 0 ? PARALLEL / 2 : 1 ))" -I{} \
    bash -c 'map_one "$@"' _ {}

done_n=$(find "$SDIR" -name snps.tab | wc -l)
log "mapped $done_n / $n"

# ---------------------------------------------------------------- per-genome summary
python3 - "$SDIR" "$RESULTS/mapping_summary.tsv" <<'PY'
import glob, os, re, sys
sdir, out = sys.argv[1], sys.argv[2]
rows = []
for d in sorted(glob.glob(os.path.join(sdir, '*'))):
    iso = os.path.basename(d)
    txt = os.path.join(d, 'snps.txt')
    tab = os.path.join(d, 'snps.tab')
    if not os.path.exists(tab):
        continue
    stats = {}
    if os.path.exists(txt):
        for line in open(txt):
            if '\t' in line:
                k, v = line.rstrip('\n').split('\t', 1)
                stats[k] = v
    n_var = sum(1 for _ in open(tab)) - 1
    rows.append((iso, n_var, stats.get('VariantTotal', ''), stats.get('Reference', ''),
                 stats.get('ReferenceSize', '')))
with open(out, 'w') as fh:
    fh.write('isolate_id\tvariants_vs_PAO1\tvariant_total\treference\treference_size\n')
    for r in rows:
        fh.write('\t'.join(str(x) for x in r) + '\n')
counts = sorted(r[1] for r in rows)
if counts:
    print(f'{len(rows)} genomes mapped; variants vs PAO1: '
          f'median {counts[len(counts)//2]}, min {counts[0]}, max {counts[-1]}')
print(f'-> {out}')
PY

# ---------------------------------------------------------------- core alignment
if [[ "$done_n" -gt 1 && ! -s "$WORK/core/core.full.aln" ]]; then
    log "building core SNP alignment (snippy-core)"
    mkdir -p "$WORK/core"
    ( cd "$WORK/core" && snippy-core --ref "$MAP_REF" --prefix core \
        $(find "$SDIR" -maxdepth 1 -mindepth 1 -type d) >>"$LOGS/09_snippy_core.log" 2>&1 ) \
        || log "snippy-core failed - see $LOGS/09_snippy_core.log"
    [[ -s "$WORK/core/core.aln" ]] && log "core alignment: $WORK/core/core.aln"
fi

log "Stage 09 complete -> $RESULTS/mapping_summary.tsv"
stage_done 09
