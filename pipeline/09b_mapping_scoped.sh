#!/usr/bin/env bash
# Stage 09b - reference mapping against PAO1, scoped to the major sequence types,
#             plus a within-clone core-SNP tree for each of them.
#
# Why scoped: snippy takes ~30-60 s per genome, so all 6,955 representatives would cost
# 60+ hours. It would also answer the wrong question - mapping every lineage to PAO1
# tells you little, while SNP structure *within* a high-risk clone is where outbreak
# signal actually lives. So the top TOP_ST_N sequence types are mapped, capped at
# MAX_PER_ST genomes each.
#
# One snippy run per genome serves both products: the per-genome variant counts
# (mapping_summary.tsv, feeding master_metadata's variants_vs_PAO1) and the per-ST core
# alignments that FastTree turns into within-clone trees. Nothing is mapped twice.
#
# Usage: 09b_mapping_scoped.sh [top_st_n] [max_per_st]

source "$(dirname "$0")/config.sh"
need_dirs

TOP_ST_N="${1:-${TOP_ST_N:-6}}"
MAX_PER_ST="${2:-${MAX_PER_ST:-150}}"
SDIR="$WORK/snippy"
LISTS="$WORK/st_lists"
mkdir -p "$SDIR" "$LISTS"

[[ -s "$MAP_REF" ]] || { log "missing reference $MAP_REF - run stage 00"; exit 1; }
log "=== Stage 09b: PAO1 mapping for top $TOP_ST_N STs (max $MAX_PER_ST each)"

# ---------------------------------------------------------------- pick the genomes
python3 - "$RESULTS/mlst.tsv" "$RESULTS/dereplication.tsv" "$TOP_ST_N" "$MAX_PER_ST" \
         "$FASTA" "$LISTS" <<'PY'
import collections, csv, os, random, sys
mlst_p, derep_p, top_n, max_per, fasta_dir, lists_dir = sys.argv[1:7]
top_n, max_per = int(top_n), int(max_per)

reps = {r['isolate_id'] for r in csv.DictReader(open(derep_p), delimiter='\t')
        if r['is_representative'] == 'yes'}
by_st = collections.defaultdict(list)
for r in csv.DictReader(open(mlst_p), delimiter='\t'):
    if r['isolate_id'] in reps and r['mlst_st'] not in ('', 'unknown'):
        by_st[r['mlst_st']].append(r['isolate_id'])

picked = sorted(by_st.items(), key=lambda kv: -len(kv[1]))[:top_n]
total = 0
for st, members in picked:
    if len(members) < 5:
        continue
    if len(members) > max_per:
        # fixed seed so the same genomes are chosen on any re-run
        members = random.Random(42).sample(members, max_per)
    total += len(members)
    with open(os.path.join(lists_dir, f'ST{st}.txt'), 'w') as fh:
        for m in sorted(members):
            fh.write(os.path.join(fasta_dir, m + '.fna') + '\n')
    print(f'ST{st}: {len(members)} genomes')
print(f'total to map: {total}')
PY

cat "$LISTS"/ST*.txt | sort -u > "$WORK/mapping_targets.txt"
n=$(wc -l < "$WORK/mapping_targets.txt")
log "$n genomes to map against PAO1"

# ---------------------------------------------------------------- map
activate "$ENV_SNIPPY"
map_one() {
    local fna="$1"
    local iso; iso="$(basename "$fna" .fna)"
    [[ -s "$SDIR/$iso/snps.tab" ]] && return 0
    rm -rf "$SDIR/$iso"
    snippy --outdir "$SDIR/$iso" --ref "$MAP_REF" --ctgs "$fna" --cpus 1 --force --quiet \
        >>"$LOGS/09b_snippy.log" 2>&1 || echo "SNIPPY_FAIL $iso" >> "$LOGS/09b_failures.txt"
}
export -f map_one
export SDIR MAP_REF LOGS

already=$(find "$SDIR" -name snps.tab 2>/dev/null | wc -l)
log "$already already mapped; running $PARALLEL at a time"
xargs -a "$WORK/mapping_targets.txt" -P "$PARALLEL" -I{} bash -c 'map_one "$@"' _ {}

done_n=$(find "$SDIR" -name snps.tab 2>/dev/null | wc -l)
log "mapped $done_n / $n"

# ---------------------------------------------------------------- per-genome summary
python3 - "$SDIR" "$RESULTS/mapping_summary.tsv" <<'PY'
import glob, os, sys
sdir, out = sys.argv[1], sys.argv[2]
rows = []
for d in sorted(glob.glob(os.path.join(sdir, '*'))):
    tab = os.path.join(d, 'snps.tab')
    if not os.path.exists(tab):
        continue
    iso = os.path.basename(d)
    stats = {}
    txt = os.path.join(d, 'snps.txt')
    if os.path.exists(txt):
        for line in open(txt):
            if '\t' in line:
                k, v = line.rstrip('\n').split('\t', 1)
                stats[k] = v
    n_var = max(sum(1 for _ in open(tab)) - 1, 0)
    rows.append((iso, n_var, stats.get('VariantTotal', ''), stats.get('Reference', ''),
                 stats.get('ReferenceSize', '')))
with open(out, 'w') as fh:
    fh.write('isolate_id\tvariants_vs_PAO1\tvariant_total\treference\treference_size\n')
    for r in rows:
        fh.write('\t'.join(str(x) for x in r) + '\n')
if rows:
    c = sorted(r[1] for r in rows)
    print(f'{len(rows)} genomes mapped; variants vs PAO1: median {c[len(c)//2]}, '
          f'min {c[0]}, max {c[-1]}')
print(f'-> {out}')
PY

# ---------------------------------------------------------------- per-ST core trees
for lst in "$LISTS"/ST*.txt; do
    [[ -e "$lst" ]] || continue
    stname="$(basename "$lst" .txt)"
    [[ -s "$RESULTS/${stname}_core.newick" ]] && continue
    core="$WORK/core_$stname"
    mkdir -p "$core"

    dirs=()
    while read -r fna; do
        iso="$(basename "$fna" .fna)"
        [[ -s "$SDIR/$iso/snps.tab" ]] && dirs+=("$SDIR/$iso")
    done < "$lst"
    [[ ${#dirs[@]} -ge 4 ]] || { log "$stname: only ${#dirs[@]} mapped genomes, skipping tree"; continue; }

    log "$stname: core alignment over ${#dirs[@]} genomes"
    ( cd "$core" && snippy-core --ref "$MAP_REF" --prefix core "${dirs[@]}" \
        >>"$LOGS/09b_snippy_core.log" 2>&1 ) || { log "  snippy-core failed for $stname"; continue; }

    if [[ -s "$core/core.aln" ]]; then
        conda run -n "$ENV_TREE" fasttree -gtr -nt "$core/core.aln" \
            > "$RESULTS/${stname}_core.newick" 2>>"$LOGS/09b_fasttree.log" \
            && log "  -> $RESULTS/${stname}_core.newick" \
            || log "  fasttree failed for $stname"
        cp -f "$core/core.aln" "$RESULTS/${stname}_core.aln" 2>/dev/null || true
    fi
done

# The summary file exists even when every genome failed - it would just hold a header.
# Require actual mapped genomes before declaring the stage done.
mapped_rows=$(( $(wc -l < "$RESULTS/mapping_summary.tsv" 2>/dev/null || echo 1) - 1 ))
if [[ "$mapped_rows" -gt 0 ]]; then
    log "Stage 09b complete: $mapped_rows genomes mapped -> $RESULTS/mapping_summary.tsv"
    stage_done 09b
else
    log "Stage 09b mapped 0 genomes - see $LOGS/09b_snippy.log"
    exit 1
fi
