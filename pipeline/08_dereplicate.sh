#!/usr/bin/env bash
# Stage 08 - collapse clonal near-duplicates with Mash.
#
# Outbreak investigations deposit dozens of near-identical genomes, so counting raw
# genomes overstates how much independent evidence there is for any AMR pattern.
# This stage sketches every QC-passing genome, computes pairwise distances, and does
# single-linkage clustering at mash distance <= MASH_DIST_MAX (~99.95% ANI).
#
# Nothing is deleted: each genome gets a cluster id and a representative flag. The
# representative is the highest-quality member (completeness, then N50, then fewest
# contigs), so downstream analyses can use one genome per clone by filtering a column.

source "$(dirname "$0")/config.sh"
need_dirs
activate "$ENV_TYPING"

PASS_LIST="$RESULTS/pass_genomes.txt"
[[ -s "$PASS_LIST" ]] || { log "missing $PASS_LIST - run stage 07 first"; exit 1; }
n=$(wc -l < "$PASS_LIST")
log "=== Stage 08: dereplication of $n QC-passing genomes (mash d <= $MASH_DIST_MAX)"

SKETCH="$WORK/pass_sketch"
if [[ ! -s "$SKETCH.msh" ]]; then
    log "sketching (k=$MASH_K, s=$MASH_S)"
    mash sketch -k "$MASH_K" -s "$MASH_S" -p "$THREADS" -o "$SKETCH" -l "$PASS_LIST" \
        >>"$LOGS/08_mash.log" 2>&1
fi

# mash dist with a distance cut: writes only pairs close enough to matter, which keeps
# the output small even though the comparison itself is all-vs-all.
PAIRS="$WORK/mash_pairs.tsv"
if [[ ! -s "$PAIRS" ]]; then
    log "all-vs-all distances (reporting pairs <= $MASH_DIST_MAX)"
    mash dist -p "$THREADS" -d "$MASH_DIST_MAX" "$SKETCH.msh" "$SKETCH.msh" \
        > "$PAIRS" 2>>"$LOGS/08_mash.log"
fi
log "$(wc -l < "$PAIRS") close pairs"

python3 - "$PASS_LIST" "$PAIRS" "$RESULTS/qc_status.tsv" "$RESULTS/dereplication.tsv" <<'PY'
import csv, os, sys
pass_list, pairs, qc_path, out = sys.argv[1:5]

isolates = [os.path.basename(l.strip())[:-4] for l in open(pass_list) if l.strip()]
idx = {iso: i for i, iso in enumerate(isolates)}

# union-find: single-linkage clustering over the close pairs
parent = list(range(len(isolates)))
def find(x):
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x
def union(a, b):
    ra, rb = find(a), find(b)
    if ra != rb:
        parent[max(ra, rb)] = min(ra, rb)

for line in open(pairs):
    p = line.split('\t')
    a = os.path.basename(p[0])[:-4]
    b = os.path.basename(p[1])[:-4]
    if a != b and a in idx and b in idx:
        union(idx[a], idx[b])

clusters = {}
for iso in isolates:
    clusters.setdefault(find(idx[iso]), []).append(iso)

qc = {}
with open(qc_path, encoding='utf-8') as fh:
    for r in csv.DictReader(fh, delimiter='\t'):
        qc[r['isolate_id']] = r

def quality(iso):
    r = qc.get(iso, {})
    def f(k, d=0.0):
        try:
            return float(r.get(k) or d)
        except ValueError:
            return d
    # better = more complete, less contaminated, longer N50, fewer contigs
    return (f('completeness'), -f('contamination'), f('n50'), -f('n_contigs', 1e9))

rows = []
for n, (_, members) in enumerate(sorted(clusters.items(), key=lambda kv: -len(kv[1])), 1):
    cid = f'MC_{n:05d}'
    rep = max(members, key=quality)
    for iso in sorted(members):
        rows.append({'isolate_id': iso, 'mash_cluster': cid,
                     'cluster_size': len(members),
                     'is_representative': 'yes' if iso == rep else 'no',
                     'cluster_representative': rep})

with open(out, 'w', newline='', encoding='utf-8') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t')
    w.writeheader()
    w.writerows(rows)

sizes = sorted((len(m) for m in clusters.values()), reverse=True)
singles = sum(1 for s in sizes if s == 1)
print(f'{len(isolates)} genomes -> {len(clusters)} clusters '
      f'({singles} singletons, largest {sizes[0]})')
print(f'representatives: {len(clusters)}  redundancy removed: {len(isolates) - len(clusters)}')
print(f'-> {out}')
PY

# Representative genome list for the mapping stage
awk -F'\t' 'NR>1 && $4=="yes" {print $1}' "$RESULTS/dereplication.tsv" \
  | sed "s|^|$FASTA/|; s|$|.fna|" > "$RESULTS/representative_genomes.txt"
log "representatives -> $(wc -l < "$RESULTS/representative_genomes.txt") genomes"

log "Stage 08 complete -> $RESULTS/dereplication.tsv"
stage_done 08
