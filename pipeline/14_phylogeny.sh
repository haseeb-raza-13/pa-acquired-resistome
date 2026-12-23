#!/usr/bin/env bash
# Stage 14 - phylogeny for the AMR-annotated tree figure.
#
# Two trees, because one tool cannot do both jobs at this scale:
#
#   A. Collection tree (mashtree) over all QC-pass representatives. Mash distances ->
#      neighbour-joining. Minutes rather than days, and accurate enough to place
#      lineages relative to each other, which is all the annotated overview needs.
#
#   B. Within-clone trees (snippy + core SNP alignment + FastTree) for the largest
#      high-risk STs. Mash cannot resolve genomes that differ by a handful of SNPs;
#      reference-based core SNPs can. This is where outbreak-level structure lives.
#
# Neither tree is a substitute for the other, and both are written to results/.

source "$(dirname "$0")/config.sh"
need_dirs

REP_LIST="${1:-$RESULTS/representative_genomes.txt}"
[[ -s "$REP_LIST" ]] || { log "missing $REP_LIST - run stage 08 first"; exit 1; }
n=$(wc -l < "$REP_LIST")
log "=== Stage 14: phylogeny for $n representatives"

TDIR="$WORK/tree"
mkdir -p "$TDIR"

# ---------------------------------------------------------------- A. collection tree
if [[ ! -s "$RESULTS/collection_mashtree.newick" ]]; then
    log "A: mashtree over $n representatives"
    conda run -n "$ENV_TREE" mashtree \
        --numcpus "$THREADS" --sketch-size 10000 --kmerlength 21 \
        --file-of-files "$REP_LIST" \
        > "$TDIR/collection.newick" 2>>"$LOGS/14_mashtree.log" \
        || { log "mashtree FAILED - see 14_mashtree.log"; }
    if [[ -s "$TDIR/collection.newick" ]]; then
        # strip directory and extension from tip labels so they join to isolate_id
        sed -E 's#/[^,()]*/##g; s#\.fna##g' "$TDIR/collection.newick" \
            > "$RESULTS/collection_mashtree.newick"
        log "  -> $RESULTS/collection_mashtree.newick"
    fi
fi

# ---------------------------------------------------------------- B. within-clone trees
# Pick the largest STs among representatives; those are where clone-level structure
# and carbapenemase spread are worth resolving.
TOP_ST_N="${TOP_ST_N:-6}"
MAX_PER_ST="${MAX_PER_ST:-150}"

if [[ -s "$RESULTS/mlst.tsv" && -s "$RESULTS/dereplication.tsv" ]]; then
    python3 - "$RESULTS/mlst.tsv" "$RESULTS/dereplication.tsv" "$TOP_ST_N" \
             "$MAX_PER_ST" "$FASTA" "$TDIR" <<'PY'
import collections, csv, os, random, sys
mlst_p, derep_p, top_n, max_per, fasta_dir, tdir = sys.argv[1:7]
top_n, max_per = int(top_n), int(max_per)

reps = {r['isolate_id'] for r in csv.DictReader(open(derep_p), delimiter='\t')
        if r['is_representative'] == 'yes'}
st = {}
for r in csv.DictReader(open(mlst_p), delimiter='\t'):
    if r['isolate_id'] in reps and r['mlst_st'] not in ('', 'unknown'):
        st.setdefault(r['mlst_st'], []).append(r['isolate_id'])

os.makedirs(os.path.join(tdir, 'st_lists'), exist_ok=True)
picked = sorted(st.items(), key=lambda kv: -len(kv[1]))[:top_n]
for s, members in picked:
    if len(members) < 5:
        continue
    if len(members) > max_per:      # cap: a 1000-genome ST would dominate the runtime
        members = random.Random(42).sample(members, max_per)
    with open(os.path.join(tdir, 'st_lists', f'ST{s}.txt'), 'w') as fh:
        for m in sorted(members):
            fh.write(os.path.join(fasta_dir, m + '.fna') + '\n')
    print(f'ST{s}: {len(members)} genomes')
PY

    for lst in "$TDIR"/st_lists/*.txt; do
        [[ -e "$lst" ]] || continue
        stname="$(basename "$lst" .txt)"
        outdir="$TDIR/$stname"
        [[ -s "$RESULTS/${stname}_core.newick" ]] && continue
        log "B: $stname core-SNP tree ($(wc -l < "$lst") genomes)"
        mkdir -p "$outdir"

        # snippy each genome against PAO1 (contig mode - we have assemblies, not reads)
        ( activate "$ENV_SNIPPY"
          while read -r fna; do
              iso="$(basename "$fna" .fna)"
              [[ -s "$outdir/$iso/snps.tab" ]] && continue
              snippy --outdir "$outdir/$iso" --ref "$MAP_REF" --ctgs "$fna" \
                     --cpus 2 --force --quiet >>"$LOGS/14_snippy.log" 2>&1 || true
          done < "$lst"
          cd "$outdir"
          snippy-core --ref "$MAP_REF" --prefix core \
              $(find "$outdir" -maxdepth 1 -mindepth 1 -type d) \
              >>"$LOGS/14_snippy_core.log" 2>&1 || true
        ) || log "  $stname snippy stage had errors"

        if [[ -s "$outdir/core.aln" ]]; then
            conda run -n "$ENV_TREE" fasttree -gtr -nt "$outdir/core.aln" \
                > "$RESULTS/${stname}_core.newick" 2>>"$LOGS/14_fasttree.log" \
                || log "  fasttree failed for $stname"
            cp -f "$outdir/core.aln" "$RESULTS/${stname}_core.aln" 2>/dev/null || true
            log "  -> $RESULTS/${stname}_core.newick"
        else
            log "  $stname: no core alignment produced"
        fi
    done
fi

# Only mark the stage done if it actually produced its main output. Previously this
# ran unconditionally, so a failed mashtree still wrote .done_14 and the per-ST trees
# were silently skipped on every later run.
if [[ -s "$RESULTS/collection_mashtree.newick" ]]; then
    log "Stage 14 complete"
    stage_done 14
else
    log "Stage 14 did NOT produce a collection tree - not marking done"
    exit 1
fi
