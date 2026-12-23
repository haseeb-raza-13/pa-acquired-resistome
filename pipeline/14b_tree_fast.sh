#!/usr/bin/env bash
# Stage 14b - collection tree via `mash triangle` + neighbour-joining in R.
#
# Replaces mashtree for the whole-collection tree. mashtree is convenient but its
# distance phase ran at ~1.4 cores for over four hours on these 6,955 genomes, while
# `mash triangle` does the same all-vs-all comparison multi-threaded in minutes - the
# same tool and the same distance measure, just driven directly. The neighbour-joining
# step then happens in R with ape, which is what mashtree uses internally anyway.
#
# Output is identical in kind: a Newick tree over cluster representatives, tips labelled
# with isolate ids so it joins straight to the metadata.

source "$(dirname "$0")/config.sh"
need_dirs

REP_LIST="${1:-$RESULTS/representative_genomes.txt}"
[[ -s "$REP_LIST" ]] || { log "missing $REP_LIST"; exit 1; }
n=$(wc -l < "$REP_LIST")
TDIR="$WORK/tree"
mkdir -p "$TDIR"
log "=== Stage 14b: mash triangle + NJ tree for $n representatives"

# ---------------------------------------------------------------- 1. sketch
SKETCH="$TDIR/reps"
if [[ ! -s "$SKETCH.msh" ]]; then
    log "sketching (k=$MASH_K, s=$MASH_S)"
    conda run -n "$ENV_TYPING" mash sketch -k "$MASH_K" -s "$MASH_S" -p "$THREADS" \
        -o "$SKETCH" -l "$REP_LIST" >>"$LOGS/14b_tree.log" 2>&1
fi

# ---------------------------------------------------------------- 2. distances
# mash triangle emits a lower-triangular matrix: half the comparisons of an all-vs-all
# dist run, and the exact input shape ape::nj wants.
TRI="$TDIR/reps_triangle.tsv"
if [[ ! -s "$TRI" ]]; then
    log "all-vs-all distances (lower triangle, $THREADS threads)"
    conda run -n "$ENV_TYPING" mash triangle -p "$THREADS" "$SKETCH.msh" \
        > "$TRI" 2>>"$LOGS/14b_tree.log"
fi
log "triangle: $(wc -l < "$TRI") lines"

# ---------------------------------------------------------------- 3. NJ tree
# The R step lives in its own file: a heredoc piped through `conda run` loses stdin,
# which is what made the first attempt fail silently.
conda run -n "$ENV_R" Rscript "$(dirname "$0")/nj_from_mash_triangle.R"     "$TRI" "$RESULTS/collection_mashtree.newick" 2>&1 | tee -a "$LOGS/14b_tree.log"

if [[ -s "$RESULTS/collection_mashtree.newick" ]]; then
    log "Stage 14b complete -> $RESULTS/collection_mashtree.newick"
    stage_done 14b
else
    log "tree build FAILED - see $LOGS/14b_tree.log"
    exit 1
fi
