#!/usr/bin/env bash
# PH01 - within-lineage core-SNP trees for the integron acquisition-and-retention test.
#
# Question. Integron carriage is strongly lineage-structured (ST235 ~85%, ST274 ~3%). That is
# an association. Whether a lineage acquired its integron once and kept it, or keeps
# re-acquiring it, is a statement about the tree: one gain deep in the tree with few losses
# means acquisition and retention; many independent gains scattered across tips means
# repeated acquisition. This stage builds the trees; PH02 (02_ancestral_states.R) reads them.
#
# Lineages. ST235 and ST111 carry integrons mostly on the chromosome and on both vehicles
# respectively; ST175 carries them mostly on plasmids. Every analysis-set genome of each ST is
# used, not a sample: the earlier stage-09b trees capped each ST at 150 genomes, drew them from
# the pre-QC representative set and used FastTree, so they are not reused.
#
# Method. snippy 4.4.5 maps each assembly (--ctgs) to PAO1, the reference already used for the
# stage-09b mapping; an existing mapping of the same genome to the same reference is reused.
# snippy-core builds the core alignment, snp-sites keeps the variable sites, and IQ-TREE 3
# fits a GTR+G model with ascertainment-bias correction (+ASC, because only variable sites are
# kept) with 1,000 ultrafast bootstraps.
#
# Not done, and stated in the manuscript: recombination is not removed (Gubbins is not
# installed), and the trees are not dated.
#
#   bash phylo/01_core_trees.sh [parallel_jobs]

set -uo pipefail

PROJECT="${PA_PROJECT:-$(pwd)}"
WORK="${PA_WORK:-$HOME/pa_work}"
SNIPPY_DIR="$WORK/snippy"
PDIR="$WORK/phylo"
REF="$WORK/refs/PAO1.fna"
JOBS="${1:-16}"
STS="ST235 ST111 ST175"
IQTREE=$(conda info --base)/envs/pa_integron/bin/iqtree

mkdir -p "$PDIR/lists" "$PDIR/tmp" "$PDIR/logs" "$SNIPPY_DIR"
# conda's activation hooks reference unset variables, so nounset is lifted around them
set +u
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate pa_snippy || { echo "pa_snippy env missing"; exit 1; }
set -u

# ---------------------------------------------------------------- lineage member lists
python3 - "$PROJECT" "$PDIR/lists" $STS <<'PY'
import csv, os, sys
root, out, *sts = sys.argv[1:]
gz = {r["isolate_id"]: r["fasta_file"] for r in
      csv.DictReader(open(os.path.join(root, "plasmid", "analysis_set_fasta.tsv")), delimiter="\t")}
mem = {s: [] for s in sts}
for r in csv.DictReader(open(os.path.join(root, "stats", "outputs", "data", "analysis_dataset.csv"),
                             encoding="utf-8")):
    if r["mlst_st_std"] in mem:
        mem[r["mlst_st_std"]].append(r["isolate_id"])
for s, ids in mem.items():
    with open(os.path.join(out, f"{s}.tsv"), "w") as f:
        for i in sorted(ids):
            f.write(f"{i}\t{os.path.join(root, 'fasta', gz[i])}\n")
    print(f"{s}: {len(ids)} genomes")
PY

# ---------------------------------------------------------------- map
map_one() {
    local id="$1" gz="$2"
    [[ -s "$SNIPPY_DIR/$id/snps.tab" ]] && return 0
    local fna="$PDIR/tmp/$id.fna"
    zcat "$gz" > "$fna" || { echo "$id decompress_failed" >> "$PDIR/logs/failures.txt"; return 1; }
    rm -rf "$SNIPPY_DIR/$id"
    snippy --outdir "$SNIPPY_DIR/$id" --ref "$REF" --ctgs "$fna" --cpus 1 --force --quiet \
        >> "$PDIR/logs/snippy.log" 2>&1 || echo "$id snippy_failed" >> "$PDIR/logs/failures.txt"
    rm -f "$fna"
}
export -f map_one
export SNIPPY_DIR PDIR REF

cat "$PDIR"/lists/*.tsv > "$PDIR/lists/all.tsv"
total=$(wc -l < "$PDIR/lists/all.tsv")
have=$(cut -f1 "$PDIR/lists/all.tsv" | while read -r i; do [[ -s "$SNIPPY_DIR/$i/snps.tab" ]] && echo x; done | wc -l)
echo "[$(date '+%H:%M:%S')] mapping: $total genomes, $have already mapped to PAO1, $JOBS parallel"
awk -F'\t' '{print $1, $2}' "$PDIR/lists/all.tsv" | xargs -P "$JOBS" -n 2 bash -c 'map_one "$0" "$1"'
echo "[$(date '+%H:%M:%S')] mapping done"

# ---------------------------------------------------------------- core alignment and tree
for st in $STS; do
    od="$PDIR/$st"
    mkdir -p "$od"
    dirs=()
    while IFS=$'\t' read -r id _; do
        [[ -s "$SNIPPY_DIR/$id/snps.tab" ]] && dirs+=("$SNIPPY_DIR/$id")
    done < "$PDIR/lists/$st.tsv"
    echo "[$(date '+%H:%M:%S')] $st: snippy-core over ${#dirs[@]} genomes"
    ( cd "$od" && snippy-core --ref "$REF" --prefix core "${dirs[@]}" > "$PDIR/logs/${st}_core.log" 2>&1 )
    snippy-clean_full_aln "$od/core.full.aln" > "$od/clean.full.aln"
    snp-sites -c -o "$od/clean.core.aln" "$od/clean.full.aln"
    nsites=$(awk '/^>/{n++} n==1 && !/^>/{s+=length($0)} END{print s}' "$od/clean.core.aln")
    echo "[$(date '+%H:%M:%S')] $st: $nsites core SNP sites; IQ-TREE GTR+G+ASC, 1000 UFBoot"
    "$IQTREE" -s "$od/clean.core.aln" -m GTR+G+ASC -B 1000 -T 4 --prefix "$od/$st" -redo \
        > "$PDIR/logs/${st}_iqtree.log" 2>&1 \
        || echo "$st iqtree_failed" >> "$PDIR/logs/failures.txt"
    [[ -s "$od/$st.treefile" ]] && cp "$od/$st.treefile" "$PROJECT/phylo/${st}_core.treefile"
done

fail=$( [[ -f "$PDIR/logs/failures.txt" ]] && wc -l < "$PDIR/logs/failures.txt" || echo 0 )
echo "[$(date '+%H:%M:%S')] complete; $fail failures logged in $PDIR/logs/failures.txt"
