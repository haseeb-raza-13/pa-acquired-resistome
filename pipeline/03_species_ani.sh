#!/usr/bin/env bash
# Stage 03 - confirm every genome really is Pseudomonas aeruginosa.
#
# Three references spanning the species: PAO1 (clade 1), PA14 (clade 2), PA7 (clade 3,
# the divergent outlier). The species call uses the BEST ANI of the three. This matters:
# PA7-clade genomes sit at ~93-94% ANI to PAO1, so a single-reference 95% cutoff would
# reject real P. aeruginosa.
#
# Two-step for speed. fastANI on 16k genomes takes ~6 h; Mash estimates the same
# distance in minutes. So Mash screens everything, and fastANI - the authority - is run
# on every genome that lands anywhere near the threshold (estimated ANI < ANI_FASTANI_BAND)
# plus a random control sample of clearly-passing genomes. The control set exists to
# measure Mash-vs-fastANI agreement rather than assume it; the agreement is reported and
# recorded in the output.

source "$(dirname "$0")/config.sh"
need_dirs
activate "$ENV_QC"

ANI_FASTANI_BAND="${ANI_FASTANI_BAND:-98.0}"   # below this estimate -> confirm with fastANI
ANI_CONTROL_N="${ANI_CONTROL_N:-400}"          # random clear-pass genomes to spot-check

log "=== Stage 03: species verification (Mash screen + fastANI confirmation)"

# ---------------------------------------------------------------- 1. mash screen
MASH_REF="$WORK/refs_sketch"
MASH_ANI="$WORK/mash_vs_refs.tsv"
# A file that merely exists is not proof the step finished: an interrupted run leaves a
# truncated table. The comparison count must equal genomes x references.
n_genomes=$(wc -l < "$WORK/genome_list.txt")
n_refs=$(wc -l < "$REFS/ref_list.txt")
expected=$(( n_genomes * n_refs ))
have=0
[[ -s "$MASH_ANI" ]] && have=$(wc -l < "$MASH_ANI")
if [[ "$have" -ne "$expected" ]]; then
    [[ "$have" -gt 0 ]] && log "mash table incomplete ($have / $expected) - recomputing"
    rm -f "$MASH_ANI"
    conda run -n "$ENV_TYPING" mash sketch -k 21 -s 5000 -p "$THREADS" \
        -o "$MASH_REF" $(cat "$REFS/ref_list.txt") >>"$LOGS/03_mash.log" 2>&1
    log "mash distances for $(wc -l < "$WORK/genome_list.txt") genomes"
    conda run -n "$ENV_TYPING" mash dist -p "$THREADS" "$MASH_REF.msh" \
        -l "$WORK/genome_list.txt" > "$MASH_ANI" 2>>"$LOGS/03_mash.log"
fi
log "mash: $(wc -l < "$MASH_ANI") comparisons"

# ---------------------------------------------------------------- 2. pick what needs fastANI
python3 - "$MASH_ANI" "$WORK/genome_list.txt" "$ANI_FASTANI_BAND" "$ANI_CONTROL_N" \
         "$WORK/fastani_queries.txt" "$WORK/mash_estimates.tsv" <<'PY'
import os, random, sys
mash, glist, band, control_n, out_q, out_est = sys.argv[1:7]
band, control_n = float(band), int(control_n)

best = {}
for line in open(mash):
    ref, q, d, p, shared = line.rstrip('\n').split('\t')
    iso = os.path.basename(q)[:-4]
    ani = (1.0 - float(d)) * 100.0          # Mash distance -> approximate ANI
    r = os.path.basename(ref)[:-4]
    if iso not in best or ani > best[iso][1]:
        best[iso] = (r, ani)

all_iso = [os.path.basename(l.strip())[:-4] for l in open(glist) if l.strip()]
with open(out_est, 'w') as fh:
    fh.write('isolate_id\tmash_closest_ref\tmash_ani_estimate\n')
    for iso in all_iso:
        r, a = best.get(iso, ('NA', float('nan')))
        fh.write(f'{iso}\t{r}\t{a:.3f}\n')

borderline = [i for i in all_iso if i not in best or best[i][1] < band]
clear = [i for i in all_iso if i in best and best[i][1] >= band]
control = random.Random(20260925).sample(clear, min(control_n, len(clear)))

fasta_dir = os.environ.get('FASTA', '')
with open(out_q, 'w') as fh:
    for iso in sorted(set(borderline) | set(control)):
        fh.write(os.path.join(fasta_dir, iso + '.fna') + '\n')
print(f'{len(all_iso)} genomes: {len(borderline)} borderline (<{band}% est), '
      f'{len(clear)} clear; fastANI on {len(set(borderline) | set(control))} '
      f'(incl. {len(control)} controls)')
PY

# ---------------------------------------------------------------- 3. fastANI confirmation
RAW_OUT="$WORK/fastani_raw.tsv"
if [[ ! -s "$RAW_OUT" ]]; then
    log "fastANI on $(wc -l < "$WORK/fastani_queries.txt") genomes"
    fastANI --ql "$WORK/fastani_queries.txt" --rl "$REFS/ref_list.txt" \
            --threads "$THREADS" -o "$RAW_OUT" >>"$LOGS/03_fastani.log" 2>&1
fi

# ---------------------------------------------------------------- 4. combine
python3 - "$RAW_OUT" "$WORK/mash_estimates.tsv" "$MIN_ANI" "$RESULTS/species_ani.tsv" <<'PY'
import os, statistics, sys
raw, est_path, min_ani, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]

fast = {}
for line in open(raw):
    q, r, ani, fm, ft = line.rstrip('\n').split('\t')
    iso = os.path.basename(q)[:-4]
    ref = os.path.basename(r)[:-4]
    ani, frac = float(ani), int(fm) / int(ft)
    if iso not in fast or ani > fast[iso][1]:
        fast[iso] = (ref, ani, frac)

est = {}
for i, line in enumerate(open(est_path)):
    if i == 0:
        continue
    iso, ref, a = line.rstrip('\n').split('\t')
    est[iso] = (ref, float(a))

# how well did the screen predict the authority?
deltas = [fast[i][1] - est[i][1] for i in fast if i in est and est[i][1] == est[i][1]]
agree = (f'n={len(deltas)}, median delta {statistics.median(deltas):+.2f}%, '
         f'max |delta| {max(abs(d) for d in deltas):.2f}%') if deltas else 'no overlap'
print(f'Mash vs fastANI agreement: {agree}')

n = {'pass': 0, 'fail': 0, 'none': 0}
with open(out, 'w') as fh:
    fh.write('isolate_id\tclosest_reference\tani_percent\taligned_fraction\t'
             'ani_method\tmash_ani_estimate\tspecies_call\n')
    for iso in sorted(est):
        if iso in fast:
            ref, ani, frac = fast[iso]
            method, frac_s = 'fastANI', f'{frac:.4f}'
        else:
            ref, ani = est[iso]
            method, frac_s = 'mash_estimate', 'NA'
        if ani != ani:                      # NaN: no reference was close enough to measure
            call, n['none'] = 'no_ani_hit', n['none'] + 1
            fh.write(f'{iso}\tNA\tNA\tNA\t{method}\tNA\t{call}\n')
            continue
        if ani >= min_ani:
            call, n['pass'] = 'Pseudomonas aeruginosa', n['pass'] + 1
        else:
            call, n['fail'] = 'FAIL_below_species_threshold', n['fail'] + 1
        fh.write(f'{iso}\t{ref}\t{ani:.4f}\t{frac_s}\t{method}\t'
                 f'{est[iso][1]:.3f}\t{call}\n')
print(f"confirmed {n['pass']}, below threshold {n['fail']}, no hit {n['none']}")
PY

log "closest-reference distribution:"
awk -F'\t' 'NR>1 {c[$2]++} END {for (k in c) printf "    %-6s %d\n", k, c[k]}' "$RESULTS/species_ani.tsv"

log "Stage 03 complete -> $RESULTS/species_ani.tsv"
stage_done 03
