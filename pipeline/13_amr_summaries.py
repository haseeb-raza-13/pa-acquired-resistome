#!/usr/bin/env python3
"""Stage 13 - stratified AMR summaries with honest denominators.

Prevalence is reported on the DEREPLICATED set (one genome per Mash cluster) as the
primary figure. Counting every genome would let a single outbreak with 80 deposited
isolates dominate a country's rate. Both numbers are given side by side so the effect
of dereplication is visible rather than hidden.

Groups with fewer than MIN_N representatives are still reported but flagged
`small_sample=yes`: a 100% rate over 2 genomes is not a finding.

Outputs
  gene_prevalence_overall.tsv      every determinant, how common, which class
  amr_by_country.tsv               per country, per mechanism
  amr_by_continent.tsv
  amr_by_sequence_type.tsv         per ST, with high-risk clone flag
  amr_by_year.tsv                  temporal trend
  amr_by_sample_type.tsv
  st_gene_association.tsv          lineage-restricted vs widespread determinants
  amr_summary_report.txt           readable digest

Usage:  python3 13_amr_summaries.py <results_dir> [min_n]
"""
import csv
import os
import sys
from collections import Counter, defaultdict

csv.field_size_limit(10 ** 9)

# Internationally recognised P. aeruginosa high-risk clones: globally disseminated
# lineages that repeatedly acquire carbapenemases (Oliver et al., Drug Resist Updat 2015;
# Del Barrio-Tofino et al., Int J Antimicrob Agents 2020).
HIGH_RISK_STS = {'235', '111', '175', '244', '277', '357', '654', '298', '308', '395'}

MECH_COLS = None   # discovered from the profile header


def load(path, delim='\t'):
    if not os.path.exists(path):
        print(f'  (missing) {os.path.basename(path)}')
        return []
    with open(path, encoding='utf-8') as fh:
        return list(csv.DictReader(fh, delimiter=delim))


def pct(n, d):
    return round(100.0 * n / d, 2) if d else ''


def summarise(rows, key, out_path, min_n, extra_cols=None):
    """Group rows by `key` and count every mechanism flag within each group."""
    groups = defaultdict(list)
    for r in rows:
        groups[r.get(key) or 'unknown'].append(r)

    reps_of = lambda rs: [r for r in rs if r.get('is_representative') == 'yes']

    with open(out_path, 'w', newline='', encoding='utf-8') as fh:
        cols = ([key, 'n_isolates', 'n_representatives', 'small_sample']
                + (extra_cols or [])
                + ['carbapenemase_pos_reps', 'pct_carbapenemase_reps',
                   'pct_carbapenemase_all_isolates',
                   'median_acquired_genes_reps']
                + [f'pct_{m}' for m in MECH_COLS])
        w = csv.writer(fh, delimiter='\t')
        w.writerow(cols)
        for g, rs in sorted(groups.items(), key=lambda kv: -len(reps_of(kv[1]))):
            reps = reps_of(rs)
            nrep, nall = len(reps), len(rs)
            carb_rep = sum(1 for r in reps if r.get('carbapenemase_positive') == 'yes')
            carb_all = sum(1 for r in rs if r.get('carbapenemase_positive') == 'yes')
            counts = sorted(int(r['n_acquired_genes'] or 0) for r in reps)
            row = [g, nall, nrep, 'yes' if nrep < min_n else 'no']
            if extra_cols:
                if 'high_risk_clone' in extra_cols:
                    row.append('yes' if str(g).replace('ST', '') in HIGH_RISK_STS else 'no')
            row += [carb_rep, pct(carb_rep, nrep), pct(carb_all, nall),
                    counts[len(counts) // 2] if counts else '']
            for m in MECH_COLS:
                hit = sum(1 for r in reps if r.get(m))
                row.append(pct(hit, nrep))
            w.writerow(row)
    print(f'  {len(groups):5d} groups -> {os.path.basename(out_path)}')


def main():
    results = sys.argv[1]
    min_n = int(sys.argv[2]) if len(sys.argv) > 2 else 10

    prof = load(os.path.join(results, 'amr_isolate_profiles.tsv'))
    if not prof:
        sys.exit('no amr_isolate_profiles.tsv - run stage 12 first')

    global MECH_COLS
    MECH_COLS = [c for c in prof[0] if c.startswith('has_')]
    reps = [r for r in prof if r.get('is_representative') == 'yes']

    # True dereplication figures come from the dereplication table, not from the
    # profile table, which only covers genomes that have an AMR call.
    derep_rows = load(os.path.join(results, 'dereplication.tsv'))
    n_clustered = len(derep_rows)
    n_clusters = len({r['mash_cluster'] for r in derep_rows}) if derep_rows else 0
    print(f'{len(prof)} QC-pass isolates, {len(reps)} cluster representatives')
    print(f'{len(MECH_COLS)} mechanism columns; small-sample flag below n={min_n}')

    # ------------------------------------------------------------------ overall genes
    long_rows = load(os.path.join(results, 'amr_master_long.tsv'))
    afp = [r for r in long_rows if r['tool'] == 'AMRFinderPlus']
    rep_ids = {r['isolate_id'] for r in reps}
    all_ids = {r['isolate_id'] for r in prof}

    gene_class = {}
    seen_all, seen_rep = defaultdict(set), defaultdict(set)
    for r in afp:
        if r['determinant_type'] not in ('acquired_gene', 'point_mutation'):
            continue
        d = r['determinant']
        gene_class[d] = (r['drug_class'], r['subclass'], r['determinant_type'])
        if r['isolate_id'] in all_ids:
            seen_all[d].add(r['isolate_id'])
        if r['isolate_id'] in rep_ids:
            seen_rep[d].add(r['isolate_id'])

    with open(os.path.join(results, 'gene_prevalence_overall.tsv'), 'w', newline='',
              encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['determinant', 'determinant_type', 'drug_class', 'subclass',
                    'n_isolates', 'pct_isolates', 'n_representatives',
                    'pct_representatives'])
        for d in sorted(gene_class, key=lambda x: -len(seen_rep.get(x, ()))):
            cls, sub, dtype = gene_class[d]
            w.writerow([d, dtype, cls, sub,
                        len(seen_all.get(d, ())), pct(len(seen_all.get(d, ())), len(all_ids)),
                        len(seen_rep.get(d, ())), pct(len(seen_rep.get(d, ())), len(rep_ids))])
    print(f'  {len(gene_class):5d} determinants -> gene_prevalence_overall.tsv')

    # ------------------------------------------------------------------ stratified
    summarise(prof, 'country', os.path.join(results, 'amr_by_country.tsv'), min_n)
    summarise(prof, 'continent', os.path.join(results, 'amr_by_continent.tsv'), min_n)
    summarise(prof, 'mlst_st', os.path.join(results, 'amr_by_sequence_type.tsv'), min_n,
              extra_cols=['high_risk_clone'])
    summarise(prof, 'collection_year', os.path.join(results, 'amr_by_year.tsv'), min_n)
    summarise(prof, 'sample_type_group', os.path.join(results, 'amr_by_sample_type.tsv'), min_n)

    # ------------------------------------------------------------------ ST association
    # Which determinants are lineage-restricted and which are spread across the species?
    st_of = {r['isolate_id']: r['mlst_st'] for r in reps}
    st_n = Counter(st_of.values())
    with open(os.path.join(results, 'st_gene_association.tsv'), 'w', newline='',
              encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['determinant', 'drug_class', 'n_representatives_with_gene',
                    'n_distinct_STs', 'top_ST', 'pct_of_gene_in_top_ST',
                    'pct_within_top_ST', 'distribution'])
        for d, isos in sorted(seen_rep.items(), key=lambda kv: -len(kv[1])):
            if len(isos) < 3:
                continue
            sts = Counter(st_of.get(i, 'unknown') for i in isos)
            top, top_n = sts.most_common(1)[0]
            share = 100.0 * top_n / len(isos)
            within = 100.0 * top_n / st_n[top] if st_n.get(top) else 0
            # "lineage-restricted" = most copies sit in one ST; "widespread" = spread out
            dist = ('lineage-restricted' if share >= 80 and len(sts) <= 3
                    else 'lineage-associated' if share >= 50
                    else 'widespread')
            w.writerow([d, gene_class.get(d, ('', '', ''))[0], len(isos), len(sts),
                        f'ST{top}', round(share, 1), round(within, 1), dist])
    print('  st_gene_association.tsv')

    # ------------------------------------------------------------------ digest
    report = os.path.join(results, 'amr_summary_report.txt')
    with open(report, 'w', encoding='utf-8') as fh:
        def out(s=''):
            print(s)
            fh.write(s + '\n')

        out('=' * 72)
        out('AMR SUMMARY - Pseudomonas aeruginosa')
        out('=' * 72)
        # Be precise about denominators: the profile table covers only genomes that
        # have an AMR call, which is the dereplicated set plus a few extras processed
        # before dereplication ran - NOT every QC-passing genome.
        out(f'Isolates with an AMR profile: {len(prof)}')
        out(f'Cluster representatives:      {len(reps)}  (all prevalence below uses these)')
        out('')
        out('Dereplication context (from dereplication.tsv):')
        out(f'  QC-passing genomes clustered: {n_clustered}')
        out(f'  Mash clusters (99.95% ANI):   {n_clusters}')
        out(f'  Clonal redundancy removed:    {n_clustered - n_clusters} genomes')
        out('')
        out('GENOTYPE ONLY. These are determinants detected in assemblies, not measured')
        out('susceptibility. See ast_concordance_report.txt for the phenotype comparison.')
        out('')
        carb = sum(1 for r in reps if r.get('carbapenemase_positive') == 'yes')
        out(f'Acquired carbapenemase (representatives): {carb} ({pct(carb, len(reps))}%)')
        for m in MECH_COLS:
            n = sum(1 for r in reps if r.get(m))
            if n:
                out(f'  {m[4:]:32s} {n:6d}  {pct(n, len(reps)):>6}%')
        out('')
        sts = Counter(r['mlst_st'] for r in reps if r['mlst_st'] not in ('', 'unknown'))
        out('Top sequence types (representatives):')
        for st, n in sts.most_common(12):
            c = sum(1 for r in reps
                    if r['mlst_st'] == st and r.get('carbapenemase_positive') == 'yes')
            flag = ' [high-risk clone]' if st in HIGH_RISK_STS else ''
            out(f'  ST{st:<8} n={n:<5} carbapenemase {pct(c, n)}%{flag}')
    print(f'\nreport -> {report}')


if __name__ == '__main__':
    main()
