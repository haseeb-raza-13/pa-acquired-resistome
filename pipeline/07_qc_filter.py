#!/usr/bin/env python3
"""Stage 07 - apply QC thresholds and record WHY each genome passed or failed.

Nothing is deleted here. Every genome gets a verdict plus the list of criteria it
failed, so a threshold can be revisited later without re-running any analysis.

Thresholds come from config.sh via the environment, so the shell config stays the
single source of truth.

Usage:  python3 07_qc_filter.py <results_dir> [output.tsv]
"""
import csv
import os
import sys


def read_tsv(path, key='isolate_id'):
    # A stage that has not run yet is not an error here: CheckM2 in particular is
    # expected to still be running when this stage is first executed.
    if not os.path.exists(path):
        print(f'  (not yet available) {os.path.basename(path)}')
        return {}
    with open(path, encoding='utf-8') as fh:
        return {r[key]: r for r in csv.DictReader(fh, delimiter='\t')}


def quast_column(row, *names):
    """QUAST renames columns between versions; take the first name that exists."""
    for n in names:
        if n in row and row[n] not in ('', '-'):
            return row[n]
    return ''


def num(v, default=None):
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def main():
    results = sys.argv[1] if len(sys.argv) > 1 else '.'
    out_path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(results, 'qc_status.tsv')

    t = {
        'min_bp': float(os.environ.get('MIN_GENOME_BP', 6_000_000)),
        'max_bp': float(os.environ.get('MAX_GENOME_BP', 7_500_000)),
        'max_contigs': float(os.environ.get('MAX_CONTIGS', 500)),
        'min_n50': float(os.environ.get('MIN_N50', 50_000)),
        'min_comp': float(os.environ.get('MIN_COMPLETENESS', 95.0)),
        'max_cont': float(os.environ.get('MAX_CONTAMINATION', 5.0)),
        'min_ani': float(os.environ.get('MIN_ANI', 95.0)),
    }
    print('Thresholds:', ', '.join(f'{k}={v:g}' for k, v in t.items()))

    quast = {}
    with open(os.path.join(results, 'assembly_stats_quast.tsv'), encoding='utf-8') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            quast[r['Assembly']] = r
    checkm = read_tsv(os.path.join(results, 'checkm2.tsv'))
    ani = read_tsv(os.path.join(results, 'species_ani.tsv'))

    print(f'inputs: quast {len(quast)}, checkm2 {len(checkm)}, ani {len(ani)}')

    fields = ['isolate_id', 'qc_status', 'qc_failures', 'completeness_status',
              'genome_size_bp', 'gc_percent',
              'n_contigs', 'largest_contig', 'n50', 'l50', 'ns_per_100kbp',
              'completeness', 'contamination', 'coding_density',
              'closest_reference', 'ani_percent', 'species_call']
    rows = []
    for iso in sorted(set(quast) | set(checkm) | set(ani)):
        q, c, a = quast.get(iso, {}), checkm.get(iso, {}), ani.get(iso, {})
        size = num(quast_column(q, 'Total length', 'Total length (>= 0 bp)'))
        contigs = num(quast_column(q, '# contigs', '# contigs (>= 0 bp)'))
        n50 = num(quast_column(q, 'N50'))
        comp = num(c.get('completeness'))
        cont = num(c.get('contamination'))
        ani_v = num(a.get('ani_percent'))

        fails = []
        if size is None:
            fails.append('no assembly stats')
        elif not t['min_bp'] <= size <= t['max_bp']:
            fails.append(f'genome size {size / 1e6:.2f} Mb outside '
                         f"{t['min_bp'] / 1e6:g}-{t['max_bp'] / 1e6:g} Mb")
        if contigs is None:
            pass
        elif contigs > t['max_contigs']:
            fails.append(f"contigs {contigs:.0f} > {t['max_contigs']:.0f}")
        if n50 is None:
            pass
        elif n50 < t['min_n50']:
            fails.append(f"N50 {n50 / 1000:.1f} kb < {t['min_n50'] / 1000:g} kb")
        # CheckM2 is the slowest stage, so QC can legitimately run before it finishes.
        # A missing result is 'pending', not a failure: the genome is provisionally
        # judged on the criteria that ARE available, and re-running this stage after
        # CheckM2 completes finalises it.
        comp_status = 'available' if comp is not None else 'pending'
        if comp is None:
            pass
        elif comp < t['min_comp']:
            fails.append(f"completeness {comp:.2f}% < {t['min_comp']:g}%")
        if cont is not None and cont > t['max_cont']:
            fails.append(f"contamination {cont:.2f}% > {t['max_cont']:g}%")
        if ani_v is None:
            fails.append('no ANI hit to any P. aeruginosa reference')
        elif ani_v < t['min_ani']:
            fails.append(f"ANI {ani_v:.2f}% < {t['min_ani']:g}% (closest "
                         f"{a.get('closest_reference', '?')})")

        if fails:
            status = 'FAIL'
        elif comp_status == 'pending':
            status = 'PASS_PROVISIONAL'      # everything available passed; awaiting CheckM2
        else:
            status = 'PASS'

        rows.append({
            'isolate_id': iso,
            'qc_status': status,
            'qc_failures': '; '.join(fails),
            'completeness_status': comp_status,
            'genome_size_bp': f'{size:.0f}' if size else '',
            'gc_percent': quast_column(q, 'GC (%)'),
            'n_contigs': f'{contigs:.0f}' if contigs else '',
            'largest_contig': quast_column(q, 'Largest contig'),
            'n50': f'{n50:.0f}' if n50 else '',
            'l50': quast_column(q, 'L50'),
            'ns_per_100kbp': quast_column(q, "# N's per 100 kbp"),
            'completeness': c.get('completeness', ''),
            'contamination': c.get('contamination', ''),
            'coding_density': c.get('coding_density', ''),
            'closest_reference': a.get('closest_reference', ''),
            'ani_percent': a.get('ani_percent', ''),
            'species_call': a.get('species_call', ''),
        })

    with open(out_path, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter='\t')
        w.writeheader()
        w.writerows(rows)

    npass = sum(1 for r in rows if r['qc_status'] == 'PASS')
    nprov = sum(1 for r in rows if r['qc_status'] == 'PASS_PROVISIONAL')
    nfail = len(rows) - npass - nprov
    print(f'\n{npass} PASS, {nprov} PASS_PROVISIONAL (CheckM2 pending), {nfail} FAIL '
          f'of {len(rows)} -> {out_path}')

    reasons = {}
    for r in rows:
        for f in r['qc_failures'].split('; '):
            if f:
                reasons[f.split(' ')[0] + ' ' + f.split(' ')[1]] = \
                    reasons.get(f.split(' ')[0] + ' ' + f.split(' ')[1], 0) + 1
    print('failure reasons (by type):')
    for k, v in sorted(reasons.items(), key=lambda kv: -kv[1])[:12]:
        print(f'  {v:6d}  {k}')

    # The passing set is what the dereplication and mapping stages consume.
    pass_list = os.path.join(results, 'pass_genomes.txt')
    fasta_dir = os.environ.get('FASTA', '')
    with open(pass_list, 'w', encoding='utf-8') as fh:
        for r in rows:
            if r['qc_status'].startswith('PASS'):   # includes PASS_PROVISIONAL
                fh.write(os.path.join(fasta_dir, r['isolate_id'] + '.fna') + '\n')
    print(f'pass list -> {pass_list}')


if __name__ == '__main__':
    main()
