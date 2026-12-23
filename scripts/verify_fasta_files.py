"""Check every downloaded FASTA: gzip integrity, contents, and agreement with the dataset.

Matching byte sizes only proves the right number of bytes arrived. This decompresses each
file end to end (which validates the gzip CRC), counts contigs and bases, and compares:
  * contig count  vs `contig_count`   in the CSV
  * total bases   vs `genome_size_bp` in the CSV
  * the organism named in the first FASTA header

Usage:  python scripts/verify_fasta_files.py [workers]
Writes fasta_integrity_report.csv; exit code is non-zero if any file fails.
"""
import csv
import gzip
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN_CSV = os.path.join(ROOT, 'P_aeruginosa_global_isolates.csv')
DEST = os.path.join(ROOT, 'fasta')
REPORT = os.path.join(ROOT, 'fasta_integrity_report.csv')

sys.stdout.reconfigure(encoding='utf-8', errors='replace')


def inspect(row):
    """Decompress one file and describe what is actually inside it."""
    path = os.path.join(DEST, row['fasta_file'])
    out = {'fasta_file': row['fasta_file'], 'genome_assembly_acc': row['genome_assembly_acc'],
           'contigs': 0, 'bases': 0, 'first_header': '', 'status': 'ok'}
    if not os.path.exists(path):
        out['status'] = 'missing'
        return out
    try:
        with gzip.open(path, 'rt') as fh:          # full read -> gzip CRC is checked
            for line in fh:
                if line.startswith('>'):
                    out['contigs'] += 1
                    if out['contigs'] == 1:
                        out['first_header'] = line[1:].strip()
                else:
                    out['bases'] += len(line.strip())
    except Exception as e:
        out['status'] = f'corrupt: {type(e).__name__}: {e}'
        return out

    problems = []
    if out['contigs'] == 0:
        problems.append('no sequences')
    if 'Pseudomonas aeruginosa' not in out['first_header']:
        problems.append(f'unexpected organism in header')
    if str(out['contigs']) != row['contig_count']:
        problems.append(f"contigs {out['contigs']} != csv {row['contig_count']}")
    if str(out['bases']) != row['genome_size_bp']:
        problems.append(f"bases {out['bases']} != csv {row['genome_size_bp']}")
    if problems:
        out['status'] = '; '.join(problems)
    return out


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    rows = list(csv.DictReader(open(IN_CSV, encoding='utf-8')))
    print(f'Checking {len(rows)} FASTA files in {DEST}', flush=True)

    started = time.time()
    results = []
    bad = 0
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for i, res in enumerate(ex.map(inspect, rows), 1):
            results.append(res)
            if res['status'] != 'ok':
                bad += 1
                print(f"  BAD {res['genome_assembly_acc']}: {res['status']}", flush=True)
            if i % 2000 == 0:
                print(f'  {i}/{len(rows)}  problems {bad}', flush=True)

    with open(REPORT, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(results[0]))
        w.writeheader()
        w.writerows(results)

    bases = sum(r['bases'] for r in results)
    contigs = sum(r['contigs'] for r in results)
    print(f'\n{len(results) - bad}/{len(results)} files valid, {bad} problems, '
          f'in {(time.time() - started) / 60:.1f} min')
    print(f'Total: {contigs:,} contigs, {bases / 1e9:.2f} Gbp of sequence')
    print(f'Report -> {REPORT}')
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
