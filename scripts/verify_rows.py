"""Independently re-check random rows of the CSV against live NCBI and ENA.

For each sampled row this re-queries sources the build did NOT use for that field:
  * NCBI Datasets API      -> assembly accession is live, and its BioSample matches
  * NCBI BioSample (efetch)-> collection date, country, host, isolation source as submitted
  * NCBI FTP (HTTP HEAD)   -> FASTA .fna.gz byte size
  * ENA filereport         -> FASTQ byte sizes for the run

Usage:  python scripts/verify_rows.py [n_rows] [seed]
Exit code is non-zero if any check fails.
"""
import csv
import json
import os
import random
import re
import sys
import urllib.request
import xml.etree.ElementTree as ET

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN_CSV = os.path.join(ROOT, 'P_aeruginosa_global_isolates.csv')
UA = {'User-Agent': 'pa-genomics-verification/1.0'}


sys.stdout.reconfigure(encoding='utf-8', errors='replace')  # source metadata is not ASCII


def get(url, timeout=90):
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout).read()


def head_len(url):
    req = urllib.request.Request(url, method='HEAD', headers=UA)
    return int(urllib.request.urlopen(req, timeout=90).headers['Content-Length'])


def datasets_report(acc):
    url = ('https://api.ncbi.nlm.nih.gov/datasets/v2alpha/genome/accession/'
           f'{acc}/dataset_report')
    return json.loads(get(url)).get('reports', [{}])[0]


def biosample_attrs(acc):
    # efetch resolves SAMN accessions directly but not SAMEA/SAMD ones, so go via the UID.
    esearch = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=biosample'
               f'&term={acc}&retmode=json')
    ids = json.loads(get(esearch))['esearchresult'].get('idlist') or [acc]
    url = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=biosample'
           f'&id={ids[0]}&rettype=full&retmode=xml')
    root = ET.fromstring(get(url))
    out = {}
    for a in root.iter('Attribute'):
        key = (a.get('harmonized_name') or a.get('attribute_name') or '').lower()
        if key:
            out[key] = (a.text or '').strip()
    return out


def ena_run(acc):
    url = ('https://www.ebi.ac.uk/ena/portal/api/filereport?accession=' + acc +
           '&result=read_run&fields=run_accession,fastq_bytes&format=tsv')
    lines = get(url).decode().strip().splitlines()
    return dict(zip(lines[0].split('\t'), lines[1].split('\t')))


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20260920
    rows = list(csv.DictReader(open(IN_CSV, encoding='utf-8')))
    sample = random.Random(seed).sample(rows, n)

    failures = []
    for i, r in enumerate(sample, 1):
        acc = r['genome_assembly_acc']
        print(f"\n[{i}/{n}] {r['pdg_isolate_acc']}  {acc}  {r['biosample_acc']}  "
              f"{r['country']} {r['collection_date']}")

        def check(label, got, expected, soft=False):
            # NCBI's Pathogen Detection TSV transliterates non-ASCII to '?'
            # (e.g. 'Hopitaux' with a circumflex arrives as 'H?pitaux'), so compare
            # the live value with non-ASCII characters folded the same way.
            live = ''.join(c if ord(c) < 128 else '?' for c in str(got).strip())
            ok = live == str(expected).strip()
            print(f'   {"OK " if ok else "XX "}{label}: csv={expected!r} live={live!r}')
            if not ok and not soft:
                failures.append((r['pdg_isolate_acc'], label, expected, live))
            return ok

        try:
            rep = datasets_report(acc)
            check('assembly accession live', rep.get('accession'), acc)
            check('assembly -> biosample', rep.get('assembly_info', {}).get('biosample', {}).get('accession'),
                  r['biosample_acc'])
            check('genome size bp', rep.get('assembly_stats', {}).get('total_sequence_length'),
                  r['genome_size_bp'])
            check('organism', rep.get('organism', {}).get('organism_name', '')[:23],
                  'Pseudomonas aeruginosa')
        except Exception as e:
            failures.append((acc, 'datasets API', '', repr(e)))
            print('   XX datasets API:', e)

        try:
            bs = biosample_attrs(r['biosample_acc'])
            check('biosample collection_date', bs.get('collection_date', ''), r['collection_date'])
            check('biosample geo_loc_name', bs.get('geo_loc_name', bs.get('geographic location', '')),
                  r['geo_loc_name'])
            check('biosample host', bs.get('host', ''), r['host_as_submitted'])
            check('biosample isolation_source', bs.get('isolation_source', ''), r['sample_type'])
        except Exception as e:
            failures.append((r['biosample_acc'], 'biosample efetch', '', repr(e)))
            print('   XX biosample efetch:', e)

        try:
            check('fasta bytes', head_len(r['fasta_url']), r['fasta_size_bytes'])
        except Exception as e:
            failures.append((acc, 'fasta HEAD', '', repr(e)))
            print('   XX fasta HEAD:', e)

        try:
            live = ena_run(r['sra_run_acc'])
            check('ena run accession', live.get('run_accession'), r['sra_run_acc'])
            check('fastq bytes', sum(int(b) for b in live['fastq_bytes'].split(';') if b),
                  r['fastq_size_bytes'])
        except Exception as e:
            failures.append((r['sra_run_acc'], 'ena filereport', '', repr(e)))
            print('   XX ena filereport:', e)

    print(f'\n{"=" * 60}\nChecked {n} rows. Failures: {len(failures)}')
    for f in failures:
        print('  FAIL', f)
    return 1 if failures else 0


if __name__ == '__main__':
    sys.exit(main())
