"""Build a curated, globally distributed Pseudomonas aeruginosa isolate table.

Sources (all public, all re-checkable):
  1. NCBI Pathogen Detection isolate + AMRFinderPlus table
     https://ftp.ncbi.nlm.nih.gov/pathogen/Results/Pseudomonas_aeruginosa/latest_snps/AMR/
  2. NCBI GenBank assembly index (confirms the assembly is live, gives FTP path)
     https://ftp.ncbi.nlm.nih.gov/genomes/genbank/bacteria/Pseudomonas_aeruginosa/assembly_summary.txt
  3. NCBI FTP HTTP HEAD on <asm>_genomic.fna.gz (exact FASTA file size)
  4. ENA read_run report (exact FASTQ file sizes for the SRA run)
     https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=tax_tree(287)

Usage:  python scripts/build_dataset.py
Only the Python standard library is used.
"""
import csv
import datetime
import json
import os
import re
import sys
import time
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, 'raw')
PDG_RELEASE = 'PDG000000036.1791'
PDG_TSV = os.path.join(RAW, f'{PDG_RELEASE}.amr.metadata.tsv')
ASM_TSV = os.path.join(RAW, 'assembly_summary_pa.txt')
ENA_TSV = os.path.join(RAW, 'ena_runs_pa.tsv')
FASTA_CACHE = os.path.join(RAW, 'fasta_sizes.json')
OUT_CSV = os.path.join(ROOT, 'P_aeruginosa_global_isolates.csv')
EXCL_CSV = os.path.join(ROOT, 'excluded_isolates_log.csv')

csv.field_size_limit(10**9)

MISSING = {s.lower() for s in [
    '', 'NULL', 'NaN', 'missing', 'not collected', 'not applicable', 'unknown',
    'not provided', 'not available', 'NA', 'N/A', 'none', '-', 'restricted access',
    'not determined', 'Pseudomonas', 'Pseudomonas aeruginosa']}

# Host synonyms -> one scientific name. Non-host environmental labels -> 'Environment (no host)'.
HOST_MAP = {
    'homo sapiens': 'Homo sapiens', 'human': 'Homo sapiens',
    'canis lupus familiaris': 'Canis lupus familiaris', 'canine': 'Canis lupus familiaris',
    'dog': 'Canis lupus familiaris',
    'felis catus': 'Felis catus', 'feline': 'Felis catus', 'cat': 'Felis catus',
    'equus caballus': 'Equus caballus', 'equus ferus caballus': 'Equus caballus',
    'horse': 'Equus caballus',
    'gallus gallus domesticus': 'Gallus gallus domesticus', 'gallus gallus': 'Gallus gallus domesticus',
    'sus scrofa': 'Sus scrofa', 'sus scrofa domesticus': 'Sus scrofa',
    'bos taurus': 'Bos taurus', 'capra hircus': 'Capra hircus',
    'oryctolagus cuniculus': 'Oryctolagus cuniculus',
    'macropodidae': 'Macropodidae', 'turtle': 'Testudines',
    'rhizosphere of helianthus annuus': 'Helianthus annuus',
}
ENV_HOST = {'p-trap', 'u-bend', 'environmental', 'environment', 'water', 'sink', 'drain'}

COUNTRY_MAP = {'Viet Nam': 'Vietnam', 'Czech Republic': 'Czechia'}

DATE_RE = re.compile(r'^\d{4}(-\d{2}(-\d{2})?)?$')
TODAY = datetime.date.today().isoformat()
MIN_YEAR = 1950  # earlier dates in this release are typos (e.g. 1905 inside a 1985 series)

# Coarse body-site / source grouping over the free-text isolation_source field.
SAMPLE_GROUPS = [
    ('Respiratory', ('sputum', 'respirat', 'bronch', 'bal', 'trache', 'lung', 'nasal', 'nasopharyn',
                     'throat', 'pharyn', 'endotracheal', 'ett', 'oropharyn')),
    ('Urine / urinary tract', ('urine', 'urinary', 'catheter tip urine', 'foley')),
    ('Blood / sterile site', ('blood', 'bacterem', 'septic', 'csf', 'cerebrospinal', 'pleural',
                              'peritoneal', 'ascit', 'bone', 'joint', 'synovial')),
    ('Wound / skin / soft tissue', ('wound', 'abscess', 'skin', 'tissue', 'burn', 'ulcer', 'pus',
                                    'soft tissue', 'groin', 'axilla', 'toe', 'foot')),
    ('Ear / eye', ('ear', 'otit', 'aural', 'eye', 'ocular', 'cornea', 'conjunctiv', 'contact lens')),
    ('Gastrointestinal / rectal', ('rectal', 'stool', 'faec', 'fecal', 'perianal', 'gastro',
                                   'intestin', 'colon', 'bile', 'liver')),
    ('Device / catheter', ('catheter', 'device', 'implant', 'line tip', 'drain tip', 'prosthe')),
    ('Environmental / water', ('environment', 'water', 'sink', 'drain', 'p-trap', 'u-bend', 'soil',
                               'sewage', 'effluent', 'surface', 'hospital', 'icu',
                               'intensive care unit', 'tap', 'shower', 'plumbing', 'food', 'plant')),
]
CARBAPENEMASE_FAMILIES = ('blaVIM', 'blaIMP', 'blaNDM', 'blaKPC', 'blaGES', 'blaSPM', 'blaAIM', 'blaFIM')


def sample_group(src):
    s = src.lower()
    for label, keys in SAMPLE_GROUPS:
        if any(k in s for k in keys):
            return label
    return 'Other / unspecified'


def carbapenemases(genotypes):
    hits = [g.strip() for g in genotypes.split(',')
            if g.strip().startswith(CARBAPENEMASE_FAMILIES) and 'PARTIAL' not in g]
    return '; '.join(sorted(set(hits)))
ASM_RE = re.compile(r'^GCA_\d{9}\.\d+$')
RUN_RE = re.compile(r'^[SED]RR\d+$')


def present(v):
    return v.strip().lower() not in MISSING


def norm_host(h):
    k = h.strip().lower()
    if k in HOST_MAP:
        return HOST_MAP[k]
    if k in ENV_HOST:
        return 'Environment (no host)'
    return None


def load_assemblies():
    out = {}
    with open(ASM_TSV, encoding='utf-8') as fh:
        next(fh)
        header = next(fh).lstrip('#').rstrip('\n').split('\t')
        for line in fh:
            r = dict(zip(header, line.rstrip('\n').split('\t')))
            out[r['assembly_accession']] = r
    return out


def load_ena():
    out = {}
    with open(ENA_TSV, encoding='utf-8') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['fastq_bytes'] and r['fastq_ftp']:
                out[r['run_accession']] = r
    return out


def head_size(url):
    req = urllib.request.Request(url, method='HEAD')
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=60) as resp:
                return int(resp.headers['Content-Length'])
        except Exception:
            time.sleep(2 ** attempt)  # NCBI throttles bursts; back off and retry
    return None


def fetch_fasta_sizes(urls):
    cache = json.load(open(FASTA_CACHE)) if os.path.exists(FASTA_CACHE) else {}
    todo = [u for u in urls if cache.get(u) is None]
    print(f'FASTA HEAD requests: {len(todo)} to do, {len(urls) - len(todo)} cached', flush=True)
    with ThreadPoolExecutor(max_workers=6) as ex:
        for i, (u, size) in enumerate(zip(todo, ex.map(head_size, todo)), 1):
            cache[u] = size
            if i % 1000 == 0:
                print(f'  {i}/{len(todo)}', flush=True)
                json.dump(cache, open(FASTA_CACHE, 'w'))
    json.dump(cache, open(FASTA_CACHE, 'w'))
    return cache


def main():
    rows = list(csv.DictReader(open(PDG_TSV, encoding='utf-8'), delimiter='\t'))
    asm = load_assemblies()
    ena = load_ena()
    print(f'PDG isolates: {len(rows)}; live GenBank assemblies: {len(asm)}; ENA runs w/ FASTQ: {len(ena)}')

    # "Study sample size" = isolates in the same BioProject within this PDG release.
    project_n = Counter(r['bioproject_acc'] for r in rows if r['bioproject_acc'].startswith('PRJ'))

    excluded = []
    keep = []
    for r in rows:
        reason = None
        if not ASM_RE.match(r['asm_acc']):
            reason = 'no GenBank assembly accession'
        elif r['asm_acc'] not in asm or asm[r['asm_acc']]['version_status'] != 'latest':
            reason = 'assembly not live/latest in GenBank'
        elif not RUN_RE.match(r['Run']):
            reason = 'no SRA run (no FASTQ)'
        elif r['Run'] not in ena:
            reason = 'FASTQ not listed in ENA'
        elif not DATE_RE.match(r['collection_date'].strip()):
            reason = 'collection date missing/non-ISO'
        elif int(r['collection_date'][:4]) < MIN_YEAR:
            reason = f'collection date implausible (before {MIN_YEAR})'
        elif r['collection_date'].strip()[:len(TODAY)] > TODAY:
            reason = 'collection date in the future'
        elif not present(r['geo_loc_name']):
            reason = 'country missing'
        elif not present(r['isolation_source']):
            reason = 'sample type missing'
        elif norm_host(r['host']) is None:
            reason = 'host missing/unrecognised'
        elif not present(r['AMR_genotypes']):
            reason = 'no AMRFinderPlus result'
        if reason:
            excluded.append((r['target_acc'], r['biosample_acc'], r['asm_acc'], reason))
        else:
            keep.append(r)
    print(f'Candidates after metadata checks: {len(keep)}')

    def fasta_url(a):
        p = asm[a]['ftp_path'].rstrip('/')
        return f'{p}/{p.rsplit("/", 1)[1]}_genomic.fna.gz'

    sizes = fetch_fasta_sizes(sorted({fasta_url(r['asm_acc']) for r in keep}))

    out = []
    for r in keep:
        url = fasta_url(r['asm_acc'])
        fa = sizes.get(url)
        if not fa:
            excluded.append((r['target_acc'], r['biosample_acc'], r['asm_acc'], 'FASTA file not retrievable'))
            continue
        e = ena[r['Run']]
        fq_bytes = [int(b) for b in e['fastq_bytes'].split(';') if b]
        fq_files = e['fastq_ftp'].split(';')
        a = asm[r['asm_acc']]
        geo = r['geo_loc_name'].strip()
        country = COUNTRY_MAP.get(geo.split(':')[0].strip(), geo.split(':')[0].strip())
        locality = geo.split(':', 1)[1].strip() if ':' in geo else ''
        out.append({
            'pdg_isolate_acc': r['target_acc'],
            'biosample_acc': r['biosample_acc'],
            'bioproject_acc': r['bioproject_acc'],
            'study_sample_size': project_n.get(r['bioproject_acc'], ''),
            'strain': r['strain'] if present(r['strain']) else '',
            'organism': 'Pseudomonas aeruginosa',
            'sample_type': r['isolation_source'].strip(),
            'sample_type_group': sample_group(r['isolation_source']),
            'epi_type': r['epi_type'] if present(r['epi_type']) else '',
            'organism_of_origin': norm_host(r['host']),
            'host_as_submitted': r['host'].strip(),
            'country': country,
            'location': locality,
            'geo_loc_name': geo,
            'lat_lon': r['lat_lon'] if present(r['lat_lon']) else '',
            'collection_date': r['collection_date'].strip(),
            'collection_year': r['collection_date'].strip()[:4],
            'collection_date_precision': {4: 'year', 7: 'month', 10: 'day'}[len(r['collection_date'].strip())],
            'genome_assembly_acc': r['asm_acc'],
            'assembly_level': a['assembly_level'],
            'genome_size_bp': a['genome_size'],
            'gc_percent': a['gc_percent'][:5],
            'contig_count': a['contig_count'],
            'contig_n50': r['asm_stats_contig_n50'],
            'sequencing_platform': r['Platform'],
            'sra_run_acc': r['Run'],
            'amr_gene_count': r['number_amr_genes'],
            'resistance_genes': r['AMR_genotypes'].replace(',', '; '),
            'acquired_carbapenemase_genes': carbapenemases(r['AMR_genotypes']),
            'fasta_file': url.rsplit('/', 1)[1],
            'fasta_size_bytes': fa,
            'fasta_size_MB': round(fa / 1e6, 2),
            'fastq_file_count': len(fq_files),
            'fastq_size_bytes': sum(fq_bytes),
            'fastq_size_MB': round(sum(fq_bytes) / 1e6, 2),
            'fasta_url': url,
            'fastq_urls': '; '.join('https://' + f for f in fq_files),
        })

    out.sort(key=lambda d: (d['country'], d['collection_date'], d['biosample_acc']))
    with open(OUT_CSV, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    with open(EXCL_CSV, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['pdg_isolate_acc', 'biosample_acc', 'asm_acc', 'exclusion_reason'])
        w.writerows(excluded)

    print(f'Written {len(out)} isolates -> {OUT_CSV}')
    print('Exclusion reasons:', Counter(x[3] for x in excluded).most_common())
    by_c = Counter(d['country'] for d in out)
    print(f'{len(by_c)} countries:', by_c.most_common())
    print('Hosts:', Counter(d['organism_of_origin'] for d in out).most_common())


if __name__ == '__main__':
    sys.exit(main())
