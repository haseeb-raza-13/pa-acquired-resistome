"""Profile the finished isolate CSV: coverage, spread and file-size totals.

Usage:  python scripts/summarize_dataset.py
Writes a country breakdown to dataset_summary_by_country.csv and prints the rest.
"""
import csv
import os
from collections import Counter, defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN_CSV = os.path.join(ROOT, 'P_aeruginosa_global_isolates.csv')
OUT_CSV = os.path.join(ROOT, 'dataset_summary_by_country.csv')

# UN M49 regions, limited to the countries this dataset actually contains.
REGION = {
    'USA': 'Americas', 'Canada': 'Americas', 'Mexico': 'Americas', 'Colombia': 'Americas',
    'Chile': 'Americas', 'Bolivia': 'Americas', 'Argentina': 'Americas', 'Paraguay': 'Americas',
    'Brazil': 'Americas', 'Haiti': 'Americas', 'Nicaragua': 'Americas', 'Venezuela': 'Americas',
    'Ecuador': 'Americas', 'Peru': 'Americas', 'Guatemala': 'Americas', 'Honduras': 'Americas',
    'Costa Rica': 'Americas', 'Panama': 'Americas', 'Uruguay': 'Americas', 'Cuba': 'Americas',
    'Dominican Republic': 'Americas', 'Greenland': 'Americas', 'Puerto Rico': 'Americas',
    'France': 'Europe', 'Spain': 'Europe', 'Germany': 'Europe', 'Norway': 'Europe',
    'Slovenia': 'Europe', 'Switzerland': 'Europe', 'Denmark': 'Europe', 'Belgium': 'Europe',
    'Sweden': 'Europe', 'United Kingdom': 'Europe', 'Portugal': 'Europe', 'Italy': 'Europe',
    'Croatia': 'Europe', 'Cyprus': 'Europe', 'Czechia': 'Europe', 'Netherlands': 'Europe',
    'Greece': 'Europe', 'Albania': 'Europe', 'Bulgaria': 'Europe', 'Lithuania': 'Europe',
    'Hungary': 'Europe', 'Russia': 'Europe', 'Romania': 'Europe', 'Poland': 'Europe',
    'Ireland': 'Europe', 'Austria': 'Europe', 'Finland': 'Europe', 'Serbia': 'Europe',
    'Slovakia': 'Europe', 'Estonia': 'Europe', 'Latvia': 'Europe', 'Iceland': 'Europe',
    'Luxembourg': 'Europe', 'Malta': 'Europe', 'Ukraine': 'Europe', 'Belarus': 'Europe',
    'China': 'Asia', 'Japan': 'Asia', 'Singapore': 'Asia', 'India': 'Asia', 'Turkey': 'Asia',
    'Israel': 'Asia', 'Saudi Arabia': 'Asia', 'Lebanon': 'Asia', 'Thailand': 'Asia',
    'Bangladesh': 'Asia', 'Iraq': 'Asia', 'Qatar': 'Asia', 'Myanmar': 'Asia',
    'Vietnam': 'Asia', 'Philippines': 'Asia', 'Pakistan': 'Asia', 'South Korea': 'Asia',
    'Taiwan': 'Asia', 'Malaysia': 'Asia', 'United Arab Emirates': 'Asia', 'Iran': 'Asia',
    'Indonesia': 'Asia', 'Nepal': 'Asia', 'Sri Lanka': 'Asia', 'Jordan': 'Asia',
    'Kuwait': 'Asia', 'Oman': 'Asia', 'Kazakhstan': 'Asia', 'Cambodia': 'Asia',
    'Egypt': 'Africa', 'Ethiopia': 'Africa', 'Ghana': 'Africa', 'Nigeria': 'Africa',
    'Burkina Faso': 'Africa', 'Algeria': 'Africa', 'Gambia': 'Africa', 'Kenya': 'Africa',
    'South Africa': 'Africa', 'Tanzania': 'Africa', 'Uganda': 'Africa', 'Morocco': 'Africa',
    'Tunisia': 'Africa', 'Senegal': 'Africa', 'Malawi': 'Africa', 'Zambia': 'Africa',
    'Australia': 'Oceania', 'Fiji': 'Oceania', 'New Zealand': 'Oceania',
    'Papua New Guinea': 'Oceania', 'New Caledonia': 'Oceania',
}

# Acquired carbapenemase families worth counting separately (blaPDC/blaOXA-50-like
# are intrinsic to P. aeruginosa and deliberately excluded here).
CARBAPENEMASE = ('blaVIM', 'blaIMP', 'blaNDM', 'blaKPC', 'blaGES', 'blaSPM', 'blaAIM', 'blaFIM')
ESBL = ('blaCTX-M', 'blaPER', 'blaVEB', 'blaSHV', 'blaTEM', 'blaGES')


def main():
    rows = list(csv.DictReader(open(IN_CSV, encoding='utf-8')))
    n = len(rows)
    print(f'Isolates: {n}')

    unknown = sorted({r['country'] for r in rows} - REGION.keys())
    if unknown:
        print('!! country missing from REGION map:', unknown)

    by_country = defaultdict(list)
    for r in rows:
        by_country[r['country']].append(r)

    def gene_hit(r, fams):
        genes = [g.strip() for g in r['resistance_genes'].split(';')]
        return any(g.startswith(f) for g in genes for f in fams)

    with open(OUT_CSV, 'w', newline='', encoding='utf-8') as fh:
        w = csv.writer(fh)
        w.writerow(['country', 'region', 'isolates', 'pct_of_dataset', 'first_year', 'last_year',
                    'human_isolates', 'clinical_isolates', 'carbapenemase_positive',
                    'pct_carbapenemase', 'median_amr_genes', 'total_fasta_GB', 'total_fastq_GB'])
        for c, rs in sorted(by_country.items(), key=lambda kv: (-len(kv[1]), kv[0])):
            years = sorted(r['collection_year'] for r in rs)
            amr = sorted(int(r['amr_gene_count']) for r in rs)
            carb = sum(1 for r in rs if gene_hit(r, CARBAPENEMASE))
            w.writerow([
                c, REGION.get(c, 'Unassigned'), len(rs), round(100 * len(rs) / n, 2),
                years[0], years[-1],
                sum(1 for r in rs if r['organism_of_origin'] == 'Homo sapiens'),
                sum(1 for r in rs if r['epi_type'] == 'clinical'),
                carb, round(100 * carb / len(rs), 1), amr[len(amr) // 2],
                round(sum(int(r['fasta_size_bytes']) for r in rs) / 1e9, 2),
                round(sum(int(r['fastq_size_bytes']) for r in rs) / 1e9, 2),
            ])
    print(f'Country breakdown -> {OUT_CSV}')

    reg = Counter(REGION.get(r['country'], 'Unassigned') for r in rows)
    print('\nRegions:', reg.most_common())
    print('Countries:', len(by_country))
    yrs = sorted(r['collection_year'] for r in rows)
    print(f'Collection years: {yrs[0]}-{yrs[-1]}')
    print('Top years:', Counter(yrs).most_common(8))
    print('Hosts:', Counter(r['organism_of_origin'] for r in rows).most_common())
    print('Epi type:', Counter(r['epi_type'] for r in rows).most_common())
    print('Top sample types:', Counter(r['sample_type'].lower() for r in rows).most_common(15))
    print('Assembly level:', Counter(r['assembly_level'] for r in rows).most_common())
    print('Platform:', Counter(r['sequencing_platform'] for r in rows).most_common(6))

    carb = sum(1 for r in rows if gene_hit(r, CARBAPENEMASE))
    esbl = sum(1 for r in rows if gene_hit(r, ESBL))
    print(f'\nAcquired carbapenemase positive: {carb} ({100 * carb / n:.1f}%)')
    print(f'ESBL-family positive: {esbl} ({100 * esbl / n:.1f}%)')
    fam = Counter()
    for r in rows:
        for g in r['resistance_genes'].split(';'):
            g = g.strip()
            for f in CARBAPENEMASE:
                if g.startswith(f):
                    fam[g] += 1
    print('Top carbapenemase alleles:', fam.most_common(15))

    amr = sorted(int(r['amr_gene_count']) for r in rows)
    print(f'AMR genes per isolate: min {amr[0]}, median {amr[len(amr) // 2]}, max {amr[-1]}')
    gl = sorted(int(r['genome_size_bp']) for r in rows)
    print(f'Genome size bp: min {gl[0]:,}, median {gl[len(gl) // 2]:,}, max {gl[-1]:,}')
    fa = sum(int(r['fasta_size_bytes']) for r in rows)
    fq = sum(int(r['fastq_size_bytes']) for r in rows)
    print(f'Total FASTA: {fa / 1e9:.1f} GB; total FASTQ: {fq / 1e12:.2f} TB')


if __name__ == '__main__':
    main()
