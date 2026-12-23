#!/usr/bin/env python3
"""Stage 10 - join every stage into one master metadata table.

One row per isolate: the curated NCBI metadata, the assembly statistics this pipeline
computed, the species verification, completeness, sequence type, the locally re-run AMR
genotype, the dereplication cluster and the mapping result.

Columns produced here are computed by THIS pipeline; columns carried over from the
source dataset keep their original names so the two are never confused.

Usage:  python3 10_master_table.py <metadata.csv> <results_dir> <output.csv>
"""
import csv
import os
import sys
from collections import Counter


def read_tsv(path, key='isolate_id'):
    if not os.path.exists(path):
        print(f'  (missing, skipped) {os.path.basename(path)}')
        return {}
    with open(path, encoding='utf-8') as fh:
        rows = {r[key]: r for r in csv.DictReader(fh, delimiter='\t')}
    print(f'  {len(rows):6d}  {os.path.basename(path)}')
    return rows


def main():
    meta_csv, results, out_csv = sys.argv[1], sys.argv[2], sys.argv[3]

    print('inputs:')
    qc = read_tsv(os.path.join(results, 'qc_status.tsv'))
    mlst = read_tsv(os.path.join(results, 'mlst.tsv'))
    amr = read_tsv(os.path.join(results, 'amr_by_isolate.tsv'))
    derep = read_tsv(os.path.join(results, 'dereplication.tsv'))
    mapping = read_tsv(os.path.join(results, 'mapping_summary.tsv'))

    with open(meta_csv, encoding='utf-8') as fh:
        source = list(csv.DictReader(fh))
    print(f'  {len(source):6d}  {os.path.basename(meta_csv)} (source metadata)')

    # Source columns worth carrying into the master table.
    carry = ['pdg_isolate_acc', 'biosample_acc', 'bioproject_acc', 'strain',
             'sample_type', 'sample_type_group', 'epi_type', 'organism_of_origin',
             'country', 'location', 'lat_lon', 'collection_date', 'collection_year',
             'collection_date_precision', 'genome_assembly_acc', 'sra_run_acc',
             'resistance_genes', 'fasta_file']

    fields = (['isolate_id'] + [c for c in carry if c != 'pdg_isolate_acc'] +
              # --- computed by this pipeline ---
              ['qc_status', 'qc_failures', 'completeness_status',
               'genome_size_bp_quast', 'gc_percent_quast', 'n_contigs', 'largest_contig',
               'n50', 'l50', 'ns_per_100kbp',
               'completeness', 'contamination', 'coding_density',
               'species_call', 'closest_reference', 'ani_percent',
               'mlst_st', 'mlst_alleles',
               'amr_gene_count_local', 'amr_genes_local', 'point_mutations',
               'carbapenemases_local', 'esbl_genes_local',
               'n_stress_genes', 'n_virulence_genes',
               'mash_cluster', 'cluster_size', 'is_representative', 'cluster_representative',
               'variants_vs_PAO1'])

    rows = []
    for s in source:
        iso = s['pdg_isolate_acc']
        q, m, a = qc.get(iso, {}), mlst.get(iso, {}), amr.get(iso, {})
        d, p = derep.get(iso, {}), mapping.get(iso, {})
        row = {'isolate_id': iso}
        row.update({c: s.get(c, '') for c in carry if c != 'pdg_isolate_acc'})
        row.update({
            'qc_status': q.get('qc_status', 'not_analysed'),
            'qc_failures': q.get('qc_failures', ''),
            'completeness_status': q.get('completeness_status', ''),
            'genome_size_bp_quast': q.get('genome_size_bp', ''),
            'gc_percent_quast': q.get('gc_percent', ''),
            'n_contigs': q.get('n_contigs', ''),
            'largest_contig': q.get('largest_contig', ''),
            'n50': q.get('n50', ''),
            'l50': q.get('l50', ''),
            'ns_per_100kbp': q.get('ns_per_100kbp', ''),
            'completeness': q.get('completeness', ''),
            'contamination': q.get('contamination', ''),
            'coding_density': q.get('coding_density', ''),
            'species_call': q.get('species_call', ''),
            'closest_reference': q.get('closest_reference', ''),
            'ani_percent': q.get('ani_percent', ''),
            'mlst_st': m.get('mlst_st', ''),
            'mlst_alleles': m.get('mlst_alleles', ''),
            'amr_gene_count_local': a.get('n_amr_genes', ''),
            'amr_genes_local': a.get('amr_genes', ''),
            'point_mutations': a.get('point_mutations', ''),
            'carbapenemases_local': a.get('carbapenemases', ''),
            'esbl_genes_local': a.get('esbl_genes', ''),
            'n_stress_genes': a.get('n_stress_genes', ''),
            'n_virulence_genes': a.get('n_virulence_genes', ''),
            'mash_cluster': d.get('mash_cluster', ''),
            'cluster_size': d.get('cluster_size', ''),
            'is_representative': d.get('is_representative', ''),
            'cluster_representative': d.get('cluster_representative', ''),
            'variants_vs_PAO1': p.get('variants_vs_PAO1', ''),
        })
        rows.append(row)

    with open(out_csv, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

    print(f'\n{len(rows)} isolates x {len(fields)} columns -> {out_csv}')

    # ------------------------------------------------------------------ summary
    npass = sum(1 for r in rows if r['qc_status'] == 'PASS')
    nprov = sum(1 for r in rows if r['qc_status'] == 'PASS_PROVISIONAL')
    reps = sum(1 for r in rows if r['is_representative'] == 'yes')
    print(f'QC PASS: {npass}   PASS_PROVISIONAL: {nprov}   representatives: {reps}')
    st = Counter(r['mlst_st'] for r in rows if r['mlst_st'] not in ('', 'unknown'))
    if st:
        print('top sequence types:', ', '.join(f'ST{k} ({v})' for k, v in st.most_common(10)))
    carb = Counter()
    for r in rows:
        for g in filter(None, (x.strip() for x in r['carbapenemases_local'].split(';'))):
            carb[g] += 1
    if carb:
        n = sum(1 for r in rows if r['carbapenemases_local'])
        print(f'carbapenemase-positive: {n} ({100 * n / len(rows):.1f}%)')
        print('  ', ', '.join(f'{k} ({v})' for k, v in carb.most_common(8)))

    # An AMR-analysis-ready subset: QC-passing, one genome per clone.
    # PASS_PROVISIONAL counts as passing here: it means every criterion that has been
    # measured passed and only CheckM2 completeness is still outstanding. Excluding it
    # would make this file empty until a ~20 h stage finishes, for no analytical gain -
    # the completeness_status column says exactly which rows are still provisional.
    ready = os.path.join(os.path.dirname(out_csv), 'amr_ready_dataset.csv')
    keep = [r for r in rows
            if r['qc_status'].startswith('PASS') and r['is_representative'] == 'yes']
    with open(ready, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(keep)
    print(f'\nAMR-ready subset (QC PASS + one per Mash cluster): {len(keep)} -> {ready}')


if __name__ == '__main__':
    main()
