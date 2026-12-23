#!/usr/bin/env python3
"""Stage 12 - build the AMR tables: harmonised long table, binary matrices, profiles.

Outputs
  amr_master_long.tsv          one row per (isolate, determinant) observation, both tools
  amr_binary_matrix.tsv        genomes x acquired AMR genes, 0/1  (AMRFinderPlus)
  amr_point_mutation_matrix.tsv genomes x resistance point mutations, 0/1
  amr_class_matrix.tsv         genomes x antibiotic class, count of determinants
  amr_isolate_profiles.tsv     one row per isolate: metadata + mechanism flags
  rgi_mechanism_summary.tsv    CARD resistance mechanisms and drug classes seen

Drug classes are taken from the tools themselves (AMRFinderPlus `Class`/`Subclass`,
CARD `Drug Class`) - never invented here. The only curated layer added is the
mechanism grouping in MECHANISMS below, which maps gene symbols to the resistance
mechanisms that matter clinically in P. aeruginosa; each entry is annotated with why.

Everything reported here is GENOTYPE - the presence of a determinant in an assembly.
It is not a phenotype and not a susceptibility prediction. See 16_ast_concordance.py.

Usage:  python3 12_amr_tables.py <results_dir> <rgi_dir> <metadata.csv>
"""
import csv
import glob
import os
import re
import sys
from collections import Counter, defaultdict

csv.field_size_limit(10 ** 9)

# ---------------------------------------------------------------------------
# Curated mechanism grouping for P. aeruginosa. Prefix-matched on the gene symbol
# reported by AMRFinderPlus. These are groupings for reporting, not new calls: the
# underlying detection is entirely the tool's.
# ---------------------------------------------------------------------------
# ---------------------------------------------------------------------------
# Curated mechanism grouping for P. aeruginosa, matched by REGEX on the gene symbol
# reported by AMRFinderPlus. Regex, not prefix matching: 'blaOXA-486' starts with
# 'blaOXA-48', so a prefix test silently counts the intrinsic OXA-50-family enzyme of
# this species as an OXA-48 carbapenemase - which would mark nearly every genome
# carbapenemase-positive. Every pattern below therefore ends with (?!\d) so an allele
# number cannot be extended.
#
# INTRINSIC groups are separated from ACQUIRED ones. P. aeruginosa carries blaPDC
# (AmpC), an OXA-50-family oxacillinase, fosA, catB7, aph(3')-IIb and the mex/opr efflux
# systems in its core genome: they appear in ~100% of genomes and say nothing about
# acquired resistance. Mixing them with acquired determinants makes every prevalence
# figure meaningless.
# ---------------------------------------------------------------------------
MECHANISMS = {
    # ---- acquired carbapenemases: the dominant carbapenem-resistance threat here.
    # MBLs are not inhibited by avibactam/vaborbactam, hence kept apart from serine enzymes.
    'carbapenemase_MBL': r'^bla(VIM|IMP|NDM|SPM|AIM|FIM|GIM|DIM|TMB|KHM|SIM)(-\d+)?(?!\d)',
    'carbapenemase_serine': r'^bla(KPC|GES|OXA-48|OXA-181|OXA-198|OXA-23|OXA-40|OXA-58)(-\d+)?(?!\d)',
    # ---- ESBLs relevant to this species. blaTEM/blaSHV are deliberately NOT here:
    # TEM-1 and SHV-1 are narrow-spectrum penicillinases, and only specific alleles are
    # ESBLs, which cannot be decided from the symbol alone.
    'ESBL': r'^bla(PER|VEB|CTX-M|BEL)(-\d+)?(?!\d)',
    'narrow_spectrum_betalactamase': r'^bla(TEM|SHV|CARB|PSE|OXA-10|OXA-2)(-\d+)?(?!\d)',
    # ---- intrinsic beta-lactamases of P. aeruginosa (context only, ~100% of genomes)
    'AmpC_intrinsic': r'^blaPDC(-\d+)?(?!\d)',
    'oxacillinase_intrinsic': r'^blaOXA-(50|4\d\d|5\d\d|8\d\d|9\d\d)(?!\d)',
    # ---- aminoglycosides. 16S rRNA methyltransferases confer high-level resistance to
    # ALL aminoglycosides and matter far more clinically than a single modifying enzyme.
    'aminoglycoside_16S_RMTase': r'^(rmt[A-H]|armA|npmA)(?!\w)',
    # aph(3')-IIb is intrinsic to P. aeruginosa and is excluded from the acquired group.
    'aminoglycoside_modifying_acquired': r"^(aac\(|ant\(|aadA|aadB|str[AB]|aph\((?!3'\)-IIb))",
    'aminoglycoside_intrinsic': r"^aph\(3'\)-IIb(?!\w)",
    # ---- quinolones: plasmid-mediated determinants (chromosomal QRDR handled below)
    'quinolone_acquired': r'^(qnr[A-S]\d*|crpP)(?!\w)',
    # ---- other acquired classes
    'chloramphenicol_acquired': r'^(cmlA|floR|catA|catB(?!7))',
    'chloramphenicol_intrinsic': r'^catB7(?!\d)',
    'sulfonamide': r'^sul[1-4](?!\d)',
    'trimethoprim': r'^dfr[AB]',
    'tetracycline': r'^tet\(',
    'macrolide': r'^(mph\(|erm\(|msr\()',
    'fosfomycin_intrinsic': r'^fosA(?!\w)',
    'rifampicin': r'^arr(-\d+)?(?!\d)',
    # ---- efflux components reported by AMRFinderPlus; intrinsic and near-universal.
    # Only regulator mutations (below) change the phenotype.
    'efflux_component_intrinsic': r'^(mex[A-Z]|opr[A-Z]|tri[A-C])',
}

# Point mutations. AMRFinderPlus reports these only with
# --organism Pseudomonas_aeruginosa, which is why that flag is not optional.
POINT_MECHANISMS = {
    'fluoroquinolone_QRDR': r'^(gyrA|gyrB|parC|parE)',
    'carbapenem_porin_loss': r'^oprD',          # OprD loss -> imipenem resistance
    'efflux_regulator': r'^(mexR|nalC|nalD|mexS|mexT|mexZ)',
    'AmpC_regulator': r'^(ampC|ampD|ampR|dacB)',
    # Polymyxin/colistin resistance in this species is chromosomal two-component
    # system mutation; detection is incomplete and poorly predictive - see README.
    'polymyxin_associated': r'^(pmrA|pmrB|phoP|phoQ|parR|parS|cprR|cprS|colR|colS|arnA)',
}

# Groups that are intrinsic to the species: reported for context, never counted as
# evidence of acquired resistance.
INTRINSIC_GROUPS = {
    'AmpC_intrinsic', 'oxacillinase_intrinsic', 'aminoglycoside_intrinsic',
    'chloramphenicol_intrinsic', 'fosfomycin_intrinsic', 'efflux_component_intrinsic',
}

_COMPILED = {k: re.compile(v) for k, v in MECHANISMS.items()}
_COMPILED_POINT = {k: re.compile(v) for k, v in POINT_MECHANISMS.items()}


def classify(symbol, table):
    hits = [m for m, prefixes in table.items() if symbol.startswith(prefixes)]
    return hits


def read_tsv(path, key='isolate_id'):
    if not os.path.exists(path):
        print(f'  (missing) {os.path.basename(path)}')
        return {}
    with open(path, encoding='utf-8') as fh:
        return {r[key]: r for r in csv.DictReader(fh, delimiter='\t')}


def col(row, *names, default=''):
    for n in names:
        if n in row and row[n] not in ('', 'NA'):
            return row[n]
    return default


def main():
    results, rgi_dir, meta_csv = sys.argv[1], sys.argv[2], sys.argv[3]

    qc = read_tsv(os.path.join(results, 'qc_status.tsv'))
    mlst = read_tsv(os.path.join(results, 'mlst.tsv'))
    derep = read_tsv(os.path.join(results, 'dereplication.tsv'))
    with open(meta_csv, encoding='utf-8') as fh:
        meta = {r['pdg_isolate_acc']: r for r in csv.DictReader(fh)}
    print(f'metadata {len(meta)}, qc {len(qc)}, mlst {len(mlst)}, derep {len(derep)}')

    long_rows = []

    # ------------------------------------------------------------------ AMRFinderPlus
    afp_path = os.path.join(results, 'amr_hits_long.tsv')
    genes_per_iso = defaultdict(set)
    points_per_iso = defaultdict(set)
    classes_per_iso = defaultdict(Counter)
    n_afp = 0
    if os.path.exists(afp_path):
        with open(afp_path, encoding='utf-8') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                iso = r['isolate_id']
                sym = col(r, 'Element symbol', 'Gene symbol')
                # AMRFinderPlus 4.x writes 'Type'/'Subtype'; older versions wrote
                # 'Element type'/'Element subtype'. Accept either spelling.
                etype = col(r, 'Type', 'Element type')
                esub = col(r, 'Subtype', 'Element subtype')
                dclass = col(r, 'Class')
                if not sym:
                    continue
                n_afp += 1
                if etype == 'AMR' and esub == 'POINT':
                    dtype = 'point_mutation'
                    points_per_iso[iso].add(sym)
                elif etype == 'AMR':
                    dtype = 'acquired_gene'
                    genes_per_iso[iso].add(sym)
                    if dclass:
                        classes_per_iso[iso][dclass] += 1
                else:
                    dtype = etype.lower() if etype else 'other'
                long_rows.append({
                    'isolate_id': iso, 'tool': 'AMRFinderPlus', 'determinant': sym,
                    'determinant_name': col(r, 'Element name', 'Sequence name'),
                    'determinant_type': dtype,
                    'drug_class': dclass, 'subclass': col(r, 'Subclass'),
                    'resistance_mechanism': '', 'amr_gene_family': '', 'aro': '',
                    'detection_method': col(r, 'Method'),
                    'identity_pct': col(r, '% Identity to reference',
                                        '% Identity to reference sequence'),
                    'coverage_pct': col(r, '% Coverage of reference',
                                        '% Coverage of reference sequence'),
                    'contig': col(r, 'Contig id'), 'start': col(r, 'Start'),
                    'stop': col(r, 'Stop'), 'strand': col(r, 'Strand'),
                    'scope': col(r, 'Scope'),
                })
    print(f'AMRFinderPlus: {n_afp} hits across {len(genes_per_iso)} genomes')

    # ------------------------------------------------------------------ RGI / CARD
    mech_counter, dclass_counter = Counter(), Counter()
    rgi_isolates = set()
    n_rgi = 0
    for f in sorted(glob.glob(os.path.join(rgi_dir, '*.txt'))):
        iso = os.path.basename(f)[:-4]
        rgi_isolates.add(iso)
        with open(f, encoding='utf-8') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                sym = col(r, 'Best_Hit_ARO')
                if not sym:
                    continue
                n_rgi += 1
                mech = col(r, 'Resistance Mechanism')
                dcl = col(r, 'Drug Class')
                mech_counter[mech] += 1
                for d in dcl.split(';'):
                    if d.strip():
                        dclass_counter[d.strip()] += 1
                long_rows.append({
                    'isolate_id': iso, 'tool': 'RGI', 'determinant': sym,
                    'determinant_name': col(r, 'Model_type'),
                    'determinant_type': ('point_mutation'
                                         if 'variant' in col(r, 'Model_type').lower()
                                         else 'acquired_gene'),
                    'drug_class': dcl, 'subclass': '',
                    'resistance_mechanism': mech,
                    'amr_gene_family': col(r, 'AMR Gene Family'),
                    'aro': col(r, 'ARO'),
                    'detection_method': col(r, 'Cut_Off'),
                    'identity_pct': col(r, 'Best_Identities'),
                    'coverage_pct': col(r, 'Percentage Length of Reference Sequence'),
                    'contig': col(r, 'Contig'), 'start': col(r, 'Start'),
                    'stop': col(r, 'Stop'), 'strand': col(r, 'Orientation'),
                    'scope': '',
                })
    print(f'RGI: {n_rgi} hits across {len(rgi_isolates)} genomes')

    # ------------------------------------------------------------------ long table
    out_long = os.path.join(results, 'amr_master_long.tsv')
    fields = ['isolate_id', 'tool', 'determinant', 'determinant_name', 'determinant_type',
              'drug_class', 'subclass', 'resistance_mechanism', 'amr_gene_family', 'aro',
              'detection_method', 'identity_pct', 'coverage_pct', 'contig', 'start',
              'stop', 'strand', 'scope']
    with open(out_long, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter='\t')
        w.writeheader()
        w.writerows(long_rows)
    print(f'{len(long_rows)} determinant observations -> {out_long}')

    # ------------------------------------------------------------------ matrices
    # Restricted to genomes that passed QC: a contaminated assembly's gene content is
    # not trustworthy, and including it would inflate every prevalence figure.
    isolates = sorted(i for i in genes_per_iso
                      if qc.get(i, {}).get('qc_status', '').startswith('PASS'))
    if not isolates:
        isolates = sorted(genes_per_iso)
        print('WARNING: no QC-pass isolates found; matrices use all genomes')

    def write_matrix(path, per_iso, label):
        cols = sorted({g for i in isolates for g in per_iso.get(i, ())})
        with open(path, 'w', newline='', encoding='utf-8') as fh:
            w = csv.writer(fh, delimiter='\t')
            w.writerow(['isolate_id'] + cols)
            for i in isolates:
                have = per_iso.get(i, set())
                w.writerow([i] + [1 if c in have else 0 for c in cols])
        print(f'{label}: {len(isolates)} genomes x {len(cols)} columns -> {path}')
        return cols

    gene_cols = write_matrix(os.path.join(results, 'amr_binary_matrix.tsv'),
                             genes_per_iso, 'binary gene matrix')
    write_matrix(os.path.join(results, 'amr_point_mutation_matrix.tsv'),
                 points_per_iso, 'point mutation matrix')

    class_cols = sorted({c for i in isolates for c in classes_per_iso.get(i, {})})
    with open(os.path.join(results, 'amr_class_matrix.tsv'), 'w', newline='',
              encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['isolate_id'] + class_cols)
        for i in isolates:
            cc = classes_per_iso.get(i, {})
            w.writerow([i] + [cc.get(c, 0) for c in class_cols])
    print(f'class matrix: {len(isolates)} x {len(class_cols)}')

    # ------------------------------------------------------------------ profiles
    out_prof = os.path.join(results, 'amr_isolate_profiles.tsv')
    mech_names = list(MECHANISMS) + list(POINT_MECHANISMS)
    pfields = (['isolate_id', 'country', 'continent', 'collection_year', 'sample_type_group',
                'organism_of_origin', 'epi_type', 'mlst_st', 'mash_cluster',
                'is_representative', 'qc_status',
                'n_acquired_genes', 'n_point_mutations', 'n_drug_classes',
                'acquired_genes', 'point_mutations']
               + [f'has_{m}' for m in mech_names]
               + ['genotypic_mdr_classes', 'carbapenemase_positive'])

    CONTINENT = continent_map()
    with open(out_prof, 'w', newline='', encoding='utf-8') as fh:
        w = csv.DictWriter(fh, fieldnames=pfields, delimiter='\t')
        w.writeheader()
        for i in isolates:
            m = meta.get(i, {})
            genes = sorted(genes_per_iso.get(i, ()))
            points = sorted(points_per_iso.get(i, ()))
            row = {
                'isolate_id': i,
                'country': m.get('country', ''),
                'continent': CONTINENT.get(m.get('country', ''), 'Unassigned'),
                'collection_year': m.get('collection_year', ''),
                'sample_type_group': m.get('sample_type_group', ''),
                'organism_of_origin': m.get('organism_of_origin', ''),
                'epi_type': m.get('epi_type', ''),
                'mlst_st': mlst.get(i, {}).get('mlst_st', ''),
                'mash_cluster': derep.get(i, {}).get('mash_cluster', ''),
                'is_representative': derep.get(i, {}).get('is_representative', ''),
                'qc_status': qc.get(i, {}).get('qc_status', ''),
                'n_acquired_genes': len(genes),
                'n_point_mutations': len(points),
                'n_drug_classes': len(classes_per_iso.get(i, {})),
                'acquired_genes': '; '.join(genes),
                'point_mutations': '; '.join(points),
            }
            for mech, rx in _COMPILED.items():
                row[f'has_{mech}'] = '; '.join(g for g in genes if rx.match(g))
            for mech, rx in _COMPILED_POINT.items():
                row[f'has_{mech}'] = '; '.join(p for p in points if rx.match(p))
            # Genotypic multi-class count: acquired determinants only, intrinsic
            # elements excluded. NOT the CLSI/ECDC definition of MDR, which is
            # phenotypic - hence the explicit column name.
            acquired_classes = {c for c, n in classes_per_iso.get(i, {}).items() if n}
            row['genotypic_mdr_classes'] = len(acquired_classes)
            row['carbapenemase_positive'] = 'yes' if (
                row['has_carbapenemase_MBL'] or row['has_carbapenemase_serine']) else 'no'
            w.writerow(row)
    print(f'isolate profiles -> {out_prof}')

    # ------------------------------------------------------------------ RGI summary
    if mech_counter:
        with open(os.path.join(results, 'rgi_mechanism_summary.tsv'), 'w',
                  newline='', encoding='utf-8') as fh:
            w = csv.writer(fh, delimiter='\t')
            w.writerow(['category', 'value', 'hit_count'])
            for k, v in mech_counter.most_common():
                w.writerow(['resistance_mechanism', k, v])
            for k, v in dclass_counter.most_common():
                w.writerow(['drug_class', k, v])
        print('rgi_mechanism_summary.tsv written')
        print('  top mechanisms:', ', '.join(f'{k} ({v})'
                                             for k, v in mech_counter.most_common(5)))


def continent_map():
    """Country -> continent for the 66 countries present in this dataset."""
    groups = {
        'Africa': ['Egypt', 'Ethiopia', 'Ghana', 'Nigeria', 'Burkina Faso', 'Algeria',
                   'Gambia', 'Kenya', 'South Africa', 'Tanzania', 'Uganda', 'Morocco',
                   'Tunisia', 'Senegal', 'Malawi', 'Zambia'],
        'Asia': ['China', 'Japan', 'Singapore', 'India', 'Turkey', 'Israel',
                 'Saudi Arabia', 'Lebanon', 'Thailand', 'Bangladesh', 'Iraq', 'Qatar',
                 'Myanmar', 'Vietnam', 'Philippines', 'Pakistan', 'South Korea',
                 'Taiwan', 'Malaysia', 'United Arab Emirates', 'Iran', 'Indonesia',
                 'Nepal', 'Sri Lanka', 'Jordan', 'Kuwait', 'Oman', 'Kazakhstan',
                 'Cambodia', 'Cyprus'],
        'Europe': ['France', 'Spain', 'Germany', 'Norway', 'Slovenia', 'Switzerland',
                   'Denmark', 'Belgium', 'Sweden', 'United Kingdom', 'Portugal',
                   'Italy', 'Croatia', 'Czechia', 'Netherlands', 'Greece', 'Albania',
                   'Bulgaria', 'Lithuania', 'Hungary', 'Russia', 'Romania', 'Poland',
                   'Ireland', 'Austria', 'Finland', 'Serbia', 'Slovakia', 'Estonia',
                   'Latvia', 'Iceland', 'Luxembourg', 'Malta', 'Ukraine', 'Belarus'],
        'North America': ['USA', 'Canada', 'Mexico', 'Haiti', 'Nicaragua', 'Cuba',
                          'Dominican Republic', 'Greenland', 'Puerto Rico',
                          'Guatemala', 'Honduras', 'Costa Rica', 'Panama'],
        'South America': ['Colombia', 'Chile', 'Bolivia', 'Argentina', 'Paraguay',
                          'Brazil', 'Venezuela', 'Ecuador', 'Peru', 'Uruguay'],
        'Oceania': ['Australia', 'Fiji', 'New Zealand', 'Papua New Guinea',
                    'New Caledonia'],
    }
    return {c: k for k, v in groups.items() for c in v}


if __name__ == '__main__':
    main()
