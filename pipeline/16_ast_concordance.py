#!/usr/bin/env python3
"""Stage 16 - genotype vs measured phenotype, kept strictly separate.

Everything else in this pipeline is GENOTYPE: a determinant was found in an assembly.
That is not the same claim as "this isolate is resistant". 104 isolates in the
collection carry submitter-reported AST results in the NCBI Pathogen Detection table,
which is enough to ask how often the genotype and the laboratory agree.

The comparison is deliberately narrow and reported as counts, not as a validated
predictor. n=104 is a spot-check, not a validation study, and AST methods and
breakpoints differ between submitting laboratories.

For each drug the isolate is called genotype-positive if it carries a determinant that
AMRFinderPlus assigns to that drug class; phenotype-positive if the submitted AST says
R (I is counted separately, never merged into R).

Outputs
  ast_phenotypes.tsv           the raw submitted AST, one row per isolate/drug
  ast_concordance.tsv          per drug: TP/FP/FN/TN, sensitivity, specificity
  ast_concordance_report.txt   readable digest with the caveats attached

Usage:  python3 16_ast_concordance.py <results_dir> <PDG_metadata.tsv>
"""
import csv
import importlib.util
import os
import sys
from collections import defaultdict

csv.field_size_limit(10 ** 9)

# Drug -> the AMRFinderPlus Class values that speak to that drug. Taken from the
# tool's own class vocabulary; no new resistance claims are introduced here.
DRUG_TO_CLASS = {
    'amikacin': {'AMINOGLYCOSIDE'},
    'gentamicin': {'AMINOGLYCOSIDE'},
    'tobramycin': {'AMINOGLYCOSIDE'},
    'ciprofloxacin': {'QUINOLONE'},
    'levofloxacin': {'QUINOLONE'},
    'meropenem': {'CARBAPENEM', 'BETA-LACTAM'},
    'imipenem': {'CARBAPENEM', 'BETA-LACTAM'},
    'ceftazidime': {'CEPHALOSPORIN', 'BETA-LACTAM'},
    'cefepime': {'CEPHALOSPORIN', 'BETA-LACTAM'},
    'piperacillin': {'BETA-LACTAM'},
    'aztreonam': {'MONOBACTAM', 'BETA-LACTAM'},
    'colistin': {'COLISTIN', 'POLYMYXIN'},
}

# Drugs where a genotype-based call is known to be unreliable in this species and the
# concordance numbers must not be read as predictor performance.
UNRELIABLE = {
    'colistin': 'polymyxin resistance is chromosomal (pmrAB/phoPQ/parRS); '
                'acquired determinants are rare and poorly captured',
    'meropenem': 'carbapenem resistance is often porin loss (oprD) plus efflux, '
                 'not an acquired carbapenemase',
    'imipenem': 'same as meropenem - oprD loss dominates',
    'ceftazidime': 'commonly AmpC (blaPDC) derepression, a regulatory change '
                   'rather than gene acquisition',
    'cefepime': 'same as ceftazidime',
    'piperacillin': 'multiple overlapping mechanisms including AmpC and efflux',
}


def main():
    results, pdg_tsv = sys.argv[1], sys.argv[2]

    # ------------------------------------------------------------------ phenotypes
    ast = defaultdict(dict)
    if os.path.exists(pdg_tsv):
        with open(pdg_tsv, encoding='utf-8') as fh:
            for r in csv.DictReader(fh, delimiter='\t'):
                raw = (r.get('AST_phenotypes') or '').strip()
                if not raw or raw == 'NULL':
                    continue
                for item in raw.split(','):
                    if '=' not in item:
                        continue
                    drug, call = item.split('=', 1)
                    ast[r['target_acc']][drug.strip().lower()] = call.strip().upper()
    else:
        sys.exit(f'PDG metadata not found: {pdg_tsv}')
    print(f'isolates with submitted AST: {len(ast)}')

    # ------------------------------------------------------------------ genotypes
    prof_path = os.path.join(results, 'amr_isolate_profiles.tsv')
    long_path = os.path.join(results, 'amr_master_long.tsv')
    if not os.path.exists(long_path):
        sys.exit('amr_master_long.tsv missing - run stage 12 first')

    # Intrinsic determinants must be excluded. P. aeruginosa carries blaPDC, an
    # OXA-50-family oxacillinase, aph(3')-IIb, fosA, catB7 and the mex/opr efflux
    # systems in its core genome. Counting them makes EVERY isolate genotype-positive
    # for beta-lactams and aminoglycosides, so specificity collapses to zero and the
    # comparison measures nothing. The regexes are imported from stage 12 so the two
    # stages cannot drift apart.
    spec = importlib.util.spec_from_file_location(
        'amr_tables', os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                   '12_amr_tables.py'))
    amr_tables = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(amr_tables)
    intrinsic_rx = [amr_tables._COMPILED[g] for g in amr_tables.INTRINSIC_GROUPS
                    if g in amr_tables._COMPILED]

    def is_intrinsic(symbol):
        return any(rx.match(symbol) for rx in intrinsic_rx)

    classes_per_iso = defaultdict(set)
    n_skipped = 0
    with open(long_path, encoding='utf-8') as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['tool'] != 'AMRFinderPlus' or r['determinant_type'] not in (
                    'acquired_gene', 'point_mutation'):
                continue
            if is_intrinsic(r['determinant']):
                n_skipped += 1
                continue
            for c in (r['drug_class'] or '').split('/'):
                if c.strip():
                    classes_per_iso[r['isolate_id']].add(c.strip().upper())
    print(f'intrinsic determinant rows excluded from genotype calls: {n_skipped}')

    analysed = sorted(set(ast) & set(classes_per_iso))
    print(f'isolates with BOTH genotype and phenotype: {len(analysed)}')

    # ------------------------------------------------------------------ raw AST table
    with open(os.path.join(results, 'ast_phenotypes.tsv'), 'w', newline='',
              encoding='utf-8') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['isolate_id', 'antibiotic', 'ast_call', 'in_genomic_analysis'])
        for iso in sorted(ast):
            for drug, call in sorted(ast[iso].items()):
                w.writerow([iso, drug, call, 'yes' if iso in classes_per_iso else 'no'])

    # ------------------------------------------------------------------ concordance
    rows = []
    for drug, classes in DRUG_TO_CLASS.items():
        tp = fp = fn = tn = n_i = 0
        for iso in analysed:
            call = ast[iso].get(drug)
            if not call:
                continue
            if call == 'I':
                n_i += 1
                continue
            geno = bool(classes & classes_per_iso[iso])
            pheno = (call == 'R')
            if geno and pheno:
                tp += 1
            elif geno and not pheno:
                fp += 1
            elif not geno and pheno:
                fn += 1
            else:
                tn += 1
        n = tp + fp + fn + tn
        if not n:
            continue
        rows.append({
            'antibiotic': drug, 'n_isolates_tested': n, 'n_intermediate_excluded': n_i,
            'genotype_pos_pheno_R': tp, 'genotype_pos_pheno_S': fp,
            'genotype_neg_pheno_R': fn, 'genotype_neg_pheno_S': tn,
            'sensitivity_pct': round(100 * tp / (tp + fn), 1) if (tp + fn) else '',
            'specificity_pct': round(100 * tn / (tn + fp), 1) if (tn + fp) else '',
            'concordance_pct': round(100 * (tp + tn) / n, 1),
            'genotype_reliable_for_this_drug': 'no' if drug in UNRELIABLE else 'caution',
            'caveat': UNRELIABLE.get(drug, ''),
        })

    out = os.path.join(results, 'ast_concordance.tsv')
    if rows:
        with open(out, 'w', newline='', encoding='utf-8') as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t')
            w.writeheader()
            w.writerows(rows)
        print(f'{len(rows)} drugs compared -> {out}')

    # ------------------------------------------------------------------ report
    rep = os.path.join(results, 'ast_concordance_report.txt')
    with open(rep, 'w', encoding='utf-8') as fh:
        def out_line(s=''):
            print(s)
            fh.write(s + '\n')

        out_line('=' * 74)
        out_line('GENOTYPE vs MEASURED PHENOTYPE')
        out_line('=' * 74)
        out_line(f'Isolates with submitted AST results:      {len(ast)}')
        out_line(f'Of those, with genomic AMR results:       {len(analysed)}')
        out_line('')
        out_line('READ THIS BEFORE USING THE NUMBERS BELOW')
        out_line('  * This is a spot-check on a small, non-random subset, not a')
        out_line('    validation of genotypic prediction.')
        out_line('  * AST methods and breakpoints vary between submitting laboratories')
        out_line('    and were not harmonised.')
        out_line('  * Intermediate (I) results are excluded, never merged into R.')
        out_line('  * For several drugs the dominant mechanism in P. aeruginosa is')
        out_line('    chromosomal (porin loss, AmpC derepression, efflux upregulation),')
        out_line('    which gene detection cannot see. Low sensitivity there reflects')
        out_line('    the biology, not a failure of the assembly.')
        out_line('')
        if rows:
            out_line(f"{'antibiotic':<14}{'n':>5}{'sens%':>8}{'spec%':>8}{'conc%':>8}  note")
            for r in sorted(rows, key=lambda x: -x['n_isolates_tested']):
                note = 'chromosomal mechanism dominates' if r['antibiotic'] in UNRELIABLE else ''
                out_line(f"{r['antibiotic']:<14}{r['n_isolates_tested']:>5}"
                         f"{str(r['sensitivity_pct']):>8}{str(r['specificity_pct']):>8}"
                         f"{str(r['concordance_pct']):>8}  {note}")
        else:
            out_line('No overlapping isolates to compare.')
    print(f'report -> {rep}')


if __name__ == '__main__':
    main()
