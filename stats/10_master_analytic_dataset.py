#!/usr/bin/env python3
"""S10 - determinant classification lookup + clean master analytic dataset.

Two deliverables:

1. determinant_classification.csv
   A reproducible lookup assigning every distinct determinant detected in this collection
   to exactly one category:
       acquired_amr_gene
       intrinsic_resistance_determinant
       chromosomal_resistance_mutation
       non_amr_stress_determinant        (biocide / metal / heat tolerance, virulence)
       uncertain_unclassified
   The rule that produced each call, the supporting evidence, and a confidence level are
   recorded per determinant, so the classification can be audited and changed without
   re-running any genomics.

2. master_analytic_dataset (isolate-level + long format + acquired-only subset)
   Isolate metadata joined to classified determinants.

Design decisions that matter:

  * AMRFinderPlus is the primary source. RGI/CARD is attached as corroborating evidence
    only, and only where it exists (cluster representatives), never as a substitute.
  * Nothing is assumed acquired. "Acquired" is what remains after intrinsic determinants
    and chromosomal mutations are positively identified, and the basis for each exclusion
    is written down.
  * Curated knowledge is the primary rule; observed prevalence in this collection is
    recorded as corroboration, not as an override. A gene that is intrinsic to the
    species is intrinsic whether or not every assembly happened to yield a call for it.
"""
import csv
import os
import re
import sys
from collections import Counter, defaultdict

csv.field_size_limit(10 ** 9)

WIN   = os.environ.get("PA_PROJECT", ".")
RES   = os.path.join(WIN, "results")
SDATA = os.path.join(WIN, "stats", "outputs", "data")
WORK  = os.environ.get("PA_WORK", os.path.expanduser("~/pa_work"))
os.makedirs(SDATA, exist_ok=True)

# ===========================================================================
# CURATED INTRINSIC DETERMINANTS OF P. AERUGINOSA
#
# These are part of the species core genome. Detecting one says nothing about acquired
# resistance; counting them alongside blaVIM or blaNDM would make every genome look
# multi-resistant. Each entry records why it is here.
# ===========================================================================
INTRINSIC_RULES = [
    # (regex, gene_family_label, reason)
    (r"^blaPDC(-\d+[a-z]?)?$", "blaPDC",
     "chromosomal AmpC cephalosporinase of P. aeruginosa; present in the core genome"),
    (r"^blaOXA-(50|4\d\d|5\d\d|8\d\d|9\d\d)$", "blaOXA-50 family",
     "intrinsic class D oxacillinase (OXA-50 family) of P. aeruginosa"),
    (r"^fosA$", "fosA",
     "chromosomal fosfomycin-modifying enzyme; intrinsic in P. aeruginosa"),
    (r"^catB7$", "catB7",
     "chromosomal chloramphenicol acetyltransferase intrinsic to P. aeruginosa"),
    (r"^aph\(3'\)-IIb$", "aph(3')-IIb",
     "chromosomal aminoglycoside phosphotransferase intrinsic to P. aeruginosa"),
    (r"^mex[A-Z]+$", "mex efflux",
     "RND efflux pump component (mex family); core genome, constitutively present"),
    (r"^opr[A-Z]$", "opr efflux/porin",
     "outer-membrane efflux/porin component of intrinsic RND systems"),
    (r"^tri[ABC]$", "tri efflux",
     "triclosan efflux components; chromosomal"),
    # armR only, NOT armA. armR is the chromosomal antirepressor of MexR in this species;
    # armA is an acquired, usually plasmid-borne 16S rRNA methyltransferase conferring
    # high-level resistance to all aminoglycosides. "^arm[AR]$" captured both and put
    # armA in the intrinsic category, which is exactly the error this lookup exists to
    # prevent. The control assertions below now fail if it recurs.
    (r"^armR$|^amrAB", "amr efflux",
     "chromosomal multidrug efflux components"),
    (r"^PDC-\d+$", "blaPDC",
     "chromosomal AmpC cephalosporinase (alternative symbol form)"),
]
INTRINSIC_RX = [(re.compile(p), fam, why) for p, fam, why in INTRINSIC_RULES]

# Symbol patterns alone are brittle: the intrinsic OXA-50 family of this species spans
# blaOXA-50, -394..-397, -486..-491, -519, -676, -905 and more, and new alleles keep
# being named. Matching on numeric ranges would both miss alleles and wrongly capture
# acquired enzymes such as OXA-10 or OXA-198. AMRFinderPlus already states the family in
# its 'Element name' field, so that annotation is used as the authority instead.
INTRINSIC_NAME_RULES = [
    (r"OXA-50 family", "blaOXA-50 family",
     "AMRFinderPlus assigns this to the OXA-50 family, the intrinsic class D "
     "oxacillinase of P. aeruginosa"),
    (r"class D beta-lactamase OXA-50$", "blaOXA-50 family",
     "OXA-50 itself, prototype of the intrinsic P. aeruginosa oxacillinase family"),
    (r"(PDC family class C|class C beta-lactamase PDC)", "blaPDC",
     "AMRFinderPlus assigns this to the PDC family, the chromosomal AmpC "
     "cephalosporinase of P. aeruginosa"),
]
INTRINSIC_NAME_RX = [(re.compile(p), fam, why) for p, fam, why in INTRINSIC_NAME_RULES]


def curated_intrinsic_by_name(element_name):
    for rx, fam, why in INTRINSIC_NAME_RX:
        if rx.search(element_name or ""):
            return fam, why
    return None, None

# Prevalence thresholds used only as corroborating evidence.
PREV_CORE   = 95.0   # at or above this, a determinant behaves like core genome
PREV_AMBIG_LO = 50.0 # 50-95% without curation support = genuinely ambiguous

def curated_intrinsic(sym):
    for rx, fam, why in INTRINSIC_RX:
        if rx.match(sym):
            return fam, why
    return None, None


def split_allele(sym):
    """blaVIM-2 -> (blaVIM, 2); gyrA_T83I -> (gyrA, T83I); fosA -> (fosA, '')."""
    m = re.match(r"^(.*?)[_]([A-Z]\d+[A-Z*]?)$", sym)        # point mutation form
    if m:
        return m.group(1), m.group(2)
    m = re.match(r"^(.*?)-(\d+)$", sym)                        # allele-numbered gene
    if m:
        return m.group(1), m.group(2)
    return sym, ""


print("=" * 78)
print("S10  DETERMINANT CLASSIFICATION AND MASTER ANALYTIC DATASET")
print("=" * 78)

# ---------------------------------------------------------------------------
# 1. Read AMRFinderPlus hits (primary source)
# ---------------------------------------------------------------------------
hits_path = os.path.join(RES, "amr_hits_long.tsv")
hits = []
with open(hits_path, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        hits.append(r)
genomes_with_amr = {r["isolate_id"] for r in hits}
print(f"\nAMRFinderPlus: {len(hits)} hits across {len(genomes_with_amr)} genomes")

# ---------------------------------------------------------------------------
# 2. Observed prevalence of each determinant (corroborating evidence only)
# ---------------------------------------------------------------------------
per_det = defaultdict(set)
for r in hits:
    per_det[r["Element symbol"]].add(r["isolate_id"])
N_amr = len(genomes_with_amr)

# ---------------------------------------------------------------------------
# 3. Build the classification lookup
# ---------------------------------------------------------------------------
meta_by_sym = {}
for r in hits:
    s = r["Element symbol"]
    if s not in meta_by_sym:
        meta_by_sym[s] = r
    # prefer a non-partial exemplar so the recorded Method reflects a clean detection
    elif "PARTIAL" in (meta_by_sym[s].get("Method") or "") and \
         "PARTIAL" not in (r.get("Method") or ""):
        meta_by_sym[s] = r

lookup = []
for sym, iso_set in sorted(per_det.items(), key=lambda kv: -len(kv[1])):
    r = meta_by_sym[sym]
    etype, esub = r.get("Type", ""), r.get("Subtype", "")
    method = r.get("Method", "")
    prev = 100.0 * len(iso_set) / N_amr
    fam, allele = split_allele(sym)
    cur_fam, cur_why = curated_intrinsic(sym)
    rule_id_intrinsic = "R3"
    if not cur_fam:
        cur_fam, cur_why = curated_intrinsic_by_name(r.get("Element name", ""))
        if cur_fam:
            rule_id_intrinsic = "R3b"

    # ---- rule cascade (first match wins; the rule id is recorded)
    if etype in ("STRESS", "VIRULENCE"):
        cls, rule, why, conf = ("non_amr_stress_determinant", "R1",
            f"AMRFinderPlus Type={etype}, Subtype={esub}: biocide/metal/heat tolerance or "
            "virulence, not an antimicrobial resistance determinant", "high")
    elif esub in ("POINT", "POINT_DISRUPT"):
        cls, rule, why, conf = ("chromosomal_resistance_mutation", "R2",
            f"AMRFinderPlus Subtype={esub}: a resistance-associated mutation in a "
            "chromosomal gene, detected by the organism-specific point screen", "high")
    elif cur_fam:
        conf = "high" if prev >= PREV_CORE else "medium"
        cls, rule, why = ("intrinsic_resistance_determinant", rule_id_intrinsic,
            f"curated: {cur_why}; observed in {prev:.1f}% of genomes with AMR calls"
            + ("" if prev >= PREV_CORE else " (below the 95% corroboration threshold - "
               "detection is incomplete, but species membership is established by curation)"))
    elif prev >= PREV_CORE:
        cls, rule, why, conf = ("intrinsic_resistance_determinant", "R4",
            f"not on the curated list, but present in {prev:.1f}% of genomes - behaves as "
            "core genome; flagged for review", "medium")
    elif prev >= PREV_AMBIG_LO:
        cls, rule, why, conf = ("uncertain_unclassified", "R5",
            f"present in {prev:.1f}% of genomes: too common to assume acquired, not "
            "curated as intrinsic - requires manual review before use", "low")
    else:
        conf = "high" if prev < PREV_AMBIG_LO else "medium"
        cls, rule, why = ("acquired_amr_gene", "R6",
            f"AMR gene, not intrinsic to P. aeruginosa by curation, present in "
            f"{prev:.1f}% of genomes - consistent with horizontal acquisition")

    # detection-quality flag kept separate from the biological classification
    partial = "PARTIAL" in method or method == "INTERNAL_STOP"

    lookup.append(dict(
        determinant=sym, gene_family=cur_fam or fam, allele=allele,
        classification=cls, rule_applied=rule, classification_confidence=conf,
        rationale=why,
        amrfinder_type=etype, amrfinder_subtype=esub, amrfinder_scope=r.get("Scope", ""),
        amrfinder_class=r.get("Class", ""), amrfinder_subclass=r.get("Subclass", ""),
        detection_method=method, truncated_detection=partial,
        n_genomes_detected=len(iso_set), pct_genomes_detected=round(prev, 3),
        element_name=r.get("Element name", "")))

with open(os.path.join(SDATA, "determinant_classification.csv"), "w", newline="",
          encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(lookup[0]))
    w.writeheader(); w.writerows(lookup)

cls_counts = Counter(x["classification"] for x in lookup)
print("\n--- determinant classification lookup")
for k, v in cls_counts.most_common():
    print(f"  {k:36s} {v:5d} distinct determinants")
print(f"  {'TOTAL':36s} {len(lookup):5d}")

print("\n  by rule:")
for k, v in Counter(f'{x["rule_applied"]} {x["classification"]}' for x in lookup).most_common():
    print(f"    {k:48s} {v}")

print("\n  determinants needing manual review (uncertain):")
for x in lookup:
    if x["classification"] == "uncertain_unclassified":
        print(f"    {x['determinant']:22s} {x['pct_genomes_detected']:6.1f}%  {x['amrfinder_class']}")

CLS = {x["determinant"]: x for x in lookup}

# ---------------------------------------------------------------------------
# 3b. Control assertions
# ---------------------------------------------------------------------------
# Determinants whose category is not in doubt. A curated pattern that quietly widens and
# swallows one of these is the single most damaging failure mode of this lookup, so it is
# checked rather than trusted. Absent determinants are skipped: not every control is
# expected in every collection.
CONTROL_INTRINSIC = ["fosA", "catB7", "aph(3')-IIb", "mexA", "mexB", "oprM", "armR"]
CONTROL_ACQUIRED = ["blaVIM-2", "blaNDM-1", "blaKPC-2", "blaIMP-1", "blaOXA-10",
                    "blaOXA-2", "blaGES-1", "sul1", "aadA1", "armA", "rmtB",
                    "qnrVC1", "dfrA1", "tet(A)", "floR", "mph(E)"]

ctrl_fail = []
for d in CONTROL_INTRINSIC:
    x = CLS.get(d)
    if x and x["classification"] != "intrinsic_resistance_determinant":
        ctrl_fail.append(f"{d}: expected intrinsic, got {x['classification']} ({x['rule_applied']})")
for d in CONTROL_ACQUIRED:
    x = CLS.get(d)
    if x and x["classification"] != "acquired_amr_gene":
        ctrl_fail.append(f"{d}: expected acquired, got {x['classification']} ({x['rule_applied']})")

n_checked = sum(1 for d in CONTROL_INTRINSIC + CONTROL_ACQUIRED if d in CLS)
if ctrl_fail:
    print("\n  CONTROL CHECK FAILED:")
    for f in ctrl_fail:
        print(f"    {f}")
    raise SystemExit("classification controls failed - fix the rules before using the lookup")
print(f"\n  control check: {n_checked} known determinants all classified as expected")

# ---------------------------------------------------------------------------
# 4. RGI / CARD corroboration (complementary evidence only, where it exists)
# ---------------------------------------------------------------------------
def norm_gene(g):
    g = (g or "").strip().lower()
    g = re.sub(r"^bla", "", g)
    g = re.sub(r"[^a-z0-9]", "", g)
    return g

rgi_dir = os.path.join(WORK, "rgi")
rgi_by_iso = defaultdict(set)
rgi_aro = {}
n_rgi_files = 0
if os.path.isdir(rgi_dir):
    for fn in os.listdir(rgi_dir):
        if not fn.endswith(".txt"):
            continue
        iso = fn[:-4]
        n_rgi_files += 1
        try:
            with open(os.path.join(rgi_dir, fn), encoding="utf-8", errors="replace") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    aro = r.get("Best_Hit_ARO", "")
                    if aro:
                        rgi_by_iso[iso].add(norm_gene(aro))
                        rgi_aro.setdefault(norm_gene(aro), r.get("ARO", ""))
        except Exception:
            pass
print(f"\n--- RGI/CARD corroboration: {n_rgi_files} genomes with RGI output "
      f"({len(rgi_by_iso)} parsed)")

# ---------------------------------------------------------------------------
# 5. Isolate-level metadata
# ---------------------------------------------------------------------------
LATLON = re.compile(r"^\s*([\d.]+)\s*([NS])\s+([\d.]+)\s*([EW])\s*$")

def parse_latlon(s):
    m = LATLON.match(s or "")
    if not m:
        return "", ""
    lat, ns, lon, ew = float(m.group(1)), m.group(2), float(m.group(3)), m.group(4)
    return (round(-lat if ns == "S" else lat, 5), round(-lon if ew == "W" else lon, 5))

analysis_ids = set()
apath = os.path.join(SDATA, "analysis_dataset.csv")
if os.path.exists(apath):
    with open(apath, encoding="utf-8") as fh:
        adata = {r["isolate_id"]: r for r in csv.DictReader(fh)}
    analysis_ids = set(adata)
else:
    adata = {}

iso_rows = []
with open(os.path.join(RES, "master_metadata.csv"), encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        iso = r["isolate_id"]
        lat, lon = parse_latlon(r.get("lat_lon", ""))
        a = adata.get(iso, {})
        iso_rows.append(dict(
            isolate_id=iso,
            biosample_acc=r.get("biosample_acc", ""),
            bioproject_acc=r.get("bioproject_acc", ""),
            genome_assembly_acc=r.get("genome_assembly_acc", ""),
            sra_run_acc=r.get("sra_run_acc", ""),
            country=a.get("country_std") or r.get("country", ""),
            iso3=a.get("iso3", ""),
            continent=a.get("continent_derived", ""),
            region_or_state=r.get("location", ""),
            latitude=lat, longitude=lon,
            collection_date=r.get("collection_date", ""),
            collection_year=r.get("collection_year", ""),
            collection_date_precision=r.get("collection_date_precision", ""),
            host=r.get("organism_of_origin", ""),
            host_group=a.get("host_group", ""),
            specimen_source=r.get("sample_type", ""),
            source_group=a.get("source_group") or r.get("sample_type_group", ""),
            epi_type=r.get("epi_type", ""),
            mlst_st=a.get("mlst_st_std") or r.get("mlst_st", ""),
            qc_status=r.get("qc_status", ""),
            is_representative=r.get("is_representative", ""),
            mash_cluster=r.get("mash_cluster", ""),
            in_analysis_set=int(iso in analysis_ids),
            has_amrfinder=int(iso in genomes_with_amr),
            has_rgi=int(iso in rgi_by_iso)))

with open(os.path.join(SDATA, "master_analytic_isolates.csv"), "w", newline="",
          encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(iso_rows[0]))
    w.writeheader(); w.writerows(iso_rows)

n_latlon = sum(1 for r in iso_rows if r["latitude"] != "" and r["in_analysis_set"])
print(f"\n--- isolate table: {len(iso_rows)} genomes "
      f"({len(analysis_ids)} in analysis set)")
print(f"    coordinates parsed for {n_latlon} analysis-set genomes "
      f"({100*n_latlon/max(len(analysis_ids),1):.1f}%)")
print(f"    sub-national region recorded for "
      f"{sum(1 for r in iso_rows if r['region_or_state'] and r['in_analysis_set'])} analysis-set genomes")

ISO = {r["isolate_id"]: r for r in iso_rows}

# ---------------------------------------------------------------------------
# 6. Long determinant table, classified
# ---------------------------------------------------------------------------
long_cols = ["isolate_id", "country", "iso3", "continent", "region_or_state",
             "latitude", "longitude", "collection_year", "collection_date",
             "host", "host_group", "specimen_source", "source_group", "epi_type",
             "mlst_st", "in_analysis_set",
             "determinant", "gene_family", "allele", "classification",
             "classification_confidence", "rule_applied",
             "antimicrobial_class", "antimicrobial_subclass",
             "amrfinder_type", "amrfinder_subtype", "amrfinder_scope",
             "detection_method", "truncated_detection",
             "pct_identity", "pct_coverage", "contig_id",
             "rgi_corroborated", "card_aro"]

seen = set()
n_long = 0
with open(os.path.join(SDATA, "master_analytic_long.csv"), "w", newline="",
          encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=long_cols)
    w.writeheader()
    for r in hits:
        iso, sym = r["isolate_id"], r["Element symbol"]
        if not sym or iso not in ISO:
            continue
        c, m = CLS[sym], ISO[iso]
        ng = norm_gene(sym)
        has_rgi = iso in rgi_by_iso
        w.writerow({
            **{k: m[k] for k in ("isolate_id", "country", "iso3", "continent",
                                 "region_or_state", "latitude", "longitude",
                                 "collection_year", "collection_date", "host",
                                 "host_group", "specimen_source", "source_group",
                                 "epi_type", "mlst_st", "in_analysis_set")},
            "determinant": sym, "gene_family": c["gene_family"], "allele": c["allele"],
            "classification": c["classification"],
            "classification_confidence": c["classification_confidence"],
            "rule_applied": c["rule_applied"],
            "antimicrobial_class": r.get("Class", ""),
            "antimicrobial_subclass": r.get("Subclass", ""),
            "amrfinder_type": r.get("Type", ""), "amrfinder_subtype": r.get("Subtype", ""),
            "amrfinder_scope": r.get("Scope", ""),
            "detection_method": r.get("Method", ""),
            "truncated_detection": int(bool(c["truncated_detection"])),
            "pct_identity": r.get("% Identity to reference", ""),
            "pct_coverage": r.get("% Coverage of reference", ""),
            "contig_id": r.get("Contig id", ""),
            # corroboration is only meaningful where RGI was actually run
            "rgi_corroborated": (int(ng in rgi_by_iso[iso]) if has_rgi else ""),
            "card_aro": rgi_aro.get(ng, "") if has_rgi else "",
        })
        n_long += 1
print(f"\n--- long table: {n_long} isolate-determinant observations")

# ---------------------------------------------------------------------------
# 7. Acquired-only primary analysis dataset
# ---------------------------------------------------------------------------
acq_syms = {d for d, c in CLS.items() if c["classification"] == "acquired_amr_gene"}
acq_rows = [r for r in hits
            if r["Element symbol"] in acq_syms and r["isolate_id"] in analysis_ids]
acq_iso = {r["isolate_id"] for r in acq_rows}

with open(os.path.join(SDATA, "acquired_amr_long.csv"), "w", newline="",
          encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=long_cols); w.writeheader()
    for r in acq_rows:
        iso, sym = r["isolate_id"], r["Element symbol"]
        c, m = CLS[sym], ISO[iso]
        ng = norm_gene(sym); has_rgi = iso in rgi_by_iso
        w.writerow({
            **{k: m[k] for k in ("isolate_id", "country", "iso3", "continent",
                                 "region_or_state", "latitude", "longitude",
                                 "collection_year", "collection_date", "host",
                                 "host_group", "specimen_source", "source_group",
                                 "epi_type", "mlst_st", "in_analysis_set")},
            "determinant": sym, "gene_family": c["gene_family"], "allele": c["allele"],
            "classification": c["classification"],
            "classification_confidence": c["classification_confidence"],
            "rule_applied": c["rule_applied"],
            "antimicrobial_class": r.get("Class", ""),
            "antimicrobial_subclass": r.get("Subclass", ""),
            "amrfinder_type": r.get("Type", ""), "amrfinder_subtype": r.get("Subtype", ""),
            "amrfinder_scope": r.get("Scope", ""),
            "detection_method": r.get("Method", ""),
            "truncated_detection": int(bool(c["truncated_detection"])),
            "pct_identity": r.get("% Identity to reference", ""),
            "pct_coverage": r.get("% Coverage of reference", ""),
            "contig_id": r.get("Contig id", ""),
            "rgi_corroborated": (int(ng in rgi_by_iso[iso]) if has_rgi else ""),
            "card_aro": rgi_aro.get(ng, "") if has_rgi else "",
        })

# presence/absence matrix over the analysis set
acq_sorted = sorted({r["Element symbol"] for r in acq_rows})
by_iso = defaultdict(set)
for r in acq_rows:
    by_iso[r["isolate_id"]].add(r["Element symbol"])
with open(os.path.join(SDATA, "acquired_amr_matrix.csv"), "w", newline="",
          encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["isolate_id"] + acq_sorted)
    for iso in sorted(analysis_ids):
        have = by_iso.get(iso, set())
        w.writerow([iso] + [int(g in have) for g in acq_sorted])

print(f"\n--- ACQUIRED AMR primary dataset (analysis set, n={len(analysis_ids)})")
print(f"    distinct acquired genes            : {len(acq_sorted)}")
print(f"    isolate-gene observations          : {len(acq_rows)}")
print(f"    genomes carrying >=1 acquired gene : {len(acq_iso)} "
      f"({100*len(acq_iso)/len(analysis_ids):.1f}%)")
print(f"    genomes carrying none              : {len(analysis_ids - acq_iso)}")

rgi_eval = [r for r in acq_rows if r["isolate_id"] in rgi_by_iso]
if rgi_eval:
    corro = sum(1 for r in rgi_eval
                if norm_gene(r["Element symbol"]) in rgi_by_iso[r["isolate_id"]])
    print(f"    RGI corroboration (where RGI run)  : {corro}/{len(rgi_eval)} "
          f"({100*corro/len(rgi_eval):.1f}%) of acquired-gene calls")

# Carriage is counted as PRESENCE PER GENOME, never as number of hits. In draft
# short-read assemblies a repeated element - most often the class 1 integron carrying
# sul1/aadA - is frequently split across contigs, so the same gene is reported at two
# loci in one genome (checked: sul1 gives 2,548 hits across 1,173 genomes, the duplicate
# hits sitting on different contigs at near-identical coordinates). Those are assembly
# fragments, not verified gene copies; counting hits would inflate carriage roughly
# two-fold for exactly the integron-borne genes this analysis is about.
gene_genomes = defaultdict(set)
gene_hits = Counter()
for r in acq_rows:
    gene_genomes[r["Element symbol"]].add(r["isolate_id"])
    gene_hits[r["Element symbol"]] += 1
print("\n  most frequent acquired genes (genomes carrying; hit count shown separately):")
for g, iso_s in sorted(gene_genomes.items(), key=lambda kv: -len(kv[1]))[:12]:
    print(f"    {g:22s} {len(iso_s):5d} genomes ({100*len(iso_s)/len(analysis_ids):5.1f}%)"
          f"  [{gene_hits[g]:5d} hits]  {CLS[g]['amrfinder_class']}")

print(f"\nwritten to {SDATA}:")
for f in ("determinant_classification.csv", "master_analytic_isolates.csv",
          "master_analytic_long.csv", "acquired_amr_long.csv", "acquired_amr_matrix.csv"):
    p = os.path.join(SDATA, f)
    print(f"  {f:38s} {os.path.getsize(p)/1e6:8.2f} MB")
