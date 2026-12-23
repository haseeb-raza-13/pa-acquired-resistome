#!/usr/bin/env python3
"""
P03 - join MOB-suite and IntegronFinder output onto the acquired determinant table.

This is the stage that converts the manuscript's "at least one further vehicle" into an
assignment. For every acquired determinant it asks: in the genomes that carry it, does it
sit on a contig that mob_recon assigned to a reconstructed plasmid, or to the chromosome,
and if a plasmid, which replicon family and what predicted mobility? Separately, does the
contig carry an integron that IntegronFinder detected directly, and of what type?

Interpretation limits, which the output tables repeat in their own headers:

  * mob_recon reconstructs plasmids from a fragmented draft assembly. A cluster assignment
    is a prediction. A contig left unassigned may still be plasmid-borne, so the plasmid
    fraction is a LOWER BOUND, exactly as same-contig co-location already is.
  * Nothing here dates or directs a transfer event between genomes.
  * Integron detection locates an element. It does not establish what that element sits on;
    that is what the mob_recon assignment of the same contig is for.

Column names are discovered from the files rather than hard-coded, because MOB-suite has
renamed columns between minor versions. If an expected field is absent the script stops and
prints what was actually present, rather than silently producing an empty column.

Outputs (stats/outputs/tables/):
  table15_determinant_vehicle.csv
  table16_plasmid_clusters_amr.csv
  table17_integron_typing.csv
  table18_integron_marker_validation.csv
Report: stats/outputs/logs/P03_vehicle_assignment.txt
"""

import collections
import csv
import glob
import io
import os
import statistics
import sys

ROOT = os.environ.get("PA_PROJECT", ".")
WORK = os.path.join(os.environ.get("PA_WORK", os.path.expanduser("~/pa_work")), "plasmid")
DATA = os.path.join(ROOT, "stats", "outputs", "data")
TAB = os.path.join(ROOT, "stats", "outputs", "tables")
LOGS = os.path.join(ROOT, "stats", "outputs", "logs")
os.makedirs(TAB, exist_ok=True)
os.makedirs(LOGS, exist_ok=True)

REPORT = []


def say(s=""):
    print(s)
    REPORT.append(s)


def pick(header, *candidates):
    """First present column from candidates; fail loudly naming what was there."""
    low = {h.lower().strip(): h for h in header}
    for c in candidates:
        if c.lower() in low:
            return low[c.lower()]
    sys.exit(f"none of {candidates} in columns: {sorted(header)}")


def read_tsv(path):
    with io.open(path, encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        return rd.fieldnames or [], list(rd)


# ---------------------------------------------------------------- 1. mob_recon
mob_files = sorted(glob.glob(os.path.join(WORK, "mob", "*.contig_report.tsv")))
if not mob_files:
    sys.exit(f"no mob_recon output in {os.path.join(WORK, 'mob')}; run 01_mob_recon.sh first")

# contig -> assignment, keyed by (isolate_id, contig_accession)
contig_vehicle = {}
# primary cluster -> accumulated plasmid properties
cluster_info = collections.defaultdict(lambda: {"genomes": set(), "sizes": [],
                                                "rep": collections.Counter(),
                                                "mob": collections.Counter(),
                                                "rel": collections.Counter()})
def clean(v):
    """MOB-suite writes '-' for absent values; treat that as empty."""
    v = (v or "").strip()
    return "" if v in ("-", "NA", "nan") else v


mob_ok = 0
for path in mob_files:
    iid = os.path.basename(path).replace(".contig_report.tsv", "")
    hdr, rows = read_tsv(path)
    if not rows:
        continue
    c_contig = pick(hdr, "contig_id", "contig", "sample_id")
    c_mol = pick(hdr, "molecule_type", "moltype")
    c_clust = pick(hdr, "primary_cluster_id", "cluster_id")
    c_rep = pick(hdr, "rep_type(s)", "rep_types", "rep_type")
    c_size = pick(hdr, "size", "length")

    # Per-plasmid typing lives in mobtyper_results, not in the contig report: in 3.1.9 the
    # contig report's predicted_mobility column is '-' for every contig. Mobility, relaxase,
    # MPF and oriT are therefore read from the mobtyper file and joined on primary cluster.
    mt = {}
    mpath = path.replace(".contig_report.tsv", ".mobtyper.tsv")
    if os.path.exists(mpath):
        mhdr, mrows = read_tsv(mpath)
        if mrows:
            m_clust = pick(mhdr, "primary_cluster_id", "cluster_id")
            m_mob = pick(mhdr, "predicted_mobility", "mobility")
            m_rep = pick(mhdr, "rep_type(s)", "rep_types", "rep_type")
            m_rel = pick(mhdr, "relaxase_type(s)", "relaxase_type")
            m_mpf = pick(mhdr, "mpf_type")
            m_size = pick(mhdr, "size", "length")
            for r in mrows:
                mt[clean(r[m_clust])] = {
                    "mobility": clean(r[m_mob]), "replicon": clean(r[m_rep]),
                    "relaxase": clean(r[m_rel]), "mpf": clean(r[m_mpf]),
                    "size": clean(r[m_size])}

    mob_ok += 1
    for r in rows:
        # mob_recon writes the full FASTA header; keep the accession only
        acc = (r[c_contig] or "").split()[0]
        mol = (r[c_mol] or "").strip().lower()
        clust = clean(r[c_clust])
        meta = mt.get(clust, {})
        # prefer the contig-level replicon call, fall back to the plasmid-level one
        rep = clean(r[c_rep]) or meta.get("replicon", "")
        mobil = meta.get("mobility", "")
        contig_vehicle[(iid, acc)] = {"molecule": mol, "cluster": clust,
                                      "replicon": rep, "mobility": mobil,
                                      "relaxase": meta.get("relaxase", ""),
                                      "mpf": meta.get("mpf", "")}
        if mol == "plasmid" and clust:
            ci = cluster_info[clust]
            ci["genomes"].add(iid)
            try:
                ci["sizes"].append(int(float(meta.get("size") or r[c_size])))
            except (TypeError, ValueError):
                pass
            for x in filter(None, (y.strip() for y in rep.split(","))):
                ci["rep"][x] += 1
            if mobil:
                ci["mob"][mobil] += 1
            if meta.get("relaxase"):
                ci["rel"][meta["relaxase"]] += 1

say(f"mob_recon: {mob_ok} genomes parsed, {len(contig_vehicle):,} contigs assigned, "
    f"{len(cluster_info)} distinct plasmid clusters")

# ------------------------------------------------------------ 2. IntegronFinder
# (isolate, contig) -> list of (type, start, end); plus per-genome type counts
contig_integrons = collections.defaultdict(list)
genome_int_types = collections.defaultdict(collections.Counter)
if_files = sorted(glob.glob(os.path.join(WORK, "integron", "*.integrons.tsv")))
# A genome that IntegronFinder processed but found nothing in still writes an empty file.
# Those genomes are the negatives, so the processed set must be tracked separately from the
# set with elements, or the detection rate is computed against itself and is always 100%.
if_processed = set()
if_ok = 0
for path in if_files:
    iid = os.path.basename(path).replace(".integrons.tsv", "")
    if_processed.add(iid)
    if_ok += 1
    with io.open(path, encoding="utf-8", newline="") as f:
        lines = [l for l in f if l.strip() and not l.startswith("#")]
    if not lines:
        continue
    rd = csv.DictReader(lines, delimiter="\t")
    hdr = rd.fieldnames or []
    if not hdr:
        continue
    c_rep = pick(hdr, "ID_replicon", "id_replicon", "replicon")
    c_type = pick(hdr, "type")
    c_beg, c_end = pick(hdr, "pos_beg"), pick(hdr, "pos_end")
    c_id = pick(hdr, "ID_integron", "id_integron")
    seen = {}
    for r in rd:
        acc = (r[c_rep] or "").split()[0]
        t = (r[c_type] or "").strip()
        key = (acc, r[c_id])
        try:
            b, e = int(r[c_beg]), int(r[c_end])
        except (TypeError, ValueError):
            continue
        if key in seen:
            seen[key] = (t, min(seen[key][1], b), max(seen[key][2], e))
        else:
            seen[key] = (t, b, e)
    for (acc, _), (t, b, e) in seen.items():
        contig_integrons[(iid, acc)].append((t, b, e))
        genome_int_types[iid][t] += 1

say(f"IntegronFinder: {if_ok} genomes parsed, "
    f"{sum(sum(c.values()) for c in genome_int_types.values()):,} elements on "
    f"{len(contig_integrons):,} contigs")
say()

# ------------------------------------------------- 3. the acquired determinant table
det_rows = []
with io.open(os.path.join(DATA, "acquired_amr_long.csv"), encoding="utf-8", newline="") as f:
    for r in csv.DictReader(f):
        det_rows.append((r["isolate_id"], r["determinant"], (r.get("contig_id") or "").split()[0]))

typed = {iid for iid, _ in contig_vehicle}
say(f"acquired determinant observations: {len(det_rows):,} "
    f"in {len({i for i, _, _ in det_rows}):,} genomes")
say(f"genomes with vehicle typing available: {len(typed):,}")
say()

# ------------------------------------------------- 4. per-determinant assignment
per_det = collections.defaultdict(lambda: {"genomes": set(), "plasmid": set(),
                                           "chrom": set(), "untyped": set(),
                                           "rep": collections.Counter(),
                                           "clust": collections.Counter(),
                                           "mobility": collections.Counter(),
                                           "integron": set()})
for iid, det, acc in det_rows:
    d = per_det[det]
    d["genomes"].add(iid)
    v = contig_vehicle.get((iid, acc))
    if v is None:
        d["untyped"].add(iid)
    elif v["molecule"] == "plasmid":
        d["plasmid"].add(iid)
        for x in filter(None, (y.strip() for y in v["replicon"].split(","))):
            d["rep"][x] += 1
        if v["cluster"]:
            d["clust"][v["cluster"]] += 1
        if v["mobility"]:
            d["mobility"][v["mobility"]] += 1
    else:
        d["chrom"].add(iid)
    for t, b, e in contig_integrons.get((iid, acc), []):
        d["integron"].add(iid)

with io.open(os.path.join(TAB, "table15_determinant_vehicle.csv"), "w",
             encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["# Vehicle assignment per acquired determinant. A determinant may be present "
                "in more than one copy in a genome, and the copies need not share a "
                "location, so the categories plasmid_only, chromosome_only and both are "
                "mutually exclusive and sum with untyped to the number of carriers. "
                "'any_plasmid' is plasmid_only + both, which is the figure to quote for "
                "'carried on a plasmid'. Draft assemblies fragment, so plasmid assignment "
                "is a LOWER BOUND: a contig left untyped may still be plasmid-borne. "
                "Nothing here establishes transfer between genomes."])
    w.writerow(["determinant", "genomes_carrying",
                "plasmid_only", "chromosome_only", "both", "untyped",
                "genomes_any_plasmid", "pct_any_plasmid",
                "genomes_with_integron_on_same_contig", "pct_with_integron",
                "top_replicon_families", "top_plasmid_clusters", "predicted_mobility"])
    for det, d in sorted(per_det.items(), key=lambda kv: -len(kv[1]["genomes"])):
        n = len(d["genomes"])
        both = d["plasmid"] & d["chrom"]
        p_only = d["plasmid"] - d["chrom"]
        c_only = d["chrom"] - d["plasmid"]
        unt = d["genomes"] - d["plasmid"] - d["chrom"]
        any_p = d["plasmid"]
        w.writerow([det, n,
                    len(p_only), len(c_only), len(both), len(unt),
                    len(any_p), round(100 * len(any_p) / n, 1),
                    len(d["integron"]), round(100 * len(d["integron"]) / n, 1),
                    "; ".join(f"{k} ({v})" for k, v in d["rep"].most_common(4)),
                    "; ".join(f"{k} ({v})" for k, v in d["clust"].most_common(3)),
                    "; ".join(f"{k} ({v})" for k, v in d["mobility"].most_common(3))])
say("-> table15_determinant_vehicle.csv")

# ------------------------------------------------- 5. plasmid clusters carrying AMR
clust_det = collections.defaultdict(collections.Counter)
for iid, det, acc in det_rows:
    v = contig_vehicle.get((iid, acc))
    if v and v["molecule"] == "plasmid" and v["cluster"]:
        clust_det[v["cluster"]][det] += 1

with io.open(os.path.join(TAB, "table16_plasmid_clusters_amr.csv"), "w",
             encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["# Reconstructed plasmid clusters (MOB-suite primary cluster) that carry at "
                "least one acquired determinant, ordered by the number of genomes in which "
                "the cluster was reconstructed. Sizes are of the reconstructed plasmid in a "
                "draft assembly and are approximate."])
    w.writerow(["primary_cluster_id", "genomes", "median_size_bp", "replicon_families",
                "predicted_mobility", "relaxase_types", "n_distinct_determinants",
                "determinants"])
    for clust, dets in sorted(clust_det.items(), key=lambda kv: -len(cluster_info[kv[0]]["genomes"])):
        ci = cluster_info[clust]
        w.writerow([clust, len(ci["genomes"]),
                    int(statistics.median(ci["sizes"])) if ci["sizes"] else "",
                    "; ".join(f"{k} ({v})" for k, v in ci["rep"].most_common(4)),
                    "; ".join(f"{k} ({v})" for k, v in ci["mob"].most_common(2)),
                    "; ".join(f"{k} ({v})" for k, v in ci["rel"].most_common(3)),
                    len(dets),
                    "; ".join(f"{k} ({v})" for k, v in dets.most_common(12))])
say("-> table16_plasmid_clusters_amr.csv")

# ----------- 5b. tidy edge list, so the figure stage does not repeat this logic
# One row per determinant and replicon family, counting GENOMES rather than observations,
# because a determinant may be called more than once in one genome.
edge_rep = collections.defaultdict(set)
edge_clust = collections.defaultdict(set)
for iid, det, acc in det_rows:
    v = contig_vehicle.get((iid, acc))
    if not v or v["molecule"] != "plasmid":
        continue
    reps = [x.strip() for x in v["replicon"].split(",") if x.strip()] or ["untyped replicon"]
    for rp in reps:
        edge_rep[(det, rp)].add(iid)
    if v["cluster"]:
        edge_clust[(det, v["cluster"])].add(iid)

for name, edges, lab in (("table19_determinant_replicon_edges.csv", edge_rep, "replicon_family"),
                         ("table20_determinant_cluster_edges.csv", edge_clust, "primary_cluster_id")):
    with io.open(os.path.join(TAB, name), "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow([f"# Edge list for plotting. Weight is the number of GENOMES in which the "
                    f"determinant was called on a contig assigned to a plasmid of that "
                    f"{lab}, not the number of observations. Co-occurrence within a genome "
                    f"only; no direction and no transfer is implied."])
        w.writerow(["determinant", lab, "n_genomes"])
        for (det, rp), g in sorted(edges.items(), key=lambda kv: -len(kv[1])):
            w.writerow([det, rp, len(g)])
    say(f"-> {name}")

# ------------------------------------------------- 6. integron typing per genome
with io.open(os.path.join(TAB, "table17_integron_typing.csv"), "w",
             encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["# IntegronFinder element counts per genome. 'complete' carries an "
                "integrase and at least one attC site, 'In0' an integrase without "
                "cassettes, 'CALIN' cassettes without a detected integrase."])
    w.writerow(["isolate_id", "complete", "In0", "CALIN", "total"])
    for iid in sorted(genome_int_types):
        c = genome_int_types[iid]
        w.writerow([iid, c.get("complete", 0), c.get("In0", 0), c.get("CALIN", 0),
                    sum(c.values())])
say("-> table17_integron_typing.csv")

# ------------------- 7. does direct detection agree with the 3'-CS marker proxy?
CS3 = {"qacEdelta1", "qacE", "sul1"}
marker_pos = set()
with io.open(os.path.join(DATA, "amr_long_clean.csv"), encoding="utf-8", newline="") as f:
    for r in csv.DictReader(f):
        if r.get("determinant_clean") in CS3 or r.get("determinant") in CS3:
            marker_pos.add(r["isolate_id"])
if_pos = {i for i, c in genome_int_types.items() if sum(c.values()) > 0}
acq_pos = {i for i, _, _ in det_rows}
universe = acq_pos & if_processed

a = len(universe & marker_pos & if_pos)
b = len((universe & marker_pos) - if_pos)
c_ = len((universe & if_pos) - marker_pos)
d_ = len(universe - marker_pos - if_pos)
with io.open(os.path.join(TAB, "table18_integron_marker_validation.csv"), "w",
             encoding="utf-8", newline="") as f:
    w = csv.writer(f)
    w.writerow(["# Agreement between the 3'-conserved-segment marker proxy used in S12 "
                "(qacEdelta1, qacE or sul1 present) and direct detection by IntegronFinder, "
                "among acquired-positive genomes with both analyses available."])
    w.writerow(["", "IntegronFinder positive", "IntegronFinder negative"])
    w.writerow(["3'-CS marker positive", a, b])
    w.writerow(["3'-CS marker negative", c_, d_])
say("-> table18_integron_marker_validation.csv")
say()

# ------------------------------------------------------------------ headline numbers
on_plasmid = {i for (i, acc), v in contig_vehicle.items() if v["molecule"] == "plasmid"}
acq_on_plasmid = {i for i, det, acc in det_rows
                  if (contig_vehicle.get((i, acc)) or {}).get("molecule") == "plasmid"}
# Percentages must use the denominator of genomes actually typed by each tool, not the
# full acquired-positive set, or a partially complete run silently understates every rate.
mob_den = acq_pos & typed
if_den = acq_pos & if_processed
say("HEADLINE NUMBERS")
say(f"  acquired-positive genomes                      {len(acq_pos):,}")
say(f"  of these, typed by mob_recon                   {len(mob_den):,} "
    f"({100 * len(mob_den) / max(len(acq_pos), 1):.1f}% coverage)")
say(f"  with >=1 acquired determinant on a plasmid     {len(acq_on_plasmid):,} "
    f"({100 * len(acq_on_plasmid) / max(len(mob_den), 1):.1f}% of those typed)")
if if_den:
    say(f"  of these, typed by IntegronFinder              {len(if_den):,} "
        f"({100 * len(if_den) / max(len(acq_pos), 1):.1f}% coverage)")
    say(f"  with an integron detected directly             {len(acq_pos & if_pos):,} "
        f"({100 * len(acq_pos & if_pos) / max(len(if_den), 1):.1f}% of those typed)")
else:
    say("  IntegronFinder                                 not yet run")
say(f"  3'-CS marker positive (S12 proxy)              {len(acq_pos & marker_pos):,} "
    f"({100 * len(acq_pos & marker_pos) / max(len(acq_pos), 1):.1f}% of all acquired-positive)")
if len(mob_den) < len(acq_pos):
    say()
    say(f"  NOTE: mob_recon is still running. These rates are over the "
        f"{len(mob_den):,} genomes typed so far and will move.")

io.open(os.path.join(LOGS, "P03_vehicle_assignment.txt"), "w",
        encoding="utf-8", newline="\n").write("\n".join(REPORT) + "\n")
print("\n-> stats/outputs/logs/P03_vehicle_assignment.txt")
