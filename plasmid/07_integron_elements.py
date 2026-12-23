#!/usr/bin/env python3
"""
P07 - one row per integron element, and one 0/1 row per genome, for the lineage analysis.

P03 counted integron elements per genome but kept only the genomes that had one, and never
saved where each element sits. The lineage analysis (stats/18_integron_lineage.R) and the
phylogenetic test (phylo/) need three things P03 did not write down:

  * an explicit 0/1 integron call for every one of the 5,473 genomes, because a genome that
    is absent from table17 is a negative and has to be counted as one;
  * the vehicle of each element: the mob_recon assignment of the contig the element is on,
    for the 1,826 genomes MOB-suite was run on, and "not typed" for the rest;
  * the cassette array of each element: the acquired determinants inside the element span,
    in genomic order, so arrays can be compared between genomes of one lineage.

Interpretation limits:
  * mob_recon "chromosome" means "not assigned to a reconstructed plasmid". It is the
    complement of a plasmid prediction from a draft assembly, not a closed chromosome.
  * An array read from a draft assembly is truncated wherever the contig ends, so two
    genomes with the same element can show different arrays. Array identity is therefore
    a lower bound on conservation, not an upper one.
  * IntegronFinder labels an integrase "intI" without a class. The class is assigned
    separately by P08 (08_integrase_class.py).

Outputs (stats/outputs/data/):
  integron_elements.csv      one row per element
  integron_per_genome.csv    one row per analysis-set genome (5,473)
Report: stats/outputs/logs/P07_integron_elements.txt
"""

import collections
import csv
import glob
import io
import os
import sys

ROOT = os.environ.get("PA_PROJECT", ".")
WORK = os.path.join(os.environ.get("PA_WORK", os.path.expanduser("~/pa_work")), "plasmid")
DATA = os.path.join(ROOT, "stats", "outputs", "data")
LOGS = os.path.join(ROOT, "stats", "outputs", "logs")
os.makedirs(LOGS, exist_ok=True)

# Cassette genes sit between attC sites inside the element; a gene whose coordinates start
# or end just outside the IntegronFinder span is usually the first or last cassette, cut
# by the span boundary, so the span is padded by this many bases on each side.
PAD = 200

REPORT = []


def say(s=""):
    print(s)
    REPORT.append(s)


def read_tsv(path):
    with io.open(path, encoding="utf-8", newline="") as f:
        rd = csv.DictReader(f, delimiter="\t")
        return rd.fieldnames or [], list(rd)


def clean(v):
    v = (v or "").strip()
    return "" if v in ("-", "NA", "nan") else v


# ------------------------------------------------------------ 0. analysis set
with io.open(os.path.join(DATA, "analysis_dataset.csv"), encoding="utf-8", newline="") as f:
    analysis = {r["isolate_id"]: r for r in csv.DictReader(f)}
say(f"analysis set: {len(analysis):,} genomes")

# acquired determinants, from the S10 classification (the paper's standing rule)
with io.open(os.path.join(DATA, "determinant_classification.csv"), encoding="utf-8",
             newline="") as f:
    acquired = {r["determinant"] for r in csv.DictReader(f)
                if r["classification"] == "acquired_amr_gene"}
say(f"acquired determinants in the classification: {len(acquired)}")

# ------------------------------------------------------------ 1. mob_recon contigs
contig_vehicle = {}
mob_typed = set()
for path in sorted(glob.glob(os.path.join(WORK, "mob", "*.contig_report.tsv"))):
    iid = os.path.basename(path).replace(".contig_report.tsv", "")
    hdr, rows = read_tsv(path)
    if not rows:
        continue
    mob_typed.add(iid)
    for r in rows:
        acc = (r["contig_id"] or "").split()[0]
        contig_vehicle[(iid, acc)] = {
            "molecule": (r["molecule_type"] or "").strip().lower(),
            "cluster": clean(r["primary_cluster_id"]),
            "replicon": clean(r.get("rep_type(s)", ""))}
say(f"mob_recon: {len(mob_typed):,} genomes typed")

# ------------------------------------------------------------ 2. acquired gene positions
# contig -> list of (start, stop, strand, symbol), acquired determinants only
genes = collections.defaultdict(list)
with io.open(os.path.join(ROOT, "results", "amr_hits_long.tsv"), encoding="utf-8",
             newline="") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        sym = r["Element symbol"]
        if sym not in acquired or r["isolate_id"] not in analysis:
            continue
        try:
            b, e = int(r["Start"]), int(r["Stop"])
        except (TypeError, ValueError):
            continue
        genes[(r["isolate_id"], r["Contig id"].split()[0])].append((min(b, e), max(b, e), sym))

# ------------------------------------------------------------ 3. IntegronFinder elements
elements = []
for path in sorted(glob.glob(os.path.join(WORK, "integron", "*.integrons.tsv"))):
    iid = os.path.basename(path).replace(".integrons.tsv", "")
    if iid not in analysis:
        continue
    with io.open(path, encoding="utf-8", newline="") as f:
        lines = [l for l in f if l.strip() and not l.startswith("#")]
    if not lines:
        continue
    el = {}
    for r in csv.DictReader(lines, delimiter="\t"):
        acc = (r["ID_replicon"] or "").split()[0]
        key = (acc, r["ID_integron"])
        try:
            b, e = int(r["pos_beg"]), int(r["pos_end"])
        except (TypeError, ValueError):
            continue
        d = el.setdefault(key, {"type": r["type"].strip(), "begin": b, "end": e,
                                "n_attC": 0, "intI": []})
        d["begin"], d["end"] = min(d["begin"], b), max(d["end"], e)
        if r["type_elt"] == "attC":
            d["n_attC"] += 1
        if r["annotation"] == "intI":
            d["intI"].append((b, e, r["strand"]))
    for (acc, ident), d in el.items():
        inside = sorted(g for g in genes.get((iid, acc), [])
                        if g[1] >= d["begin"] - PAD and g[0] <= d["end"] + PAD)
        veh = contig_vehicle.get((iid, acc))
        if iid not in mob_typed:
            loc = "not typed"
        elif veh is None:
            loc = "unassigned contig"
        else:
            loc = "plasmid" if veh["molecule"] == "plasmid" else "chromosome"
        i0 = d["intI"][0] if d["intI"] else ("", "", "")
        elements.append({
            "isolate_id": iid, "integron_id": ident, "contig": acc, "type": d["type"],
            "begin": d["begin"], "end": d["end"], "n_attC": d["n_attC"],
            "has_integrase": int(bool(d["intI"])),
            "intI_begin": i0[0], "intI_end": i0[1], "intI_strand": i0[2],
            "location": loc,
            "plasmid_cluster": (veh or {}).get("cluster", "") if loc == "plasmid" else "",
            "replicon": (veh or {}).get("replicon", "") if loc == "plasmid" else "",
            "n_acquired_in_array": len(inside),
            "array": "|".join(g[2] for g in inside),
            "mlst_st": analysis[iid]["mlst_st_std"],
        })

if not elements:
    sys.exit("no IntegronFinder elements parsed; check " + os.path.join(WORK, "integron"))

cols = list(elements[0].keys())
with io.open(os.path.join(DATA, "integron_elements.csv"), "w", encoding="utf-8",
             newline="") as f:
    w = csv.DictWriter(f, fieldnames=cols)
    w.writeheader()
    w.writerows(elements)

# ------------------------------------------------------------ 4. per genome
by_g = collections.defaultdict(list)
for e in elements:
    by_g[e["isolate_id"]].append(e)

rows = []
for iid in sorted(analysis):
    es = by_g.get(iid, [])
    t = collections.Counter(e["type"] for e in es)
    locs = {e["location"] for e in es}
    rows.append({
        "isolate_id": iid,
        "integron_any": int(bool(es)),
        "integron_with_integrase": int(any(e["has_integrase"] for e in es)),
        "n_complete": t.get("complete", 0), "n_In0": t.get("In0", 0),
        "n_CALIN": t.get("CALIN", 0), "n_elements": len(es),
        "mob_typed": int(iid in mob_typed),
        "integron_on_plasmid": int("plasmid" in locs) if iid in mob_typed and es else "",
        "integron_on_chromosome": int("chromosome" in locs) if iid in mob_typed and es else "",
    })
with io.open(os.path.join(DATA, "integron_per_genome.csv"), "w", encoding="utf-8",
             newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

# ------------------------------------------------------------ 5. report
n_any = sum(r["integron_any"] for r in rows)
n_int = sum(r["integron_with_integrase"] for r in rows)
say(f"elements: {len(elements):,} in {n_any:,} genomes "
    f"({100 * n_any / len(rows):.1f}% of {len(rows):,}); "
    f"{n_int:,} genomes carry an element with an integrase")
for k, v in sorted(collections.Counter(e["type"] for e in elements).items()):
    say(f"  {k:10s} {v:6,d}")
say("element location:")
for k, v in sorted(collections.Counter(e["location"] for e in elements).items()):
    say(f"  {k:18s} {v:6,d}")
with_arr = sum(1 for e in elements if e["n_acquired_in_array"])
say(f"elements carrying at least one acquired determinant in the span (+/-{PAD} bp): "
    f"{with_arr:,} of {len(elements):,}")
say()
say("Limits: mob_recon 'chromosome' means not assigned to a reconstructed plasmid; arrays "
    "from draft assemblies are truncated at contig ends, so array identity is a lower bound.")

with io.open(os.path.join(LOGS, "P07_integron_elements.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(REPORT) + "\n")
