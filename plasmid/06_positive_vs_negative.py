#!/usr/bin/env python3
"""
P06 - plasmid load in acquired-positive versus acquired-negative genomes.

This is the reason the 400-genome acquired-negative comparison sample was typed alongside
the 1,424 acquired-positive genomes. Without it, the statement "70.9% of acquired-positive
genomes carry a determinant on a plasmid" has no reference point: it could simply reflect
that this species carries plasmids, rather than anything about resistance.

Writes stats/outputs/tables/table21_plasmid_load_by_acquired_status.csv and prints a summary.
"""

import collections
import csv
import glob
import io
import os
import statistics

ROOT = os.environ.get("PA_PROJECT", ".")
WORK = os.path.join(os.environ.get("PA_WORK", os.path.expanduser("~/pa_work")), "plasmid")
TAB = os.path.join(ROOT, "stats", "outputs", "tables")

acq = set()
with io.open(os.path.join(ROOT, "stats/outputs/data/acquired_amr_long.csv"),
             encoding="utf-8", newline="") as f:
    for r in csv.DictReader(f):
        acq.add(r["isolate_id"])

# integron element counts per genome, from the IntegronFinder stage
int_n = collections.Counter()
for p in glob.glob(os.path.join(WORK, "integron", "*.integrons.tsv")):
    iid = os.path.basename(p).replace(".integrons.tsv", "")
    with io.open(p, encoding="utf-8", newline="") as f:
        lines = [l for l in f if l.strip() and not l.startswith("#")]
    if len(lines) < 2:
        int_n[iid] = 0
        continue
    rd = csv.DictReader(lines, delimiter="\t")
    int_n[iid] = len({(r.get("ID_replicon"), r.get("ID_integron")) for r in rd})

rows = {}
for p in glob.glob(os.path.join(WORK, "mob", "*.contig_report.tsv")):
    iid = os.path.basename(p).replace(".contig_report.tsv", "")
    clusters, npl = set(), 0
    with io.open(p, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if (r.get("molecule_type") or "").strip() == "plasmid":
                npl += 1
                c = (r.get("primary_cluster_id") or "").strip()
                if c and c != "-":
                    clusters.add(c)
    rows[iid] = (npl, len(clusters))

groups = {"acquired-positive": {i: v for i, v in rows.items() if i in acq},
          "acquired-negative": {i: v for i, v in rows.items() if i not in acq}}

out = [["# Plasmid and integron load by acquired-determinant status, among genomes typed by "
        "MOB-suite. The acquired-negative group is a seeded random sample of 400 genomes "
        "drawn for comparison; it is not the whole acquired-negative set. Plasmid counts are "
        "reconstructed clusters in a draft assembly and are predictions."],
       ["group", "genomes", "with_plasmid_n", "with_plasmid_pct", "median_plasmids",
        "mean_plasmids", "with_integron_n", "with_integron_pct", "mean_integrons"]]

print("genomes typed by MOB-suite: %d" % len(rows))
for lab, d in groups.items():
    if not d:
        continue
    cl = [v[1] for v in d.values()]
    withpl = sum(1 for c in cl if c > 0)
    ints = [int_n.get(i, 0) for i in d]
    withint = sum(1 for n in ints if n > 0)
    out.append([lab, len(d), withpl, round(100 * withpl / len(d), 1),
                statistics.median(cl), round(statistics.mean(cl), 2),
                withint, round(100 * withint / len(d), 1), round(statistics.mean(ints), 2)])
    print("  %-19s n=%4d  >=1 plasmid %4d (%.1f%%)  mean %.2f clusters  "
          ">=1 integron %4d (%.1f%%)  mean %.2f"
          % (lab, len(d), withpl, 100 * withpl / len(d), statistics.mean(cl),
             withint, 100 * withint / len(d), statistics.mean(ints)))

with io.open(os.path.join(TAB, "table21_plasmid_load_by_acquired_status.csv"), "w",
             encoding="utf-8", newline="") as f:
    csv.writer(f).writerows(out)
print("-> table21_plasmid_load_by_acquired_status.csv")
