#!/usr/bin/env python3
"""
S12 - what evidence about mobile elements already exists in the AMRFinderPlus output?

This stage does NOT type plasmids. No plasmid, integron or ICE prediction has been run on
this collection. What it does is measure the two signals that are already present in the
existing output, so the decision about whether to run MOB-suite / PlasmidFinder /
IntegronFinder is made on evidence rather than on assumption:

  1. Class 1 integron 3'-conserved segment markers. qacEdelta1 and sul1 form the 3'-CS of
     the class 1 integron. Their presence is a well-established marker that an integron is
     there; it says nothing about whether that integron sits on a plasmid, in an ICE, or
     in the chromosome.

  2. Same-contig co-location. Two genes called on one contig are physically linked in that
     assembly. Draft assemblies fragment, so genes on different contigs may still be
     linked - "different contig" is not evidence of separation, and the same-contig
     fraction is therefore a LOWER BOUND. What makes the comparison informative is that
     fragmentation depresses every gene equally, so large differences in same-contig rate
     between genes are not an assembly artefact.

Everything here is a within-assembly observation. None of it establishes that a
determinant is plasmid-borne, and no output of this stage should be described that way.

Outputs (stats/outputs/tables/):
  table10_integron_marker_cooccurrence.csv
  table11_acquired_gene_colocation.csv
Report: stats/outputs/logs/12_mge_evidence.txt
"""

import collections
import csv
import os
import sys

ROOT = os.environ.get("PA_PROJECT", ".")
DATA = os.path.join(ROOT, "stats", "outputs", "data")
TAB = os.path.join(ROOT, "stats", "outputs", "tables")
LOGS = os.path.join(ROOT, "stats", "outputs", "logs")
os.makedirs(TAB, exist_ok=True)
os.makedirs(LOGS, exist_ok=True)

# qacE/qacEdelta1 and sul1 are the 3'-conserved segment of the class 1 integron.
# They are markers of the element, not of any particular vehicle carrying it.
CS3_MARKERS = {"qacEdelta1", "qacE", "sul1"}

report = []


def say(line=""):
    print(line)
    report.append(line)


def read_csv(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


say("=" * 78)
say("S12  MOBILE-ELEMENT EVIDENCE ALREADY PRESENT IN THE AMRFINDERPLUS OUTPUT")
say("=" * 78)
say("No plasmid, integron or ICE prediction has been run. This stage only measures")
say("signals that exist in the current output. Nothing here shows that a determinant")
say("is plasmid-borne.")
say()

for f in ("analysis_dataset.csv", "master_analytic_long.csv", "acquired_amr_long.csv"):
    p = os.path.join(DATA, f)
    if not os.path.exists(p):
        sys.exit(f"missing input: {p} - run stage 10 and stage 01 first")

analysis, acq_pos = set(), set()
for r in read_csv(os.path.join(DATA, "analysis_dataset.csv")):
    analysis.add(r["isolate_id"])
    if r["acquired_positive"] == "TRUE":
        acq_pos.add(r["isolate_id"])

# ---------------------------------------------------------------------------
# 1. Integron 3'-CS marker co-occurrence
# ---------------------------------------------------------------------------
marker_isolates = collections.defaultdict(set)
marker_contigs = collections.defaultdict(set)
with open(os.path.join(DATA, "master_analytic_long.csv"), encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        if r["isolate_id"] in analysis and r["determinant"] in CS3_MARKERS:
            marker_isolates[r["determinant"]].add(r["isolate_id"])
            if r["contig_id"]:
                marker_contigs[r["isolate_id"]].add(r["contig_id"])

# All three 3'-CS markers, not just two: qacE is the full-length ancestor of qacEdelta1
# and marks a class 1 integron the same way. S16 uses the identical definition so the two
# stages cannot report different totals for the same quantity.
any_marker = set().union(*marker_isolates.values()) if marker_isolates else set()

say("--- class 1 integron 3'-CS markers (analysis set, n=%d)" % len(analysis))
for m in sorted(CS3_MARKERS):
    say("    %-14s %5d genomes" % (m, len(marker_isolates.get(m, ()))))
say("    %-14s %5d genomes" % ("any marker", len(any_marker)))
say()
say("    acquired-positive genomes              : %d" % len(acq_pos))
say("    ... carrying an integron marker        : %d (%.1f%%)"
    % (len(acq_pos & any_marker), 100 * len(acq_pos & any_marker) / max(len(acq_pos), 1)))
say("    ... carrying NO integron marker        : %d (%.1f%%)"
    % (len(acq_pos - any_marker), 100 * len(acq_pos - any_marker) / max(len(acq_pos), 1)))
say("    integron marker but not acquired-pos   : %d" % len(any_marker - acq_pos))
say("    (sul1 is itself an acquired AMR gene, so it can never produce the last line;")
say("     the genomes there carry qacE or qacEdelta1, which are biocide-resistance")
say("     determinants marking an integron that carries no acquired AMR cassette)")

rows = [{
    "category": "acquired-positive, integron marker present",
    "n_genomes": len(acq_pos & any_marker),
    "pct_of_acquired_positive": round(100 * len(acq_pos & any_marker) / max(len(acq_pos), 1), 1),
}, {
    "category": "acquired-positive, no integron marker",
    "n_genomes": len(acq_pos - any_marker),
    "pct_of_acquired_positive": round(100 * len(acq_pos - any_marker) / max(len(acq_pos), 1), 1),
}, {
    "category": "integron marker, not acquired-positive",
    "n_genomes": len(any_marker - acq_pos),
    "pct_of_acquired_positive": "",
}]
with open(os.path.join(TAB, "table10_integron_marker_cooccurrence.csv"), "w",
          newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    w.writerows(rows)

# ---------------------------------------------------------------------------
# 2. What do the genomes WITHOUT an integron marker carry?
# ---------------------------------------------------------------------------
acq_rows = read_csv(os.path.join(DATA, "acquired_amr_long.csv"))
no_marker = acq_pos - any_marker
carried = collections.Counter(
    r["determinant"] for r in acq_rows if r["isolate_id"] in no_marker)
say()
say("--- most frequent acquired genes in the %d genomes with NO integron marker"
    % len(no_marker))
for d, n in carried.most_common(12):
    say("    %-22s %4d genomes" % (d, n))

# ---------------------------------------------------------------------------
# 3. Same-contig co-location with the integron marker
# ---------------------------------------------------------------------------
by_gene = collections.defaultdict(lambda: [0, 0])
same = diff = 0
for r in acq_rows:
    det, iso, ctg = r["determinant"], r["isolate_id"], r["contig_id"]
    if det in CS3_MARKERS:
        continue                      # a marker cannot corroborate itself
    mc = marker_contigs.get(iso)
    if not mc or not ctg:
        continue
    if ctg in mc:
        same += 1
        by_gene[det][0] += 1
    else:
        diff += 1
        by_gene[det][1] += 1

tot = same + diff
say()
say("--- same-contig co-location with the integron marker")
say("    acquired-gene observations assessed    : %d" % tot)
say("    on the same contig as the marker       : %d (%.1f%%)" % (same, 100 * same / max(tot, 1)))
say("    on a different contig                  : %d (%.1f%%)" % (diff, 100 * diff / max(tot, 1)))
say("    Draft assemblies fragment, so this is a LOWER BOUND on linkage. Fragmentation")
say("    affects every gene equally, so the differences BETWEEN genes below are the")
say("    informative part, not the absolute percentages.")
say()
say("    %-22s %6s %6s %8s" % ("gene", "same", "other", "% same"))
col_rows = []
for det, (a, b) in sorted(by_gene.items(), key=lambda kv: -(kv[1][0] + kv[1][1])):
    pct = round(100 * a / (a + b), 1)
    col_rows.append({"determinant": det, "n_same_contig_as_marker": a,
                     "n_other_contig": b, "pct_same_contig": pct,
                     "n_observations": a + b})
    if a + b >= 150:
        say("    %-22s %6d %6d %7.1f%%" % (det, a, b, pct))

with open(os.path.join(TAB, "table11_acquired_gene_colocation.csv"), "w",
          newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=list(col_rows[0]))
    w.writeheader()
    w.writerows(sorted(col_rows, key=lambda r: -r["n_observations"]))

say()
say("--- how to read this")
say("    Genes with a high same-contig rate behave like class 1 integron cassettes.")
say("    Genes with a rate near zero are carried by something else: their near-absence")
say("    from the integron contig is not explained by assembly fragmentation, because")
say("    fragmentation would depress every gene alike.")
say("    Distinguishing those vehicles - plasmid, ICE, transposon, chromosome - requires")
say("    an actual typing tool. This stage only shows that more than one vehicle is")
say("    present, which is the question that decides whether running one is worthwhile.")

with open(os.path.join(LOGS, "12_mge_evidence.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(report) + "\n")

say()
say("written:")
say("  tables/table10_integron_marker_cooccurrence.csv")
say("  tables/table11_acquired_gene_colocation.csv")
say("  logs/12_mge_evidence.txt")
say("S12 complete.")
