#!/usr/bin/env python3
"""
S22 - accession numbers for every curated genome (Supplementary Data S17).

A referee who wants to confirm that the genomes were really downloaded and analysed needs
the archive accession of each one. This stage writes one row per curated genome, all
16,036 of them, with every public identifier that resolves it, and states whether the genome
entered the 5,473-genome analysis set or why it did not.

Columns
  isolate_id            NCBI Pathogen Detection isolate accession (PDT...)
  genome_assembly_acc   GenBank assembly accession; this is the file that was downloaded
  biosample_acc         BioSample accession
  bioproject_acc        BioProject accession
  sra_run_acc           SRA or ENA read-run accession(s), where deposited
  status                analysed | excluded: clonal duplicate | excluded: quality control
  exclusion_reason      the recorded reason, empty for analysed genomes

The counts are asserted against the figures reported in the manuscript; the table is not
written if any of them disagrees.

Inputs
  results/master_metadata.csv               16,036 curated isolates with accessions
  stats/outputs/data/analysis_dataset.csv   the 5,473 analysed genomes
  stats/outputs/data/exclusion_audit.csv    the 10,563 excluded genomes and the reason
Output
  stats/outputs/data/accession_table.csv
"""

import csv
import os
import re
import sys
from collections import Counter

ROOT = os.environ.get("PA_PROJECT",
                      os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.path.join(ROOT, "stats", "outputs", "data")
OUT = os.path.join(DATA, "accession_table.csv")

EXPECT = {"curated": 16036, "analysed": 5473, "excluded": 10563,
          "excluded: clonal duplicate": 7356, "excluded: quality control": 3207}

MISSING = {"", "NA", "nan", "None"}


def read(path):
    """CSV rows as dicts, dropping a provenance comment written as a quoted first field."""
    with open(path, encoding="utf-8-sig", newline="") as f:
        rows = list(csv.reader(f))
    while rows and rows[0] and rows[0][0].lstrip().startswith("#"):
        rows.pop(0)
    return [dict(zip(rows[0], r)) for r in rows[1:] if r]


def clean(x):
    x = (x or "").strip()
    return "" if x in MISSING else x


def main():
    master = read(os.path.join(ROOT, "results", "master_metadata.csv"))
    analysed = {r["isolate_id"] for r in read(os.path.join(DATA, "analysis_dataset.csv"))}
    excluded = {r["isolate_id"]: r["exclusion_reason"]
                for r in read(os.path.join(DATA, "exclusion_audit.csv"))}

    problems = []
    if analysed & excluded.keys():
        problems.append(f"{len(analysed & excluded.keys())} genomes both analysed and excluded")

    out = []
    for r in master:
        iid = r["isolate_id"]
        if iid in analysed:
            status, reason = "analysed", ""
        elif iid in excluded:
            reason = excluded[iid]
            # 'failed QC and not a cluster representative' is a quality-control failure:
            # the genome would have been excluded whether or not it was a duplicate
            status = ("excluded: quality control" if "failed QC" in reason
                      else "excluded: clonal duplicate")
        else:
            problems.append(f"{iid} is in neither the analysis set nor the exclusion audit")
            continue
        out.append({
            "isolate_id": iid,
            "genome_assembly_acc": clean(r["genome_assembly_acc"]),
            "biosample_acc": clean(r["biosample_acc"]),
            "bioproject_acc": clean(r["bioproject_acc"]),
            "sra_run_acc": clean(r["sra_run_acc"]),
            "status": status,
            "exclusion_reason": reason,
        })

    # ---------------------------------------------------------------- checks
    n = Counter(r["status"] for r in out)
    got = {"curated": len(out), "analysed": n["analysed"],
           "excluded": len(out) - n["analysed"],
           "excluded: clonal duplicate": n["excluded: clonal duplicate"],
           "excluded: quality control": n["excluded: quality control"]}
    for k, v in EXPECT.items():
        if got[k] != v:
            problems.append(f"{k}: {got[k]:,} genomes, the manuscript reports {v:,}")
    asm = [r["genome_assembly_acc"] for r in out]
    bad = [a for a in asm if not re.fullmatch(r"GC[AF]_\d{9}\.\d+", a)]
    if bad:
        problems.append(f"{len(bad)} assembly accessions malformed, e.g. {bad[:3]}")
    dup = [a for a, c in Counter(asm).items() if c > 1]
    if dup:
        problems.append(f"{len(dup)} assembly accessions repeated, e.g. {dup[:3]}")
    if problems:
        sys.exit("accession table not written:\n  " + "\n  ".join(problems))

    # analysed first, then excluded, each in accession order, so a referee reading the
    # file sees the analysis set as one block
    order = {"analysed": 0, "excluded: clonal duplicate": 1, "excluded: quality control": 2}
    out.sort(key=lambda r: (order[r["status"]], r["genome_assembly_acc"]))
    with open(OUT, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    with_sra = sum(1 for r in out if r["sra_run_acc"])
    print(f"  {len(out):,} genomes: {got['analysed']:,} analysed, "
          f"{got['excluded: clonal duplicate']:,} clonal duplicates, "
          f"{got['excluded: quality control']:,} quality-control failures")
    print(f"  assembly accession for all {len(out):,}; read-run accession for {with_sra:,}")
    print(f"  -> {os.path.relpath(OUT, ROOT)}")


if __name__ == "__main__":
    main()
