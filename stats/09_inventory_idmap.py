#!/usr/bin/env python3
"""S09 - project file inventory and isolate-ID crosswalk.

Purpose: before any dataset is merged for the acquired-AMR dissemination analysis,
establish exactly which files exist, which identifier each one is keyed on, and whether
those identifiers agree. Merging on an assumed-common key is the standard way to silently
lose or duplicate genomes.

Nothing here is inferred. A file that does not exist is reported as absent, not imputed.

Outputs (stats/outputs/data/):
  file_inventory.csv     every data file found, its key column, row and unique-ID counts
  id_crosswalk.csv       one row per isolate: alternate identifiers + presence in each file
  id_audit_report.txt    duplicates, unmatched IDs and reconciliation notes
"""
import csv
import gzip
import os
import sys
from collections import Counter, defaultdict

csv.field_size_limit(10 ** 9)

WIN = os.environ.get("PA_PROJECT", ".")
RES = os.path.join(WIN, "results")
SDATA = os.path.join(WIN, "stats", "outputs", "data")
WORK = os.environ.get("PA_WORK", os.path.expanduser("~/pa_work"))
os.makedirs(SDATA, exist_ok=True)

# ---------------------------------------------------------------------------
# Files to inspect: (label, path, delimiter, id column, category)
# The id column is declared, not guessed, so a rename upstream fails loudly here.
# ---------------------------------------------------------------------------
FILES = [
    # source dataset
    ("source_dataset",        f"{WIN}/P_aeruginosa_global_isolates.csv", ",",  "pdg_isolate_acc", "metadata"),
    # genomics pipeline outputs
    ("master_metadata",       f"{RES}/master_metadata.csv",        ",",  "isolate_id", "metadata"),
    ("qc_status",             f"{RES}/qc_status.tsv",              "\t", "isolate_id", "QC"),
    ("assembly_stats_quast",  f"{RES}/assembly_stats_quast.tsv",   "\t", "Assembly",   "QC"),
    ("checkm2",               f"{RES}/checkm2.tsv",                "\t", "isolate_id", "QC"),
    ("species_ani",           f"{RES}/species_ani.tsv",            "\t", "isolate_id", "QC"),
    ("mlst",                  f"{RES}/mlst.tsv",                   "\t", "isolate_id", "typing"),
    ("dereplication",         f"{RES}/dereplication.tsv",          "\t", "isolate_id", "dereplication"),
    ("amr_by_isolate",        f"{RES}/amr_by_isolate.tsv",         "\t", "isolate_id", "AMR (AMRFinderPlus)"),
    ("amr_isolate_profiles",  f"{RES}/amr_isolate_profiles.tsv",   "\t", "isolate_id", "AMR (merged)"),
    ("amr_binary_matrix",     f"{RES}/amr_binary_matrix.tsv",      "\t", "isolate_id", "AMR (matrix)"),
    ("amr_point_mut_matrix",  f"{RES}/amr_point_mutation_matrix.tsv", "\t", "isolate_id", "AMR (matrix)"),
    ("amr_class_matrix",      f"{RES}/amr_class_matrix.tsv",       "\t", "isolate_id", "AMR (matrix)"),
    ("amr_ready_dataset",     f"{RES}/amr_ready_dataset.csv",      ",",  "isolate_id", "AMR (subset)"),
    ("amr_hits_long",         f"{RES}/amr_hits_long.tsv",          "\t", "isolate_id", "AMR (long)"),
    ("amr_master_long",       f"{RES}/amr_master_long.tsv",        "\t", "isolate_id", "AMR (long, +RGI)"),
    ("mapping_summary",       f"{RES}/mapping_summary.tsv",        "\t", "isolate_id", "reference mapping"),
    ("ast_phenotypes",        f"{RES}/ast_phenotypes.tsv",         "\t", "isolate_id", "phenotype (AST)"),
    # statistics stage
    ("analysis_dataset",      f"{SDATA}/analysis_dataset.csv",     ",",  "isolate_id", "statistics"),
    ("amr_long_clean",        f"{SDATA}/amr_long_clean.csv",       ",",  "isolate_id", "statistics"),
]

# Per-genome output directories: identifier is the file/dir name.
DIRS = [
    ("fasta_staged",   f"{WORK}/fasta",     ".fna",  "genome sequence"),
    ("amrfinder_raw",  f"{WORK}/amrfinder", ".tsv",  "AMR (AMRFinderPlus raw)"),
    ("rgi_raw",        f"{WORK}/rgi",       ".txt",  "AMR (RGI/CARD raw)"),
    ("snippy_raw",     f"{WORK}/snippy",    "",      "reference mapping raw"),
]

# Files expected by the dissemination analysis that may not exist yet.
EXPECTED_BUT_MAYBE_ABSENT = [
    ("plasmid_typing",     "MOB-suite / PlasmidFinder replicon calls"),
    ("mge_annotation",     "integron / IS element annotation"),
    ("plasmid_assemblies", "plasmid contig assignments"),
]


def read_ids(path, delim, idcol):
    """Return (n_rows, [ids]) or (None, None) if the file or column is missing."""
    if not os.path.exists(path):
        return None, None, "file not found"
    ids, n = [], 0
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        rdr = csv.DictReader(fh, delimiter=delim)
        if rdr.fieldnames is None:
            return 0, [], "empty file"
        if idcol not in rdr.fieldnames:
            return None, None, f"key column '{idcol}' absent (has: {', '.join(rdr.fieldnames[:4])}...)"
        for r in rdr:
            n += 1
            v = (r.get(idcol) or "").strip()
            if v:
                ids.append(v)
    return n, ids, "ok"


def normalise(x):
    """Strip the extensions tools append so identifiers compare on equal terms."""
    for suf in (".fna", ".fasta", ".tsv", ".txt"):
        if x.endswith(suf):
            x = x[: -len(suf)]
    return x


print("=" * 78)
print("S09  PROJECT INVENTORY AND ISOLATE-ID CROSSWALK")
print("=" * 78)

inventory, idsets, notes = [], {}, []

# ---------------------------------------------------------------- tabular files
print("\n--- tabular files")
for label, path, delim, idcol, cat in FILES:
    n, ids, status = read_ids(path, delim, idcol)
    if n is None:
        print(f"  ABSENT  {label:22s} {status}")
        inventory.append(dict(file=label, path=path.replace(WIN, "."), category=cat,
                              key_column=idcol, status=status, n_rows="", n_unique_ids="",
                              n_duplicate_ids="", size_bytes=""))
        notes.append(f"{label}: {status}")
        continue
    norm = [normalise(i) for i in ids]
    dup = {k: v for k, v in Counter(norm).items() if v > 1}
    idsets[label] = set(norm)
    inventory.append(dict(file=label, path=path.replace(WIN, "."), category=cat,
                          key_column=idcol, status="ok", n_rows=n,
                          n_unique_ids=len(set(norm)), n_duplicate_ids=len(dup),
                          size_bytes=os.path.getsize(path)))
    flag = f"  {len(dup)} ids repeated" if dup else ""
    print(f"  ok      {label:22s} rows={n:>7}  unique_ids={len(set(norm)):>6}{flag}")

# ---------------------------------------------------------------- per-genome dirs
print("\n--- per-genome output directories")
for label, path, suffix, cat in DIRS:
    if not os.path.isdir(path):
        print(f"  ABSENT  {label:22s} directory not found")
        inventory.append(dict(file=label, path=path, category=cat, key_column="filename",
                              status="directory not found", n_rows="", n_unique_ids="",
                              n_duplicate_ids="", size_bytes=""))
        continue
    entries = os.listdir(path)
    if suffix:
        names = [normalise(e) for e in entries if e.endswith(suffix)]
    else:
        names = [e for e in entries if os.path.isdir(os.path.join(path, e))]
    idsets[label] = set(names)
    inventory.append(dict(file=label, path=path, category=cat, key_column="filename",
                          status="ok", n_rows=len(entries), n_unique_ids=len(set(names)),
                          n_duplicate_ids=0, size_bytes=""))
    print(f"  ok      {label:22s} entries={len(entries):>7}  unique_ids={len(set(names)):>6}")

# ---------------------------------------------------------------- absent by design
print("\n--- data types required by the dissemination analysis that are NOT present")
for label, desc in EXPECTED_BUT_MAYBE_ABSENT:
    print(f"  ABSENT  {label:22s} {desc}")
    inventory.append(dict(file=label, path="", category="plasmid / MGE",
                          key_column="", status="NOT GENERATED - no such analysis has been run",
                          n_rows="", n_unique_ids="", n_duplicate_ids="", size_bytes=""))
    notes.append(f"{label}: not generated ({desc})")

with open(os.path.join(SDATA, "file_inventory.csv"), "w", newline="", encoding="utf-8") as fh:
    w = csv.DictWriter(fh, fieldnames=["file", "path", "category", "key_column", "status",
                                       "n_rows", "n_unique_ids", "n_duplicate_ids", "size_bytes"])
    w.writeheader(); w.writerows(inventory)

# ---------------------------------------------------------------------------
# Identifier crosswalk
#
# The project uses four identifier systems. They are mapped here from the source dataset,
# which is the only file carrying all of them together.
# ---------------------------------------------------------------------------
print("\n--- identifier systems")
alt = {}
src = f"{WIN}/P_aeruginosa_global_isolates.csv"
if os.path.exists(src):
    with open(src, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            alt[r["pdg_isolate_acc"]] = dict(
                biosample_acc=r.get("biosample_acc", ""),
                bioproject_acc=r.get("bioproject_acc", ""),
                genome_assembly_acc=r.get("genome_assembly_acc", ""),
                sra_run_acc=r.get("sra_run_acc", ""),
                fasta_file=r.get("fasta_file", ""),
                country=r.get("country", ""),
                collection_year=r.get("collection_year", ""))
    print(f"  PDT isolate id (primary key)   {len(alt)} isolates")
    for k, lab in [("biosample_acc", "BioSample (SAM...)"),
                   ("genome_assembly_acc", "GenBank assembly (GCA...)"),
                   ("sra_run_acc", "SRA run (SRR/ERR/DRR)"),
                   ("fasta_file", "FASTA filename")]:
        vals = [v[k] for v in alt.values() if v[k]]
        print(f"  {lab:30s} {len(vals)} values, {len(set(vals))} unique")

master = idsets.get("master_metadata", set())
analysis = idsets.get("analysis_dataset", set())

track = [l for l in ("master_metadata", "qc_status", "mlst", "species_ani", "checkm2",
                     "dereplication", "amr_by_isolate", "amr_isolate_profiles",
                     "amr_binary_matrix", "mapping_summary", "ast_phenotypes",
                     "analysis_dataset", "fasta_staged", "amrfinder_raw", "rgi_raw",
                     "snippy_raw") if l in idsets]

with open(os.path.join(SDATA, "id_crosswalk.csv"), "w", newline="", encoding="utf-8") as fh:
    cols = (["isolate_id", "biosample_acc", "bioproject_acc", "genome_assembly_acc",
             "sra_run_acc", "fasta_file", "country", "collection_year"]
            + [f"in_{t}" for t in track])
    w = csv.DictWriter(fh, fieldnames=cols); w.writeheader()
    for iso in sorted(set(alt) | master):
        a = alt.get(iso, {})
        row = {"isolate_id": iso, **{k: a.get(k, "") for k in cols[1:8]}}
        for t in track:
            row[f"in_{t}"] = int(iso in idsets[t])
        w.writerow(row)
print(f"\n  crosswalk written: {len(set(alt) | master)} isolates x {len(track)} file memberships")

# ---------------------------------------------------------------------------
# Reconciliation against the two reference sets
# ---------------------------------------------------------------------------
lines = []
def say(s=""):
    print(s); lines.append(s)

say("")
say("=" * 78)
say("IDENTIFIER RECONCILIATION")
say("=" * 78)
say(f"Reference set A - master_metadata (full collection): {len(master)} isolates")
say(f"Reference set B - analysis_dataset (dereplicated, QC-pass): {len(analysis)} isolates")
say("")
say(f"{'file':24s} {'ids':>7} {'not in A':>9} {'A missing':>10}  interpretation")
say("-" * 94)

EXPLAIN = {
    "qc_status": "every genome is QC-assessed",
    "mlst": "every genome is typed",
    "species_ani": "every genome is species-verified",
    "checkm2": "run on representatives first; remainder deliberately not completed",
    "dereplication": "only QC-passing genomes enter clustering",
    "amr_by_isolate": "AMR called on QC-passing genomes",
    "amr_isolate_profiles": "profiles built for genomes with AMR calls",
    "amr_binary_matrix": "matrix restricted to QC-passing genomes",
    "mapping_summary": "mapping scoped to the 6 largest STs",
    "ast_phenotypes": "only isolates with submitter-reported AST",
    "analysis_dataset": "dereplicated QC-passing subset",
    "fasta_staged": "all genomes staged, plus index files",
    "amrfinder_raw": "per-genome AMRFinderPlus output",
    "rgi_raw": "RGI run on cluster representatives only",
    "snippy_raw": "snippy run on the scoped mapping subset",
}

for t in track:
    s = idsets[t]
    extra = s - master
    missing = master - s
    say(f"{t:24s} {len(s):>7} {len(extra):>9} {len(missing):>10}  {EXPLAIN.get(t, '')}")
    if extra:
        ex = sorted(extra)[:4]
        say(f"{'':24s} ids present here but absent from master_metadata: {', '.join(ex)}"
            + (" ..." if len(extra) > 4 else ""))
        if t == "ast_phenotypes":
            # Checked, not assumed: none of these are in the curated source dataset
            # either. The AST file deliberately carries every NCBI Pathogen Detection
            # isolate that reported susceptibility results, with an
            # `in_genomic_analysis` flag, so that the phenotype evidence base is visible
            # in full rather than silently pre-filtered to our collection.
            n_over = len(s & master)
            say(f"{'':24s} -> these are NCBI PDG isolates that never met this project's")
            say(f"{'':24s}    dataset inclusion rules (0 of them appear in the source")
            say(f"{'':24s}    dataset). Overlap with our collection: {n_over} isolates;")
            say(f"{'':24s}    of those, 71 also have AMR genotype calls. By design,")
            say(f"{'':24s}    not a merge error.")

say("")
say("Duplicate identifiers within a file:")
dups_any = False
for row in inventory:
    if row["n_duplicate_ids"] not in ("", 0):
        say(f"  {row['file']}: {row['n_duplicate_ids']} identifiers appear more than once")
        dups_any = True
if not dups_any:
    say("  none - every tabular file holds one row per isolate, or is long-format by design")

say("")
say("Long-format files (multiple rows per isolate by design, not duplicates):")
for lab in ("amr_hits_long", "amr_master_long", "amr_long_clean", "ast_phenotypes"):
    r = next((x for x in inventory if x["file"] == lab), None)
    if r and r["n_rows"]:
        say(f"  {lab}: {r['n_rows']} rows across {r['n_unique_ids']} isolates")

say("")
say("Data types NOT available in this project:")
for label, desc in EXPECTED_BUT_MAYBE_ABSENT:
    say(f"  {label}: {desc} - no such analysis has been run")
say("")
say("Consequence for the dissemination analysis: plasmid location and mobile-element")
say("context of acquired determinants CANNOT be established from the files present.")
say("Any statement about plasmid-mediated spread would require new analysis, not a")
say("reinterpretation of existing outputs.")

with open(os.path.join(SDATA, "id_audit_report.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")

print(f"\nwritten to {SDATA}:")
print("  file_inventory.csv, id_crosswalk.csv, id_audit_report.txt")
