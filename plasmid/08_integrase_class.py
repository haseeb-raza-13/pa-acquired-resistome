#!/usr/bin/env python3
"""
P08 - assign an integron class to every integrase IntegronFinder detected.

IntegronFinder finds the integrase with the intersection of two HMMs (tyrosine recombinase
and the integron-specific IntI motif) and labels it "intI". It does not say which class, and
the manuscript's earlier wording "class 1 integron" rested on the 3'-CS marker proxy
(qacEdelta1/qacE/sul1), which is a class 1 feature but is not the integrase itself.

Method. Each intI coding sequence is cut from the assembly at the coordinates IntegronFinder
reported, translated (table 11), and compared by blastp with one reference protein per
mobile integron class. Integrase classes differ from one another by roughly 40-60% amino
acid identity, whereas members of one class are typically >95% identical, so a 90% identity
and 80% query coverage threshold separates them without ambiguity. Anything below it is
recorded as "other", which in P. aeruginosa would be a chromosomal or divergent integrase.

References (NCBI RefSeq, fetched at run time and cached; accessions fixed here):
  WP_000845048.1  MULTISPECIES: class 1 integron integrase IntI1 [Bacteria], 337 aa
  WP_447852237.1  class 2 integron integrase IntI2 [Escherichia coli], 325 aa
  WP_013250880.1  class 3 integron integrase IntI3 [Escherichia coli], 346 aa

Outputs:
  stats/outputs/data/integrase_class.csv   one row per integrase-bearing element
  stats/outputs/logs/P08_integrase_class.txt
"""

import collections
import csv
import gzip
import io
import os
import subprocess
import sys
import urllib.request

ROOT = os.environ.get("PA_PROJECT", ".")
WORK = os.path.join(os.environ.get("PA_WORK", os.path.expanduser("~/pa_work")), "plasmid", "intI")
DATA = os.path.join(ROOT, "stats", "outputs", "data")
LOGS = os.path.join(ROOT, "stats", "outputs", "logs")
BLAST = os.path.join(os.environ.get("CONDA_ROOT", os.path.expanduser("~/miniforge3")), "envs", "pa_integron", "bin")
os.makedirs(WORK, exist_ok=True)

REFS = {"WP_000845048.1": "IntI1", "WP_447852237.1": "IntI2", "WP_013250880.1": "IntI3"}
MIN_ID, MIN_COV = 90.0, 80.0

REPORT = []


def say(s=""):
    print(s)
    REPORT.append(s)


BASES = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AA[16 * i + 4 * j + k]
         for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")


def translate(nt):
    prot = [CODON.get(nt[i:i + 3].upper(), "X") for i in range(0, len(nt) - 2, 3)]
    if prot:
        prot[0] = "M"               # alternative start codons (GTG, TTG) initiate as Met
    return "".join(prot).rstrip("*")


# ------------------------------------------------------------ 1. references
ref_faa = os.path.join(WORK, "intI_references.faa")
if not os.path.exists(ref_faa):
    url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&rettype=fasta"
           "&retmode=text&id=" + ",".join(REFS))
    with urllib.request.urlopen(url, timeout=60) as r:
        txt = r.read().decode()
    if txt.count(">") != len(REFS):
        sys.exit("reference fetch returned an unexpected record count:\n" + txt[:500])
    with open(ref_faa, "w") as f:
        f.write(txt)
say(f"references: {', '.join(f'{a} ({c})' for a, c in REFS.items())}")

# ------------------------------------------------------------ 2. extract and translate
with io.open(os.path.join(DATA, "integron_elements.csv"), encoding="utf-8", newline="") as f:
    elements = [r for r in csv.DictReader(f) if r["has_integrase"] == "1"]
with io.open(os.path.join(ROOT, "plasmid", "analysis_set_fasta.tsv"), encoding="utf-8") as f:
    gz_of = {r["isolate_id"]: r["fasta_file"] for r in csv.DictReader(f, delimiter="\t")}

by_genome = collections.defaultdict(list)
for e in elements:
    by_genome[e["isolate_id"]].append(e)

qry_faa = os.path.join(WORK, "intI_queries.faa")
n_q = 0
with open(qry_faa, "w") as out:
    for iid, es in sorted(by_genome.items()):
        want = {e["contig"] for e in es}
        seqs, cur = {}, None
        with gzip.open(os.path.join(ROOT, "fasta", gz_of[iid]), "rt") as f:
            for line in f:
                if line.startswith(">"):
                    cur = line[1:].split()[0]
                    cur = cur if cur in want else None
                    if cur:
                        seqs[cur] = []
                elif cur:
                    seqs[cur].append(line.strip())
        for e in es:
            s = "".join(seqs.get(e["contig"], []))
            b, en = int(e["intI_begin"]), int(e["intI_end"])
            nt = s[b - 1:en]
            if e["intI_strand"] == "-1":
                nt = nt.translate(COMP)[::-1]
            p = translate(nt)
            if len(p) < 50:
                continue
            out.write(f">{iid}|{e['integron_id']}|{e['contig']}\n{p}\n")
            n_q += 1
say(f"integrase sequences extracted: {n_q:,} from {len(by_genome):,} genomes")

# ------------------------------------------------------------ 3. blastp
hits_tsv = os.path.join(WORK, "intI_vs_refs.tsv")
subprocess.run([os.path.join(BLAST, "makeblastdb"), "-in", ref_faa, "-dbtype", "prot",
                "-out", os.path.join(WORK, "intI_refs")], check=True, capture_output=True)
subprocess.run([os.path.join(BLAST, "blastp"), "-query", qry_faa,
                "-db", os.path.join(WORK, "intI_refs"), "-outfmt",
                "6 qseqid sseqid pident length qlen slen evalue bitscore",
                "-max_target_seqs", "3", "-evalue", "1e-10", "-out", hits_tsv],
               check=True, capture_output=True)

best = {}
with open(hits_tsv) as f:
    for line in f:
        q, s, pid, ln, ql, sl, ev, bs = line.rstrip("\n").split("\t")
        if q not in best or float(bs) > best[q][-1]:
            acc = s.split("|")[1] if "|" in s else s
            best[q] = (acc, float(pid), 100 * int(ln) / int(ql), float(bs))

rows = []
for q in (l[1:].strip() for l in open(qry_faa) if l.startswith(">")):
    iid, ident, contig = q.split("|")
    if q in best:
        acc, pid, cov, _ = best[q]
        cls = REFS.get(acc, acc) if pid >= MIN_ID and cov >= MIN_COV else "other"
    else:
        acc, pid, cov, cls = "", 0.0, 0.0, "other"
    rows.append({"isolate_id": iid, "integron_id": ident, "contig": contig,
                 "integrase_class": cls, "best_reference": acc,
                 "pct_identity": round(pid, 1), "pct_query_coverage": round(cov, 1)})

with io.open(os.path.join(DATA, "integrase_class.csv"), "w", encoding="utf-8", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

cnt = collections.Counter(r["integrase_class"] for r in rows)
say("integrase class (>=90% identity, >=80% coverage to the class reference):")
for k, v in cnt.most_common():
    say(f"  {k:8s} {v:6,d}  ({100 * v / len(rows):.1f}%)")
g_cls = collections.defaultdict(set)
for r in rows:
    g_cls[r["isolate_id"]].add(r["integrase_class"])
say(f"genomes with at least one IntI1: {sum('IntI1' in v for v in g_cls.values()):,} "
    f"of {len(g_cls):,} with an integrase")
other = [r for r in rows if r["integrase_class"] == "other"]
if other:
    ids = sorted(r["pct_identity"] for r in other)
    say(f"'other' integrases: identity to nearest reference median {ids[len(ids) // 2]}%, "
        f"range {ids[0]}-{ids[-1]}%")

with io.open(os.path.join(LOGS, "P08_integrase_class.txt"), "w", encoding="utf-8") as f:
    f.write("\n".join(REPORT) + "\n")
