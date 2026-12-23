#!/usr/bin/env python3
"""
P04 - pyCirclize figures for the mobile element stage.

Three panels, each answering a question the earlier figures could not:

  P1  determinant to replicon family. Which plasmid backbones carry which acquired
      determinants. This is the figure that replaces "at least one further vehicle".
  P2  determinant to MOB-suite primary cluster, for the clusters that actually carry
      acquired resistance.
  P3  vehicle composition per determinant, as a stacked bar: plasmid, chromosome, untyped.
      A chord diagram cannot show the denominator, and the denominator is the point.

Conventions carried over from the existing chord figures, deliberately:
  * a chord is co-occurrence within single genomes. It has no direction and no arrowheads,
    and it does not indicate transfer, flow or transmission.
  * weights are GENOMES carrying the relationship, never observations.
  * an inclusion threshold is applied for legibility and is stated in the caption, with the
    complete data retained in the supplementary tables.
  * colour-vision-deficiency safe palette throughout.
  * no title, subtitle or caption is drawn inside the image; captions are text only.

Run inside the pa_circos environment.
"""

import collections
import csv
import io
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import pandas as pd
from pycirclize import Circos

ROOT = os.environ.get("PA_PROJECT", ".")
TAB = os.path.join(ROOT, "stats", "outputs", "tables")
FIG = os.environ.get("PA_FIG_DIR", os.path.join(ROOT, "stats", "outputs", "figures"))
os.makedirs(FIG, exist_ok=True)

# Okabe-Ito, safe for all common forms of colour vision deficiency
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442",
             "#0072B2", "#D55E00", "#CC79A7", "#999999"]

TOP_DETERMINANTS = 20      # stated in the caption; full data in table15/19/20
MIN_EDGE_GENOMES = 5       # an edge must be seen in at least this many genomes


def read_edges(path, cat_col):
    """Read a 03_assign_vehicles edge list, skipping its leading comment row."""
    if not os.path.exists(path):
        sys.exit(f"missing {path}; run 03_assign_vehicles.py first")
    with io.open(path, encoding="utf-8", newline="") as f:
        rows = [r for r in csv.reader(f) if r and not r[0].startswith("#")]
    hdr, body = rows[0], rows[1:]
    i_d, i_c, i_n = hdr.index("determinant"), hdr.index(cat_col), hdr.index("n_genomes")
    return [(r[i_d], r[i_c], int(r[i_n])) for r in body]


def chord(edges, out_name, cat_label, drop=()):
    """Chord diagram from an edge list, determinants on one side, categories on the other.

    `drop` removes categories that are an absence of information rather than a category.
    "untyped replicon" is the dominant such case: most plasmid contigs carry no replicon
    call at all, so leaving it in produces a figure that is mostly one grey wedge and says
    nothing about which backbones carry which determinants. The count is kept in
    table19 so nothing is hidden, and the caption states the exclusion.
    """
    edges = [(d, c, n) for d, c, n in edges if c not in drop]
    tot = collections.Counter()
    for d, c, n in edges:
        tot[d] += n
    keep = {d for d, _ in tot.most_common(TOP_DETERMINANTS)}
    edges = [(d, c, n) for d, c, n in edges if d in keep and n >= MIN_EDGE_GENOMES]
    if not edges:
        print(f"  {out_name}: no edges above threshold, skipped")
        return None

    dets = sorted({d for d, _, _ in edges})
    cats = sorted({c for _, c, _ in edges},
                  key=lambda c: -sum(n for _, cc, n in edges if cc == c))
    mat = pd.DataFrame(0, index=dets, columns=cats, dtype=int)
    for d, c, n in edges:
        mat.at[d, c] += n

    cat_col = {c: OKABE_ITO[i % len(OKABE_ITO)] for i, c in enumerate(cats)}
    link_cmap = [(d, c, cat_col[c]) for d, c, _ in edges]

    circos = Circos.chord_diagram(
        mat,
        space=2,
        r_lim=(93, 100),
        cmap={**{d: "#BBBBBB" for d in dets}, **cat_col},
        link_cmap=link_cmap,
        label_kws=dict(size=7, r=104, orientation="vertical"),
        link_kws=dict(direction=0, ec="white", lw=0.2, alpha=0.75),
    )
    # The circle fills the axes, so a legend placed inside the figure overlaps the sector
    # labels at the bottom of the ring. Anchoring it below the axes and saving with
    # bbox_inches="tight" expands the canvas to include it instead of overlapping.
    fig = circos.plotfig(figsize=(8.5, 8.5), dpi=100)
    nrow = (len(cats) + 3) // 4
    fig.legend(handles=[Patch(fc=cat_col[c], ec="#555555", lw=0.4, label=c) for c in cats],
               loc="upper center", ncol=min(4, max(1, len(cats))), frameon=False,
               fontsize=7, title=cat_label, title_fontsize=8,
               bbox_to_anchor=(0.5, -0.02 - 0.005 * nrow))
    save(fig, out_name)
    return mat


def stacked_vehicle(out_name):
    """Vehicle composition per determinant, with the denominator visible."""
    path = os.path.join(TAB, "table15_determinant_vehicle.csv")
    if not os.path.exists(path):
        sys.exit(f"missing {path}; run 03_assign_vehicles.py first")
    # the leading comment is written as a quoted CSV field, so it must be dropped after
    # parsing rather than by a line-level "#" test
    with io.open(path, encoding="utf-8", newline="") as f:
        raw = [r for r in csv.reader(f) if r and not r[0].startswith("#")]
    hdr, rows = raw[0], [dict(zip(raw[0], r)) for r in raw[1:]]
    rows = sorted(rows, key=lambda r: -int(r["genomes_carrying"]))[:TOP_DETERMINANTS]
    rows.reverse()

    det = [r["determinant"] for r in rows]
    # mutually exclusive categories, so the bar lengths equal the number of carriers
    pla = [int(r["plasmid_only"]) for r in rows]
    both = [int(r["both"]) for r in rows]
    chrom = [int(r["chromosome_only"]) for r in rows]
    unt = [int(r["untyped"]) for r in rows]

    fig, ax = plt.subplots(figsize=(7.2, 0.30 * len(det) + 1.4), dpi=100)
    left = [0] * len(det)
    for vals, lab, col in ((pla, "Plasmid only", OKABE_ITO[5]),
                           (both, "Both locations", OKABE_ITO[0]),
                           (chrom, "Chromosome only", OKABE_ITO[4]),
                           (unt, "Not assigned", OKABE_ITO[7])):
        ax.barh(det, vals, left=left, color=col, label=lab, height=0.72,
                edgecolor="white", linewidth=0.4)
        left = [a + b for a, b in zip(left, vals)]
    ax.set_xlabel("Genomes carrying the determinant", fontsize=9)
    ax.tick_params(axis="y", labelsize=7)
    ax.tick_params(axis="x", labelsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.legend(loc="lower right", frameon=False, fontsize=7.5)
    fig.tight_layout()
    save(fig, out_name)


def save(fig, name):
    stem = os.path.join(FIG, name)
    fig.savefig(stem + ".pdf", bbox_inches="tight")
    fig.savefig(stem + ".jpg", dpi=300, bbox_inches="tight")
    try:
        fig.savefig(stem + ".tiff", dpi=600, bbox_inches="tight",
                    pil_kwargs={"compression": "tiff_lzw"})
    except Exception as e:                                   # TIFF is optional
        print(f"  TIFF failed for {name}: {e}")
    plt.close(fig)
    sizes = []
    for ext in ("pdf", "jpg", "tiff"):
        p = stem + "." + ext
        sizes.append(f"{ext} {os.path.getsize(p)/1e6:.1f}MB" if os.path.exists(p)
                     else f"{ext} FAILED")
    print(f"  saved {name:38s} {' | '.join(sizes)}")



# ---------------------------------------------------------------------------
# Merged figure: both category views in one figure, sharing one determinant
# ordering and one legend.
#
# They are two circles rather than one. Clusters and replicon families are many-to-many,
# not hierarchical: of the clusters that survive the thresholds, roughly half carry no
# replicon call at all, including AC293, the most AMR-dense of them, while AF809 maps to
# four replicon families at once. Forcing them into a single ring would need about 70
# sectors and would have to invent a nesting the data does not contain.
#
# Links are coloured by the determinant's antimicrobial class, not by the category, so the
# same legend serves both panels and the figure reports classes rather than individual
# genes.
# ---------------------------------------------------------------------------
CLASS_SHORT = {
    "AMINOGLYCOSIDE": "Aminoglycoside", "BETA-LACTAM": "Beta-lactam",
    "SULFONAMIDE": "Sulfonamide", "TETRACYCLINE": "Tetracycline",
    "PHENICOL": "Phenicol", "QUINOLONE": "Quinolone", "MACROLIDE": "Macrolide",
    "TRIMETHOPRIM": "Trimethoprim", "RIFAMPICIN": "Rifampicin",
    "TIGECYCLINE": "Tigecycline", "BLEOMYCIN": "Bleomycin",
}


def determinant_classes():
    """Modal antimicrobial class per determinant, from the acquired determinant table."""
    path = os.path.join(ROOT, "stats", "outputs", "data", "acquired_amr_long.csv")
    tally = collections.defaultdict(collections.Counter)
    with io.open(path, encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            c = (r.get("antimicrobial_class") or "").strip().upper()
            if c:
                tally[r["determinant"]][c] += 1
    out = {}
    for det, c in tally.items():
        raw = c.most_common(1)[0][0]
        out[det] = CLASS_SHORT.get(raw, raw.title())
    return out


def chord_pair(out_name, n_top=18, min_edge=5):
    rep = read_edges(os.path.join(TAB, "table19_determinant_replicon_edges.csv"),
                     "replicon_family")
    clu = read_edges(os.path.join(TAB, "table20_determinant_cluster_edges.csv"),
                     "primary_cluster_id")
    rep = [(d, c, n) for d, c, n in rep if c != "untyped replicon"]

    # one determinant set and one order for both panels, ranked on the combined weight
    tot = collections.Counter()
    for d, _, n in rep + clu:
        tot[d] += n
    dets = [d for d, _ in tot.most_common(n_top)]
    det_order = sorted(dets)

    det_cls = determinant_classes()
    classes = sorted({det_cls.get(d, "Other") for d in dets})
    cls_col = {c: OKABE_ITO[i % len(OKABE_ITO)] for i, c in enumerate(classes)}

    def panel(edges, cat_sort_key):
        e = [(d, c, n) for d, c, n in edges if d in dets and n >= min_edge]
        cats = sorted({c for _, c, _ in e},
                      key=lambda c: -sum(n for _, cc, n in e if cc == c))
        mat = pd.DataFrame(0, index=det_order, columns=cats, dtype=int)
        for d, c, n in e:
            mat.at[d, c] += n
        mat = mat.loc[[d for d in det_order if mat.loc[d].sum() > 0]]
        cmap = {d: cls_col[det_cls.get(d, "Other")] for d in mat.index}
        cmap.update({c: "#CCCCCC" for c in cats})
        link_cmap = [(d, c, cls_col[det_cls.get(d, "Other")]) for d, c, _ in e
                     if d in mat.index]
        return Circos.chord_diagram(
            mat, space=2, r_lim=(93, 100), cmap=cmap, link_cmap=link_cmap,
            label_kws=dict(size=6, r=103, orientation="vertical"),
            link_kws=dict(direction=0, ec="white", lw=0.2, alpha=0.75))

    fig, axes = plt.subplots(1, 2, figsize=(15.6, 7.8), dpi=100,
                             subplot_kw=dict(polar=True))
    for ax, edges, title in ((axes[0], rep, "A   Replicon family"),
                             (axes[1], clu, "B   MOB-suite plasmid cluster")):
        panel(edges, None).plotfig(ax=ax)
        ax.set_title(title, loc="left", fontsize=9, fontweight="bold", pad=26)

    fig.legend(handles=[Patch(fc=cls_col[c], ec="#555555", lw=0.4, label=c)
                        for c in classes],
               loc="upper center", ncol=min(6, len(classes)), frameon=False,
               fontsize=7.5, title="Antimicrobial class of the determinant",
               title_fontsize=8.5, bbox_to_anchor=(0.5, 0.055))
    # a wide gutter is what keeps the two label rings apart; everything else is secondary
    fig.subplots_adjust(wspace=0.42, left=0.045, right=0.955, bottom=0.11, top=0.93)
    save(fig, out_name)

if __name__ == "__main__":
    print("P04: plasmid and integron figures")
    chord(read_edges(os.path.join(TAB, "table19_determinant_replicon_edges.csv"),
                     "replicon_family"),
          "plasmid01_determinant_by_replicon", "Replicon family",
          drop=("untyped replicon",))
    chord(read_edges(os.path.join(TAB, "table20_determinant_cluster_edges.csv"),
                     "primary_cluster_id"),
          "plasmid02_determinant_by_cluster", "MOB-suite primary cluster")
    stacked_vehicle("plasmid03_vehicle_composition")
    chord_pair("plasmid04_determinant_vehicles_merged")
    print("done")
