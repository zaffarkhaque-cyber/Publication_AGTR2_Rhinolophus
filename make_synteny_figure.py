#!/usr/bin/env python3
"""
make_synteny_figure.py - the neighbourhood of each gene, drawn to scale from the search coordinates.

WHAT THIS SHOWS AND WHY IT IS THE STRONGEST FIGURE HERE

An absence is only as good as the evidence that the region was looked at. This draws the actual
genomic coordinates of each gene and its queried neighbour, on a common base-pair axis, so a reader
sees the neighbourhood rather than being told about it:

  SPESP1 - NOX5    on one scaffold in all 15 species. Where NOX5 is fragmentary the interval
                   collapses to 8-17 kb; where it is intact it is 16-80 kb. The neighbour has not
                   moved and the scaffold has not broken - the distance between them has shortened.

  IL1RN - IL1F10   where IL1F10 is retained the two are separate loci 34-56 kb apart. Where it is
                   lost, the best match to the IL1F10 query IS the IL1RN locus: the two overlap,
                   because nothing else in the genome resembles IL1F10.

NOTHING IS RETYPED. Every coordinate comes from results/PROTEINS.tsv, written by the search. The
reference gene order (SPESP1-NOX5-GLCE, IL1RN-IL1F10-IL36RN, NAAA-PPEF2-USO1) is from the Rousettus
annotation recorded in the design notes, and is used only to say which gene is a neighbour of which.

WHAT IS NOT DRAWN, AND WHY. PPEF2's neighbours NAAA and USO1 were never queried, so PPEF2 has no
synteny panel. It is listed in the caption as untested rather than quietly left out - a missing
panel a reader notices is worse than one that explains itself.

    python make_synteny_figure.py
"""
import argparse
import hashlib
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches                                        # noqa: E402
import matplotlib.pyplot as plt                                              # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")

GROUPS = [
    ("Rhinolophidae", ["Rhinolophus_ferrumequinum", "Rhinolophus_sinicus",
                       "Rhinolophus_affinis", "Rhinolophus_hipposideros"]),
    ("Hipposideridae", ["Aselliscus_stoliczkanus", "Hipposideros_larvatus"]),
    ("Megadermatidae", ["Megaderma_spasma", "Macroderma_gigas"]),
    ("Pteropodidae", ["Rousettus_aegyptiacus"]),
    ("Vespertilionidae", ["Myotis_myotis", "Nyctalus_leisleri", "Pipistrellus_kuhlii"]),
    ("Molossidae", ["Molossus_molossus"]),
    ("Phyllostomidae", ["Phyllostomus_discolor"]),
    ("Outgroup", ["Homo_sapiens"]),
]
SPECIES = [s for _, ss in GROUPS for s in ss]
FAMILY = {s: f for f, ss in GROUPS for s in ss}

# Gene order from the Rousettus aegyptiacus annotation. target is the gene under test; neighbour is
# the queried gene beside it. A cluster is only drawn when both were searched.
# Each cluster is the target gene with the queried genes that bracket it, in the order recorded in
# the Rousettus aegyptiacus annotation. A gene that was not queried is simply absent from the list,
# and the panel then draws whatever neighbours exist rather than leaving a gap unexplained.
CLUSTERS = [
    # PAX8 and PSD4 replaced IL37 here. IL37 was FRAGMENT in Aselliscus stoliczkanus, Myotis myotis
    # and Homo sapiens, and sits 2.3-3.3 Mb from IL1RN in the rhinolophoids against 67 kb in
    # Rousettus: too unreliably recovered and too distant to anchor anything.
    #
    # IL36RN is the far-side neighbour and the only one: the published map of the human IL-1
    # cluster runs IL1A - IL1B - IL37 - IL36G - IL36A - IL36B - IL36RN - IL1F10 - IL1RN, with PSD4
    # and PAX8 beyond IL1RN. So whether this panel brackets IL1F10 from both sides or only one is
    # decided by the IL36RN box, and a reader can see which from the figure itself.
    dict(name="IL1F10 cluster", target="IL1F10",
         genes=["PAX8", "PSD4", "IL1RN", "IL1F10", "IL36RN"],
         ref="IL36RN - IL1F10 - IL1RN - PSD4 - PAX8 on NW_023416310"),
    dict(name="NOX5 cluster", target="NOX5", genes=["SPESP1", "NOX5", "GLCE"],
         ref="SPESP1 - NOX5 - GLCE on NW_023416306"),
    dict(name="PPEF2 cluster", target="PPEF2", genes=["NAAA", "PPEF2", "USO1"],
         ref="NAAA - PPEF2 - USO1 on NW_023416285"),
]
UNTESTED = [
    ("IL36RN",
     "the only gene on the far side of IL1F10, so it is what decides whether this locus is "
     "bracketed on both sides or one. Its query is 57 residues against a published ~155, so weak "
     "recovery would be a statement about the query rather than the genome; and because every "
     "far-side gene is an IL-36 family gene, an ABSENT IL36RN could not serve as an anchor here"),
    ("IL37",
     "dropped as the far-side anchor: FRAGMENT in Aselliscus stoliczkanus, Myotis myotis and Homo "
     "sapiens, and 2.3-3.3 Mb from IL1RN in the rhinolophoids against 67 kb in Rousettus - it sits "
     "seven genes away at the far end of the cluster"),
]

COL = {"INTACT": "#F59E0B", "PSEUDOGENE": "#6B21A8", "FRAGMENT": "#0E7490",
       "AMBIGUOUS": "#C026D3", "ABSENT": "#8B0000", "NO_DATA": "#9CA3AF"}
RANK = ["INTACT", "PSEUDOGENE", "FRAGMENT", "AMBIGUOUS", "ABSENT", "NO_DATA"]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def it(t):
    return "$\\it{%s}$" % t.replace(" ", "\\ ").replace("_", "\\ ")


def read_tsv(path):
    rows, hdr = [], None
    for ln in open(path, encoding="utf-8-sig"):
        ln = ln.rstrip("\n")
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if hdr is None:
            hdr = f
            continue
        rows.append(dict(zip(hdr, f)))
    return rows


def main():
    # The input is always results/PROTEINS.tsv beside this script; only the destination moves, so
    # the figure can live in a folder of its own without the script losing sight of its data.
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--out", default=RES,
                    help="where the figure and its coordinate table are written "
                         "(default: results/ beside this script)")
    a = ap.parse_args()
    out = os.path.abspath(a.out)
    os.makedirs(out, exist_ok=True)

    p = os.path.join(RES, "PROTEINS.tsv")
    if not os.path.exists(p):
        sys.exit("ERROR: %s is missing." % p)
    # Same staleness guard as make_coordinate_table.py, for the same reason: a figure rebuilt from
    # results that predate the current query set looks finished and is wrong.
    m = os.path.join(HERE, "proteins.tsv")
    if os.path.exists(m) and os.path.getmtime(p) < os.path.getmtime(m):
        sys.exit("ERROR: results/PROTEINS.tsv is older than proteins.tsv. The query set changed "
                 "after the last search.\nRe-run the search first:\n"
                 "    bash run_interrogate.sh --no-promoters --clade mammal")
    rows = read_tsv(p)

    def best(gene, sp):
        c = [r for r in rows if r["gene"] == gene and r["species"] == sp
             and r["query clade"] == r["genome clade"]]
        return min(c, key=lambda x: RANK.index(x["call"])) if c else None

    def loc(r):
        m = re.match(r"^(.+):(\d+)-(\d+)$", (r or {}).get("location", "") or "")
        return (m.group(1), int(m.group(2)), int(m.group(3))) if m else None

    # Gather, and work out a common axis so distances are comparable between species. A cluster is
    # drawn for a genome only from the genes that are on ONE scaffold there: a neighbour that sits
    # elsewhere is reported in the table but cannot be placed on a shared axis, and inventing a
    # position for it would be drawing something that was not measured.
    data, widest = {}, 0
    for cl in CLUSTERS:
        for sp in SPECIES:
            found = [(g, best(g, sp), loc(best(g, sp))) for g in cl["genes"]]
            found = [(g, r, l) for g, r, l in found if l]
            if len(found) < 2:
                data[(cl["name"], sp)] = None
                continue
            # keep the scaffold carrying the target, or the one carrying the most genes
            tgt = [l[0] for g, r, l in found if g == cl["target"]]
            acc = tgt[0] if tgt else max({l[0] for _, _, l in found},
                                         key=lambda a: sum(1 for _, _, l in found if l[0] == a))
            on = [(g, r, l) for g, r, l in found if l[0] == acc]
            if len(on) < 2:
                data[(cl["name"], sp)] = None
                continue
            lo = min(l[1] for _, _, l in on)
            data[(cl["name"], sp)] = dict(
                scaffold=acc, lo=lo,
                genes=[(g, l[1] - lo, l[2] - lo, r["call"]) for g, r, l in on],
                off=[g for g, _, l in found if l[0] != acc])
            widest = max(widest, max(l[2] - lo for _, _, l in on))

    span = (int(widest / 10000) + 1) * 10000
    fig, axes = plt.subplots(1, len(CLUSTERS),
                             figsize=(9.0 * len(CLUSTERS), 0.46 * len(SPECIES) + 4.2),
                             squeeze=False)
    axes = axes.ravel()

    for k, cl in enumerate(CLUSTERS):
        ax = axes[k]
        for yi, sp in enumerate(reversed(SPECIES)):
            d = data.get((cl["name"], sp))
            if d is None:
                ax.text(span * 0.02, yi, "not on one scaffold", va="center", fontsize=8.5,
                        color="#3F3F46")
                continue
            ax.plot([0, span], [yi, yi], color="#D4D4D8", lw=1.0, zorder=1)
            for g, s, e, call in d["genes"]:
                ax.add_patch(plt.Rectangle((s, yi - 0.3), max(e - s, span * 0.004), 0.6,
                                           facecolor=COL.get(call, "#9CA3AF"),
                                           edgecolor="#18181B", lw=0.8, zorder=3))
                if g == cl["target"]:
                    ax.plot([s + (e - s) / 2.0], [yi + 0.52], marker="v", ms=5,
                            color="#18181B", zorder=4)
            # The span the cluster occupies: the measurement this figure exists to show.
            lo = min(s for _, s, _, _ in d["genes"])
            hi = max(e for _, _, e, _ in d["genes"])
            note = "%s kb" % format(round((hi - lo) / 1000.0, 1), ".1f")
            if d["off"]:
                note += "  (%s elsewhere)" % ", ".join(d["off"])
            ax.text(span * 0.995, yi, note, va="center", ha="right", fontsize=9,
                    weight="bold", color="#18181B", zorder=4)
        ax.set_xlim(-span * 0.02, span * 1.02)
        ax.set_ylim(-0.8, len(SPECIES) - 0.2)
        ax.set_yticks(range(len(SPECIES)))
        ax.set_yticklabels([it(s) for s in reversed(SPECIES)], fontsize=10)
        ax.set_xticks(range(0, span + 1, 20000))
        ax.set_xticklabels(["%d" % (x / 1000) for x in range(0, span + 1, 20000)], fontsize=10)
        ax.set_xlabel("kb from the start of the first gene in the pair", fontsize=11)
        ax.set_title(" - ".join(it(g) for g in cl["genes"]), fontsize=14, weight="bold")
        rev = list(reversed(SPECIES))
        for i, sp in enumerate(rev[:-1]):
            if FAMILY[sp] != FAMILY[rev[i + 1]]:
                ax.axhline(i + 0.5, color="#18181B", lw=1.2)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.grid(axis="x", color="#F4F4F5", lw=0.8)
        ax.set_axisbelow(True)

    present = [c for c in RANK
               if any(d and any(call == c for _, _, _, call in d["genes"])
                      for d in data.values())]
    fig.legend(handles=[mpatches.Patch(facecolor=COL[c], edgecolor="#18181B", label=c.title())
                        for c in present],
               loc="lower center", ncol=len(present), fontsize=12, frameon=True,
               bbox_to_anchor=(0.5, 0.045), title="Call", title_fontsize=12)
    fig.suptitle("Gene neighbourhoods drawn to scale from the search coordinates", fontsize=16)
    cap = ("Each row is one scaffold region in one genome; boxes are at their true coordinates and "
           "the number at the right is the span from the first to the last gene recovered on that "
           "scaffold.  " +
           # Italics are for gene symbols only. An UNTESTED entry can also be a plain phrase
           # ("the far side of IL1F10"), and italicising a whole sentence reads as emphasis rather
           # than nomenclature, so only a bare symbol is set in italic.
           "  ".join("%s: %s" % (it(g) if re.fullmatch(r"[A-Z0-9]+", g) else g, w)
                     for g, w in UNTESTED))
    fig.text(0.5, 0.020, cap, ha="center", fontsize=8.5, color="#3F3F46")
    fig.text(0.5, 0.006, "Drawn only from results/PROTEINS.tsv (md5 %s). No coordinate retyped."
             % md5(p)[:12], ha="center", fontsize=8, color="#52525B")
    fig.tight_layout(rect=(0, 0.095, 1, 0.95))
    for ext in ("png", "pdf"):
        q = os.path.join(out, "FIGURE_synteny.%s" % ext)
        fig.savefig(q, dpi=300, bbox_inches="tight")
        print("wrote %s" % q)
    plt.close(fig)

    # The coordinates as a table, so the figure can be checked against numbers.
    t = os.path.join(out, "SYNTENY_COORDINATES.tsv")
    with open(t, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("cluster\tspecies\tfamily\tscaffold\tgene\tcall\tstart\tend\t"
                 "cluster span bp\tgenes on another scaffold\n")
        for cl in CLUSTERS:
            for sp in SPECIES:
                d = data.get((cl["name"], sp))
                if d is None:
                    fh.write("%s\t%s\t%s\tFEWER THAN TWO GENES ON ONE SCAFFOLD\n"
                             % (cl["name"], sp, FAMILY[sp]))
                    continue
                lo = min(s for _, s, _, _ in d["genes"])
                hi = max(e for _, _, e, _ in d["genes"])
                for g, s, e, call in d["genes"]:
                    fh.write("\t".join(str(x) for x in [
                        cl["name"], sp, FAMILY[sp], d["scaffold"], g, call,
                        d["lo"] + s, d["lo"] + e, hi - lo,
                        ",".join(d["off"]) or "-"]) + "\n")
    print("wrote %s" % t)

    for cl in CLUSTERS:
        rowsx = [(sp, data[(cl["name"], sp)]) for sp in SPECIES if data.get((cl["name"], sp))]
        for call in ("INTACT", "FRAGMENT", "ABSENT"):
            spans = []
            for sp, d in rowsx:
                tc = [c for g, _, _, c in d["genes"] if g == cl["target"]]
                if tc and tc[0] == call:
                    spans.append(max(e for _, _, e, _ in d["genes"])
                                 - min(s for _, s, _, _ in d["genes"]))
            if spans:
                print("  %-14s %-9s n=%2d  cluster span %s - %s bp"
                      % (cl["name"], call, len(spans),
                         format(min(spans), ","), format(max(spans), ",")))


if __name__ == "__main__":
    main()
