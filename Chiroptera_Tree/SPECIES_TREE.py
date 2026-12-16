#!/usr/bin/env python3
"""Draw the classification of the bat genomes examined in this study.

The figure is the indented bracket tree supplied by the author, redrawn as vector graphics so
that it prints at any size and so that the binomials can be set in italic. The connectors are
real line segments rather than box-drawing characters, because no font this script can rely on
is guaranteed to carry those glyphs and a missing glyph would be published as a blank.

Nothing here is a phylogeny. No branch length is drawn, no node is dated and no tree was
inferred: this is the classification as supplied, and the nesting is the author's. 'level' in
TAXONOMY.tsv is structural depth, not rank - the families of Yangochiroptera sit where the
superfamilies of Yinpterochiroptera sit, because no superfamily was interposed for them.

The tips are checked against TABLE1.tsv in both directions before anything is drawn. A bat in
the study that is missing from the tree stops the script, and so does a species on the tree that
the study never examined. Hipposideros caffer had already gone missing from one tree in this
project before this check existed; it will not go missing from this one.

Usage:
    python3 SPECIES_TREE.py
    python3 SPECIES_TREE.py --out results/SPECIES_TREE_notitle --no-title
"""

import argparse
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# The group names used by TABLE1.tsv. Listing the non-bat groups explicitly, rather than treating
# 'not a bat group' as the default, means a group added to TABLE1.tsv later cannot be classed as a
# non-bat by silence: it stops this script until somebody says which it is.
BAT_GROUPS = {"Rhinolophus", "Hipposideridae", "Other bats"}
NON_BAT_GROUPS = {"Mammals", "Hummingbirds", "Other birds"}

INK = "#8B1A1A"      # rank names, matching the other figures in this deposit
SPECIES = "#231309"
COMMON = "#8A7A6D"
LINE = "#C4B7AD"

RANK_WORD = {"order": "Order", "suborder": "Suborder",
             "superfamily": "Superfamily", "family": "Family"}

INDENT = 1.0         # data units per level of nesting
SPINE = 0.30         # where a parent's vertical connector sits, measured from its own text
PAD = 0.14           # gap between a name and its common name


def mathit(s):
    """A name in italic, or upright if mathtext would change what it says.

    matplotlib reads $..$ as mathtext, where an unescaped space is DROPPED, _ becomes a subscript
    and ^ a superscript. A binomial is safe once its space is escaped, but anything else would be
    silently reworded on the page, so such a name is left upright rather than risked.
    """
    if not s:
        return s
    if any(c in s for c in "_^${}\\"):
        return s
    return "$\\it{%s}$" % s.replace(" ", "\\ ")


def read_taxonomy(path):
    """The tree as rows of (level, kind, name, common), in file order."""
    rows = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if f[0] == "level":          # the header
                continue
            if len(f) < 4:
                f = f + [""] * (4 - len(f))
            rows.append((int(f[0]), f[1].strip(), f[2].strip(), f[3].strip()))
    if not rows:
        sys.exit("%s holds no rows" % path)
    return rows


def study_bats(path):
    """Every bat in TABLE1.tsv, as 'Genus species'."""
    if not os.path.exists(path):
        sys.exit("cannot find %s - pass --table1 with the right path" % path)
    bats, seen = set(), set()
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g = (r.get("group") or "").strip()
            seen.add(g)
            if g in BAT_GROUPS:
                bats.add((r["species"] or "").strip().replace("_", " "))
    unknown = seen - BAT_GROUPS - NON_BAT_GROUPS
    if unknown:
        sys.exit("TABLE1.tsv uses group(s) this script has never been told about: %s\n"
                 "Add each to BAT_GROUPS or NON_BAT_GROUPS before drawing, so that a new group "
                 "cannot be left off the tree by accident." % ", ".join(sorted(unknown)))
    return bats


def check(tips, bats):
    """Refuse to draw a tree that disagrees with the study's own species list."""
    missing = sorted(bats - set(tips))
    extra = sorted(set(tips) - bats)
    dupes = sorted(t for t in set(tips) if tips.count(t) > 1)
    ok = True
    for s in missing:
        print("MISSING  %s is a bat in TABLE1.tsv but is not on the tree" % s)
        ok = False
    for s in extra:
        print("UNKNOWN  %s is on the tree but is not a bat in TABLE1.tsv" % s)
        ok = False
    for s in dupes:
        print("REPEATED %s appears on the tree more than once" % s)
        ok = False
    if not ok:
        sys.exit("\nThe tree and TABLE1.tsv disagree; nothing was drawn. Fix TAXONOMY.tsv, or "
                 "say why the study's species list has changed.")
    print("Tips checked against TABLE1.tsv: %d bats, all present, none unaccounted for." % len(bats))


def children_of(rows):
    """For each row, the rows nested directly beneath it.

    A row's children are the rows after it at exactly one level deeper, up to the first row that
    is not deeper than the row itself. This is what the indentation of the source tree means.
    """
    kids = {i: [] for i in range(len(rows))}
    for i, (lvl, _k, _n, _c) in enumerate(rows):
        for j in range(i + 1, len(rows)):
            if rows[j][0] <= lvl:
                break
            if rows[j][0] == lvl + 1:
                kids[i].append(j)
    return kids


def draw(rows, out, title):
    kids = children_of(rows)
    n = len(rows)

    fig, ax = plt.subplots(figsize=(9.2, 0.6 + 0.265 * n))
    ax.set_axis_off()
    ax.set_ylim(-(n - 1) - 0.7, 0.9 if not title else 0.7)

    # Connectors first, so the text sits over them rather than under.
    for i, (lvl, _k, _n, _c) in enumerate(rows):
        if not kids[i]:
            continue
        x = lvl * INDENT + SPINE
        ax.plot([x, x], [-i - 0.42, -kids[i][-1]], color=LINE, lw=1.0,
                solid_capstyle="butt", zorder=1)
        for j in kids[i]:
            ax.plot([x, rows[j][0] * INDENT - 0.04], [-j, -j], color=LINE, lw=1.0,
                    solid_capstyle="butt", zorder=1)

    # Each row is two pieces of text: the name, and its common name in a lighter colour. The
    # second cannot be positioned until the first has been measured, which needs a renderer, so
    # it is placed with a provisional offset here and moved into place below.
    main, extra = [], []
    for i, (lvl, kind, name, common) in enumerate(rows):
        x = lvl * INDENT
        if kind == "species":
            t = ax.text(x, -i, mathit(name), va="center", ha="left",
                        fontsize=9.0, color=SPECIES, zorder=2)
        else:
            t = ax.text(x, -i, "%s %s" % (RANK_WORD.get(kind, kind.capitalize()), name),
                        va="center", ha="left", fontsize=9.3, color=INK,
                        fontweight="bold", zorder=2)
        main.append(t)
        extra.append(ax.text(x, -i, "(%s)" % common if common else "", va="center",
                             ha="left", fontsize=8.0, color=COMMON, zorder=2)
                     if common else None)

    # The width of a label is fixed in points, but how far it reaches in data units depends on the
    # x range, which is what is being chosen here - so the two are settled together. Measuring
    # beats guessing a width: the longest line depends on the species names and on the font, and
    # a label cut off by the edge of the image does not look like a fault, it looks like a
    # shorter name.
    xmax = max(r[0] for r in rows) * INDENT + 4.0
    for _ in range(8):
        ax.set_xlim(-0.08, xmax)
        fig.canvas.draw()
        rend = fig.canvas.get_renderer()
        inv = ax.transData.inverted()
        for i, t in enumerate(main):
            if extra[i] is None:
                continue
            right = inv.transform((t.get_window_extent(renderer=rend).x1, 0))[0]
            extra[i].set_position((right + PAD, -i))
        fig.canvas.draw()
        need = max(inv.transform((t.get_window_extent(renderer=rend).x1, 0))[0]
                   for t in main + [e for e in extra if e is not None])
        if abs((need + 0.12) - xmax) < 0.01:
            break
        xmax = need + 0.12

    if title:
        ax.set_title(title, fontsize=11.4, color=INK, fontweight="bold", loc="left", pad=10)
    fig.tight_layout(rect=(0, 0, 1, 1))

    for ext in ("png", "pdf"):
        p = "%s.%s" % (out, ext)
        d = os.path.dirname(p)
        if d and not os.path.isdir(d):
            os.makedirs(d)
        fig.savefig(p, dpi=400, bbox_inches="tight", facecolor="white")
        print("wrote %s" % p)
    plt.close(fig)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--taxonomy", default=os.path.join(here, "TAXONOMY.tsv"))
    ap.add_argument("--table1", default=os.path.join(here, "..", "TABLE1", "results", "TABLE1.tsv"))
    ap.add_argument("--out", default=os.path.join(here, "results", "SPECIES_TREE"))
    ap.add_argument("--no-title", action="store_true",
                    help="draw without the title, for a manuscript whose caption carries it")
    a = ap.parse_args()

    rows = read_taxonomy(a.taxonomy)
    tips = [r[2] for r in rows if r[1] == "species"]
    check(tips, study_bats(a.table1))

    counts = {}
    for lvl, kind, _n, _c in rows:
        counts[kind] = counts.get(kind, 0) + 1
    print("Tree: " + ", ".join("%d %s" % (counts[k], k)
                               for k in ("suborder", "superfamily", "family", "species")
                               if k in counts))

    title = None if a.no_title else ("Classification of the %d bat genomes examined" % len(tips))
    if a.no_title:
        print("Figure title: none (caption carries it)")
    draw(rows, a.out, title)


if __name__ == "__main__":
    main()
