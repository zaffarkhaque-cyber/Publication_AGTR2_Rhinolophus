#!/usr/bin/env python3
"""
MAKE_LOCUS_FIGURE.py - publication synteny figure from SYNTENY_SCAN.py output.

One panel per cluster. Each species is a track drawn TO SCALE in kilobases: every gene is placed at
the coordinates tblastn reported for it, so the spacing on the page is the spacing in the assembly.
Nothing is drawn at a coordinate that was not measured - where the target gene has no model, the gap
between the two neighbours that WERE found is marked, and no box is drawn for it.

Tracks are mirrored where the locus runs on the opposite strand, so every track reads in the same
gene order; the coordinates printed in Locus_maps.xlsx are the unmirrored, as-measured ones.

Usage:
  python MAKE_LOCUS_FIGURE.py synteny_final/SYNTENY_locations.tsv \
                              --genes IL1F10 NOX5 PPEF2 --out figures
  [--coords synteny_final/reference_gene_coords.tsv] [--dpi 600] [--format png,pdf,svg]

--genes names the panels to draw, and is how the published set is pinned. Without it every cluster
in the input is drawn, which makes the figure set a consequence of whichever table was passed
rather than a stated choice: the same input grown from three clusters to fifteen silently becomes
fifteen panels. Naming the genes also means a typo, or a table that does not contain them, is an
error here rather than a missing file discovered later.

A gene of a cluster that is found in no assembly at all is left out of the panel and reported on
stdout, rather than taking a colour in the legend that appears nowhere in the figure.

Later input files override earlier ones for the same species and gene, exactly as in
MAKE_LOCUS_TABLE.py, so a re-run of one cluster is folded in without disturbing the others.

Setting SOURCE_DATE_EPOCH makes the output byte-reproducible: matplotlib stamps a PDF with the
moment it was written, so two runs over identical data otherwise differ in that one field and the
figure cannot be checksummed. This is the same escape MAKE_LOCUS_TABLE.py uses for the workbook.

    SOURCE_DATE_EPOCH=1764172800 python3 MAKE_LOCUS_FIGURE.py ...

Requires: matplotlib. Writes <out>/<GENE>_locus.png/.pdf/.svg, one per gene named.
"""
import argparse
import csv
import os
import sys

# Categorical hues in fixed order, one per gene of the cluster: slots 1-8 of the validated
# reference palette, used unchanged and never cycled. Identity is carried by the legend as well as
# by colour, and the target additionally by a heavy outline, so no gene is told apart by hue alone.
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
MISS_C = "#d03b3b"        # where the target has no model
GREY = "#52514e"
INK = "#0b0b0b"


def read_locations(paths):
    rows, species, clusters, src = {}, [], {}, {}
    for p in paths:
        with open(p, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                cl, sp, g = r["cluster (target gene)"], r["species"], r["gene"]
                rows[(cl, sp, g)] = r
                if sp not in species:
                    species.append(sp)
                if cl != "-":
                    clusters.setdefault(cl, [])
                    if g not in clusters[cl]:
                        clusters[cl].append(g)
                    src[cl] = os.path.basename(p)
    return rows, species, clusters, src


def read_coords(path):
    out = {}
    if not path or not os.path.exists(path):
        return out
    for ln in open(path, encoding="utf-8"):
        if ln.startswith("#"):
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) == 6 and f[5] == "protein_coding":
            g = f[4]
            if g not in out or (int(f[2]) - int(f[1])) > (out[g][2] - out[g][1]):
                out[g] = (f[0], int(f[1]), int(f[2]), f[3])
    return out


def present_genes(rows, cluster, genes):
    """Split a cluster's genes into those found in at least one assembly and those found in none.

    A gene in the cluster definition that no assembly places cannot be drawn anywhere, so including
    it only puts a colour and a name in the legend that the reader will hunt for and never find.
    G3BP2 is the case in hand: it is defined as a PPEF2 flanker and is recovered in 0 of 17
    assemblies. It is returned separately rather than dropped quietly, so the run says out loud
    which genes its figure cannot show.
    """
    kept, missing = [], []
    for g in genes:
        if any(k[0] == cluster and k[2] == g and rows[k]["chromosome"] != "NOT FOUND"
               for k in rows):
            kept.append(g)
        else:
            missing.append(g)
    return kept, missing


def gene_order(cluster, genes, coords):
    placed = [g for g in genes if g in coords]
    rest = [g for g in genes if g not in coords]
    rev = cluster in coords and coords[cluster][3] == "-"
    placed.sort(key=lambda g: coords[g][1], reverse=rev)
    return placed + rest


def track(rows, cluster, sp, genes, max_gap_kb):
    """One species' track: [(gene, start_kb, end_kb, forward, row)], plus the genes left off it.

    Only genes on the cluster's main scaffold are drawn, and only those in its contiguous CORE - the
    run of genes no further apart than --max-gap. A copy that sits megabases away would otherwise set
    the scale for the whole panel and squash every real locus into the margin; it is reported in
    words at the end of its row instead, never silently dropped.

    Coordinates are mirrored where the locus runs on the opposite strand, so every track reads in the
    same gene order, and 0 kb is the start of the first gene of the core.
    """
    got = {g: rows[(cluster, sp, g)] for g in genes
           if (cluster, sp, g) in rows and rows[(cluster, sp, g)]["chromosome"] != "NOT FOUND"}
    if not got:
        return [], None, [], {}
    tally = {}
    for r in got.values():
        tally[r["scaffold"]] = tally.get(r["scaffold"], 0) + 1
    main = max(tally, key=lambda k: (tally[k], k))
    on = {g: r for g, r in got.items() if r["scaffold"] == main}
    bycoord = sorted(on, key=lambda g: int(on[g]["start"]))

    runs, cur = [], [bycoord[0]]
    for prev, g in zip(bycoord, bycoord[1:]):
        if int(on[g]["start"]) - int(on[prev]["end"]) > max_gap_kb * 1000:
            runs.append(cur)
            cur = []
        cur.append(g)
    runs.append(cur)
    core = next((r for r in runs if cluster in r), max(runs, key=len))
    if len(core) < 2:
        core = max(runs, key=len)

    aside = []
    lo = min(int(on[g]["start"]) for g in core)
    hi = max(int(on[g]["end"]) for g in core)
    for g in on:
        if g not in core:
            d = int(on[g]["start"]) - hi if int(on[g]["start"]) > hi else int(on[g]["end"]) - lo
            aside.append((g, d / 1000.0))
    for g, r in got.items():
        if r["scaffold"] != main:
            aside.append((g, None))

    seq = [g for g in genes if g in core]
    mirror = len(seq) > 1 and int(on[seq[-1]]["start"]) < int(on[seq[0]]["start"])
    out = []
    for g in seq:
        a, b = int(on[g]["start"]), int(on[g]["end"])
        fwd = on[g]["strand"] == "+"
        a, b, fwd = (hi - b, hi - a, not fwd) if mirror else (a - lo, b - lo, fwd)
        out.append((g, a / 1000.0, b / 1000.0, fwd, on[g]))
    if mirror:
        aside = [(g, (-d if d is not None else None)) for g, d in aside]
    return out, main, sorted(aside, key=lambda x: x[0]), on


def pick_font(preferred=None):
    """The first of these sans faces actually installed, so the figure is drawn in a font that
    exists rather than falling back silently. Arial and Helvetica are what journals ask for;
    Liberation Sans and Nimbus Sans are metrically identical to Arial and are what Linux usually
    has (apt install fonts-liberation); DejaVu Sans ships with matplotlib and always works."""
    import logging
    from matplotlib import font_manager
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    have = {f.name for f in font_manager.fontManager.ttflist}
    order = ([preferred] if preferred else []) + ["Arial", "Helvetica", "Liberation Sans",
                                                  "Nimbus Sans", "Helvetica Neue", "Arimo",
                                                  "DejaVu Sans"]
    for f in order:
        if f in have:
            return f
    if preferred:
        sys.exit("ERROR: font %r is not installed. Installed sans faces include: %s"
                 % (preferred, ", ".join(sorted(have)[:12])))
    return "DejaVu Sans"


def draw(cluster, genes, species, rows, out, fmts, dpi, src, max_gap_kb, font, borrowed=()):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrow, Patch
    plt.rcParams["font.family"] = font
    plt.rcParams["pdf.fonttype"] = 42          # editable text in the PDF, as journals ask
    plt.rcParams["svg.fonttype"] = "none"
    # matplotlib names every internal SVG element - clip paths, reused glyph outlines - with an id
    # salted per process, so two runs over identical data produce SVGs differing in 380 lines of
    # id="m5023f38d8a" and url(#pede0efa4d0) and nothing else. Fixing the salt makes those ids a
    # function of the drawing instead, so the SVG is byte-reproducible like the PNG and the PDF.
    # Verified: without this, two runs differ in 380 lines but are identical once the ids are
    # stripped; with it, every byte matches.
    plt.rcParams["svg.hashsalt"] = "AGTR2_NOX5_PPEF2_IL1F10_locus_maps"

    colour = {g: SERIES[i % len(SERIES)] for i, g in enumerate(genes)}
    tracks = {sp: track(rows, cluster, sp, genes, max_gap_kb) for sp in species}
    usable = [sp for sp in species if tracks[sp][0]]
    if not usable:
        print("  %s: nothing to draw" % cluster)
        return
    span = max(t[0][-1][2] for t in (tracks[sp] for sp in usable))
    pad = span * 0.30                           # room at the right for the off-core notes
    h = 0.40 * len(usable) + 2.6
    fig, ax = plt.subplots(figsize=(10.5, h))

    arrow_h = 0.34
    y = {sp: len(usable) - 1 - i for i, sp in enumerate(usable)}
    for sp in usable:
        row, main, aside, on = tracks[sp]
        yy = y[sp]
        ax.plot([row[0][1], row[-1][2]], [yy, yy], color=GREY, lw=0.8, zorder=1)
        for g, a, b, fwd, r in row:
            w = max(b - a, span * 0.005)        # a 300 bp exon must still be visible on the page
            x0, dx = (a, w) if fwd else (a + w, -w)
            ax.add_patch(FancyArrow(x0, yy, dx, 0, width=arrow_h, head_width=arrow_h * 1.5,
                                    head_length=min(span * 0.013, abs(dx) * 0.5),
                                    length_includes_head=True, facecolor=colour[g],
                                    edgecolor=INK, linewidth=1.3 if g == cluster else 0.4,
                                    zorder=4 if g == cluster else 3))
            if g == cluster:
                ax.text(a + w / 2.0, yy - 0.34, "%s aa" % r["predicted aa length"], ha="center",
                        va="top", fontsize=6.2, color=INK, fontweight="bold", zorder=5)
        drawn = [g for g, *_ in row]
        if cluster not in drawn:
            idx = genes.index(cluster)
            left = [t for t in row if genes.index(t[0]) < idx]
            right = [t for t in row if genes.index(t[0]) > idx]
            if left and right:
                x1, x2 = left[-1][2], right[0][1]
                ax.plot([x1, x2], [yy, yy], color=MISS_C, lw=1.8, ls=(0, (2.2, 1.6)), zorder=2)
                ax.text((x1 + x2) / 2.0, yy + 0.30, "✕", ha="center", va="bottom", fontsize=7.5,
                        color=MISS_C, fontweight="bold", zorder=5)
        notes = []
        for g, d in aside:
            notes.append("%s on another scaffold" % g if d is None
                         else "%s %+.0f kb" % (g, d))
        if notes:
            ax.text(span * 1.03, yy, "; ".join(notes), ha="left", va="center", fontsize=6,
                    color=GREY, style="italic", zorder=5)

    ax.set_yticks([y[sp] for sp in usable])
    ax.set_yticklabels([sp.replace("_", " ") for sp in usable], fontsize=8.5, fontstyle="italic",
                       color=INK)
    ax.set_xlabel("kilobases from the start of the first gene of the locus", fontsize=9, color=INK)
    ax.set_xlim(-span * 0.02, span + pad)
    ax.set_ylim(-0.9, len(usable) - 0.1)
    ax.set_xticks([t for t in ax.get_xticks() if -span * 0.02 <= t <= span])
    ax.set_title("$\\it{%s}$ locus" % cluster, fontsize=12, fontweight="bold", color=INK, pad=10)
    ax.grid(axis="x", ls=":", alpha=0.3, zorder=0, color=GREY)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(GREY)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", labelsize=8, colors=GREY)
    handles = [Patch(facecolor=colour[g], edgecolor=INK, linewidth=1.3 if g == cluster else 0.4)
               for g in genes]
    labels = ["%s (target)" % g if g == cluster else g for g in genes]
    handles.append(plt.Line2D([], [], color=MISS_C, lw=1.8, ls=(0, (2.2, 1.6))))
    labels.append("no %s model between the anchors (✕)" % cluster)
    leg = ax.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, -1.25 / h),
                    ncol=min(len(labels), 4), fontsize=7.5, frameon=False, handlelength=1.6,
                    columnspacing=1.4)
    for t in leg.get_texts():
        t.set_color(INK)
    # Where an anchor's measurement was borrowed from its own cluster search, the figure says so.
    # The coordinates are identical either way - the same chained tblastn model, the same
    # reciprocal-best-blastp test - but a reader comparing this panel with the cluster definition
    # would otherwise find a gene here that the definition does not list, and be left guessing.
    borrow_note = ""
    if borrowed:
        # Worded to avoid "a IL1F10 flanker", and to keep its/their right for one gene or several.
        borrow_note = (" %s %s drawn from %s own cluster search rather than as %s of %s; the "
                       "coordinates are the same chained tblastn model either way."
                       % (", ".join(borrowed),
                          "is" if len(borrowed) == 1 else "are",
                          "its" if len(borrowed) == 1 else "their",
                          "a flanker" if len(borrowed) == 1 else "flankers",
                          cluster))

    fig.text(0.005, 0.004,
             "Drawn to scale by MAKE_LOCUS_FIGURE.py from %s. Arrowheads give the strand of the "
             "chained tblastn model; the number under the target is the length of its predicted "
             "protein in residues. Tracks are mirrored where the locus runs on the opposite strand, "
             "so every track reads in the same gene order; coordinates are tabulated unmirrored. A "
             "copy further than %d kb from the rest of the locus is noted at the end of its row "
             "rather than drawn, so one distant copy cannot set the scale.%s Typeface: %s."
             % (src, max_gap_kb, borrow_note, font),
             fontsize=5.8, color=GREY, wrap=True)
    fig.tight_layout(rect=(0, 0.035, 1, 1))
    os.makedirs(out, exist_ok=True)
    for f in fmts:
        p = os.path.join(out, "%s_locus.%s" % (cluster, f))
        # written aside and moved into place: overwriting directly on a synced drive fails with
        # EINVAL whenever the sync client holds the previous version open
        tmp = p + ".tmp"
        fig.savefig(tmp, format=f, dpi=dpi, bbox_inches="tight")
        try:
            os.replace(tmp, p)
        except OSError as e:
            print("  could not replace %s (%s); the new figure is at %s" % (p, e.strerror, tmp))
            continue
        print("  wrote %s" % os.path.abspath(p))
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description="Publication synteny figure from SYNTENY_SCAN output")
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--genes", default=None, metavar="GENE,GENE",
                    help="comma-separated, as --format is: the clusters to draw, one panel each. "
                         "A list rather than repeated values because the inputs are positional and "
                         "variadic too, and argparse cannot tell where one list ends and the other "
                         "begins. Without it every cluster in the "
                         "input is drawn, which leaves the published figure set at the mercy of "
                         "whichever table was passed; naming them pins it, and a gene the table "
                         "does not contain is an error rather than a silently missing panel")
    ap.add_argument("--add-anchors", default=None, metavar="CLUSTER:GENE,GENE",
                    help="draw a gene on a cluster's panel using the measurement made under its "
                         "OWN cluster search, for an anchor the cluster definition does not list. "
                         "Several groups separated by ';'. A gene's coordinates do not depend on "
                         "which cluster it was searched under - the same chained tblastn model and "
                         "the same reciprocal-best-blastp test produced them - but the figure says "
                         "so in its footnote, because the reader is owed the distinction")
    ap.add_argument("--out", default="figures")
    ap.add_argument("--coords", default=None)
    ap.add_argument("--dpi", type=int, default=600)
    ap.add_argument("--format", default="png,pdf,svg")
    ap.add_argument("--font", default=None,
                    help="typeface to draw in; without it the first installed of Arial, Helvetica, "
                         "Liberation Sans, Nimbus Sans, Arimo, DejaVu Sans is used, and named on "
                         "the figure. Given explicitly, a font that is not installed is an error "
                         "rather than a silent substitution")
    ap.add_argument("--max-gap", type=int, default=300, metavar="KB",
                    help="a gene further than this from the rest of the locus is noted at the end "
                         "of its row instead of drawn, so one distant copy cannot set the scale")
    a = ap.parse_args()
    for p in a.inputs:
        if not os.path.exists(p):
            sys.exit("ERROR: no such file: %s" % p)
    coords_path = a.coords or os.path.join(os.path.dirname(os.path.abspath(a.inputs[0])),
                                           "reference_gene_coords.tsv")
    rows, species, clusters, src = read_locations(a.inputs)
    coords = read_coords(coords_path)

    # An anchor measured under its own cluster heading, borrowed onto another cluster's panel.
    # IL1F10 is the case this exists for: the scan defines its flanks as IL1RN|PSD4,IL1B|IL1A, but
    # IL1A and IL1B sit 3.1 Mb away in every rhinolophoid and hipposiderid, so they fall outside
    # the drawable core and seven of nine absences end up bracketed on one side only. IL36RN is
    # the gene immediately on the other side of IL1F10 in the reference - 9 kb from it - and is
    # within 68 kb of IL1RN on one scaffold in all 17 assemblies. It is simply filed under its own
    # cluster, because it was also searched as a target in its own right.
    borrowed = {}
    if a.add_anchors:
        for spec in a.add_anchors.split(";"):
            cl, _, glist = spec.partition(":")
            cl = cl.strip()
            if cl not in clusters:
                sys.exit("ERROR: --add-anchors names cluster %r, which is not in these inputs.\n"
                         "       The %d cluster(s) present: %s"
                         % (cl, len(clusters), ", ".join(clusters)))
            for g in [x.strip() for x in glist.split(",") if x.strip()]:
                took, from_cl = 0, set()
                for sp in species:
                    if (cl, sp, g) in rows:
                        continue
                    hit = next(((k, rows[k]) for k in rows if k[1] == sp and k[2] == g
                                and rows[k]["chromosome"] != "NOT FOUND"), None)
                    if hit:
                        rows[(cl, sp, g)] = hit[1]
                        from_cl.add(hit[0][0])
                        took += 1
                if not took:
                    sys.exit("ERROR: --add-anchors asks for %s on the %s panel, but %s is not "
                             "measured anywhere in these inputs." % (g, cl, g))
                if g not in clusters[cl]:
                    clusters[cl].append(g)
                borrowed.setdefault(cl, []).append(g)
                print("%s panel: %s borrowed from the %s search, in %d of %d assemblies"
                      % (cl, g, "/".join(sorted(from_cl)), took, len(species)))
        print()

    fmts = [x.strip() for x in a.format.split(",") if x.strip()]
    font = pick_font(a.font)
    print("typeface: %s%s\n" % (font, "" if font in ("Arial", "Helvetica", "Liberation Sans",
                                                     "Nimbus Sans", "Arimo") else
                                " (Arial and its metric clones are not installed; on Debian/Ubuntu: "
                                "sudo apt install fonts-liberation)"))
    todo = list(clusters)
    if a.genes:
        want = [x.strip() for x in a.genes.split(",") if x.strip()]
        unknown = [g for g in want if g not in clusters]
        if unknown:
            sys.exit("ERROR: %s is not a cluster in these inputs.\n"
                     "       The %d cluster(s) present: %s"
                     % (", ".join(unknown), len(clusters), ", ".join(clusters)))
        todo = want
        skipped = [c for c in clusters if c not in todo]
        if skipped:
            print("drawing %d of the %d clusters in the input; not drawn: %s\n"
                  % (len(todo), len(clusters), ", ".join(skipped)))

    for cl in todo:
        print("%s:" % cl)
        genes, nowhere = present_genes(rows, cl, clusters[cl])
        if nowhere:
            print("  not drawn, found in no assembly: %s" % ", ".join(nowhere))
        draw(cl, gene_order(cl, genes, coords), species, rows, a.out, fmts, a.dpi,
             src.get(cl, "-"), a.max_gap, font, borrowed.get(cl, []))


if __name__ == "__main__":
    main()
