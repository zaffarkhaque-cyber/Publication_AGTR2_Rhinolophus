#!/usr/bin/env python3
"""
MAKE_STATUS_HEATMAP.py - the compact figure: species x gene, one cell per call.

Where MAKE_LOCUS_FIGURE.py draws each locus to scale and needs a page per cluster, this draws the
whole screen as one panel small enough for a journal column: a row per species, a column per gene,
each cell carrying its status as colour AND the measurement that produced it as a number, so no cell
is read by colour alone.

The call shown is the same one the Results sheet of the workbook carries, computed by importing
MAKE_LOCUS_TABLE.py rather than reimplementing it, so the figure and the table cannot drift apart.
VERIFY_LOCUS_TABLE.py remains the independent check on both.

Usage:
  python MAKE_STATUS_HEATMAP.py synteny_results/SYNTENY_locations_*.tsv --out figures \
      --order AGTR2,NOX5,IL1F10,PPEF2 --genomes genomes.tsv --intact-pct 60

Requires: matplotlib, and MAKE_LOCUS_TABLE.py beside this script.
"""
import argparse
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("MAKE_LOCUS_TABLE",
                                               os.path.join(HERE, "MAKE_LOCUS_TABLE.py"))
if _spec is None or not os.path.exists(os.path.join(HERE, "MAKE_LOCUS_TABLE.py")):
    sys.exit("ERROR: MAKE_LOCUS_TABLE.py must sit beside this script - the call shown here is the "
             "one it computes, and is not reimplemented")
M = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(M)

# The validated status palette, used for what it is meant for and nothing else. Each cell also
# carries a number and, for Absent, a texture, so identity never rests on hue alone.
FILL = {"Intact": "#0ca30c", "Degraded": "#fab219", "Absent": "#d03b3b", "Undetermined": "#c3c2b7"}
TEXT = {"Intact": "#ffffff", "Degraded": "#0b0b0b", "Absent": "#ffffff", "Undetermined": "#0b0b0b"}
HATCH = {"Absent": "///", "Undetermined": "xxx"}
INK, GREY = "#0b0b0b", "#52514e"


def pick_font(preferred=None):
    import logging
    from matplotlib import font_manager
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    have = {f.name for f in font_manager.fontManager.ttflist}
    for f in ([preferred] if preferred else []) + ["Arial", "Helvetica", "Liberation Sans",
                                                   "Nimbus Sans", "Arimo", "DejaVu Sans"]:
        if f in have:
            return f
    if preferred:
        sys.exit("ERROR: font %r is not installed" % preferred)
    return "DejaVu Sans"


def main():
    ap = argparse.ArgumentParser(description="Compact species x gene status heat map")
    ap.add_argument("inputs", nargs="+", help="SYNTENY_locations.tsv files; later override earlier")
    ap.add_argument("--out", default="figures")
    ap.add_argument("--order", default=None, help="gene columns, left to right (default: as found)")
    ap.add_argument("--column-groups", default=None,
                    help="order the columns AND band them under headings, e.g. "
                         "\"Lost in Rhinolophus only:PLS3,AGTR2,SLC6A14;Lost in Rhinolophoidea:"
                         "SPESP1,NOX5,GLCE\". Overrides --order. Use it to lay the genes out by "
                         "how deep in the tree the loss goes, so the figure states the ordering "
                         "instead of leaving a reader to infer it.")
    ap.add_argument("--include-anchors", action="store_true",
                    help="show every gene of each locus, not only the target: the anchors appear "
                         "beside the gene they bracket, which is what makes a missing gene in a "
                         "present locus visible as a pattern rather than as a single column")
    ap.add_argument("--species", default=None, help="species rows, top to bottom (default: as found)")
    ap.add_argument("--genomes", default=None, help="genomes.tsv, to group the rows by lineage")
    ap.add_argument("--models", default=None)
    ap.add_argument("--intact-pct", type=float, default=60.0)
    ap.add_argument("--count-edge-stops", action="store_true")
    ap.add_argument("--coords", default=None)
    ap.add_argument("--font", default=None)
    ap.add_argument("--dpi", type=int, default=600)
    ap.add_argument("--format", default="png,pdf,svg")
    ap.add_argument("--title", default="Recovery of each gene from each genome assembly")
    a = ap.parse_args()
    for p in a.inputs:
        if not os.path.exists(p):
            sys.exit("ERROR: no such file: %s" % p)

    rows, species, clusters, src = M.read_locations(a.inputs)
    root = a.models or os.path.dirname(os.path.abspath(a.inputs[0]))
    coords = M.read_coords(a.coords or os.path.join(root, "reference_gene_coords.tsv"))
    lineage, order_sp = {}, []
    if a.genomes and os.path.exists(a.genomes):
        for ln in open(a.genomes, encoding="utf-8"):
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 2 and ln.strip() and not ln.startswith("#"):
                lineage[f[0]] = f[1]
                order_sp.append(f[0])
    disr = {cl: M.read_disruptions(root, cl, lineage, a.count_edge_stops) for cl in clusters}

    bands = []
    if a.column_groups:
        for part in a.column_groups.split(";"):
            if not part.strip():
                continue
            label, _, gl = part.partition(":")
            gs = [g.strip().upper() for g in gl.split(",") if g.strip()]
            if not gs:
                sys.exit("ERROR: --column-groups entry %r names no genes" % part)
            bands.append((label.strip(), gs))
        genes = [g for _lab, gs in bands for g in gs]
        dup = {g for g in genes if genes.count(g) > 1}
        if dup:
            sys.exit("ERROR: --column-groups lists %s more than once" % ", ".join(sorted(dup)))
    else:
        genes = [g.strip().upper() for g in a.order.split(",")] if a.order else list(clusters)
    missing = [g for g in genes if g not in clusters]
    if missing:
        sys.exit("ERROR: no rows for %s in the input files. Run SYNTENY_SCAN.py for %s and pass its "
                 "SYNTENY_locations.tsv here as well." % (", ".join(missing), ", ".join(missing)))
    if a.species:
        sp_order = [s.strip() for s in a.species.split(",")]
    elif order_sp:
        sp_order = [s for s in order_sp if s in species] + [s for s in species if s not in order_sp]
    else:
        sp_order = species

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.patheffects as pe
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle, Patch
    font = pick_font(a.font)
    plt.rcParams["font.family"] = font
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["svg.fonttype"] = "none"

    # the columns: each target alone, or every gene of its locus in the order the reference places
    # them, so an absent gene is read against its own present neighbours
    cols = []
    for g in genes:
        if a.include_anchors:
            for x in M.gene_order(g, clusters[g], coords):
                cols.append((g, x, x == g))
        else:
            cols.append((g, g, True))

    grouped = bool(lineage) and len({lineage.get(s) for s in sp_order}) > 1
    w = 1.9 + (0.86 if a.include_anchors else 1.18) * len(cols) + (1.5 if grouped else 0)
    h = (2.0 if a.include_anchors else 1.6) + 0.335 * len(sp_order)
    fig, ax = plt.subplots(figsize=(w, h))

    n_star = 0
    for yi, sp in enumerate(sp_order):
        y = len(sp_order) - 1 - yi
        for xi, (cl, g, is_tgt) in enumerate(cols):
            srcrow = rows.get((cl, sp, g))
            others = {gg for (c2, s2, gg) in rows if c2 == cl and s2 == sp and gg != g}
            n_found = sum(1 for gg in others if rows[(cl, sp, gg)]["chromosome"] != "NOT FOUND")
            # the stop-codon test exists only where the run wrote a disruptions table, which is for
            # the target of each locus; an anchor is therefore scored on coverage alone, and the
            # figure says so rather than implying the same test was applied to it
            sd = (disr.get(cl) or {}).get(sp) if (is_tgt and disr.get(cl) is not None) else None
            st, _why, mark = M.classify(srcrow, n_found, a.intact_pct, sd, lineage)
            ax.add_patch(Rectangle((xi, y), 0.94, 0.9, facecolor=FILL[st], hatch=HATCH.get(st),
                                   edgecolor="white", linewidth=1.4, zorder=2))
            if is_tgt and a.include_anchors:      # the target column is boxed, not just coloured
                ax.add_patch(Rectangle((xi - 0.03, y - 0.03), 1.0, 0.96, facecolor="none",
                                       edgecolor=INK, linewidth=0.9, zorder=4))
            if srcrow is not None and srcrow["chromosome"] != "NOT FOUND":
                lab = "%.0f%%" % (100.0 * int(srcrow["predicted aa length"]) /
                                  int(srcrow["query aa length"]))
            else:
                lab = "absent" if st == "Absent" else "n.d."
            if mark:
                lab += " *"
                n_star += 1
            t = ax.text(xi + 0.47, y + 0.45, lab, ha="center", va="center", fontsize=7.4,
                        fontweight="bold", color=TEXT[st], zorder=3)
            if st in HATCH:          # keep the label readable where it sits over the texture
                t.set_path_effects([pe.withStroke(linewidth=1.9, foreground=FILL[st])])

    if grouped:                      # a hairline where the lineage changes, named at the right
        start = 0
        for i in range(len(sp_order) + 1):
            same = i < len(sp_order) and lineage.get(sp_order[i]) == lineage.get(sp_order[start])
            if not same:
                y0 = len(sp_order) - i
                mid = len(sp_order) - (start + i) / 2.0
                ax.text(len(cols) + 0.12, mid, lineage.get(sp_order[start], ""), ha="left",
                        va="center", fontsize=7.5, color=GREY, style="italic")
                if i < len(sp_order):
                    ax.plot([-0.02, len(cols) - 0.06], [y0, y0], color="#d7d6d2", lw=1.0, zorder=1)
                start = i

    ax.set_xlim(-0.04, len(cols) + (1.45 if grouped else 0.0))
    ax.set_ylim(-0.08, len(sp_order) + 0.02)
    ax.set_xticks([i + 0.47 for i in range(len(cols))])
    ax.set_xticklabels(["$\\it{%s}$" % g for _cl, g, _t in cols],
                       fontsize=7.4 if a.include_anchors else 9.5, color=INK)
    ax.xaxis.set_ticks_position("top")
    if bands:
        # a labelled rule over each block of columns, in axis-fraction coordinates so it clears
        # the gene names whatever their length
        tr = ax.get_xaxis_transform()
        i = 0
        for label, gs in bands:
            j = i + len(gs)
            ax.plot([i + 0.02, j - 0.08], [1.055, 1.055], transform=tr, color=GREY, lw=1.1,
                    clip_on=False, zorder=5)
            ax.text((i + j) / 2.0 - 0.03, 1.072, label, transform=tr, ha="center", va="bottom",
                    fontsize=8.2, color=INK, fontweight="bold", clip_on=False, zorder=5)
            if j < len(cols):
                ax.plot([j - 0.03] * 2, [-0.06, len(sp_order) + 0.04], color="#ffffff", lw=3.0,
                        zorder=3)
            i = j
    if a.include_anchors:
        # a band naming each locus, drawn above the gene names in axis-fraction coordinates so it
        # cannot collide with them however long the names are
        tr = ax.get_xaxis_transform()
        start = 0
        for i in range(len(cols) + 1):
            if i == len(cols) or cols[i][0] != cols[start][0]:
                ax.plot([start + 0.02, i - 0.08], [1.055, 1.055], transform=tr, color=GREY, lw=1.1,
                        clip_on=False, zorder=5)
                ax.text((start + i) / 2.0 - 0.03, 1.072, "%s locus" % cols[start][0], transform=tr,
                        ha="center", va="bottom", fontsize=8.2, color=INK, fontweight="bold",
                        clip_on=False, zorder=5)
                if i < len(cols):
                    ax.plot([i - 0.03] * 2, [-0.06, len(sp_order) + 0.04], color="#ffffff", lw=3.0,
                            zorder=3)
                start = i
    ax.set_yticks([len(sp_order) - 1 - i + 0.45 for i in range(len(sp_order))])
    ax.set_yticklabels([s.replace("_", " ") for s in sp_order], fontsize=8.2, fontstyle="italic",
                       color=INK)
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
    if a.title:
        ax.set_title(a.title, fontsize=10, fontweight="bold", color=INK,
                     pad=62 if a.include_anchors else (42 if bands else 22))

    keys = ["Intact", "Degraded", "Absent", "Undetermined"]
    lab = {"Intact": "Intact (≥ %d%% recovered, no shared stop)" % a.intact_pct,
           "Degraded": "Degraded (below that, or a stop shared with another species)",
           "Absent": "Absent (no model; locus placed by ≥ 2 anchors)",
           "Undetermined": "Undetermined (locus not placed)"}
    ax.legend([Patch(facecolor=FILL[k], hatch=HATCH.get(k), edgecolor="white") for k in keys],
              [lab[k] for k in keys], loc="upper left", bbox_to_anchor=(0, -0.012 - 0.9 / h),
              ncol=2, fontsize=7, frameon=False, handlelength=1.5, columnspacing=1.2)
    foot = ("Each cell gives the percentage of the reference protein recovered by the chained "
            "tblastn model. ")
    if a.include_anchors:
        foot += ("The boxed column of each locus is the gene in question; the others are its "
                 "neighbours in the reference, shown in the order the reference places them. Every "
                 "gene here was searched for, chained and identified by the same program under the "
                 "same criteria; the stop-codon test is applied to the boxed gene of each locus, "
                 "for which the run writes a disruptions table, so a neighbour is scored on "
                 "coverage and presence alone. ")
    if n_star:
        foot += ("* marks a gene called Intact on coverage that nonetheless carries in-frame stop "
                 "codons found in that species alone; their residues, codons and coordinates are "
                 "footnoted in the accompanying table. ")
    foot += "Figure drawn by MAKE_STATUS_HEATMAP.py from %s." % ", ".join(
        sorted({os.path.basename(p) for p in a.inputs}))
    fig.text(0.004, 0.004, foot, fontsize=5.8, color=GREY, wrap=True)

    os.makedirs(a.out, exist_ok=True)
    print("typeface: %s" % font)
    for f in [x.strip() for x in a.format.split(",") if x.strip()]:
        p = os.path.join(a.out, "status_heatmap.%s" % f)
        # Write to a temporary name and move it into place. Overwriting a file directly on a
        # OneDrive- or Dropbox-synced drive fails with EINVAL whenever the sync client happens to
        # hold the previous version open, which is a race no amount of retrying makes reliable.
        tmp = p + ".tmp"
        fig.savefig(tmp, format=f, dpi=a.dpi, bbox_inches="tight")
        try:
            os.replace(tmp, p)
        except OSError as e:
            print("  could not replace %s (%s); the new figure is at %s" % (p, e.strerror, tmp))
            continue
        print("  wrote %s" % os.path.abspath(p))


if __name__ == "__main__":
    main()
