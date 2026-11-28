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

# ---------------------------------------------------------------- type scaling
# Every fontsize below is written through fs(). A figure drawn 21 inches wide and placed in a
# 6.5-inch column is reproduced at 31%, so a 9-point label reaches the page at under 3 points;
# the cure is to narrow the figure AND raise the type together, because doing either alone gives
# either unreadable labels or labels that collide. _FONT_SCALE is set once from --font-scale and
# defaults to 1.0, so the figures already deposited are reproduced byte for byte unless it is
# passed.
_FONT_SCALE = 1.0


def fs(x):
    return x * _FONT_SCALE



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
# Every cell label is black. White on the Intact green measured 3.35:1 and white on the previous
# Absent red 4.80:1, which is why the numbers were hard to read at print size; black on the same
# green is 5.87:1. The Absent red was lightened from #d03b3b to #e8706e so that it too takes black
# type (4.10:1 -> 6.54:1). All four fills now clear 4.5:1 against black: 5.87, 10.73, 6.54, 10.99.
#
# Lightening the red also fixed a colour-blindness failure rather than causing one. Separation was
# measured as OKLab Delta E between every pair, in normal vision and under simulated protanopia and
# deuteranopia (Vienot, Brettel & Mollon 1999): the worst pair is now 15.1 normal / 10.6 protan /
# 8.9 deutan, clearing the >= 15 and >= 8 floors. The previous palette failed the second of those,
# Intact green against Absent red measuring 4.3 under deuteranopia. Hue is in any case never the
# only channel here - every cell prints its number, and Absent and Undetermined carry a hatch.
#
# Paler fills were tried and rejected: they take black type beautifully but every pair fell below
# the normal-vision floor, the worst at 4.5.
FILL = {"Intact": "#0ca30c", "Degraded": "#fab219", "Absent": "#e8706e", "Undetermined": "#c3c2b7"}
TEXT = {"Intact": "#0b0b0b", "Degraded": "#0b0b0b", "Absent": "#0b0b0b", "Undetermined": "#0b0b0b"}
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
    ap.add_argument("--locus-n", default=None,
                    help="LOCUS_N.tsv from make_locus_n.py: assembly gap (N) per locus. Supplying "
                         "it lets the figure distinguish a gene that is degraded from a locus the "
                         "assembly cannot read, which otherwise look identical on a recovery "
                         "scale. Without it the figure behaves exactly as before.")
    ap.add_argument("--max-locus-pct-n", type=float, default=10.0,
                    help="a Degraded call made on coverage alone is shown as Undetermined when "
                         "this much of the locus is N (default: 10). Applies ONLY to coverage-"
                         "driven Degraded calls: a gap cannot explain away a stop codon, and it "
                         "cannot undermine a gene that WAS recovered, so Intact and Absent calls "
                         "are untouched.")
    ap.add_argument("--min-stop-context-identity", type=float, default=0.0,
                    help="discard a stop codon when the 20 residues around it align to the query "
                         "below this percent identity, i.e. when the stop sits in sequence that "
                         "is not recognisably the protein. Catches a tblastn hit over-running a "
                         "splice boundary into an intron, which the --count-edge-stops rule only "
                         "catches when the over-run is shorter than 10 residues. 0 disables it.")
    ap.add_argument("--coords", default=None)
    ap.add_argument("--font", default=None)
    ap.add_argument("--dpi", type=int, default=600)
    ap.add_argument("--format", default="png,pdf,svg")
    ap.add_argument("--values", default=None,
                    help="also write the figure's source data to this .csv: one row per cell, "
                         "carrying the status, the label printed on the cell and the numbers "
                         "behind it. Written from inside the drawing loop, so the table and the "
                         "figure cannot disagree. Journals that ask for figure source data want "
                         "this file rather than the upstream results table.")
    ap.add_argument("--title", default="Recovery of each gene from each genome assembly")
    # Proportions. The defaults reproduce the deposited figure exactly. These exist because a
    # figure drawn 21 inches wide is reproduced at about a third of that in a journal column,
    # which takes a 9-point label to under 3 points on the page. Narrowing the grid and raising
    # the type must be done together: either alone gives labels that are unreadable or labels
    # that collide. For a 6.5 in column:
    #     --cell-width 0.78 --row-height 0.34 --font-scale 1.45
    ap.add_argument("--cell-width", type=float, default=None, metavar="IN",
                    help="width of one gene column, inches (default 1.34, or 0.86 with "
                         "--include-anchors)")
    ap.add_argument("--row-height", type=float, default=0.40, metavar="IN",
                    help="height of one species row, inches (default 0.40)")
    ap.add_argument("--font-scale", type=float, default=1.0, metavar="X",
                    help="multiply every type size by this (default 1.0, which reproduces the "
                         "deposited figure byte for byte)")
    a = ap.parse_args()
    global _FONT_SCALE
    _FONT_SCALE = a.font_scale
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
    disr = {cl: M.read_disruptions(root, cl, lineage, a.count_edge_stops,
                                   min_context=a.min_stop_context_identity)
            for cl in clusters}

    # assembly gap per locus, measured separately because it needs the BLAST databases
    locus_n = {}
    if a.locus_n:
        if not os.path.exists(a.locus_n):
            sys.exit("ERROR: no such file: %s" % a.locus_n)
        hdr = None
        for ln in open(a.locus_n, encoding="utf-8-sig"):
            f = ln.rstrip("\n").split("\t")
            if hdr is None:
                hdr = f
                continue
            r = dict(zip(hdr, f))
            if r.get("readable") == "yes" and r.get("pct N", "").strip():
                locus_n[(r["gene"], r["species"])] = float(r["pct N"])
        print("locus gap table: %d loci from %s" % (len(locus_n), a.locus_n))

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
    # Without a fixed salt, matplotlib gives each SVG element a randomly generated id, so two
    # runs of the same code on the same data produce different files. Fixing it, together with
    # suppressing the embedded timestamps below, is what lets a reader checksum the figure and
    # see that they reproduced it rather than merely produced something that looks similar.
    plt.rcParams["svg.hashsalt"] = "status_heatmap"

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
    # Wider cells and taller rows than the first version. The type below was enlarged to make the
    # figure readable on a projected slide, and enlarging type inside a fixed grid is how labels
    # collide; the grid grows with it so the extra size becomes legibility rather than crowding.
    cw = a.cell_width if a.cell_width else (0.86 if a.include_anchors else 1.34)
    w = 1.9 + cw * len(cols) + (1.7 if grouped else 0)
    h = (2.0 if a.include_anchors else 2.1) + a.row_height * len(sp_order)
    fig, ax = plt.subplots(figsize=(w, h))

    n_star = 0
    n_gap = 0           # coverage-driven Degraded calls withdrawn because the locus is gap
    cells = []          # the source data, collected where it is drawn so the two cannot diverge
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

            pct = None
            if srcrow is not None and srcrow["chromosome"] != "NOT FOUND":
                pct = (100.0 * int(srcrow["predicted aa length"]) /
                       int(srcrow["query aa length"]))

            # A Degraded call made on coverage alone says the gene is largely gone. Over a locus
            # the assembler could not read, it says nothing: the protein is missing from the
            # TABLE, not demonstrably from the GENOME. NAAA in Hipposideros armiger recovered 36%
            # across a locus that is 34.8% N in one contiguous 3,720 bp run, every other genome in
            # the panel reading 0.00%. Drawn as Degraded that is a false positive for gene loss.
            #
            # Only coverage-driven Degraded calls are touched. A gap cannot explain away a stop
            # codon, and it cannot undermine a gene that was recovered anyway - PPEF2 in the same
            # assembly is 48.9% N yet still recovers 70% of the protein, and stays Intact.
            #
            # This must happen BEFORE the cell is painted, or the override changes the label and
            # leaves the old colour underneath it.
            pn = locus_n.get((g, sp))
            gapped = (st == "Degraded" and pct is not None and pct < a.intact_pct
                      and pn is not None and pn >= a.max_locus_pct_n)
            if gapped:
                st = "Undetermined"
                n_gap += 1

            ax.add_patch(Rectangle((xi, y), 0.94, 0.9, facecolor=FILL[st], hatch=HATCH.get(st),
                                   edgecolor="white", linewidth=1.4, zorder=2))
            if is_tgt and a.include_anchors:      # the target column is boxed, not just coloured
                ax.add_patch(Rectangle((xi - 0.03, y - 0.03), 1.0, 0.96, facecolor="none",
                                       edgecolor=INK, linewidth=0.9, zorder=4))
            if gapped:
                lab = "gap"
            elif pct is not None:
                lab = "%.0f%%" % pct
            else:
                lab = "absent" if st == "Absent" else "n.d."
            if mark:
                lab += " *"
                n_star += 1
            # Recorded from the same srcrow, st and lab the cell is drawn with, so a reader
            # checking the figure against this table is checking the figure itself and not a
            # re-derivation of it.
            got = srcrow if (srcrow is not None and srcrow["chromosome"] != "NOT FOUND") else None
            cells.append({
                "locus": cl,
                "gene": g,
                "is_target_of_locus": "yes" if is_tgt else "no",
                "species": sp,
                "lineage": lineage.get(sp, ""),
                "status": st,
                "label_on_figure": lab,
                "percent_recovered": ("%.1f" % (100.0 * int(got["predicted aa length"]) /
                                                int(got["query aa length"]))) if got else "",
                "predicted_aa_length": got["predicted aa length"] if got else "",
                "query_aa_length": got["query aa length"] if got else "",
                "chromosome": srcrow["chromosome"] if srcrow is not None else "no row",
                "species_specific_stop": "yes" if mark else "no",
                "anchors_found_in_locus": n_found,
                "locus_pct_N": ("%.3f" % pn) if pn is not None else "",
            })
            t = ax.text(xi + 0.47, y + 0.45, lab, ha="center", va="center", fontsize=fs(9.0),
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
                        va="center", fontsize=fs(9.2), color=INK, style="italic")
                if i < len(sp_order):
                    ax.plot([-0.02, len(cols) - 0.06], [y0, y0], color="#d7d6d2", lw=1.0, zorder=1)
                start = i

    ax.set_xlim(-0.04, len(cols) + (1.45 if grouped else 0.0))
    ax.set_ylim(-0.08, len(sp_order) + 0.02)
    ax.set_xticks([i + 0.47 for i in range(len(cols))])
    ax.set_xticklabels(["$\\it{%s}$" % g for _cl, g, _t in cols],
                       fontsize=fs(7.4) if a.include_anchors else 11.0, color=INK)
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
            # A band heading is the one label that cannot simply scale with the rest: it has a
            # fixed span of columns to sit in, and these headings are sentences. Raising the type
            # for a narrowed figure made the three of them overlap into an unreadable line. So
            # the size is capped at what fits the band: roughly 0.52 em per character for bold
            # sans, against the band's own width. Shrinking a heading to fit is a smaller fault
            # than printing three on top of each other, and the cap only ever reduces.
            # 0.60 em per character is measured from bold DejaVu Sans at these sizes; 0.52 was
            # too generous and left the last two headings touching. The 0.94 keeps a gutter
            # between neighbouring bands, which butting them exactly does not.
            span_in = len(gs) * cw * 0.94
            fit = span_in * 72.0 / (0.60 * max(len(label), 1))
            ax.text((i + j) / 2.0 - 0.03, 1.072, label, transform=tr, ha="center", va="bottom",
                    fontsize=max(6.0, min(fs(10.0), fit)), color=INK, fontweight="bold",
                    clip_on=False, zorder=5)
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
                        ha="center", va="bottom", fontsize=fs(8.2), color=INK, fontweight="bold",
                        clip_on=False, zorder=5)
                if i < len(cols):
                    ax.plot([i - 0.03] * 2, [-0.06, len(sp_order) + 0.04], color="#ffffff", lw=3.0,
                            zorder=3)
                start = i
    ax.set_yticks([len(sp_order) - 1 - i + 0.45 for i in range(len(sp_order))])
    ax.set_yticklabels([s.replace("_", " ") for s in sp_order], fontsize=fs(10.0), fontstyle="italic",
                       color=INK)
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
    if a.title:
        ax.set_title(a.title, fontsize=fs(13), fontweight="bold", color=INK,
                     pad=72 if a.include_anchors else (50 if bands else 26))

    keys = ["Intact", "Degraded", "Absent", "Undetermined"]
    lab = {"Intact": "Intact (≥ %d%% recovered, no shared stop)" % a.intact_pct,
           "Degraded": "Degraded (below that, or a stop shared with another species)",
           "Absent": "Absent (no model; locus placed by ≥ 2 anchors)",
           "Undetermined": ("Undetermined (locus not placed, or too much assembly gap to call)"
                            if n_gap else "Undetermined (locus not placed)")}
    leg = ax.legend([Patch(facecolor=FILL[k], hatch=HATCH.get(k), edgecolor="white") for k in keys],
              [lab[k] for k in keys], loc="upper left", bbox_to_anchor=(0, -0.012 - 0.9 / h),
                    ncol=2, fontsize=fs(9.6), frameon=False, handlelength=1.9, handleheight=1.3,
                    columnspacing=2.0, labelspacing=0.7, labelcolor=INK)
    foot = ("Each cell gives the percentage of the reference protein recovered by the chained "
            "tblastn model. ")
    if a.include_anchors:
        foot += ("The boxed column of each locus is the gene in question; the others are its "
                 "neighbours in the reference, shown in the order the reference places them. Every "
                 "gene here was searched for, chained and identified by the same program under the "
                 "same criteria; the stop-codon test is applied to the boxed gene of each locus, "
                 "for which the run writes a disruptions table, so a neighbour is scored on "
                 "coverage and presence alone. ")
    if n_gap:
        foot += ('"gap" marks a locus where %.0f%% or more of the sequence is N, so a low '
                 'recovery figure there reflects what the assembly could not read rather than '
                 'what the genome does not contain; such calls are withdrawn rather than shown '
                 'as degraded. Gap fractions are in the accompanying source-data table. '
                 % a.max_locus_pct_n)
    if n_star:
        foot += ("* marks a gene called Intact on coverage that nonetheless carries in-frame stop "
                 "codons found in that species alone; their residues, codons and coordinates are "
                 "footnoted in the accompanying table. ")
    foot += "Figure drawn by MAKE_STATUS_HEATMAP.py from %s." % ", ".join(
        sorted({os.path.basename(p) for p in a.inputs}))
    # The footnote carries the method, so it has to be readable rather than merely present: it was
    # set at 5.8pt in a grey that disappeared on a projector. Enlarging it ran it straight through
    # the legend, because both were placed at fixed offsets that no longer held once the type grew.
    # So the legend is measured after a draw and the footnote placed beneath whatever room it took,
    # which keeps them apart whatever the figure's size, row count or font.
    fig.canvas.draw()
    bb = leg.get_window_extent().transformed(fig.transFigure.inverted())
    fig.text(0.004, bb.y0 - 0.055, foot, fontsize=fs(8.0), color=GREY, wrap=True,
             va="top", ha="left")

    os.makedirs(a.out, exist_ok=True)
    if a.values:
        import csv
        d = os.path.dirname(os.path.abspath(a.values))
        if d:
            os.makedirs(d, exist_ok=True)
        with open(a.values, "w", encoding="utf-8", newline="") as fh:
            wr = csv.DictWriter(fh, fieldnames=list(cells[0].keys()))
            wr.writeheader()
            wr.writerows(cells)
        print("  wrote %s (%d cells)" % (os.path.abspath(a.values), len(cells)))
    print("typeface: %s" % font)
    for f in [x.strip() for x in a.format.split(",") if x.strip()]:
        p = os.path.join(a.out, "status_heatmap.%s" % f)
        # Write to a temporary name and move it into place. Overwriting a file directly on a
        # OneDrive- or Dropbox-synced drive fails with EINVAL whenever the sync client happens to
        # hold the previous version open, which is a race no amount of retrying makes reliable.
        tmp = p + ".tmp"
        # Suppress the creation timestamp matplotlib embeds in PDF and SVG. With it, two runs of
        # the same code on the same data produce files that differ, so a checksum can never show
        # that a figure was reproduced - the one thing a reader verifying a deposit wants to do.
        # PNG carries no timestamp and already reproduced byte for byte; these two did not.
        meta = {"pdf": {"CreationDate": None},
                "svg": {"Date": None}}.get(f)
        if meta:
            fig.savefig(tmp, format=f, dpi=a.dpi, bbox_inches="tight", metadata=meta)
        else:
            fig.savefig(tmp, format=f, dpi=a.dpi, bbox_inches="tight")
        try:
            os.replace(tmp, p)
        except OSError as e:
            print("  could not replace %s (%s); the new figure is at %s" % (p, e.strerror, tmp))
            continue
        print("  wrote %s" % os.path.abspath(p))


if __name__ == "__main__":
    main()
