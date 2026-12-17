#!/usr/bin/env python3
"""Draw the promoter figure from the screen table. Reads nothing else and computes no biology.

Every number drawn here is read from SCREEN.tsv (or SCREEN_annotated.tsv, which adds the repeat
columns). This script does no searching, no alignment and no arithmetic beyond turning a
percentage into a bar length, so the figure cannot disagree with the table it came from.

WHAT THIS FIGURE DOES DIFFERENTLY FROM THE EARLIER VERSION, ALL DELIBERATE

1. Bars are the PERCENTAGE of the query recovered, not the number of aligned bases. The query
   windows are not all the same length, because a window is truncated where a neighbouring gene
   intervenes. Plotting raw base counts would make a short query look like a weak result for a
   reason that has nothing to do with the biology. Each query's length is in the legend and the
   aligned base count is printed beside each bar, so the absolute numbers stay visible.

2. Both panels are whole-genome searches. The earlier figure searched FBP2 genome-wide but AGTR2
   only inside a chosen interval, so the two panels were answering different questions.

3. EVERY same-class query gets its own bar. An earlier version kept one result per species per
   gene in a dictionary, so when two queries of the same class were present the second silently
   overwrote the first and a whole panel was drawn from the wrong query. Bars are now grouped, so
   adding a second bat query (the closest-relative control) appears as a second bar rather than
   replacing anything. If a species yields no row for a panel it is reported, not dropped.

4. An alignment lying inside an annotated interspersed repeat is drawn apart from the real
   detections, in grey hatch, because a repeat occurs in many copies genome-wide whether or not
   the promoter does. Needs SCREEN_annotated.tsv; without it the script says so.

Each species is drawn with the queries from its own class: bats with bat-derived promoters, birds
with bird-derived ones. Cross-class comparisons stay in the table as specificity data.

    python3 make_screen_figure.py --screen results/SCREEN_annotated.tsv \
                                  --out    results/PROMOTER_figure
"""

import argparse
import io
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.colors import to_rgb

BAT_SHADES = ["#E8912A", "#A8551B", "#D4A96A"]
BIRD_SHADES = ["#F4C430", "#B08D1E", "#E8DC9A"]
GONE = "#6B1A1A"
REPEAT = "#9B9B9B"
INK = "#8B1A1A"


def contrast_on(fill):
    """Dark or light text, whichever is legible on this bar's own colour.

    A label moved inside its bar sits on the bar's fill, and these fills run from pale yellow
    through orange to dark brown. One fixed text colour would be unreadable on some of them, so
    the choice is made from the fill's luminance rather than assumed. The weights are the usual
    perceptual coefficients for sRGB.
    """
    r, g, b = to_rgb(fill)
    return "#FFFFFF" if (0.299 * r + 0.587 * g + 0.114 * b) < 0.55 else "#231309"


def read_tsv(path):
    with io.open(path, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(head, ln.rstrip("\n").split("\t"))) for ln in fh if ln.strip()], head


def is_bird(group):
    return "bird" in (group or "").lower()


def assembly_core(acc):
    """The numeric core of an assembly accession, with the GCA/GCF prefix and version dropped.

    GCA_001890085.1 and GCF_001890085.2 are the GenBank and RefSeq copies of one assembly
    submission. UCSC serves the GenBank copy for some species while the genome list here names the
    RefSeq copy, so a query's header can carry GCA while the database carries GCF. Matching on the
    core lets the two be recognised as the same assembly. It is deliberately not a loose match:
    only the prefix and the version are ignored, nothing else.
    """
    if not acc or not acc.startswith(("GCA_", "GCF_")):
        return ""
    return acc[4:].split(".")[0]


def mathit(text):
    """Render a gene symbol or species binomial in italic, the way both are conventionally set.

    matplotlib reaches italic through mathtext, which treats several characters as markup: an
    underscore becomes a subscript, a caret a superscript, a backslash or brace starts a command,
    and an unescaped space is dropped altogether. Anything carrying a character that cannot be
    escaped safely here is returned upright instead, because a name set in roman is a convention
    slip while a name mangled into a subscript is a different name.
    """
    ok = set("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789 .")
    if not text or any(c not in ok for c in text):
        return text
    return "$\\it{%s}$" % text.replace(" ", "\\ ")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--screen", required=True)
    ap.add_argument("--out", required=True, help="output path without extension")
    # Left empty by default and built from the genes actually drawn, so the title cannot outlive
    # the figure's contents and announce two genes when three were plotted.
    ap.add_argument("--title", default="")
    # Journals set the figure's title in the caption and ask for no title inside the artwork, so
    # the submitted figure is drawn with --no-title. The titled form is kept as the default because
    # the repository copy is read on its own, away from any caption, where a bare chart of bars
    # would not say what it is.
    ap.add_argument("--no-title", action="store_true",
                    help="draw no title inside the figure (use for the submitted version; the "
                         "caption carries the title there)")
    a = ap.parse_args()

    rows, head = read_tsv(a.screen)
    if not rows:
        sys.exit("ERROR: %s has no rows" % a.screen)

    if "repeat explained" not in head:
        print("NOTE: %s carries no repeat annotation. Run REPEATS.py and point --screen at\n"
              "      results/SCREEN_annotated.tsv so repeat-only alignments are marked apart."
              % os.path.basename(a.screen))

    species, seen = [], set()
    for r in rows:
        if r["species"] not in seen:
            seen.add(r["species"])
            species.append(r["species"])
    group = dict((r["species"], r["group"]) for r in rows)
    assembly_group = dict((assembly_core(r["assembly"]), r["group"]) for r in rows)

    def query_is_bird(r):
        """A query's class is the class of the species its sequence came from.

        This must never fall back to the class of the species being SEARCHED. Doing so makes the
        same-class test true for every species at once, so one query is accepted into both panels
        and the later one overwrites the earlier - which is exactly how a whole panel was once drawn
        from the wrong query. If the source assembly cannot be resolved the figure stops instead.
        """
        src = r.get("query source assembly", "-")
        grp = assembly_group.get(assembly_core(src))
        if grp is None:
            sys.exit(
                "ERROR: query %r reports source assembly %r, which is not among the assemblies in\n"
                "       %s. The class of this query (bat or bird) therefore cannot be established,\n"
                "       and guessing it would let one query be drawn in both panels. Fix the\n"
                "       query's UCSC header, or add that assembly to the genome list, and re-run."
                % (r.get("query", "?"), src, a.screen))
        return is_bird(grp)

    # panel[gene][species] is a LIST, one entry per same-class query. Never a single slot.
    panel, qmeta = {}, {}
    for r in rows:
        if is_bird(r["group"]) != query_is_bird(r):
            continue
        panel.setdefault(r["gene"], {}).setdefault(r["species"], []).append(r)
        qmeta.setdefault(r["gene"], {})[r["query"]] = dict(
            bird=query_is_bird(r), length=int(r["query length bp"]))

    # The gene list is taken from the data, never hardcoded. A hardcoded ("FBP2", "AGTR2") meant
    # that adding a third gene - a control locus, say - would have it searched, scored and written
    # into the result table, and then silently left out of the figure with no error and no note.
    # The figure would have looked complete. Known genes keep their established panel order so the
    # figure does not reshuffle between runs; anything new is appended in a stable order and named
    # on stdout, so a gene that is present can never be dropped without saying so.
    # Panel order is FBP2, ACE2, AGTR2: the two controls first, the test locus last.
    # FBP2 is autosomal and ACE2 is X-linked, so by the time the reader reaches AGTR2 both
    # of its relevant controls have already been shown to work in the same assemblies -
    # an autosomal promoter and an X-linked promoter, both recovered in every Rhinolophus
    # genome. The AGTR2 panel is then read against two established positives rather than
    # being the first thing seen. Before 2026-12-17 ACE2 was absent from this tuple and so
    # was appended last by the sort below, which put the test locus in the middle.
    PREFERRED = ("FBP2", "ACE2", "AGTR2")
    genes = [g for g in PREFERRED if g in panel] + sorted(g for g in panel if g not in PREFERRED)
    if not genes:
        sys.exit("ERROR: no rows in %s could be assigned to a gene" % a.screen)
    print("Genes drawn, in panel order: %s" % ", ".join(genes))
    extra = [g for g in genes if g not in PREFERRED]
    if extra:
        print("   (%s not in the established panel order; appended)" % ", ".join(extra))

    # Gene symbols are set in italic wherever they name a locus, matching the panel headings and
    # the species binomials on the y axis. A title supplied with --title is used exactly as given,
    # since the caller may already have set it the way they want it.
    if a.no_title:
        if a.title:
            print("NOTE: --no-title was given, so the --title text is not drawn.")
        title = ""
        print("Figure title: none (caption carries it)")
    elif a.title:
        title = a.title
    elif len(genes) == 1:
        title = "Promoter retention at the %s locus across bats and birds" % mathit(genes[0])
    else:
        named = "%s and %s" % (", ".join(mathit(g) for g in genes[:-1]), mathit(genes[-1]))
        title = "Promoter retention at the %s loci across bats and birds" % named

    # stable query order per panel: bat queries first, then bird, alphabetical within each
    qorder, colour = {}, {}
    for gene in genes:
        names = sorted(qmeta[gene], key=lambda nm: (qmeta[gene][nm]["bird"], nm))
        qorder[gene] = names
        nb = nd = 0
        for nm in names:
            if qmeta[gene][nm]["bird"]:
                colour[(gene, nm)] = BIRD_SHADES[nd % len(BIRD_SHADES)]; nd += 1
            else:
                colour[(gene, nm)] = BAT_SHADES[nb % len(BAT_SHADES)]; nb += 1

    widest = max([len(panel[g].get(s, [])) for g in genes for s in species] or [1]) or 1
    n = len(species)
    fig, axes = plt.subplots(1, len(genes), figsize=(13.6, 1.4 + 0.40 * n * widest),
                             sharey=True)
    if len(genes) == 1:
        axes = [axes]
    y = list(range(n))[::-1]
    slot = 0.74
    # An empty slot has two quite different causes and they must not be reported as one.
    # 'not_asked': this gene has no query of that species' class at all - a control locus supplied
    # only as a bat sequence leaves every bird blank by design, and saying so as though data went
    # astray would be false alarm. 'missing': the gene DOES have a query of that class, yet this
    # species produced no row, which means a result went astray and has to be seen.
    missing, not_asked, repeat_bars = [], [], 0
    # Every bar label, with the bar it belongs to, so the ones that would be cut off by the figure
    # edge can be found and moved once the layout is settled. A 'not detected' label is not
    # collected: its bar is a 2.2-unit stub with no inside to move into, and at that length the
    # label has the whole panel to run into and cannot reach the edge.
    labels = []

    for ax, gene in zip(axes, genes):
        for i, sp in zip(y, species):
            got = panel[gene].get(sp, [])
            if not got:
                asked = any(m["bird"] == is_bird(group[sp]) for m in qmeta[gene].values())
                (missing if asked else not_asked).append((gene, sp))
                continue
            got = sorted(got, key=lambda r: qorder[gene].index(r["query"]))
            k = len(got)
            h = slot / k
            for j, r in enumerate(got):
                yy = i + (k - 1) / 2.0 * h - j * h
                col = colour[(gene, r["query"])]
                tag = ("  [%s]" % mathit(r["query"].split("_promoter_")[-1].replace("_", " "))) \
                    if widest > 1 else ""
                if r["detected"] == "yes" and r.get("repeat explained") == "yes":
                    pct = float(r["% of query aligned"])
                    ax.barh(yy, pct, color=REPEAT, edgecolor="black", linewidth=0.5,
                            height=h * 0.86, hatch="////")
                    labels.append((ax, min(pct, 100), REPEAT, ax.text(
                        min(pct, 100) + 1.8, yy, "repeat only   %s bp%s"
                        % (r["aligned bases"], tag), va="center", ha="left",
                        fontsize=6.9, color=REPEAT, fontweight="bold")))
                    repeat_bars += 1
                elif r["detected"] == "yes":
                    pct = float(r["% of query aligned"])
                    ax.barh(yy, pct, color=col, edgecolor="black", linewidth=0.5,
                            height=h * 0.86)
                    labels.append((ax, min(pct, 100), col, ax.text(
                        min(pct, 100) + 1.8, yy, "%s%% ID   %s bp%s"
                        % (r["identity %"], r["aligned bases"], tag), va="center",
                        ha="left", fontsize=6.9, color=col, fontweight="bold")))
                else:
                    ax.barh(yy, 2.2, color=GONE, edgecolor="black", linewidth=0.5,
                            height=h * 0.86)
                    ax.text(4.6, yy, "not detected%s" % tag, va="center", ha="left",
                            fontsize=6.9, color=GONE, fontweight="bold")

        ax.set_title("$\\it{%s}$ promoter\nsearched genome-wide" % gene, fontsize=9.8,
                     color=INK, fontweight="bold", pad=10)
        ax.set_xlim(0, 136)
        ax.set_xticks([0, 20, 40, 60, 80, 100])
        ax.set_xlabel("Per cent of the query sequence recovered", fontsize=8.6,
                      fontweight="bold")
        ax.axvline(100, color="#AAAAAA", linewidth=0.7, linestyle=":")
        ax.set_ylim(-0.8, n - 0.2)
        ax.grid(axis="x", color="#DDDDDD", linewidth=0.5)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.tick_params(labelsize=8)

    axes[0].set_yticks(y)
    axes[0].set_yticklabels([s.replace("_", " ") for s in species], fontsize=8.6, style="italic")

    handles, seenl = [], set()
    for gene in genes:
        for nm in qorder[gene]:
            # A query is named <GENE>_promoter_<Genus>_<species>. Split on that so the gene symbol
            # and the binomial can each be set in italic while the word "promoter" between them
            # stays upright. A name that does not follow the pattern is left exactly as it is
            # rather than being guessed at.
            gsym, sep, sp = nm.partition("_promoter_")
            if sep and sp:
                lab = "%s promoter %s  (%d bp)" % (mathit(gsym.replace("_", " ")),
                                                   mathit(sp.replace("_", " ")),
                                                   qmeta[gene][nm]["length"])
            else:
                lab = "%s  (%d bp)" % (nm.replace("_", " "), qmeta[gene][nm]["length"])
            if lab in seenl:
                continue
            seenl.add(lab)
            handles.append(Patch(facecolor=colour[(gene, nm)], edgecolor="black", label=lab))
    if repeat_bars:
        handles.append(Patch(facecolor=REPEAT, edgecolor="black", hatch="////",
                             label="alignment lies inside an annotated repeat"))
    handles.append(Patch(facecolor=GONE, edgecolor="black",
                         label="not detected — nothing above the measured noise floor"))
    ncol = min(3, len(handles))
    fig.legend(handles=handles, loc="lower center", ncol=ncol, frameon=False,
               fontsize=7.8, bbox_to_anchor=(0.5, 0.002))
    # With no title the panels reclaim the strip it occupied, so a title-free figure is not a
    # titled one with a blank band across the top.
    if title:
        fig.suptitle(title, fontsize=12.4, color=INK, fontweight="bold", y=0.997)
    rowsleg = (len(handles) + ncol - 1) // ncol
    bottom, top = 0.04 + 0.016 * rowsleg, (0.96 if title else 0.995)

    # Bar labels are drawn to the right of their bar, and the longest of them is wider than a
    # full-length bar. tight_layout already allows for a label that overruns its own panel - that
    # is why the labels in the earlier panels sit in the space before the next panel and read
    # normally. What it cannot allow for is a label running past the right edge of the FIGURE, so
    # the last panel's longest labels were being sliced by the image boundary. An ACE2 bar reading
    # '[Rousettus aegyptiacu' was the symptom, and a truncated binomial does not look like a
    # clipping fault, it looks like a different species.
    #
    # Moving such a label inside its bar is not an option: measured, the longest is about 138 of
    # the 136 units a panel spans, so it only fits inside a 100-unit bar at about 4.9 pt, which is
    # not legible in print. Instead the overrun is measured and tight_layout is given a narrower
    # rectangle to lay the panels out in, which buys the room honestly. Moving the panels moves
    # the labels, so this is repeated until it settles; it converges in two or three passes.
    # Bars are untouched throughout: no number and no bar length changes here.
    right, settled = 1.0, False
    for _ in range(5):
        fig.tight_layout(rect=(0, bottom, right, top))
        fig.canvas.draw()
        rend = fig.canvas.get_renderer()
        over = max([t.get_window_extent(renderer=rend).x1 for _a, _p, _f, t in labels]
                   + [fig.bbox.x1]) - fig.bbox.x1
        if over <= 1.0:
            settled = True
            break
        right -= (over + 8.0) / fig.bbox.x1
    if right < 1.0:
        print("Label placement: panels narrowed to %.1f%% of the frame so that no label is cut "
              "off by the edge of the figure." % (100.0 * right))

    # Belt and braces. If the margin could not be found - a very long species name, or a font that
    # renders much wider than the one this was written against - the label is moved inside its bar
    # rather than silently truncated, in a colour chosen from the bar's own fill, and the reduction
    # in size is reported so that an unreadable label is never deposited without warning.
    if not settled:
        rend = fig.canvas.get_renderer()
        for ax, pct, fill, t in labels:
            if t.get_window_extent(renderer=rend).x1 <= fig.bbox.x1 - 1.0:
                continue
            t.set_position((pct - 1.8, t.get_position()[1]))
            t.set_horizontalalignment("right")
            t.set_color(contrast_on(fill))
            size0 = size = t.get_fontsize()
            while t.get_window_extent(renderer=rend).x0 < ax.bbox.x0 + 1.0 and size > 4.5:
                size -= 0.2
                t.set_fontsize(size)
            print("WARNING: no margin was enough for a label; it was moved inside its bar at "
                  "%.1f pt (from %.1f pt): %s" % (size, size0, t.get_text()))

    for ext in ("png", "pdf"):
        p = "%s.%s" % (a.out, ext)
        fig.savefig(p, dpi=300)
        print("wrote %s" % p)

    print("\nQueries drawn, by panel:")
    for gene in genes:
        for nm in qorder[gene]:
            m = qmeta[gene][nm]
            print("   %-6s %-5s %-46s %d bp" % (gene, "bird" if m["bird"] else "bat", nm,
                                                m["length"]))
    drawn = sum(len(panel[g].get(s, [])) for g in genes for s in species)
    nd = sum(1 for g in genes for s in species for r in panel[g].get(s, [])
             if r["detected"] == "no")
    print("\n%d bars from %s; %d 'not detected'; %d repeat-only"
          % (drawn, os.path.basename(a.screen), nd, repeat_bars))
    if not_asked:
        bygene = {}
        for g, s in not_asked:
            bygene.setdefault(g, []).append(s)
        for g in sorted(bygene):
            print("   %s: no query of their own class, so %d species are blank by design (%s)"
                  % (g, len(bygene[g]), ", ".join(bygene[g])))
    if missing:
        print("\nWARNING: a query of their own class exists for this gene, but these species")
        print("         produced no row, so no bar was drawn. A result has gone astray:")
        for g, s in missing:
            print("   %-6s %s" % (g, s))


if __name__ == "__main__":
    main()
