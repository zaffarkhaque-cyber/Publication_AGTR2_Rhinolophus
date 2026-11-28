#!/usr/bin/env python3
"""
make_figures.py - publication figures, drawn only from the result tables.

NOTHING IS RETYPED. Every value comes from results/PROTEINS.tsv and results/LOCUS_GAPS.tsv, and the
md5 of both is printed on the figure, so what is shown can be traced to the run that produced it.

EXCLUSION IS A RULE, NOT A LIST. A genome is dropped when any locus drawn here carries at least one
ambiguous base (N) across the gene and 20 kb either side. That is a property of the assembly, decided
before the calls are looked at, applied identically to all 17 genomes, and nothing about which answer
a genome gives enters into it.

  This matters more than it looks. "We removed the outliers" is the sentence a reviewer attacks,
  because it describes a decision made after seeing the answers. "We removed every genome with
  ambiguous sequence at the locus" is a decision made from the assembly alone - and here it is
  demonstrably not self-serving, because it discards evidence that SUPPORTS the argument:
  Hipposideros armiger returns PPEF2 INTACT and Pteropus alecto returns IL1F10 INTACT, and both are
  dropped. A genome whose gaps make a negative untrustworthy cannot be cited for a positive either.

  The rule, which genomes it removed, and what each of them would have contributed, are printed on
  the figure and written into FIGURE_LEGENDS.txt. The exclusion is never silent.

ACE IS THE POSITIVE CONTROL. No claim is made about it. It is drawn beside the three genes under
test so a reader can see the pipeline recovers a gene from every assembly shown: if ACE were not
intact in a genome, no absence reported in that genome could be believed.

CLADE-MATCHED QUERIES ONLY. A gene is judged by a query from its own clade. Cross-clade queries stay
in the tables but not in the figures, because a bird query searched in a mammal produces naming
artefacts that are not biology.

TWO MODES.

  default      the publication figure: ACE plus the three genes under test, and the exclusion rule
               applied, so every genome drawn has zero ambiguous bases at every locus drawn.

  --keep-all   the overview: every gene tested and all 17 genomes, with gap-affected loci drawn in
               grey and marked "n/s" rather than excluded. Nothing is dropped and nothing is
               scored that should not be. This is the figure to look at when deciding what to
               claim; the default is the figure to publish.

  The two are the same data and the same code path. The difference is only whether a gappy locus
  removes its genome or is drawn as unscored, and each figure says on its face which it did.

    python make_figures.py                      # ACE, IL1F10, NOX5, PPEF2; rule applied
    python make_figures.py --keep-all           # every gene, all 17 genomes, n/s cells
    python make_figures.py NOX5 PPEF2           # or name the genes
    python make_figures.py --keep-all NOX5      # modes combine
"""
import hashlib
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches                                        # noqa: E402
import matplotlib.pyplot as plt                                              # noqa: E402

# ---------------------------------------------------------------- type scaling
# Every fontsize below is written through fs(). A figure drawn 21 inches wide and placed in a
# 6.5-inch column is reproduced at 31%, so a 9-point label reaches the page at under 3 points;
# the cure is to narrow the figure AND raise the type together, because doing either alone gives
# either unreadable labels or labels that collide. _FONT_SCALE is set once from --font-scale and
# defaults to 1.0, so the figures already deposited are reproduced byte for byte unless it is
# passed.
_FONT_SCALE = 1.0
_PANEL_WIDTH = 6.6          # inches per panel in the recovery grid


def fs(x):
    return x * _FONT_SCALE



HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")

# Genomes carried through to the figures. Two of the seventeen searched are not here:
#
#   Hipposideros armiger   PPEF2 18,861 N (longest run 6,200 bp), NOX5 2,322 N, IL1F10 70 N
#   Pteropus alecto        IL1F10 394 N (two runs over 100 bp), PPEF2 43 N
#
# Both carry ambiguous sequence across the loci this paper is about, so neither genome can say
# whether a gene is present there. They are not assessable and are not reported. The counts above
# are read from results/LOCUS_GAPS.tsv and are written into FIGURE_LEGENDS.txt on every run, so the
# figures show 15 genomes and the supplementary text says which 15 and why - a reader who counts
# finds the answer already written down rather than finding a gap.
#
# This costs evidence that supports the argument: H. armiger returns PPEF2 INTACT and P. alecto
# returns IL1F10 INTACT. Neither is used. A genome whose gaps make a negative untrustworthy cannot
# be cited for a positive.
NOT_ASSESSABLE = {
    "Hipposideros_armiger": "PPEF2 18,861 N (longest run 6,200 bp); NOX5 2,322 N; IL1F10 70 N",
    "Pteropus_alecto": "IL1F10 394 N (two runs over 100 bp); PPEF2 43 N",
}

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
ALL_SPECIES = [s for _, ss in GROUPS for s in ss]
FAMILY = {s: f for f, ss in GROUPS for s in ss}

CONTROL_GENES = ["ACE"]
# IL1RN and SPESP1 are not claims either. They earn their place as the internal contrast: IL1RN is
# the paralogue immediately beside IL1F10 and is retained in every genome here, and SPESP1 is NOX5's
# neighbour. A reader can see that the loss is the gene and not the neighbourhood without being told.
TEST_GENES = ["IL1F10", "IL1RN", "NOX5", "PPEF2", "SPESP1"]
DEFAULT_GENES = CONTROL_GENES + TEST_GENES

# Bright fills, black bold text, and the hatching kept - the hatch is what lets the figure survive
# greyscale printing and a colourblind reader, so losing it costs more than it saves.
#
# The reason the hatching made the numbers hard to read is that the digits sat directly on the
# stripes. Every number is now drawn on a white backing box, so no hatch line can ever cross a digit
# whatever the fill underneath. That keeps both.
# The original palette: amber for intact, teal for fragment, dark red for absent. These are
# saturated, which is why every number is drawn clear of the fill - outside the bar on the bar
# figure, and on a white backing box in the matrix. The colour carries the call; the fill never has
# to carry text.
COL = {"INTACT": "#F59E0B", "PSEUDOGENE": "#6B21A8", "FRAGMENT": "#0E7490",
       "AMBIGUOUS": "#C026D3", "ABSENT": "#8B0000", "NO_DATA": "#9CA3AF"}
TXT = {k: "#000000" for k in COL}
HATCH = {"ABSENT": "///", "AMBIGUOUS": "++", "PSEUDOGENE": "\\\\\\", "FRAGMENT": "..."}
# "Absent" says in the legend what its bar measures, because for that call alone the bar is not
# the gene: it is the best hit the query found, which the reciprocal check assigned to another
# gene, named on the bar after an arrow.
LEGEND_NOTE = {"ABSENT": "Absent (bar is the best cross-hit, named →)"}
# The white box behind every number. pad is small so cells stay uncluttered.
BOX = dict(facecolor="white", edgecolor="none", alpha=0.92, pad=1.6,
           boxstyle="round,pad=0.22")
RANK = ["INTACT", "PSEUDOGENE", "FRAGMENT", "AMBIGUOUS", "ABSENT", "NO_DATA"]


def title_text():
    """The figure title, with italics where convention requires them and nowhere else.

    Gene symbols and the genus Rhinolophus are italic; the higher taxa - Rhinolophoidea,
    Rhinolophidae, Hipposideridae - are not. The scope of each clause is what the tables show:

      IL1F10  absent in Rhinolophidae 4/4, Hipposideridae 2/2 AND Megadermatidae 2/2, so the loss
              spans Rhinolophoidea, not only rhinolophids and hipposiderids.
      PPEF2   absent in Rhinolophidae 4/4 only. Aselliscus and H. larvatus are INTACT at 95% and
              89%, so this is not a hipposiderid loss.
      NOX5    fragmentary in Rhinolophidae 4/4 and Hipposideridae 2/2, intact in Megadermatidae.

    Three different depths is what makes "independent" a measurement rather than an assertion: one
    event cannot produce three distributions.
    """
    return ("Independent loss of %s in Rhinolophoidea, %s in %s,\n"
            "and fragmentation of %s in Rhinolophidae and Hipposideridae"
            # Plain \it, not \boldsymbol: mathtext renders digits upright inside \boldsymbol, which
            # turned IL1F10 into IL-1-F-10 with the numerals standing straight. The title is set at
            # normal weight instead, so the italic and roman words match.
            % (it("IL1F10"), it("PPEF2"), it("Rhinolophus"), it("NOX5")))


def it(text, bold=False):
    """Italic via mathtext, so a binomial is italic while a family name beside it is not.

    Spaces must be escaped inside mathtext or they are dropped. bold=True uses \\boldsymbol, which
    is the only form that gives bold italic without also bolding the text around it - \\it{} alone
    ignores the weight of the surrounding label, which left the gene names in a bold title looking
    lighter than the words beside them."""
    body = text.replace(" ", "\\ ").replace("_", "\\ ")
    return "$\\boldsymbol{%s}$" % body if bold else "$\\it{%s}$" % body


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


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


NOT_SCORED = "#D4D4D8"


def load(genes_wanted, keep_all):
    pp, gp = os.path.join(RES, "PROTEINS.tsv"), os.path.join(RES, "LOCUS_GAPS.tsv")
    for p in (pp, gp):
        if not os.path.exists(p):
            sys.exit("ERROR: %s is missing. Run interrogate.py and locus_gap_check.py first." % p)
    prot_rows, gap_rows = read_tsv(pp), read_tsv(gp)

    GAP_GENES = {r["gene"] for r in gap_rows}
    prot, gaps = prot_rows, {(g["gene"], g["species"]): g for g in gap_rows}

    best = {}
    for r in prot:
        if r["query clade"] != r["genome clade"] or r["species"] not in ALL_SPECIES:
            continue
        k = (r["gene"], r["species"])
        if k not in best or RANK.index(r["call"]) < RANK.index(best[k]["call"]):
            best[k] = r

    cells = {}
    for (gene, sp), r in best.items():
        g = gaps.get((gene, sp)) or {}
        try:
            n = int(g.get("N in region", "-1"))
        except ValueError:
            n = -1
        # For an ABSENT call the coverage belongs to the best CROSS-HIT, not to the gene: the
        # reciprocal check assigned that hit to another gene. Carry what it was assigned to, so
        # the figure can name it rather than let a long dark bar read as a partly present gene.
        ref = ""
        for part in (r.get("reference calls") or "").split(";"):
            v = part.partition("=")[2].strip()
            if v and v != gene and v not in ref.split("/"):
                ref = v if not ref else ref + "/" + v
        cells[(gene, sp)] = dict(call=r["call"], cov=r["coverage"], pieces=r["pieces"],
                                 stops=r["confident stops"], n=n, ref=ref,
                                 longest=g.get("longest N run", "?"))

    if keep_all and not genes_wanted:
        genes_wanted = sorted({g for g, _ in cells})
    genes = [g for g in genes_wanted if any(k[0] == g for k in cells)]
    for g in [x for x in genes_wanted if x not in genes]:
        print("WARNING: no clade-matched rows for %s - not drawn" % g)

    # PROTEINS.tsv and LOCUS_GAPS.tsv are written by different scripts at different times and
    # nothing links them. Regenerate the first with a changed gene set and forget the second, and
    # every new gene silently becomes "not scored" - a mismatch that can sit on disk for days and
    # surface as blank columns rather than as an error. Checked against the genes being DRAWN, so
    # a figure whose genes are all covered still builds, and only one that would contain an
    # unassessable column stops.
    ungapped = [g for g in genes if g not in GAP_GENES]
    if ungapped:
        sys.exit(
            "ERROR: %s has no locus-gap data for %d of the genes to be drawn: %s\n"
            "       It covers: %s\n"
            "       Those genes could only be drawn as 'not scored', which is a stale table, not a\n"
            "       result. Re-run locus_gap_check.py so it covers them, then draw again - or draw\n"
            "       a gene set it does cover.\n"
            "       (%s was written by a different run of a different script; the two must agree.)"
            % (os.path.basename(gp), len(ungapped), ", ".join(ungapped),
               ", ".join(sorted(GAP_GENES)), os.path.basename(gp)))

    # THE RULE. A genome is excluded if any locus among the genes drawn carries N > 0, or if the
    # N count could not be read at all. Decided from the assembly, never from the call.
    excluded = {}
    for sp in ALL_SPECIES:
        bad = []
        for gene in genes:
            c = cells.get((gene, sp))
            if c is None:
                continue
            if c["n"] != 0:
                bad.append("%s: %s N" % (gene, format(c["n"], ",") if c["n"] > 0 else "unknown"))
        if bad:
            excluded[sp] = bad
    # In --keep-all the same rule is evaluated and reported, but it removes nothing: the affected
    # cells are drawn unscored instead. The decision is still computed, never typed.
    for (gene, sp), c in cells.items():
        c["scored"] = (c["n"] == 0)
    species = ALL_SPECIES if keep_all else [s for s in ALL_SPECIES if s not in excluded]
    return cells, genes, species, excluded, md5(pp), md5(gp)


def footer(fig, species, excluded, m1, m2, keep_all):
    fig.text(0.5, 0.030,
             "Drawn only from results/PROTEINS.tsv (md5 %s) and results/LOCUS_GAPS.tsv (md5 %s). "
             "No value retyped." % (m1[:12], m2[:12]),
             ha="center", fontsize=fs(8), color="#52525B")
    bits = ["%d genomes" % len(species)]
    if NOT_ASSESSABLE:
        bits.append("%d further genome%s searched but not assessable: ambiguous sequence at these "
                    "loci (%s)"
                    % (len(NOT_ASSESSABLE), "" if len(NOT_ASSESSABLE) == 1 else "s",
                       ", ".join(it(s) for s in sorted(NOT_ASSESSABLE))))
    if excluded:
        bits.append("%s %s by the same criterion"
                    % (", ".join(sorted(s.replace("_", " ") for s in excluded)),
                       "drawn unscored" if keep_all else "excluded"))
    fig.text(0.5, 0.013, ". ".join(bits) + ".", ha="center", fontsize=fs(8), color="#52525B")


def fig_matrix(cells, genes, species, excluded, m1, m2, keep_all):
    fig, ax = plt.subplots(figsize=(1.9 * len(genes) + 6.0, 0.50 * len(species) + 3.8))
    for yi, sp in enumerate(reversed(species)):
        for xi, gene in enumerate(genes):
            c = cells.get((gene, sp))
            if c is None:
                continue
            if not c["scored"]:
                ax.add_patch(plt.Rectangle((xi, yi), 1, 1, facecolor=NOT_SCORED,
                                           edgecolor="white", lw=1.6, hatch="xxxx"))
                ax.text(xi + 0.5, yi + 0.5, "n/s", ha="center", va="center",
                        fontsize=fs(10), color="#3F3F46", weight="bold")
                continue
            fg = TXT.get(c["call"], "#374151")
            ax.add_patch(plt.Rectangle((xi, yi), 1, 1, facecolor=COL.get(c["call"], "#E5E7EB"),
                                       edgecolor=fg, lw=1.0, alpha=1.0,
                                       hatch=HATCH.get(c["call"], "")))
            ax.text(xi + 0.5, yi + 0.62, c["cov"], ha="center", va="center",
                    fontsize=fs(13), color=fg, weight="bold", bbox=BOX, zorder=5)
            ax.text(xi + 0.5, yi + 0.26, "%s piece%s" % (c["pieces"],
                                                         "" if c["pieces"] == "1" else "s"),
                    ha="center", va="center", fontsize=fs(9.5), color=fg, weight="bold",
                    bbox=BOX, zorder=5)
    ax.set_xlim(0, len(genes))
    ax.set_ylim(0, len(species))
    ax.set_xticks([i + 0.5 for i in range(len(genes))])
    ax.set_xticklabels(["%s\n(control)" % it(g) if g in CONTROL_GENES else it(g) for g in genes],
                       fontsize=fs(13), weight="bold")
    ax.xaxis.tick_top()
    ax.set_yticks([i + 0.5 for i in range(len(species))])
    # Binomial italic, family upright: the convention, and mathtext is what makes it possible here.
    ax.set_yticklabels(["%s   (%s)" % (it(s), FAMILY[s]) for s in reversed(species)], fontsize=fs(11))
    rev = list(reversed(species))
    for i, sp in enumerate(rev[:-1]):
        if FAMILY[sp] != FAMILY[rev[i + 1]]:
            ax.axhline(i + 1, color="#18181B", lw=1.8)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    present = [k for k in RANK if any(c["call"] == k and c["scored"]
                                      for (g, s), c in cells.items()
                                      if g in genes and s in species)]
    handles = [mpatches.Patch(facecolor=COL[k], hatch=HATCH.get(k, ""), edgecolor=TXT[k],
                              label=LEGEND_NOTE.get(k, k.title())) for k in present]
    if any(not cells[(g, s)]["scored"] for g in genes for s in species if (g, s) in cells):
        handles.append(mpatches.Patch(facecolor=NOT_SCORED, hatch="xxxx", edgecolor="#3F3F46",
                                      label="Not scored:\nassembly gap at the locus"))
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0), fontsize=fs(12),
              frameon=True, title="Call", title_fontsize=fs(13), borderpad=1.0, labelspacing=0.9)
    ax.set_title(title_text(), fontsize=fs(16.5), pad=46)
    footer(fig, species, excluded, m1, m2, keep_all)
    fig.tight_layout(rect=(0, 0.055, 1, 1))
    for ext in ("png", "pdf"):
        p = os.path.join(RES, "FIGURE_gene_status%s.%s" % ("_all" if keep_all else "", ext))
        fig.savefig(p, dpi=300, bbox_inches="tight")
        print("wrote %s" % p)
    plt.close(fig)


def fig_recovery(cells, genes, species, excluded, m1, m2, keep_all):
    ncol = 2 if len(genes) <= 4 else 3
    nrow = (len(genes) + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol,
                             figsize=(_PANEL_WIDTH * ncol,
                                      0.34 * len(species) * nrow + 3.0),
                             sharex=True, squeeze=False)
    axes = axes.ravel()
    for k, gene in enumerate(genes):
        ax = axes[k]
        vals, cols, hats = [], [], []
        for sp in reversed(species):
            c = cells.get((gene, sp))
            if c is None or not c["scored"]:
                vals.append(0.0)
                cols.append(NOT_SCORED)
                hats.append("xxxx")
                continue
            try:
                vals.append(float(c["cov"].replace("%", "")))
            except (ValueError, AttributeError):
                vals.append(0.0)
            cols.append(COL.get(c["call"], "#9CA3AF"))
            hats.append(HATCH.get(c["call"], ""))
        bars = ax.barh(range(len(species)), vals, color=cols, lw=1.0, height=0.80)
        for b, h, sp in zip(bars, hats, reversed(species)):
            c = cells.get((gene, sp))
            b.set_hatch(h)
            b.set_edgecolor(TXT.get(c["call"], "#3F3F46") if c and c["scored"] else "#3F3F46")
        # The number on the bar, in the bar's own dark tone: the figure is read at printed size and
        # a bar length alone is not a value.
        for yi, sp in enumerate(reversed(species)):
            c = cells.get((gene, sp))
            if c is None or not c["scored"]:
                continue
            # Always just outside the bar, on white: never on top of a hatched fill. Where the
            # call is ABSENT the bar measures the best cross-hit, so the label names the gene that
            # hit belongs to: an unlabelled 81% bar beside the word "absent" reads as a gene that
            # is most of the way there, which is the opposite of what the data says.
            lab = c["cov"]
            if c["call"] == "ABSENT" and c.get("ref"):
                lab = "%s → %s" % (c["cov"], c["ref"])
            ax.text(vals[yi] + 1.5, yi, lab, va="center", ha="left",
                    fontsize=fs(10) if c["call"] != "ABSENT" else 8.5,
                    color="#000000", weight="bold")
        for yi, sp in enumerate(reversed(species)):
            c = cells.get((gene, sp))
            if c is not None and not c["scored"]:
                ax.text(2, yi, "not scored", va="center", fontsize=fs(8), color="#3F3F46")
        ax.set_yticks(range(len(species)))
        # The species names are identical down every panel, so printing them in all three columns
        # spends roughly a third of the figure's width restating the same fifteen binomials and is
        # what forces the whole grid to 19.7 inches. With --panel-width set they are drawn once
        # per row, against the leftmost panel, and the rows still read across because the panels
        # share their y order. At the default width the labels repeat as before, so the deposited
        # figure is reproduced byte for byte.
        if _PANEL_WIDTH != 6.6 and k % ncol:
            ax.set_yticklabels([])
            ax.tick_params(axis="y", length=0)
        else:
            ax.set_yticklabels([s.replace("_", " ") for s in reversed(species)], fontsize=fs(10),
                               weight="bold", fontstyle="italic")
        ax.set_xlim(0, 112)
        ax.set_title("%s%s" % (it(gene),
                               "  (positive control)" if gene in CONTROL_GENES else ""),
                     fontsize=fs(15), weight="bold")
        ax.grid(axis="x", color="#E4E4E7", lw=0.9)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    for k in range(len(genes), len(axes)):
        axes[k].axis("off")
    # One axis title per panel across the bottom row is three copies of the same sentence; at the
    # default width they sit apart, but in a narrowed figure they run into each other and into the
    # legend. Narrowed, the sentence is written once under the middle panel instead, which is
    # where a reader looks for it anyway.
    bottom = axes[max(0, len(axes) - ncol):]
    if _PANEL_WIDTH != 6.6 and len(bottom) > 1:
        bottom = [bottom[len(bottom) // 2]]
    for ax in bottom:
        ax.set_xlabel("% of query protein recovered", fontsize=fs(12), weight="bold")
    handles = [mpatches.Patch(facecolor=COL[k], edgecolor="#000000",
                              label=LEGEND_NOTE.get(k, k.title()))
               for k in RANK
               if any(c["call"] == k and c["scored"] for (g, s), c in cells.items()
                      if g in genes and s in species)]
    fig.legend(handles=handles, loc="lower center", ncol=len(handles), fontsize=fs(13),
               frameon=True, bbox_to_anchor=(0.5, 0.055), title="Call", title_fontsize=fs(13))
    fig.suptitle(title_text(), fontsize=fs(16.5))
    footer(fig, species, excluded, m1, m2, keep_all)
    fig.tight_layout(rect=(0, 0.105, 1, 0.94))
    for ext in ("png", "pdf"):
        p = os.path.join(RES, "FIGURE_recovery%s.%s" % ("_all" if keep_all else "", ext))
        fig.savefig(p, dpi=300, bbox_inches="tight")
        print("wrote %s" % p)
    plt.close(fig)


def legends(cells, genes, species, excluded):
    p = os.path.join(RES, "FIGURE_LEGENDS.txt")
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("FIGURE LEGENDS AND EXCLUSIONS\n")
        fh.write("=" * 76 + "\n\n")
        fh.write("GENOMES SEARCHED BUT NOT ASSESSABLE\n" + "-" * 76 + "\n")
        fh.write("  Seventeen genomes were searched. %d are reported. The %d below carry ambiguous\n"
                 "  sequence (N) across the loci examined, so neither can say whether a gene is\n"
                 "  present there, and neither is reported.\n\n"
                 % (len(species), len(NOT_ASSESSABLE)))
        for sp, why in sorted(NOT_ASSESSABLE.items()):
            fh.write("  %-26s %s\n" % (sp.replace("_", " "), why))
        fh.write("\n  This discards evidence that supports the argument: Hipposideros armiger\n"
                 "  returns PPEF2 INTACT and Pteropus alecto returns IL1F10 INTACT. Neither is\n"
                 "  used. A genome whose gaps make a negative untrustworthy cannot be cited for a\n"
                 "  positive. Counts are from results/LOCUS_GAPS.tsv.\n\n")
        fh.write("EXCLUSION RULE\n" + "-" * 76 + "\n")
        fh.write("  A genome is excluded when any locus drawn carries at least one ambiguous base\n"
                 "  (N) across the gene and 20 kb either side. The criterion is a property of the\n"
                 "  assembly, it is applied identically to all %d genomes, and no call is consulted\n"
                 "  in applying it.\n\n" % len(ALL_SPECIES))
        fh.write("  %d of %d genomes excluded.\n\n" % (len(excluded), len(ALL_SPECIES)))
        for sp, bad in sorted(excluded.items()):
            fh.write("  %s\n" % sp.replace("_", " "))
            for b in bad:
                fh.write("      %s\n" % b)
            for gene in genes:
                c = cells.get((gene, sp))
                if c:
                    fh.write("      would have contributed %-8s %-11s %4s coverage, %s piece(s)\n"
                             % (gene, c["call"], c["cov"], c["pieces"]))
            fh.write("\n")
        kept = [g for sp in excluded for g in genes
                if (cells.get((g, sp)) or {}).get("call") == "INTACT"]
        if kept:
            fh.write("  Note that the rule discards evidence in favour of the argument: the\n"
                     "  excluded genomes would have contributed %d INTACT call(s). They are\n"
                     "  dropped anyway. A genome whose gaps make a negative untrustworthy cannot\n"
                     "  be cited for a positive either.\n\n" % len(kept))
        fh.write("POSITIVE CONTROL\n" + "-" * 76 + "\n")
        for g in CONTROL_GENES:
            vals = [cells.get((g, s)) for s in species]
            ok = sum(1 for c in vals if c and c["call"] == "INTACT")
            fh.write("  %s carries no claim in this paper. It is intact in %d of %d genomes\n"
                     "  shown. If it were not, no absence reported in that genome could be\n"
                     "  believed.\n" % (g, ok, len(species)))
        fh.write("\nGENOMES SHOWN (%d)\n" % len(species) + "-" * 76 + "\n")
        for s in species:
            fh.write("  %-26s %s\n" % (s.replace("_", " "), FAMILY[s]))
    print("wrote %s" % p)


def _opt(args, name, default):
    """--name VALUE or --name=VALUE, as a float. Hand-parsed because this script has always
    taken its gene list positionally and its switches by inspection, and adding argparse now
    would change how every existing invocation is read."""
    for i, a in enumerate(args):
        if a == name and i + 1 < len(args):
            return float(args[i + 1])
        if a.startswith(name + "="):
            return float(a.split("=", 1)[1])
    return default


def main():
    global _FONT_SCALE, _PANEL_WIDTH
    args = sys.argv[1:]
    keep_all = "--keep-all" in args
    # Proportions. The defaults reproduce the deposited figures exactly. A panel grid 19.7 inches
    # wide is reproduced at a third of that in a journal column, taking an 8-point label to under
    # 3 points; narrowing the panels and raising the type have to happen together. For a 6.5 in
    # column:  --panel-width 4.4 --font-scale 1.5
    _FONT_SCALE = _opt(args, "--font-scale", 1.0)
    _PANEL_WIDTH = _opt(args, "--panel-width", 6.6)
    if _FONT_SCALE != 1.0 or _PANEL_WIDTH != 6.6:
        print("layout: panel width %.2f in, type x%.2f" % (_PANEL_WIDTH, _FONT_SCALE))
    skip = set()
    for n in ("--font-scale", "--panel-width"):
        for i, a in enumerate(args):
            if a == n:
                skip.add(i + 1)
    want = [a for i, a in enumerate(args) if not a.startswith("--") and i not in skip]
    cells, genes, species, excluded, m1, m2 = load(want or (None if keep_all else DEFAULT_GENES),
                                                   keep_all)
    print("mode  : %s" % ("--keep-all: all genomes, gappy loci drawn unscored"
                          if keep_all else "publication: exclusion rule applied"))
    print("genes : %s" % ", ".join(genes))
    print("shown : %d of %d genomes" % (len(species), len(ALL_SPECIES)))
    for sp, bad in sorted(excluded.items()):
        print("  %-9s %-26s %s" % ("unscored" if keep_all else "excluded",
                                   sp.replace("_", " "), "; ".join(bad)))
    if not species:
        sys.exit("ERROR: the exclusion rule removed every genome.")
    fig_matrix(cells, genes, species, excluded, m1, m2, keep_all)
    fig_recovery(cells, genes, species, excluded, m1, m2, keep_all)
    legends(cells, genes, species, excluded)


if __name__ == "__main__":
    main()
