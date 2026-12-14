#!/usr/bin/env python3
"""
MAKE_FIGURE2.py - draws Figure 2 of the manuscript: the inactivating mutations in AGTR2 of the
four hipposiderid bats in FOCUS, on human AGTR2 protein coordinates, with AGTR2-intact bats and human as
control tracks.

WHY THIS SCRIPT EXISTS. The figure that was in the manuscript could not be regenerated from this
repository. Its data were right - every stop codon and frameshift in it matches
TABLE1_disruptions.tsv - but its title, its grouping into control and pseudogene panels, and its
per-species verdicts were added outside the pipeline. Searched across the whole repository, the
strings "AGTR2 PSEUDOGENES (DISRUPTED)", "no intact ORF" and "Position shared by" appeared in zero
files. The two labels that existed only in the manuscript version were the two INTERPRETIVE ones,
which is the worst way round for a paper whose claim is that nothing is drawn by hand.

So this script draws that figure, and computes those two labels instead of being told them.

TABLE1_stop_codon_map.py is kept as the diagnostic view - same data, no interpretation, and its
output is the one already verified byte-identical across runs. This is the publication figure.

THE GUARD. Before drawing, the per-species stop-codon count taken from TABLE1_disruptions.tsv is
compared with the 'AGTR2 internal stop codons' column of TABLE1.tsv. If they disagree the script
refuses to draw. That disagreement is exactly the defect this figure and Table 1 had: the table
counted the top-ranked gene model's stops while the figure counted the locus's, so the manuscript
printed 2 and 5 in one place and 4 and 7 in the other. TABLE1.py now counts the locus for both.
Until TABLE1.py has been re-run, the deposited TABLE1.tsv still holds the old numbers and this
guard will fire - that is the guard working, not a bug.

Input:  the results folder of TABLE1.py (TABLE1_disruptions.tsv, TABLE1_alignment.fasta, TABLE1.tsv)
Usage:  python MAKE_FIGURE2.py <results folder> [output name without extension]
Output: <name>.png (300 dpi), <name>.pdf
Needs:  Python 3 with matplotlib.
"""
import csv
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

FOCUS = ["Aselliscus_stoliczkanus", "Hipposideros_armiger", "Hipposideros_larvatus", "Hipposideros_caffer"]
REFS = ["Homo_sapiens", "Myotis_myotis", "Megaderma_spasma"]

STOP_C = "#C00000"      # stop codon markers and labels
FS_C = "#2F5597"        # reading-frame change markers and labels
SHARED_C = "#FFE699"    # vertical band behind a position shared by >= 2 hipposiderids
BAR_C = "#7F7F7F"       # aligned sequence
GAP_C = "#D9D9D9"       # no aligned sequence
OK_C = "#548235"        # "intact"
BAD_C = "#C00000"       # "no intact ORF"
PANEL_OK = "#EDF5EC"    # control panel wash
PANEL_BAD = "#FDEFEF"   # pseudogene panel wash


def fasta(path):
    d, cur = {}, None
    with open(path) as fh:
        for ln in fh:
            ln = ln.strip()
            if ln.startswith(">"):
                cur = ln[1:].split()[0]
                d[cur] = ""
            elif cur:
                d[cur] += ln
    return d


def italic(sp):
    g, s = sp.split("_", 1)
    return "%s. %s" % (g[0], s.replace("_", " "))


def read_calls(res):
    """species -> (call, internal stop codon count) from TABLE1.tsv."""
    p = os.path.join(res, "TABLE1.tsv")
    out = {}
    with open(p, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["species"]] = (r["AGTR2 call"], r["AGTR2 internal stop codons"])
    return out


def main(res, name):
    with open(os.path.join(res, "TABLE1_disruptions.tsv")) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    poscol = [c for c in rows[0] if c.startswith("human AGTR2 position")][0]
    fa = fasta(os.path.join(res, "TABLE1_alignment.fasta"))
    human = next(v for k, v in fa.items() if k.startswith("Homo_sapiens_") and k.endswith("_query"))
    L = len(human)
    calls = read_calls(res)

    # ------------------------------------------------------------------ events
    ev = {s: [] for s in FOCUS}
    for r in rows:
        if r["species"] in ev and r["event"] in ("STOP", "FRAME_CHANGE"):
            m = re.match(r"(\d+)(?:-(\d+))?$", r[poscol])
            if not m:
                continue
            a = int(m.group(1))
            b = int(m.group(2) or a)
            ev[r["species"]].append(dict(type=r["event"], a=a, b=b, codon=r["codon"]))

    # ------------------------------------------------------------------ THE GUARD
    problems = []
    for s in FOCUS:
        drawn = sum(1 for e in ev[s] if e["type"] == "STOP")
        call, col = calls.get(s, ("MISSING", "-"))
        if s not in calls:
            problems.append("%s is not in TABLE1.tsv at all." % s)
        elif str(col) != str(drawn):
            problems.append(
                "%s: this figure would draw %d stop codon(s) from TABLE1_disruptions.tsv, but "
                "TABLE1.tsv reports %s in its 'AGTR2 internal stop codons' column."
                % (s, drawn, col))
    if problems:
        sys.stderr.write("\nREFUSING TO DRAW. The table and the figure disagree:\n\n")
        for p in problems:
            sys.stderr.write("  - %s\n" % p)
        sys.stderr.write(
            "\nThe figure and Table 1 would state different numbers for the same quantity, which is\n"
            "the defect this guard exists to stop. TABLE1.py now counts stop codons over the whole\n"
            "locus rather than over the top-ranked model alone; if the deposited TABLE1.tsv predates\n"
            "that change, re-run it first:\n\n"
            "    bash run_TABLE1.sh\n\n"
            "and then draw this figure again.\n")
        sys.exit(2)

    # ------------------------------------- positions shared by >= 2 of the hipposiderids in FOCUS
    shared = []
    allev = [(s, e) for s in FOCUS for e in ev[s]]
    for s, e in allev:
        sp = {s}
        for s2, e2 in allev:
            if s2 != s and e2["type"] == e["type"] and (
                    (e["type"] == "STOP" and e2["a"] == e["a"]) or
                    (e["type"] == "FRAME_CHANGE" and e2["a"] <= e["b"] + 3 and e["a"] <= e2["b"] + 3)):
                sp.add(s2)
        e["shared"] = sorted(sp)
        if len(sp) > 1:
            shared.append((e["a"], e["b"]))

    # ------------------------------------------------------------------ verdicts
    # Computed, never typed. A species with at least one stop codon or reading-frame change in its
    # AGTR2 locus has no uninterrupted reading frame left; one with none, and a FOUND call, does.
    verdict = {}
    for s in REFS + FOCUS:
        call = calls.get(s, ("", ""))[0]
        lesions = len(ev.get(s, []))
        if lesions:
            verdict[s] = ("no intact ORF", BAD_C)
        elif call == "FOUND":
            verdict[s] = ("intact", OK_C)
        else:
            verdict[s] = (call.lower().replace("_", " "), "#7F7F7F")

    # ------------------------------------------------------------------ figure
    def stagger(xs, gap=9):
        """Line index for each label: a label moves up a line while it is within `gap` residues of
        the last label already on that line."""
        lv, last = [], {}
        for x in xs:
            k = 0
            while k in last and x - last[k] < gap:
                k += 1
            last[k] = x
            lv.append(k)
        return lv

    tracks = REFS + FOCUS
    # Stop labels closer than LABEL_GAP residues go on separate lines. Rows are spaced so that the
    # highest line of one row stays clear of the row above; each raised label gets a leader line.
    LABEL_GAP = 14                                  # a 'NNN TAG' label spans ~14 residues
    max_lv = 0
    for s in FOCUS:
        xs = sorted(e["a"] for e in ev[s] if e["type"] == "STOP")
        if xs:
            max_lv = max(max_lv, max(stagger(xs, gap=LABEL_GAP)))
    STEP = 1.7 + 0.38 * max(0, max_lv - 1)
    fig, ax = plt.subplots(figsize=(14, 1.15 * len(tracks) * STEP / 1.7 + 2.6))

    def ypos(s):
        return (len(tracks) - 1 - tracks.index(s)) * STEP

    # panel washes, drawn first so everything else sits on top
    pad = 0.95
    ref_lo, ref_hi = ypos(REFS[-1]) - pad, ypos(REFS[0]) + pad
    foc_lo, foc_hi = ypos(FOCUS[-1]) - pad, ypos(FOCUS[0]) + pad
    ax.axhspan(ref_lo, ref_hi, color=PANEL_OK, zorder=0, lw=0)
    ax.axhspan(foc_lo, foc_hi, color=PANEL_BAD, zorder=0, lw=0)
    ax.text(-1, ref_hi - 0.22, "INTACT AGTR2 (CONTROLS)", fontsize=8.5, fontweight="bold",
            color=OK_C, va="top", ha="left")
    ax.text(-1, foc_hi - 0.22, "AGTR2 PSEUDOGENES (DISRUPTED)", fontsize=8.5, fontweight="bold",
            color=BAD_C, va="top", ha="left", fontstyle="italic")

    for a, b in shared:
        ax.axvspan(a - 1.5, b + 1.5, color=SHARED_C, zorder=1, lw=0)

    def runs(mask):
        out, start = [], None
        for p in range(1, L + 2):
            on = p <= L and mask[p - 1]
            if on and start is None:
                start = p
            elif not on and start is not None:
                out.append((start, p - 1))
                start = None
        return out

    for s in tracks:
        y = ypos(s)
        seq = human if s == "Homo_sapiens" else fa.get(s, "")
        have = [p <= len(seq) and seq[p - 1] != "-" for p in range(1, L + 1)]
        ax.plot([0.5, L + 0.5], [y, y], color=GAP_C, lw=2, zorder=2)
        for a, b in runs(have):
            ax.plot([a - 0.5, b + 0.5], [y, y], color=BAR_C, lw=8, solid_capstyle="butt", zorder=3)
        label, colour = verdict[s]
        ax.text(L + 8, y, label, va="center", fontsize=8, color=colour,
                fontweight="bold" if label == "no intact ORF" else "normal")
        if s not in ev:
            continue
        stops = sorted([e for e in ev[s] if e["type"] == "STOP"], key=lambda e: e["a"])
        fss = sorted([e for e in ev[s] if e["type"] != "STOP"], key=lambda e: e["a"])
        for e, k in zip(stops, stagger([e["a"] for e in stops], gap=LABEL_GAP)):
            ax.plot(e["a"], y + 0.3, marker="v", ms=9, color=STOP_C, zorder=5)
            if k:                                   # leader line from a raised label down to its marker
                ax.plot([e["a"], e["a"]], [y + 0.42, y + 0.45 + 0.38 * k], color=STOP_C, lw=0.6, zorder=4)
            ax.text(e["a"], y + 0.45 + 0.38 * k, "%d %s" % (e["a"], e["codon"]), ha="center",
                    va="bottom", fontsize=7, color=STOP_C, zorder=6,
                    fontweight="bold" if len(e["shared"]) > 1 else "normal",
                    # panel-coloured box so a leader line passing behind a lower label stays hidden
                    bbox=dict(boxstyle="square,pad=0.1", facecolor=PANEL_BAD, edgecolor="none"))
        for e, k in zip(fss, stagger([(e["a"] + e["b"]) / 2 for e in fss], gap=14)):
            mid = (e["a"] + e["b"]) / 2
            ax.plot([mid, mid], [y - 0.3, y + 0.3], color=FS_C, lw=3, zorder=5)
            ax.text(mid, y - 0.4 - 0.32 * k,
                    "fs %s" % (e["a"] if e["a"] + 1 >= e["b"] else "%d-%d" % (e["a"], e["b"])),
                    ha="center", va="top", fontsize=7, color=FS_C,
                    fontweight="bold" if len(e["shared"]) > 1 else "normal")

    ax.set_yticks([ypos(s) for s in tracks])
    ax.set_yticklabels([italic(s) for s in tracks], fontstyle="italic", fontsize=10)
    ax.set_ylim(foc_lo - 0.7, ref_hi + 0.35)
    ax.set_xlim(-2, L + 42)
    ax.set_xlabel("Position on human AGTR2 protein (NP_000677.2), amino acids 1-%d" % L, fontsize=10)
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)

    ax.legend(handles=[
        Line2D([], [], marker="v", ls="", color=STOP_C, ms=9, label="Stop codon (position, codon)"),
        Line2D([], [], color=FS_C, lw=3, label="Reading-frame change (fs)"),
        Patch(facecolor=SHARED_C, label="Position shared by >= 2 hipposiderids"),
        Line2D([], [], color=GAP_C, lw=2, label="No aligned sequence")],
        loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=4, frameon=False, fontsize=8)

    fig.suptitle("Disruption of AGTR2 in hipposiderid bats", x=0.012, y=0.985, ha="left",
                 fontsize=13, fontweight="bold")
    fig.text(0.012, 0.942,
             "Alignment to human AGTR2 (NP_000677.2, %d aa). Stop codons and frameshifts are "
             "mapped onto human protein coordinates." % L,
             ha="left", fontsize=8.5, color="#404040")
    fig.tight_layout(rect=[0, 0, 1, 0.925])
    fig.savefig(name + ".png", dpi=300)
    fig.savefig(name + ".pdf")

    # ------------------------------------------------------------------ what was drawn
    print("Figure 2 drawn from %s" % os.path.abspath(res))
    print("  %-28s %-8s %-6s %-6s %s" % ("species", "call", "stops", "fs", "verdict"))
    for s in tracks:
        print("  %-28s %-8s %-6d %-6d %s"
              % (s, calls.get(s, ("?",))[0],
                 sum(1 for e in ev.get(s, []) if e["type"] == "STOP"),
                 sum(1 for e in ev.get(s, []) if e["type"] == "FRAME_CHANGE"),
                 verdict[s][0]))
    print("  positions shaded as shared by >= 2 hipposiderids: %d"
          % len({(a, b) for a, b in shared}))
    print("  guard passed: every stop count above equals TABLE1.tsv's own column.")
    print("Saved %s.png, %s.pdf" % (name, name))


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2] if len(sys.argv) == 3 else os.path.join(sys.argv[1], "FIGURE2"))
