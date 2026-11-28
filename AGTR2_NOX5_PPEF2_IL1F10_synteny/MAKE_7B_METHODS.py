#!/usr/bin/env python3
"""
MAKE_7B_METHODS.py - the Materials and Methods paragraph for the status heat map, as manuscript
prose.

The manuscript numbers this panel Figure 6b; it was 7b in the draft this file is named after, and
the filename keeps that so existing references to it still resolve. Pass --label to change how the
text numbers it, rather than editing the number in by hand.

The heat map is "Gene loss by depth in the rhinolophoid tree" - rhinolophoid, the superfamily, not
rhinolophid: the panel includes Megadermatidae. The repository
already carries a methods page for it in Gene_Loss_By_Depth_Rhinolophoid_Tree/, written for a
reader of the deposit; this script writes the same content as continuous prose for the manuscript,
with every count, threshold and version read from the run's own files rather than retyped.

    python3 MAKE_7B_METHODS.py --out FIGURE_7B_METHODS.txt

Nothing here is a figure the author must take on trust: run it and paste what it prints.
"""
import argparse
import csv
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def read_csv(p):
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def read_tsv(p):
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def italics(s):
    return s.replace("_", " ")


def main():
    ap = argparse.ArgumentParser(
        description="Methods for the gene-loss heat map (Figure 6b), as manuscript prose")
    ap.add_argument("--values", default=os.path.join(
        HERE, "..", "Gene_Loss_By_Depth_Rhinolophoid_Tree", "status_heatmap_source_data.csv"),
        help="the figure's own source-data table, one row per cell")
    ap.add_argument("--methods", default=os.path.join(
        HERE, "..", "Gene_Loss_By_Depth_Rhinolophoid_Tree", "MATERIALS_AND_METHODS.md"),
        help="the generated methods page, for the recorded parameters and software versions")
    ap.add_argument("--genomes", default=os.path.join(HERE, "genomes.tsv"))
    ap.add_argument("--out", default="FIGURE_7B_METHODS.txt")
    # The manuscript renumbered this panel from 7b to 6b when it closed the gap left by a missing
    # Figure 5. The label is an option rather than a literal so the text cannot drift from the
    # paper again; the filename keeps 7B so existing references to it still resolve.
    ap.add_argument("--label", default="Figure 6b",
                    help="how the manuscript numbers this panel (default: Figure 6b)")
    a = ap.parse_args()

    for p in (a.values, a.methods):
        if not os.path.exists(p):
            sys.exit("ERROR: no such file: %s\n"
                     "       Run run_STATUS_HEATMAP.sh first, or pass --values/--methods." % p)

    rows = read_csv(a.values)
    md = open(a.methods, encoding="utf-8").read()

    species = list(dict.fromkeys(r["species"] for r in rows))
    genes = list(dict.fromkeys(r["gene"] for r in rows))
    # the column is "status" in the figure's source data; fail loudly rather than guess
    key = next((k for k in ("status", "call") if rows and k in rows[0]), None)
    if key is None:
        sys.exit("ERROR: %s has no status column. Columns: %s"
                 % (a.values, ", ".join(rows[0]) if rows else "none"))
    calls = {}
    for r in rows:
        calls[r[key]] = calls.get(r[key], 0) + 1

    # the thresholds the run actually used, read out of its own parameter block
    def param(name, default="?"):
        m = re.search(r"--%s\s+([^\s`]+)" % re.escape(name), md)
        return m.group(1) if m else default

    intact = param("intact-pct", "60")
    ctx = param("min-stop-context-identity")
    maxn = param("max-locus-pct-n")
    dpi = param("dpi")

    def version(label):
        """The version NUMBER on a '- label : ...' line. The interpreter line reads
        'Python 3.14.7 at ~/...', so taking the first token after the colon gives the word
        'Python' and prints 'Python Python'. Take the first dotted number instead, and fall
        back to the first token only when the line carries no number at all."""
        m = re.search(r"-\s*%s\s*:\s*([^\n]+)" % re.escape(label), md)
        if not m:
            return "?"
        rest = m.group(1).strip()
        num = re.search(r"\d[\w.+]*", rest)
        return num.group(0) if num else rest.split()[0]

    py, mpl, blast = version("interpreter"), version("matplotlib"), version("blastdbcmd")

    # which genes carry a claim, and which are the flanking anchors
    targets = [g for g in genes if g in ("AGTR2", "PPEF2", "NOX5", "IL1F10")]
    anchors = [g for g in genes if g not in targets]

    # per-target, the species called Absent and Degraded - counted, never asserted
    def by_call(gene, want):
        return [r["species"] for r in rows if r["gene"] == gene and r[key] == want]

    out = []
    w = out.append

    w("%s. Gene loss by depth in the rhinolophoid tree" % a.label)
    w("")
    w("Each cell gives the percentage of the reference protein recovered by chained tblastn in "
      "that assembly. %d genes were scored across %d mammalian genomes (%d cells): the %d genes "
      "carrying a claim in this work (%s) and the %d flanking genes that identify each locus "
      "(%s)." % (len(genes), len(species), len(rows), len(targets), ", ".join(targets),
                 len(anchors), ", ".join(anchors)))
    w("")
    w("The panel was chosen to bracket each loss phylogenetically rather than to sample bat "
      "diversity evenly. Every Rhinolophus assembly available at the time of the search was "
      "included, then progressively more distant outgroups - Hipposideridae and Aselliscus, "
      "Megadermatidae, the two pteropodid genera, Vespertilionidae, Molossidae and "
      "Phyllostomidae - with Homo sapiens as the non-chiropteran outgroup. The nearest lineage "
      "that retains a gene places the upper bound on when that gene was lost, so the panel is "
      "built outwards from the lineage carrying the loss until the gene is recovered intact.")
    w("")
    w("Status was assigned from the measurements in the table alone, with no gene judged by eye. "
      "Intact: at least %s%% of the reference protein recovered, with no stop codon shared with "
      "another species. Degraded: less than that recovered, or a stop codon found at the same "
      "residue in another species. Absent: no model of the gene although its locus is identified "
      "by at least two anchor genes. Undetermined: no model and fewer than two anchors, so the "
      "locus itself is not identified." % intact)
    w("")
    w("A stop codon seen in one species alone does not change a call and is reported as presumed "
      "an alignment artefact: a mutation inherited from a common ancestor recurs at one residue "
      "across species, whereas an artefact does not. A stop was counted only where the sequence "
      "around it is recognisably the protein, the worse of its two flanks aligning to the query "
      "at %s%% identity or better over the ten residues on each side; this excludes stops "
      "produced by an alignment running past a splice boundary into an intron, which the earlier "
      "within-ten-residues rule does not catch when the over-run is longer than that." % ctx)
    w("")
    w("An absence is conditional on the locus and should be read that way. It states that the "
      "gene is not present between its anchors in that assembly. It does not state that no copy "
      "exists anywhere in that genome: a sequence that had moved elsewhere would not be recovered "
      "by a search framed on the ancestral neighbourhood, and no claim is made against that "
      "possibility. An absence is therefore reported only where the anchor interval is both "
      "present and readable, and a low recovery figure over a locus that is at least %s%% "
      "ambiguous bases is withdrawn to Undetermined rather than reported as degradation." % maxn)
    w("")
    counts = ", ".join("%s %d" % (k, v) for k, v in sorted(calls.items()))
    w("Of the %d cells, the calls are: %s." % (len(rows), counts))
    w("")
    for g in targets:
        ab, de = by_call(g, "Absent"), by_call(g, "Degraded")
        bits = []
        if ab:
            bits.append("absent in %d (%s)" % (len(ab), "; ".join(italics(s) for s in ab)))
        if de:
            bits.append("degraded in %d (%s)" % (len(de), "; ".join(italics(s) for s in de)))
        if bits:
            w("%s: %s." % (g, "; ".join(bits)))
    w("")
    w("Software: Python %s, matplotlib %s, BLAST+ %s. The figure was drawn at %s dpi by "
      "MAKE_STATUS_HEATMAP.py; the exact command, the checksum of every input and the figure's "
      "own source-data table (one row per cell, giving the call, the percentage recovered, the "
      "assembly gap fraction at that locus and whether a species-specific stop was counted) are "
      "deposited in Gene_Loss_By_Depth_Rhinolophoid_Tree/." % (py, mpl, blast, dpi))

    text = "\n".join(out) + "\n"
    with open(a.out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    print(text)
    print("-" * 70)
    print("written to %s" % os.path.abspath(a.out))
    print("%d words. Every count above is read from %s"
          % (len(text.split()), os.path.basename(a.values)))


if __name__ == "__main__":
    main()
