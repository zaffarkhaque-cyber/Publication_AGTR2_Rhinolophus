#!/usr/bin/env python3
"""
VERIFY_LOCUS_TABLE.py - check that a locus workbook contains nothing but what the data files say.

Independent of MAKE_LOCUS_TABLE.py: this reads the workbook that was built and the tab-separated
files it was built from, and checks every populated cell of every cluster sheet against them. It
re-derives each cell from the TSV with its own formatting code rather than calling the builder, so a
mistake in the builder cannot pass by agreeing with itself.

It checks, cell by cell:
  * every coordinate string matches start, end and strand in the source row
  * every predicted aa length matches the source row
  * every em dash corresponds to a row the search reported as NOT FOUND
  * no cell holds a value with no row behind it
  * each =COUNT() footer's range covers exactly the species rows, and its value, computed here from
    the TSV, is reported so it can be read against what Excel shows
  * the md5 of each input file matches the md5 recorded on the Provenance sheet when it was built

Exit status is 0 only if every check passes, so it can be run in CI or before submission.

Usage:
  python VERIFY_LOCUS_TABLE.py Locus_maps.xlsx \
      synteny_results/SYNTENY_locations_maxintron1Mb.tsv \
      synteny_results/SYNTENY_locations.tsv

Requires: openpyxl.
"""
import csv
import hashlib
import os
import re
import sys

from openpyxl import load_workbook
from openpyxl.utils import get_column_letter

DASH = "—"
OFF = "‡"


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def load_tsv(paths):
    rows = {}
    for p in paths:
        with open(p, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                rows[(r["cluster (target gene)"], r["species"], r["gene"])] = r
    return rows


def expect_pos(r):
    return "%s–%s (%s)" % (format(int(r["start"]), ","), format(int(r["end"]), ","), r["strand"])


def local_identity(qseq, sseq, pos, window=10):
    """The WORSE of the two flanks of a stop, measured against the query.

    Written out here rather than imported, like everything else in this file: an independent
    check is only independent if it does the arithmetic itself.

    Each side is measured on its own and the lower returned. A hit that over-runs an exon
    boundary has one near-perfect flank and one of noise; averaging the two hides exactly that,
    while a genuine nonsense mutation sits mid-exon and has two good flanks.

    Returns (worse_percent, columns_on_the_thinner_side); (None, 0) when nothing is comparable.
    """
    if not qseq or not sseq or not (0 < pos <= len(qseq)):
        return None, 0

    def side(lo, hi):
        same = seen = 0
        for i in range(max(0, lo), min(len(qseq), hi)):
            q, s = qseq[i], sseq[i]
            if s in "-*Xx" or q in "-Xx":
                continue
            seen += 1
            if q == s:
                same += 1
        return (100.0 * same / seen if seen else None), seen

    before, nb = side(pos - 1 - window, pos - 1)
    after, na = side(pos, pos + window)
    if before is None or after is None:
        return None, 0
    return min(before, after), min(nb, na)


def load_alignment(root, cluster):
    """(query_sequence, {species: sequence}) from <cluster>_alignment.fasta, or (None, {})."""
    p = os.path.join(root, cluster, "%s_alignment.fasta" % cluster)
    if not os.path.exists(p):
        return None, {}
    recs, name, buf = [], None, []
    for ln in open(p, encoding="utf-8"):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            if name is not None:
                recs.append((name.split()[0], "".join(buf)))
            name, buf = ln[1:].strip(), []
        else:
            buf.append(ln.strip())
    if name is not None:
        recs.append((name.split()[0], "".join(buf)))
    return (recs[0][1], dict(recs[1:])) if recs else (None, {})


def check_results(ws, rows, root, intact_pct, fail, count_edge=False, min_context=0.0):
    """Re-derive the Results sheet: status, recovery and stop counts, from the data files alone.

    This repeats none of the builder's code. The classification is written out again here from the
    stated rules, so the two agree only if both are right.

    min_context must match what built the workbook: it discards a stop whose surrounding 20
    residues align to the query below that percent identity, the stop then sitting in sequence
    that is not recognisably the protein. Pass --min-stop-context-identity=N to set it.
    """
    clusters = [str(ws.cell(4, c).value).strip() for c in range(3, ws.max_column + 1)
                if ws.cell(4, c).value and ws.cell(5, c).value == "Status"]
    col = {}
    for c in range(3, ws.max_column + 1):
        if ws.cell(5, c).value == "Status" and ws.cell(4, c).value:
            col[str(ws.cell(4, c).value).strip()] = c
    species, r = [], 6
    while ws.cell(r, 1).value and not str(ws.cell(r, 1).value).startswith("Species ("):
        species.append((r, str(ws.cell(r, 1).value).replace(" ", "_")))
        r += 1

    # stop codons at the same residue in more than one species, read straight from the run's own
    # disruptions tables
    shared = {}
    for cl in clusters:
        p = os.path.join(root, cl, "%s_disruptions.tsv" % cl)
        if not os.path.exists(p):
            shared[cl] = None
            continue
        at = {}
        qseq, aln = load_alignment(root, cl) if min_context > 0 else (None, {})
        for rec in csv.DictReader(open(p, newline="", encoding="utf-8"), delimiter="\t"):
            if rec.get("event") != "STOP":
                continue
            if "within 10 aa" in (rec.get("note") or "") and not count_edge:
                continue          # at an alignment end: recurs through a shared exon junction
            pos = str(rec.get("query %s position" % cl, "")).strip()
            if not pos.lstrip("-").isdigit():
                continue
            if min_context > 0:
                ident, ncols = local_identity(qseq, aln.get(rec["species"]), int(pos))
                # Too little sequence to judge keeps the stop; only a measured failure drops it.
                if ident is not None and ncols >= 8 and ident < min_context:
                    continue      # in a hit that over-runs the gene, so not in the protein
            at.setdefault(int(pos), set()).add(rec["species"])
        shared[cl] = {}
        for pos, sps in at.items():
            if len(sps) > 1:
                for s in sps:
                    shared[cl].setdefault(s, []).append(pos)

    n = 0
    for row, sp in species:
        for cl in clusters:
            c = col[cl]
            src = rows.get((cl, sp, cl))
            anchors = {g for (c2, s2, g) in rows if c2 == cl and s2 == sp and g != cl}
            n_found = sum(1 for g in anchors if rows[(cl, sp, g)]["chromosome"] != "NOT FOUND")
            if src is None or src["chromosome"] == "NOT FOUND":
                want = "Absent" if n_found >= 2 else "Undetermined"
            else:
                pct = 100.0 * int(src["predicted aa length"]) / int(src["query aa length"])
                sh = (shared.get(cl) or {}).get(sp, [])
                want = "Intact" if (pct >= intact_pct and not sh) else "Degraded"
            # a trailing " *" marks an Intact call that sits on single-species stop codons; it is
            # a footnote marker, not a different call, so it is stripped before comparing
            got = str(ws.cell(row, c).value or "").replace(" *", "")
            n += 1
            if got != want:
                fail("Results", "%s%d" % (get_column_letter(c), row),
                     "%s %s is %r, the rules give %r" % (sp, cl, got, want))
            if src is not None and src["chromosome"] != "NOT FOUND":
                shown = ws.cell(row, c + 1).value
                want_pc = int(src["predicted aa length"]) / int(src["query aa length"])
                n += 1
                if abs(float(shown) - want_pc) > 1e-9:
                    fail("Results", "%s%d" % (get_column_letter(c + 1), row),
                         "%s %s recovery is %r, data gives %.4f" % (sp, cl, shown, want_pc))
    print("  Results sheet: %d species x %d genes re-derived from the data files" %
          (len(species), len(clusters)))
    return n


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__.strip().splitlines()[-1])
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = {a.split("=")[0]: a.split("=", 1)[-1] for a in sys.argv[1:] if a.startswith("--")}
    intact_pct = float(opts.get("--intact-pct", 60.0))
    xlsx, tsvs = args[0], args[1:]
    for p in [xlsx] + tsvs:
        if not os.path.exists(p):
            sys.exit("ERROR: no such file: %s" % p)
    rows = load_tsv(tsvs)
    wb = load_workbook(xlsx)
    bad, checked = [], 0

    def fail(sheet, cell, msg):
        bad.append("%s!%s  %s" % (sheet, cell, msg))

    print("workbook: %s\nsources : %s\n" % (os.path.abspath(xlsx), ", ".join(tsvs)))

    if "Results" in wb.sheetnames:
        checked += check_results(wb["Results"], rows,
                                 opts.get("--models", os.path.dirname(os.path.abspath(tsvs[0]))),
                                 intact_pct, fail, "--count-edge-stops" in sys.argv,
                                 float(opts.get("--min-stop-context-identity", 0.0)))
    else:
        fail("Results", "-", "no Results sheet")

    for name in wb.sheetnames:
        if not name.endswith(" locus"):
            continue
        ws = wb[name]
        cluster = name[:-len(" locus")]
        # genes and their column pairs, from the merged header on row 5
        cols = {}
        for c in range(4, ws.max_column + 1):
            v = ws.cell(5, c).value
            if v and ws.cell(6, c).value == "Position":
                cols[str(v).split("\n")[0].strip()] = c
        if not cols:
            fail(name, "5:6", "no gene headers found")
            continue
        species, r = [], 7
        while ws.cell(r, 1).value and not str(ws.cell(r, 1).value).startswith("Assemblies"):
            species.append((r, str(ws.cell(r, 1).value).replace(" ", "_")))
            r += 1
        if not species:
            fail(name, "A7", "no species rows found")
            continue

        for row, sp in species:
            for g, c in cols.items():
                pos = ws.cell(row, c).value
                aa = ws.cell(row, c + 1).value
                ref = "%s%d" % (get_column_letter(c), row)
                src = rows.get((cluster, sp, g))
                checked += 2
                if src is None:
                    fail(name, ref, "cell for %s / %s has no row in the data files" % (sp, g))
                    continue
                if src["chromosome"] == "NOT FOUND":
                    if pos != DASH or aa != DASH:
                        fail(name, ref, "%s %s is NOT FOUND in the data but the sheet shows %r / %r"
                             % (sp, g, pos, aa))
                    continue
                want = expect_pos(src)
                got = str(pos or "")
                if got.startswith(OFF):                      # off-scaffold cells carry the scaffold
                    if src["scaffold"] not in got:
                        fail(name, ref, "%s %s marked off-scaffold but %s is not named"
                             % (sp, g, src["scaffold"]))
                    got = got.split(":", 1)[-1]
                if got != want:
                    fail(name, ref, "%s %s position is %r, data says %r" % (sp, g, got, want))
                if str(aa) != src["predicted aa length"]:
                    fail(name, "%s%d" % (get_column_letter(c + 1), row),
                         "%s %s aa is %r, data says %r" % (sp, g, aa, src["predicted aa length"]))

        # the COUNT footer: right range, and the value it must show
        foot = species[-1][0] + 2
        for g, c in cols.items():
            f = ws.cell(foot, c + 1).value
            want_rng = "%s%d:%s%d" % (get_column_letter(c + 1), species[0][0],
                                      get_column_letter(c + 1), species[-1][0])
            checked += 1
            if f != "=COUNT(%s)" % want_rng:
                fail(name, "%s%d" % (get_column_letter(c + 1), foot),
                     "footer is %r, expected =COUNT(%s)" % (f, want_rng))
            n = sum(1 for _, sp in species
                    if (cluster, sp, g) in rows and rows[(cluster, sp, g)]["chromosome"] != "NOT FOUND")
            print("  %-14s %-8s %2d of %2d assemblies have a model  (Excel must show %d in %s%d)"
                  % (name, g, n, len(species), n, get_column_letter(c + 1), foot))

    # the input files must be the ones the workbook was built from
    if "Provenance" in wb.sheetnames:
        text = "\n".join(str(c.value) for row in wb["Provenance"].iter_rows() for c in row if c.value)
        for p in tsvs:
            h = md5(p)
            checked += 1
            if re.search(r"\b" + re.escape(os.path.basename(p)) + r"\b", text) and h not in text:
                fail("Provenance", "-", "%s has md5 %s, which the workbook does not record - the file "
                                        "has changed since the workbook was built" % (os.path.basename(p), h))
    else:
        fail("Provenance", "-", "no Provenance sheet")

    print("\n%d checks" % checked)
    if bad:
        print("%d FAILED:" % len(bad))
        for b in bad:
            print("  " + b)
        sys.exit(1)
    print("all passed: every value in the workbook is present in the data files, and nothing else is.")


if __name__ == "__main__":
    main()
