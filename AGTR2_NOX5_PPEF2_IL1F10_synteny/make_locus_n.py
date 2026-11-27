#!/usr/bin/env python3
"""Count assembly gap (N) across every gene model's own span, and write it as a table.

WHY THIS IS SEPARATE FROM THE FIGURE
------------------------------------
A low recovery figure has two completely different causes: the gene is degraded, or the assembly
has a hole where the rest of it should be. The screen cannot tell them apart and the heat map was
drawing both the same colour - NAAA in Hipposideros armiger showed as 36% Degraded while 34.8% of
its locus is a single contiguous run of 3,720 N, every other genome in the panel having 0.00%.

Counting N needs the BLAST databases, which are 11 GB and are not deposited. The figure must be
drawable from the deposited files alone. So this runs once, writes a small table, and the figure
reads the table - the measurement needs the databases, redrawing the figure does not.

WHAT IT DOES NOT DO
-------------------
It makes no calls. It counts N and writes the numbers down. How a gap should change a call is
decided in MAKE_STATUS_HEATMAP.py, where it can be read, argued with and switched off.

Usage:
    python3 make_locus_n.py --synteny-dir DIR --db-dir DIR [--out LOCUS_N.tsv]
"""
import argparse
import os
import re
import subprocess
import sys

ap = argparse.ArgumentParser()
ap.add_argument("--synteny-dir", required=True, help="unpacked synteny_final/")
ap.add_argument("--db-dir", required=True, help="one BLAST database per species")
ap.add_argument("--out", default="LOCUS_N.tsv")
ap.add_argument("--timeout", type=int, default=900)
a = ap.parse_args()


def read_tsv(path):
    rows, hdr = [], None
    for ln in open(path, encoding="utf-8-sig"):
        f = ln.rstrip("\n").split("\t")
        if hdr is None:
            hdr = f
            continue
        if any(x.strip() for x in f):
            rows.append(dict(zip(hdr, f)))
    return rows


genes = sorted(d for d in os.listdir(a.synteny_dir)
               if os.path.isdir(os.path.join(a.synteny_dir, d)))
out = [["gene", "species", "scaffold", "start", "end", "span bp", "N in span",
        "pct N", "longest N run", "readable"]]
n_done = n_fail = 0

for g in genes:
    mf = os.path.join(a.synteny_dir, g, "%s_gene_models.tsv" % g)
    if not os.path.exists(mf):
        continue
    for m in read_tsv(mf):
        if m.get("query") != g or m.get("model rank") != "1":
            continue
        sp, acc = m["species"], m["scaffold"]
        lo, hi = m["start"], m["end"]
        if not (str(lo).isdigit() and str(hi).isdigit()):
            continue
        try:
            o = subprocess.run(["blastdbcmd", "-db", os.path.join(a.db_dir, sp),
                                "-entry", acc, "-range", "%s-%s" % (lo, hi), "-outfmt", "%s"],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                               text=True, timeout=a.timeout)
            s = "".join(o.stdout.split()).upper()
        except Exception as e:
            s, o = "", None
            sys.stderr.write("  %s %s: %s\n" % (g, sp, e.__class__.__name__))
        if not s:
            n_fail += 1
            out.append([g, sp, acc, lo, hi, int(hi) - int(lo), "", "", "", "no"])
            continue
        n = s.count("N")
        runs = re.findall(r"N+", s)
        out.append([g, sp, acc, lo, hi, len(s), n, "%.3f" % (100.0 * n / len(s)),
                    max((len(x) for x in runs), default=0), "yes"])
        n_done += 1
        print("  %-9s %-27s %9d bp  %7d N (%5.2f%%)"
              % (g, sp, len(s), n, 100.0 * n / len(s)))

with open(a.out, "w", encoding="utf-8", newline="\n") as fh:
    for row in out:
        fh.write("\t".join(str(x) for x in row) + "\n")

print()
print("%d loci measured, %d could not be read" % (n_done, n_fail))
gapped = [r for r in out[1:] if r[9] == "yes" and float(r[7]) > 0]
print("loci with any N at all: %d" % len(gapped))
for r in sorted(gapped, key=lambda r: -float(r[7])):
    print("  %-9s %-27s %6.2f%% N, longest run %s bp" % (r[0], r[1], float(r[7]), r[8]))
print("wrote %s" % os.path.abspath(a.out))
