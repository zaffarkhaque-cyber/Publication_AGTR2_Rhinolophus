#!/usr/bin/env python3
"""Write out the PLS3-SLC6A14 intergenic sequences that the Figure 3 scan searched.

Why this exists
---------------
INTERGENIC.py reads each interval straight out of the assembly and searches it in
memory; the sequences themselves were never written to disk. Anyone wanting to
repeat the search with their own tools - or simply to BLAST the intervals by hand -
needs the subject sequences, not only the coordinates. This script regenerates them.

It takes no coordinates of its own. Every scaffold and every start/end is read from
results/INTERGENIC.tsv, so the sequence written here is the sequence that was
searched, by construction. The extraction call is the same one TABLE1.py uses
(blastdbcmd -entry <scaffold> -range <start>-<end> -outfmt %s, plus strand,
whitespace stripped, upper-cased), which is also how the deposited N counts were
measured.

Self-check
----------
For every species the script recomputes length, total N and longest N run from the
sequence it just extracted and compares them with the three values recorded in
INTERGENIC.tsv. Any disagreement is a FAIL and the script exits non-zero. A clean
run means the FASTA matches the deposit on all three independent measures.

Requires: Python >= 3.8 (standard library only) and NCBI BLAST+ (blastdbcmd).

Usage
-----
  python3 EXTRACT_INTERVALS.py --db-dir ~/bat_promoter_blast_databases
"""

import argparse
import hashlib
import os
import re
import subprocess
import sys

# INTERGENIC.tsv column positions (checked against the deposited header)
C_SPECIES, C_ASSEMBLY, C_SCAFFOLD = 0, 1, 2
C_START, C_END, C_BP = 3, 4, 5
C_N_TOTAL, C_N_RUN = 6, 7
HEADER_EXPECT = ["species", "assembly accession", "scaffold", "interval start",
                 "interval end", "interval bp", "N in interval", "longest N run"]

WRAP = 60


def run(cmd):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       universal_newlines=True)
    if p.returncode != 0:
        sys.exit("FAILED: %s\n%s" % (" ".join(cmd), p.stderr.strip()))
    return p.stdout


def fetch(db, acc, lo, hi):
    """The interval as the scan saw it: plus strand, no whitespace, upper case."""
    s = run(["blastdbcmd", "-db", db, "-entry", acc,
             "-range", "%d-%d" % (lo, hi), "-outfmt", "%s"])
    return "".join(s.split()).upper()


def n_stats(s):
    runs = [len(m.group(0)) for m in re.finditer(r"N+", s)]
    return len(s), sum(runs), (max(runs) if runs else 0)


def wrapped(s, width=WRAP):
    return "\n".join(s[i:i + width] for i in range(0, len(s), width))


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsv", default=os.path.join(here, "results", "INTERGENIC.tsv"))
    ap.add_argument("--db-dir", required=True,
                    help="directory of the per-species BLAST databases "
                         "(one db per species, named <Genus_species>)")
    ap.add_argument("--out", default=os.path.join(here, "results", "intervals"),
                    help="output directory for the FASTA files")
    a = ap.parse_args()

    db_dir = os.path.expanduser(a.db_dir)
    out_dir = os.path.expanduser(a.out)
    os.makedirs(out_dir, exist_ok=True)

    with open(a.tsv) as fh:
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    hdr, rows = rows[0], rows[1:]

    got = [hdr[i] for i in (C_SPECIES, C_ASSEMBLY, C_SCAFFOLD, C_START,
                            C_END, C_BP, C_N_TOTAL, C_N_RUN)]
    if got != HEADER_EXPECT:
        sys.exit("INTERGENIC.tsv columns are not what this script expects.\n"
                 "  expected: %s\n  found:    %s" % (HEADER_EXPECT, got))

    combined = os.path.join(out_dir, "PLS3_SLC6A14_intervals.fna")
    fails, total_bp = [], 0

    print("%-26s %12s %10s %8s  %s" % ("species", "bp", "N", "longest", "md5"))
    print("-" * 88)

    with open(combined, "w") as allfh:
        for r in rows:
            sp = r[C_SPECIES]
            acc = r[C_ASSEMBLY]
            scaf = r[C_SCAFFOLD]
            lo, hi = int(r[C_START]), int(r[C_END])

            db = os.path.join(db_dir, sp)
            if not os.path.exists(db + ".nsq") and not os.path.exists(db + ".nal"):
                sys.exit("No BLAST database for %s at %s\n"
                         "Build the databases first (run_INTERGENIC.sh does this), "
                         "or point --db-dir elsewhere." % (sp, db))

            seq = fetch(db, scaf, lo, hi)
            ln, ntot, nrun = n_stats(seq)
            md5 = hashlib.md5(seq.encode()).hexdigest()
            total_bp += ln

            # compare against the three values recorded in the deposit
            want = (int(r[C_BP]), int(r[C_N_TOTAL]), int(r[C_N_RUN]))
            if (ln, ntot, nrun) != want:
                fails.append("%s: extracted (bp=%d, N=%d, longest=%d) but "
                             "INTERGENIC.tsv records (bp=%d, N=%d, longest=%d)"
                             % (sp, ln, ntot, nrun, want[0], want[1], want[2]))

            title = ("%s %s %s:%d-%d PLS3-SLC6A14 intergenic interval, "
                     "plus strand, %d bp" % (sp, acc, scaf, lo, hi, ln))
            block = ">%s\n%s\n" % (title, wrapped(seq))

            with open(os.path.join(out_dir, sp + ".fna"), "w") as one:
                one.write(block)
            allfh.write(block)

            print("%-26s %12d %10d %8d  %s" % (sp, ln, ntot, nrun, md5))

    print("-" * 88)
    print("%d intervals, %d bp total" % (len(rows), total_bp))
    print("per species : %s/<species>.fna" % out_dir)
    print("combined    : %s" % combined)
    with open(combined, "rb") as fh:
        print("combined md5: %s" % hashlib.md5(fh.read()).hexdigest())

    print()
    if fails:
        print("SELF-CHECK FAILED (%d of %d):" % (len(fails), len(rows)))
        for f in fails:
            print("  " + f)
        sys.exit(1)
    print("SELF-CHECK PASSED (%d of %d): every interval's length, total N and "
          "longest N run match INTERGENIC.tsv." % (len(rows), len(rows)))


if __name__ == "__main__":
    main()
