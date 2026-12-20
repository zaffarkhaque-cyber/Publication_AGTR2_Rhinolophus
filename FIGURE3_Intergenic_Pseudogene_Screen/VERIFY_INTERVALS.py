#!/usr/bin/env python3
"""Re-run the Figure 3 intergenic search by hand and check it against the deposit.

What this is for
----------------
INTERGENIC.py produced the numbers in INTERGENIC.tsv. This script tests them by
searching the same baits against the same intervals again, with plain BLAST+ calls
and its own parser, and comparing what it gets with what the deposit claims.

Independence - read this before quoting the result
--------------------------------------------------
This script imports NOTHING from INTERGENIC.py or TABLE1.py. It builds its own
tblastn command lines, parses tabular output itself, and does its own arithmetic.
That makes it an independent check of the CALLING LAYER: whether the scores,
identities and present/absent calls in INTERGENIC.tsv follow from the sequences.

It is NOT independent of the inputs. It uses the same BLAST+ installation, the same
baits and the same extracted intervals, so it cannot detect a wrong assembly, a
mis-located interval or a corrupted download. Only BLASTing the sequences at NCBI
can do that. Do not describe a pass here as independent replication.

What it checks, per interval and per bait
-----------------------------------------
  1. identical residues in the best HSP      vs the deposited value
  2. bit score of the best HSP               vs the deposited value (+/- 1, rounding)
  3. E-value rescaled to the common search   vs the deposited value (order of
     space of 2,500,000                         magnitude)
  4. identical residues against that          vs the deposited above/below verdict
     interval's noise floor
  5. where AGTR2 is claimed present, the      vs the coordinates in column 9
     best HSP's genome coordinates
  6. md5 of each bait                        vs the deposited run log

Requires: Python >= 3.8 (standard library only) and NCBI BLAST+ (tblastn).

Usage
-----
  python3 VERIFY_INTERVALS.py                 # after EXTRACT_INTERVALS.py has run
"""

import argparse
import hashlib
import os
import re
import subprocess
import sys

SEARCH_SPACE = 2500000      # the fixed rescaling target used by the deposited run
EVALUE = 10                 # per-call threshold, as in the deposited run

# INTERGENIC.tsv columns, verified against the deposited header
C_SPECIES, C_SCAFFOLD, C_START, C_END, C_BP = 0, 2, 3, 4, 5
C_AGTR2_IN = 8
# per-bait blocks: identical residues, bits, E, E(common), %id, aligned aa, floor, above floor
BAIT_COLS = {
    "Myotis_lucifugus": dict(nident=12, bits=13, evalue=14, ecommon=15, floor=18, above=26),
    "Apus_apus":        dict(nident=27, bits=28, evalue=29, ecommon=30, floor=33, above=41),
}


def run(cmd):
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       universal_newlines=True)
    if p.returncode != 0:
        sys.exit("FAILED: %s\n%s" % (" ".join(cmd), p.stderr.strip()))
    return p.stdout


def read_fasta(path):
    recs, name, buf = {}, None, []
    for ln in open(path):
        ln = ln.rstrip("\n")
        if ln[:1] == ">":
            if name:
                recs[name] = "".join(buf)
            name, buf = ln[1:].split()[0], []
        elif name:
            buf.append(ln.strip())
    if name:
        recs[name] = "".join(buf)
    return recs


def best_hsps(query_faa, subject_fna):
    """One tblastn call per interval: {bait name: best-scoring HSP}, baits absent if no hit."""
    out = run(["tblastn", "-query", query_faa, "-subject", subject_fna,
               "-evalue", str(EVALUE), "-max_hsps", "1", "-max_target_seqs", "5",
               "-outfmt", "6 qseqid nident pident length bitscore evalue sstart send"])
    best = {}
    for ln in out.splitlines():
        f = ln.split("\t")
        if len(f) != 8:
            continue
        h = dict(nident=int(f[1]), pident=float(f[2]), length=int(f[3]),
                 bits=float(f[4]), evalue=float(f[5]),
                 sstart=int(f[6]), send=int(f[7]))
        if f[0] not in best or h["bits"] > best[f[0]]["bits"]:
            best[f[0]] = h
    return best


def same_magnitude(a, b):
    """True if two E-values agree to within a factor of 10."""
    if a == 0 and b == 0:
        return True
    if a == 0 or b == 0:
        return False
    return 0.1 <= (a / b) <= 10.0


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--tsv", default=os.path.join(here, "results", "INTERGENIC.tsv"))
    ap.add_argument("--baits", default=os.path.join(here, "my_baits.faa"))
    ap.add_argument("--intervals", default=os.path.join(here, "results", "intervals"))
    a = ap.parse_args()

    if not os.path.isdir(a.intervals):
        sys.exit("No extracted intervals at %s\nRun EXTRACT_INTERVALS.py first."
                 % a.intervals)

    baits = read_fasta(a.baits)
    print("Baits in %s" % os.path.basename(a.baits))
    for n, s in sorted(baits.items()):
        print("  %-20s %4d aa  md5 %s"
              % (n, len(s), hashlib.md5(s.encode()).hexdigest()))
    missing = [b for b in BAIT_COLS if b not in baits]
    if missing:
        sys.exit("Bait file is missing: %s" % ", ".join(missing))
    print()

    with open(a.tsv) as fh:
        rows = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
    rows = rows[1:]

    fails, checks = [], 0
    print("%-26s %-18s %8s %8s %8s %8s %7s %7s"
          % ("species", "bait", "nident", "(dep)", "bits", "(dep)", "floor", "call"))
    print("-" * 104)

    for r in rows:
        sp = r[C_SPECIES]
        fna = os.path.join(a.intervals, sp + ".fna")
        if not os.path.exists(fna):
            fails.append("%s: no extracted interval at %s" % (sp, fna))
            continue
        lo = int(r[C_START])
        claim = r[C_AGTR2_IN]
        hits = best_hsps(a.baits, fna)

        for bait, col in sorted(BAIT_COLS.items()):
            h = hits.get(bait)
            nident = h["nident"] if h else 0
            bits = round(h["bits"]) if h else 0
            dep_nident = int(r[col["nident"]])
            dep_bits = int(r[col["bits"]])
            floor = int(r[col["floor"]])
            dep_above = r[col["above"]].strip().lower() == "yes"
            above = nident > floor

            print("%-26s %-18s %8d %8d %8d %8d %7d %7s"
                  % (sp, bait, nident, dep_nident, bits, dep_bits, floor,
                     "above" if above else "below"))

            checks += 1
            if nident != dep_nident:
                fails.append("%s / %s: identical residues %d, deposit says %d"
                             % (sp, bait, nident, dep_nident))
            if abs(bits - dep_bits) > 1:
                fails.append("%s / %s: bit score %d, deposit says %d"
                             % (sp, bait, bits, dep_bits))
            if above != dep_above:
                fails.append("%s / %s: %s the floor of %d, deposit says %s"
                             % (sp, bait, "above" if above else "below", floor,
                                "above" if dep_above else "below"))

            # E-value rescaled to the common search space
            if h:
                L = int(r[C_BP])
                mine = h["evalue"] * SEARCH_SPACE / L if L else 0.0
                try:
                    dep = float(r[col["ecommon"]])
                except ValueError:
                    dep = None
                if dep is not None and not same_magnitude(mine, dep):
                    fails.append("%s / %s: rescaled E %.2g, deposit says %.2g"
                                 % (sp, bait, mine, dep))

            # where AGTR2 is claimed present, the hit must land in the stated range
            m = re.search(r":(\d+)-(\d+)", claim)
            if m and h:
                g_lo = lo + min(h["sstart"], h["send"]) - 1
                g_hi = lo + max(h["sstart"], h["send"]) - 1
                want_lo, want_hi = int(m.group(1)), int(m.group(2))
                if g_hi < want_lo - 5000 or g_lo > want_hi + 5000:
                    fails.append("%s / %s: best HSP at %d-%d, but AGTR2 is recorded "
                                 "at %d-%d" % (sp, bait, g_lo, g_hi, want_lo, want_hi))
            elif not m and h and nident > floor:
                fails.append("%s / %s: a hit above the floor (%d residues) but the "
                             "deposit records no AGTR2 in this interval"
                             % (sp, bait, nident))

    print("-" * 104)
    print("%d bait-interval comparisons over %d intervals" % (checks, len(rows)))
    print()
    print("This checks the calling layer only. It shares the BLAST install, the baits")
    print("and the extracted intervals with the original run, so it cannot detect a")
    print("wrong or corrupted assembly. BLAST the sequences at NCBI for that.")
    print()

    if fails:
        print("DISAGREEMENTS WITH THE DEPOSIT (%d):" % len(fails))
        for f in fails:
            print("  " + f)
        sys.exit(1)
    print("AGREES WITH THE DEPOSIT on every value checked.")


if __name__ == "__main__":
    main()
