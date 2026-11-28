"""Is the locus missing sequence, or missing assembly?

A FRAGMENT or ABSENT call says only part of the protein, or none of it, is recoverable. That has two
very different causes: the gene is largely gone, or the assembly has a hole there. The difference is
decided by counting N in the region, which is what a reviewer who suspects the assembly will ask for.

Extracts each best-hit interval plus flanks from each BLAST database and counts N.

Locations come from PROTEINS.tsv, so this reports the gap around the model the search recovered.
Where a gene is ABSENT there is no model for it and the location is the best remaining cross-hit --
so for an absent gene this measures the assembly around that cross-hit, NOT around the position the
gene would have occupied. That distinction matters when reading the output, and is restated at the
end of every run.

CONFIGURATION
-------------
No paths are stored in this file. Supply them as arguments, or set the environment variables
GAPCHECK_DB_DIR and GAPCHECK_RESULTS_DIR.

Earlier revisions hardcoded absolute paths under one user's home directory. The packaging step then
rewrote those to a "<PATH>" placeholder, which removed the identifying information but left the
published file unable to execute. Taking the paths as arguments meets both requirements at once:
nothing identifying is stored here, and a third party can run it unchanged.

Usage:
    python3 locus_gap_check.py --db-dir DIR --results-dir DIR [GENE ...]
    GAPCHECK_DB_DIR=... GAPCHECK_RESULTS_DIR=... python3 locus_gap_check.py

Requires `blastdbcmd` (NCBI BLAST+) on PATH, and one BLAST database inside --db-dir per species,
named exactly as that species appears in the 'species' column of PROTEINS.tsv.
"""
import argparse
import os
import re
import subprocess
import sys

ORDER = ["Rhinolophus_ferrumequinum", "Rhinolophus_sinicus", "Rhinolophus_affinis",
         "Rhinolophus_hipposideros", "Aselliscus_stoliczkanus", "Hipposideros_armiger",
         "Hipposideros_larvatus", "Megaderma_spasma", "Macroderma_gigas",
         "Rousettus_aegyptiacus", "Pteropus_alecto", "Myotis_myotis", "Nyctalus_leisleri",
         "Pipistrellus_kuhlii", "Molossus_molossus", "Phyllostomus_discolor", "Homo_sapiens"]

DEFAULT_GENES = ["NOX5", "PPEF2", "IL1F10", "IL1RN", "SPESP1", "SLC36A1", "SLC36A3",
                 "SELE", "ACE"]

ap = argparse.ArgumentParser(
    description="Count assembly gap (N) around each gene locus, per species.")
# Positional genes keep the original interface, which took them from sys.argv[1:].
ap.add_argument("genes", nargs="*", metavar="GENE",
                help="genes to check; default: " + " ".join(DEFAULT_GENES))
ap.add_argument("--db-dir", default=os.environ.get("GAPCHECK_DB_DIR"),
                help="directory holding one BLAST database per species "
                     "(or set GAPCHECK_DB_DIR)")
ap.add_argument("--results-dir", default=os.environ.get("GAPCHECK_RESULTS_DIR"),
                help="directory holding PROTEINS.tsv; LOCUS_GAPS.tsv is written here "
                     "(or set GAPCHECK_RESULTS_DIR)")
ap.add_argument("--flank", type=int, default=20000,
                help="bp added either side of the located interval (default: 20000)")
ap.add_argument("--timeout", type=int, default=900,
                help="seconds allowed per blastdbcmd call (default: 900)")
args = ap.parse_args()

# Fail loudly rather than silently reading nothing or writing somewhere unintended.
absent = [name for name, value in (("--db-dir", args.db_dir),
                                   ("--results-dir", args.results_dir)) if not value]
if absent:
    ap.error("path(s) not supplied: %s -- pass the flag, or set "
             "GAPCHECK_DB_DIR / GAPCHECK_RESULTS_DIR" % ", ".join(absent))
for name, value in (("--db-dir", args.db_dir), ("--results-dir", args.results_dir)):
    if not os.path.isdir(value):
        sys.exit("%s is not a directory: %s" % (name, value))

DB = args.db_dir
R = args.results_dir
FLANK = args.flank
GENES = args.genes or DEFAULT_GENES

proteins = os.path.join(R, "PROTEINS.tsv")
if not os.path.exists(proteins):
    sys.exit("no PROTEINS.tsv in --results-dir: %s" % proteins)

# Stated in the output so a reader knows what was run, without the paths being stored in the file.
print("locus_gap_check: flank=%d bp; genes=%s" % (FLANK, ",".join(GENES)))

rows, hdr = [], None
for ln in open(proteins, encoding="utf-8-sig"):
    ln = ln.rstrip("\n")
    if not ln.strip() or ln.startswith("#"):
        continue
    f = ln.split("\t")
    if hdr is None:
        hdr = f
        continue
    rows.append(dict(zip(hdr, f)))

# Written as a table as well as printed, so the figures read a file rather than scraping this text.
TSV = os.path.join(R, "LOCUS_GAPS.tsv")
tsv = [["gene", "species", "call", "coverage", "pieces", "scaffold", "locus span bp",
        "region bp", "N in region", "longest N run", "informative"]]

for gene in GENES:
    print("=" * 104)
    print("%s - is the sequence present at the locus, or is the assembly absent from it?"
          % gene)
    print("locus +/- %s bp" % format(FLANK, ","))
    print("=" * 104)
    print("%-26s %-11s %-5s %-7s %-14s %11s %10s %9s"
          % ("species", "call", "cov", "pieces", "scaffold", "locus span", "region bp", "N in it"))
    for sp in ORDER:
        cand = [r for r in rows if r["gene"] == gene and r["species"] == sp
                and r["query clade"] == r["genome clade"]]
        if not cand:
            continue
        r = cand[0]
        m = re.match(r"^(.+):(\d+)-(\d+)$", r["location"])
        if not m:
            print("%-26s %-11s %-5s %-7s  no model located, so nothing to extract"
                  % (sp, r["call"], r["coverage"], r["pieces"]))
            continue
        acc, lo, hi = m.group(1), int(m.group(2)), int(m.group(3))
        a, b = max(1, lo - FLANK), hi + FLANK
        seq = ""
        try:
            o = subprocess.run(["blastdbcmd", "-db", os.path.join(DB, sp), "-entry", acc,
                                "-range", "%d-%d" % (a, b), "-outfmt", "%s"],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                               text=True, timeout=args.timeout)
            seq = "".join(o.stdout.split())
        except Exception as e:
            print("   (%s: %s)" % (sp, e))
        n = seq.upper().count("N")
        print("%-26s %-11s %-5s %-7s %-14s %11s %10s %9s"
              % (sp, r["call"], r["coverage"], r["pieces"], acc[:14],
                 format(hi - lo, ","), format(len(seq), ","),
                 format(n, ",") if seq else "?"))
        longest = 0
        if seq and n:
            runs = re.findall(r"N+", seq.upper())
            longest = max(len(x) for x in runs)
            print("%-26s   longest N run %s bp, %d run(s) of >=100 bp  <- UNINFORMATIVE"
                  % ("", format(longest, ","), sum(1 for x in runs if len(x) >= 100)))
        # "informative" is decided here and nowhere else: a locus carrying any N cannot answer
        # whether a gene is present, so the figures must not colour it as if it had.
        tsv.append([gene, sp, r["call"], r["coverage"], r["pieces"], acc,
                    hi - lo, len(seq), n, longest,
                    "yes" if (seq and n == 0) else "no"])
    print()

with open(TSV, "w", encoding="utf-8", newline="\n") as fh:
    for row in tsv:
        fh.write("\t".join(str(x) for x in row) + "\n")
print("Wrote %s" % TSV)

print("An ABSENT or FRAGMENT call means something only where N is 0: the assembler laid down")
print("continuous sequence through the region and the gene is not in it. Where N is not 0 the")
print("genome cannot answer the question, and that species should be excluded rather than explained.")
print("For an ABSENT gene the interval measured is the best remaining cross-hit, not the gene's own")
print("syntenic position, so a clean result here does not by itself clear that position.")
