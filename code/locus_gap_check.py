"""Is the NOX5 locus missing sequence, or missing assembly?

A FRAGMENT call says only part of the protein is recoverable. That has two very different causes: the
gene is largely gone, or the assembly has a hole there. The difference is decided by counting N in the
region, which is what a reviewer who suspects the assembly will ask for.

Extracts the NOX5 best-hit interval plus flanks from each BLAST database and counts N.
"""
import os
import re
import subprocess
import sys

DB = "<PATH>/bat_promoter_blast_databases"
R = "<PATH>/OneDrive/Desktop/NOX5_PPEF2_Genome_Interrogation/results"
FLANK = 20000

rows, hdr = [], None
for ln in open(os.path.join(R, "PROTEINS.tsv"), encoding="utf-8-sig"):
    ln = ln.rstrip("\n")
    if not ln.strip() or ln.startswith("#"):
        continue
    f = ln.split("\t")
    if hdr is None:
        hdr = f
        continue
    rows.append(dict(zip(hdr, f)))

ORDER = ["Rhinolophus_ferrumequinum", "Rhinolophus_sinicus", "Rhinolophus_affinis",
         "Rhinolophus_hipposideros", "Aselliscus_stoliczkanus", "Hipposideros_armiger",
         "Hipposideros_larvatus", "Megaderma_spasma", "Macroderma_gigas",
         "Rousettus_aegyptiacus", "Pteropus_alecto", "Myotis_myotis", "Nyctalus_leisleri",
         "Pipistrellus_kuhlii", "Molossus_molossus", "Phyllostomus_discolor", "Homo_sapiens"]
GENES = sys.argv[1:] or ["NOX5", "PPEF2", "IL1F10", "IL1RN", "SPESP1", "SLC36A1", "SLC36A3",
                         "SELE", "ACE"]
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
                               text=True, timeout=900)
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
