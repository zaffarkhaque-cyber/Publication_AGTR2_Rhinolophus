#!/usr/bin/env python3
"""Does the gene outscore its own paralogues, in each genome separately?

A remnant call says "a piece of this gene is still here". The thing that can go wrong is that
the piece is not the gene at all but a relative of it - NOX1 instead of NOX5, PPEF1 instead of
PPEF2. The reciprocal best-hit test is what guards against that, and it is a yes/no answer. This
asks the quantitative version: by how much does the gene win?

The comparison is made WITHIN one gene and one genome. Pooling scores across genes is
meaningless, because a long protein scores higher than a short one for reasons that have nothing
to do with whether it is present: an earlier version of this script did exactly that and reported
that two thirds of all real genes sat "inside the paralogue range", which is an artefact of
comparing IL37 with PSD4.

For each gene and genome it reports the best orthologous model's score and the best
non-orthologous one's. Where a paralogue scores HIGHER, the reciprocal test has still placed the
gene - but the score behind that call is weaker than the score behind a relative sitting at the
same locus, and a remnant asserted on it should be reported as equivocal rather than as fact.

Usage: python3 paralogue_floor.py --synteny-dir DIR [--out TSV]
"""
import argparse
import os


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


ap = argparse.ArgumentParser()
ap.add_argument("--synteny-dir", required=True)
ap.add_argument("--out", default=None)
a = ap.parse_args()

best = {}
for g in sorted(os.listdir(a.synteny_dir)):
    mf = os.path.join(a.synteny_dir, g, "%s_gene_models.tsv" % g)
    if not os.path.exists(mf):
        continue
    for m in read_tsv(mf):
        if m.get("query") != g:
            continue
        try:
            bits = float(m["summed bits"])
        except (KeyError, ValueError):
            continue
        k = (g, m["species"])
        side = "ortho" if m.get("orthologous to query") == "yes" else "para"
        cur = best.setdefault(k, {})
        if side not in cur or bits > cur[side][0]:
            cur[side] = (bits, m.get("query coverage"), m.get("identity %"),
                         m.get("best match in reference proteome"), m.get("model rank"))

rows = []
for (g, sp), d in best.items():
    o = d.get("ortho")
    p = d.get("para")
    if not o:
        continue
    ob, ocov, oid, _obest, orank = o
    pb = p[0] if p else 0.0
    pname = p[3] if p else "-"
    rows.append((ob - pb, ob, pb, g, sp, ocov, oid, pname, orank))

rows.sort()
print("Best orthologous model vs best paralogue, within each gene and genome.")
print("A negative margin means a relative of the gene scores higher than the gene does.")
print()
print("%8s %8s %8s  %-9s %-27s %7s %7s %5s %s"
      % ("margin", "gene", "para", "gene", "species", "cover", "ident", "rank", "top paralogue"))
for margin, ob, pb, g, sp, ocov, oid, pname, orank in rows:
    flag = "   <- EQUIVOCAL: paralogue scores higher" if margin < 0 else ""
    print("%8.0f %8.0f %8.0f  %-9s %-27s %7s %7s %5s %-14s%s"
          % (margin, ob, pb, g, sp, ocov, oid, orank, pname, flag))

neg = [r for r in rows if r[0] < 0]
print()
print("%d of %d gene-by-genome calls are equivocal by this measure." % (len(neg), len(rows)))
for margin, ob, pb, g, sp, ocov, oid, pname, orank in neg:
    print("   %-9s %-27s gene %.0f bits (rank %s, %s coverage) vs %s %.0f bits"
          % (g, sp, ob, orank, ocov, pname, pb))

if a.out:
    with open(a.out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("gene\tspecies\tbest orthologous bits\tbest paralogue bits\tmargin\t"
                 "orthologous model rank\tquery coverage\tidentity %\ttop paralogue\tequivocal\n")
        for margin, ob, pb, g, sp, ocov, oid, pname, orank in sorted(rows, key=lambda r: (r[3], r[4])):
            fh.write("%s\t%s\t%.0f\t%.0f\t%.0f\t%s\t%s\t%s\t%s\t%s\n"
                     % (g, sp, ob, pb, margin, orank, ocov, oid, pname,
                        "yes" if margin < 0 else "no"))
    print()
    print("wrote %s" % os.path.abspath(a.out))
