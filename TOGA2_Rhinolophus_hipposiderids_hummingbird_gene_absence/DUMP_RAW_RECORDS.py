#!/usr/bin/env python3
"""
DUMP_RAW_RECORDS.py - the raw TOGA2 records behind every call in the table.

Writes, for every assembly screened and every gene, the lines TOGA2 itself
publishes, copied out verbatim and not interpreted:

    GENE        record  - TOGA2's own verdict for the gene
    TRANSCRIPT  records - one per reference transcript
    PROJECTION  records - one per projection obtained; ABSENT when none was
    BED         lines   - the position of each projection in the query

Nothing here is computed. The point of the file is that a reader can see the
evidence for a call without running anything, and can check the screen's
output against it by eye.

The distinction the manuscript rests on is visible in these records without
any interpretation:

    Rhinolophus      GENE ... L   with NO PROJECTION record and no BED line
    hipposiderid     GENE ... L   WITH a PROJECTION record and a BED line

Both are "lost" to TOGA2. Only the second still has a copy in the assembly.

    python3 DUMP_RAW_RECORDS.py
    python3 DUMP_RAW_RECORDS.py --cache ~/toga2_fresh --out results/raw_toga2_records.txt
"""
import argparse
import csv
import os
import sys

GENES = ["AGTR1", "FBP2", "FBP1", "ACE2", "PLS3", "AGTR2", "SLC6A14"]

ENSG = {
    "AGTR1":   "ENSG00000144891",
    "FBP2":    "ENSG00000130957",
    "FBP1":    "ENSG00000165140",
    "ACE2":    "ENSG00000130234",
    "PLS3":    "ENSG00000102024",
    "AGTR2":   "ENSG00000180772",
    "SLC6A14": "ENSG00000268104",
}

ENSGALG = {
    "AGTR1":   "ENSGALG00010017056",
    "FBP2":    "ENSGALG00010010323",
    "FBP1":    "ENSGALG00010010327",
    "ACE2":    "ENSGALG00010001524",
    "PLS3":    "ENSGALG00010018752",
    "AGTR2":   "ENSGALG00010018860",
    "SLC6A14": "SLC6A14",
}

REF_DIR = {
    "human_hg38":      "reference_human_hg38",
    "chicken_galGal7": "reference_chicken_HLgalGal7-GCF_016699485.2",
}


def read_records(path, genes):
    """symbol -> {'GENE': line, 'TRANSCRIPT': [...], 'PROJECTION': [...]}"""
    keys = {}
    for g in genes:
        for k in (ENSG.get(g), ENSGALG.get(g), g):
            if k:
                keys[k] = g
    out = {g: {"GENE": None, "TRANSCRIPT": [], "PROJECTION": []}
           for g in genes}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            p = line.split("\t")
            if len(p) < 3:
                continue
            level, entry = p[0], p[1]
            if level == "GENE":
                g = keys.get(entry)
                if g:
                    out[g]["GENE"] = line
            elif level in ("TRANSCRIPT", "PROJECTION") and "#" in entry:
                sym = entry.split("#", 1)[1].split("#")[0]
                if sym in out:
                    out[sym][level].append(line)
    return out


def read_bed(path, genes):
    out = {g: [] for g in genes}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) < 12 or "#" not in c[3]:
                continue
            sym = c[3].split("#", 1)[1].split("#")[0]
            if sym in out:
                out[sym].append(c)
    return out


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", default="~/toga2_screen")
    ap.add_argument("--results", default=os.path.join(here, "results"))
    ap.add_argument("--out", default=os.path.join(here, "results",
                                                  "raw_toga2_records.txt"))
    a = ap.parse_args()
    cache = os.path.expanduser(a.cache)
    if not os.path.isdir(cache):
        sys.exit("cache not found: %s" % cache)

    allf = os.path.join(a.results, "gene_calls_all_assemblies.tsv")
    if not os.path.exists(allf):
        sys.exit("missing %s (run TOGA2_SCREEN.py first)" % allf)
    with open(allf, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    index = {}
    for ref in sorted(os.listdir(cache)):
        rp = os.path.join(cache, ref)
        if not os.path.isdir(rp):
            continue
        for sp in sorted(os.listdir(rp)):
            f = sp.split("__")
            if len(f) > 2:
                index[(ref, f[0], f[2])] = os.path.join(rp, sp)

    n_asm = n_gene = n_line = 0
    missing = []
    with open(a.out, "w", encoding="utf-8") as w:
        w.write("RAW TOGA2 RECORDS\n")
        w.write("=" * 78 + "\n\n")
        w.write("Every line below is copied verbatim from the TOGA2 release.\n")
        w.write("Nothing is computed, summarised or re-worded here.\n\n")
        w.write("Source : https://genome.senckenberg.de/download/TOGA2/TOGA2/\n")
        w.write("Files  : loss_summary.tsv, query_annotation.bed\n")
        w.write("Written by DUMP_RAW_RECORDS.py\n\n")
        w.write("How to read a call:\n")
        w.write("  GENE record        TOGA2's own verdict; this is the call\n")
        w.write("                     the table reports\n")
        w.write("  TRANSCRIPT records one per reference transcript\n")
        w.write("  PROJECTION records one per projection obtained; ABSENT\n")
        w.write("                     means no copy was found anywhere\n")
        w.write("  BED lines          where each projection sits\n\n")
        w.write("A gene called L with no PROJECTION record has no copy in\n")
        w.write("the assembly. A gene called L WITH a PROJECTION record has\n")
        w.write("a copy, at the coordinates given, that TOGA2 judges\n")
        w.write("non-functional. TOGA2 writes L for both.\n\n")
        w.write("Status codes: FI fully intact, I intact, PI partially\n")
        w.write("intact, UL uncertain loss, L lost, PG paralogous\n")
        w.write("projection, PM partially missing, M missing, N no\n")
        w.write("projection.\n\n")

        for r in rows:
            d = index.get((REF_DIR.get(r["reference"], ""), r["species"],
                           r["assembly_tag"]))
            w.write("=" * 78 + "\n")
            w.write("%s   %s   %s\n" % (r["species"].replace("_", " "),
                                        r["assembly_tag"], r["accession"]))
            w.write("reference %s    best assembly for this species: %s\n"
                    % (r["reference"], r.get("is_best_assembly", "?")))
            if d is None:
                w.write("  CACHED FILES NOT FOUND\n\n")
                missing.append((r["species"], r["assembly_tag"]))
                continue
            w.write("cache %s\n\n" % os.path.basename(d))
            n_asm += 1
            rec = read_records(os.path.join(d, "loss_summary.tsv"), GENES)
            bedp = os.path.join(d, "query_annotation.bed")
            bed = read_bed(bedp, GENES) if os.path.exists(bedp) else \
                {g: [] for g in GENES}

            for g in GENES:
                n_gene += 1
                w.write("  --- %s ---   deposited call: %s\n"
                        % (g, r.get("%s_call" % g, "?")))
                gl = rec[g]["GENE"]
                w.write("    %s\n" % (gl if gl else
                                      "GENE record ABSENT for this gene"))
                n_line += 1
                for t in sorted(rec[g]["TRANSCRIPT"]):
                    w.write("    %s\n" % t)
                    n_line += 1
                if rec[g]["PROJECTION"]:
                    for q in sorted(rec[g]["PROJECTION"]):
                        w.write("    %s\n" % q)
                        n_line += 1
                else:
                    w.write("    PROJECTION  ABSENT - no projection was "
                            "obtained anywhere in this assembly\n")
                if bed[g]:
                    for c in sorted(bed[g], key=lambda x: (x[0], int(x[1]))):
                        w.write("    BED  %s:%s-%s(%s)  span=%d  blocks=%s  "
                                "%s\n" % (c[0], c[1], c[2], c[5],
                                          int(c[2]) - int(c[1]), c[9], c[3]))
                        n_line += 1
                else:
                    w.write("    BED  none\n")
                w.write("\n")

    print("wrote %s" % a.out)
    print("   %d assemblies, %d gene blocks, %d verbatim TOGA2 lines"
          % (n_asm, n_gene, n_line))
    if missing:
        print("   %d assembly(ies) had no cached files:" % len(missing))
        for m in missing:
            print("      %s %s" % m)
    return 0


if __name__ == "__main__":
    sys.exit(main())
