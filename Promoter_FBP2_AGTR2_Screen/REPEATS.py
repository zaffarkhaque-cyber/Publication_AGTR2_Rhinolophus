#!/usr/bin/env python3
"""Annotate the promoter queries with their interspersed repeats, and test whether any reported
locus is explained by one.

WHY THIS EXISTS

A promoter window can contain interspersed repeats - SINEs, LINEs, DNA transposons - which occur
in tens of thousands of copies across a genome whether or not the promoter does. An alignment that
falls entirely inside such a repeat is evidence of the repeat, not of the promoter. Without this
check, a short repeat-only alignment is indistinguishable in the output table from a genuine
promoter remnant, and would be reported as a detection.

WHERE THE ANNOTATION COMES FROM

The UCSC Genome Browser REST API, track 'repeatMasker', for the exact interval named in each
query's own UCSC header. Nothing is computed from the sequence here and no repeat library is
installed; the annotation is the browser's, fetched by accession and coordinate, and the raw
RepeatMasker line for every element is written out so the table can be audited.

The API's record for a repeat carries a JOINED extent in chromStart/chromEnd that includes
unaligned flanking sequence. That extent is NOT the repeat. The aligned interval is in the
'description' field, which is the original RepeatMasker .out line:

    score div del ins chrom begin end (left) strand repName repClass/Family rStart rEnd (rLeft) id

Fields 5 and 6 are the true 1-based inclusive aligned coordinates, and those are what this script
uses. Using the joined extent instead inflates coverage severely - on one of these windows it
reports 100% of the query as repeat when the real figure is 44%.

STRAND

A query whose UCSC header says strand=- is the reverse complement of the genomic interval, so a
repeat at genome position g sits at query position (hi - g + 1). Handled; see map_to_query.

OUTPUTS
  results/SCREEN_repeats.tsv    one row per repeat element per query, with the raw .out line
  results/SCREEN_annotated.tsv  SCREEN.tsv plus the repeat-overlap columns
  results/raw_repeats/*.json    the exact API responses, so a re-run needs no network

    python3 REPEATS.py --queries user_sequences --screen results/SCREEN.tsv --out results
"""

import argparse
import datetime
import io
import json
import os
import re
import sys
import urllib.request

API = "https://api.genome.ucsc.edu/getData/track"
TRACK = "repeatMasker"
TIMEOUT = 90

# A locus is called repeat-explained when at least this percentage of the query bases it aligned
# lie inside an annotated repeat. Reported as a number as well as a flag, so a reader is never
# asked to take the threshold on trust.
CONFINED_PCT = 90.0


def ucsc_range(header):
    m = re.search(r"range=([\w.]+):(\d+)-(\d+)", header)
    if not m:
        return None
    lo, hi = int(m.group(2)), int(m.group(3))
    a = re.search(r"(GC[AF]_\d+\.\d+)", header)
    s = re.search(r"strand=([+-])", header)
    return dict(scaffold=m.group(1), lo=lo, hi=hi, span=hi - lo + 1,
                assembly=a.group(1) if a else None,
                strand=s.group(1) if s else "+")


def read_one_fasta(path):
    names, seqs, cur = [], [], []
    for ln in io.open(path, encoding="utf-8"):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            names.append(ln[1:])
            if cur:
                seqs.append("".join(cur)); cur = []
        elif ln.strip():
            cur.append(ln.strip())
    if cur:
        seqs.append("".join(cur))
    if len(names) != 1:
        sys.exit("ERROR: %s holds %d sequences; expected exactly one" % (path, len(names)))
    return names[0], "".join(seqs).upper()


def fetch(assembly, chrom, lo, hi, cachedir, label):
    """Fetch the repeat track for a window, caching the raw response so a re-run is offline."""
    cache = os.path.join(cachedir, "%s.json" % label)
    url = "%s?genome=%s;track=%s;chrom=%s;start=%d;end=%d" % (API, assembly, TRACK, chrom,
                                                              lo - 1, hi)
    if os.path.exists(cache):
        with io.open(cache, encoding="utf-8") as fh:
            return json.load(fh), url, "cached"
    try:
        with urllib.request.urlopen(url, timeout=TIMEOUT) as r:
            data = json.load(r)
    except Exception as e:
        sys.exit("ERROR: could not reach the UCSC API for %s (%s: %s)\n"
                 "       URL: %s\n"
                 "       Nothing was written. If this machine has no network, run this script "
                 "where it does and copy results/raw_repeats/ across."
                 % (label, type(e).__name__, e, url))
    with io.open(cache, "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=1, sort_keys=True)
    return data, url, "fetched"


def map_to_query(gs, ge, lo, hi, strand):
    """Clip a genomic interval to the query window and convert to query coordinates."""
    cs, ce = max(gs, lo), min(ge, hi)
    if ce < cs:
        return None
    if strand == "+":
        return cs - lo + 1, ce - lo + 1
    return hi - ce + 1, hi - cs + 1


def runs(positions):
    out, s, p = [], None, None
    for x in sorted(positions):
        if s is None:
            s = p = x
        elif x == p + 1:
            p = x
        else:
            out.append((s, p)); s = p = x
    if s is not None:
        out.append((s, p))
    return out


def fmt_runs(rs):
    return ",".join("%d-%d" % t for t in rs) if rs else "-"


def parse_runs(text):
    out = set()
    if not text or text == "-":
        return out
    for part in text.split(","):
        if "-" in part:
            a, b = part.split("-", 1)
            try:
                out.update(range(int(a), int(b) + 1))
            except ValueError:
                pass
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--queries", required=True)
    ap.add_argument("--screen", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    cachedir = os.path.join(a.out, "raw_repeats")
    os.makedirs(cachedir, exist_ok=True)

    files = sorted(f for f in os.listdir(a.queries) if f.endswith((".fna", ".fa", ".fasta")))
    if not files:
        sys.exit("ERROR: no FASTA files in %s" % a.queries)

    print("REPEAT ANNOTATION FROM THE UCSC GENOME BROWSER (track '%s')" % TRACK)
    print("Coordinates come from each query's own UCSC header. Nothing is inferred "
          "from the sequence.\n")

    elements, covered_by_query, meta = [], {}, {}
    for fn in files:
        label = os.path.splitext(fn)[0]
        header, seq = read_one_fasta(os.path.join(a.queries, fn))
        u = ucsc_range(header)
        if not u:
            sys.exit("ERROR: %s has no range= in its header; cannot locate it" % fn)
        if u["span"] != len(seq):
            sys.exit("ERROR: %s holds %d bp but its header says %d bp" % (fn, len(seq), u["span"]))
        if not u["assembly"]:
            sys.exit("ERROR: %s has no GCA_/GCF_ accession in its header" % fn)

        data, url, how = fetch(u["assembly"], u["scaffold"], u["lo"], u["hi"], cachedir, label)
        meta[label] = dict(u=u, url=url, how=how,
                           when=data.get("downloadTime", "-"), qlen=len(seq))

        cov = set()
        print("%-40s %s:%d-%d (%s) %d bp   [%s]"
              % (label, u["scaffold"], u["lo"], u["hi"], u["strand"], len(seq), how))
        for r in data.get(TRACK, []):
            f = (r.get("description") or "").split()
            if len(f) < 11:
                continue
            gs, ge = int(f[5]), int(f[6])
            q = map_to_query(gs, ge, u["lo"], u["hi"], u["strand"])
            if not q:
                continue
            q1, q2 = q
            cov.update(range(q1, q2 + 1))
            rep, cls = f[9], f[10]
            elements.append(dict(query=label, rep=rep, cls=cls, gs=gs, ge=ge, q1=q1, q2=q2,
                                 strand=f[8], div=f[1], raw=" ".join(f)))
            print("    %-14s %-18s genome %d-%d  ->  query %d-%d  (%d bp)  divergence %s%%"
                  % (rep, cls, gs, ge, q1, q2, q2 - q1 + 1, f[1]))
        if not cov:
            print("    no repeats annotated inside this window")
        covered_by_query[label] = cov
        print("    repeat-covered: %d of %d bp (%.1f%%)   %s\n"
              % (len(cov), len(seq), 100.0 * len(cov) / len(seq), fmt_runs(runs(cov))))

    # ---- repeats table -------------------------------------------------------------------
    rpath = os.path.join(a.out, "SCREEN_repeats.tsv")
    with io.open(rpath, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(["query", "repeat name", "repeat class/family", "genome start",
                            "genome end", "query start", "query end", "length bp",
                            "repeat strand", "divergence %", "RepeatMasker line"]) + "\n")
        for e in elements:
            fh.write("\t".join([e["query"], e["rep"], e["cls"], str(e["gs"]), str(e["ge"]),
                                str(e["q1"]), str(e["q2"]), str(e["q2"] - e["q1"] + 1),
                                e["strand"], e["div"], e["raw"]]) + "\n")

    # ---- annotated screen table ----------------------------------------------------------
    with io.open(a.screen, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        rows = [dict(zip(head, ln.rstrip("\n").split("\t"))) for ln in fh if ln.strip()]

    # Both numbers are written, never one. 'aligned bases' is the whole alignment; 'aligned bases
    # outside repeat' is the part of it that falls on sequence RepeatMasker did not annotate as an
    # interspersed repeat. Reporting only the first overstates a result that rests on a repeat;
    # reporting only the second hides sequence that may well be functional, since ancient repeats in
    # promoters are sometimes exapted. Neither number is the whole truth on its own, so the table
    # carries both and the manuscript says which one each statement rests on.
    newcols = ["query repeat intervals", "query repeat %", "aligned bases in repeat",
               "% of aligned bases in repeat", "repeat explained",
               "aligned bases outside repeat", "% of query aligned outside repeat"]
    apath = os.path.join(a.out, "SCREEN_annotated.tsv")
    flagged = []
    with io.open(apath, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(head + newcols) + "\n")
        for r in rows:
            q = r["query"]
            cov = covered_by_query.get(q, set())
            qlen = meta.get(q, {}).get("qlen", 0) or 1
            aligned = parse_runs(r.get("query bases aligned", "-"))
            inside = len(aligned & cov)
            pct = (100.0 * inside / len(aligned)) if aligned else 0.0
            conf = "yes" if (aligned and pct >= CONFINED_PCT) else "no"
            if conf == "yes" and r.get("detected") == "yes":
                flagged.append((r["species"], q, r.get("aligned bases"), pct))
            outside = len(aligned) - inside
            fh.write("\t".join([r.get(c, "") for c in head] +
                               [fmt_runs(runs(cov)),
                                "%.1f" % (100.0 * len(cov) / qlen),
                                str(inside) if aligned else "0",
                                "%.1f" % pct if aligned else "-",
                                conf,
                                str(outside) if aligned else "0",
                                "%.1f" % (100.0 * outside / qlen) if aligned else "0.0"]) + "\n")

    # ---- provenance ----------------------------------------------------------------------
    ppath = os.path.join(a.out, "SCREEN_repeats_log.txt")
    with io.open(ppath, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("REPEAT ANNOTATION PROVENANCE\n")
        fh.write("=" * 78 + "\n")
        fh.write("written %s\n" % datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"))
        fh.write("source   UCSC Genome Browser REST API, track '%s'\n" % TRACK)
        fh.write("note     aligned coordinates are taken from the RepeatMasker .out line in the\n")
        fh.write("         record's 'description' field, NOT from chromStart/chromEnd, which is\n")
        fh.write("         a joined extent including unaligned flanks and overstates coverage.\n")
        fh.write("a locus is called 'repeat explained' when >= %.0f%% of the query bases it\n"
                 % CONFINED_PCT)
        fh.write("aligned lie inside an annotated repeat.\n\n")
        for label in sorted(meta):
            m = meta[label]
            fh.write("%s\n  %s\n  UCSC downloadTime %s   (%s)\n"
                     % (label, m["url"], m["when"], m["how"]))
        fh.write("\n")

    print("wrote %s  (%d repeat elements)" % (rpath, len(elements)))
    print("wrote %s  (%d rows, %d columns)" % (apath, len(rows), len(head) + len(newcols)))
    print("wrote %s" % ppath)

    print("\nLOCI REPORTED AS DETECTED THAT ARE EXPLAINED BY A REPEAT "
          "(>= %.0f%% of aligned bases inside one):" % CONFINED_PCT)
    if flagged:
        for sp, q, ab, pct in flagged:
            print("   %-26s %-40s %s bp aligned, %.0f%% inside a repeat" % (sp, q, ab, pct))
        print("\n   These are evidence of the repeat, not of the promoter. The figure marks them\n"
              "   separately and they should not be counted as promoter retention.")
    else:
        print("   none")


if __name__ == "__main__":
    main()
