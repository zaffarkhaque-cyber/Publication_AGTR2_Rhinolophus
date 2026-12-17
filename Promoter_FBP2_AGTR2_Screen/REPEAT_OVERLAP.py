#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Does every reported promoter hit fall inside an annotated repeat?

WHY THIS EXISTS

  SCREEN.tsv reports, for each species and query, which bases of the query aligned.
  SCREEN_repeats.tsv reports, for each query, which bases of the query are interspersed
  or simple repeat. Those two files answer a question neither answers alone: is a given
  detection built out of repeat, or out of the unique body of the promoter?

  That question decides how the Rhinolophus AGTR2 result is described. Two of the four
  Rhinolophus species return a detected AGTR2 promoter hit over query bases 9-112, while
  every AGTR2-retaining bat recovers the query out to base 1000. If 9-112 is repeat and
  198-1000 is unique, then the Rhinolophus signal is a repeat match and the unique
  promoter body is absent in all four species - which is a stronger and more defensible
  statement than a bare claim of non-detection.

  This script computes that overlap for every detected cell in the screen. It reads the
  two deposited result files and nothing else. It calls no aligner, downloads nothing,
  and writes no result file that VERIFY_RESULTS.py checksums.

WHAT IT PRINTS

  1. The repeat map of every query: which bases are repeat, which are unique.
  2. For every detected cell: aligned bases, how many fall in repeat, how many fall in
     unique sequence, and the percentage of the query's unique bases recovered.
  3. A focused summary for AGTR2 across the four Rhinolophus species.
  4. Pairwise identity between the extracted Rhinolophus sequences and the query region,
     if EXTRACT_AGTR2_HITS.py has been run. Ungapped, position by position, over the
     region the alignment reported - stated as such, not as an alignment identity.

OUTPUT
  extracted/REPEAT_OVERLAP_report.txt   everything printed below

  It writes outside results/ on purpose. Everything in results/ is checksummed by
  VERIFY_RESULTS.py against RESULTS_MD5.tsv, and an unlisted file there is reported as
  UNLISTED and costs the deposit its REPRODUCED status. This report is an interpretation
  of the deposited results, not one of them.
"""

import io
import os
import sys
import argparse

HERE = os.path.dirname(os.path.abspath(__file__))


def read_tsv(path):
    """Return (header list, list of dicts)."""
    if not os.path.exists(path):
        sys.exit("ERROR: not found: %s" % path)
    rows = []
    with io.open(path, encoding="utf-8") as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(cols):
                f += [""] * (len(cols) - len(f))
            rows.append(dict(zip(cols, f)))
    return cols, rows


def parse_ranges(text):
    """'9-112' or '7-383,388-1000' -> set of 1-based positions. '-' or '' -> empty."""
    out = set()
    text = (text or "").strip()
    if not text or text == "-":
        return out
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a, b = part.split("-", 1)
            try:
                out.update(range(int(a), int(b) + 1))
            except ValueError:
                continue
        else:
            try:
                out.add(int(part))
            except ValueError:
                continue
    return out


def fmt_ranges(positions, limit=6):
    """Set of positions -> compact '1-40,205-252' string."""
    if not positions:
        return "none"
    s = sorted(positions)
    runs, lo, prev = [], s[0], s[0]
    for p in s[1:]:
        if p == prev + 1:
            prev = p
            continue
        runs.append((lo, prev))
        lo = prev = p
    runs.append((lo, prev))
    parts = ["%d-%d" % (a, b) if a != b else str(a) for a, b in runs]
    if len(parts) > limit:
        return ",".join(parts[:limit]) + " (+%d more)" % (len(parts) - limit)
    return ",".join(parts)


def read_fasta_seq(path):
    if not os.path.exists(path):
        return None
    seq = []
    with io.open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            seq.append(line.strip())
    return "".join(seq).upper()


def ungapped_identity(a, b):
    """Position-by-position identity over the overlapping length. No gaps introduced."""
    n = min(len(a), len(b))
    if n == 0:
        return 0, 0, 0.0
    same = sum(1 for i in range(n) if a[i] == b[i])
    return same, n, 100.0 * same / n


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", default=os.path.join(HERE, "results"))
    ap.add_argument("--extracted", default=os.path.join(HERE, "extracted"))
    ap.add_argument("--gene", default="AGTR2", help="gene for the focused summary")
    a = ap.parse_args()

    a.results = os.path.abspath(os.path.expanduser(a.results))
    a.extracted = os.path.abspath(os.path.expanduser(a.extracted))

    lines = []

    def log(msg=""):
        print(msg)
        lines.append(msg)

    _, screen = read_tsv(os.path.join(a.results, "SCREEN.tsv"))
    _, repeats = read_tsv(os.path.join(a.results, "SCREEN_repeats.tsv"))

    # --------------------------------------------------------- repeat map per query
    qlen = {}
    for r in screen:
        try:
            qlen[r["query"]] = max(qlen.get(r["query"], 0), int(r["query length bp"]))
        except (ValueError, KeyError):
            pass

    rep = {}
    detail = {}
    for r in repeats:
        q = r["query"]
        pos = parse_ranges("%s-%s" % (r["query start"], r["query end"]))
        rep.setdefault(q, set()).update(pos)
        detail.setdefault(q, []).append(
            "%-8s %-16s %5s-%-5s %4s bp  %5s%% divergent"
            % (r["repeat name"], r["repeat class/family"],
               r["query start"], r["query end"], r["length bp"], r["divergence %"]))

    log("REPEAT OVERLAP OF EVERY REPORTED PROMOTER HIT")
    log("=" * 78)
    log("")
    log("Sources: results/SCREEN.tsv, results/SCREEN_repeats.tsv")
    log("Nothing here is derived from an assembly or an annotation file.")
    log("")
    log("STEP 1  repeat map of each query")
    log("")
    for q in sorted(qlen):
        n = qlen[q]
        rpos = set(x for x in rep.get(q, set()) if 1 <= x <= n)
        log("  %s  (%d bp)" % (q, n))
        for d in detail.get(q, ["none annotated"]):
            log("      %s" % d)
        log("      repeat bases   %4d  (%.1f%% of query)   %s"
            % (len(rpos), 100.0 * len(rpos) / n if n else 0.0, fmt_ranges(rpos)))
        log("      unique bases   %4d  (%.1f%% of query)   %s"
            % (n - len(rpos), 100.0 * (n - len(rpos)) / n if n else 0.0,
               fmt_ranges(set(range(1, n + 1)) - rpos)))
        log("")

    # --------------------------------------------------- overlap for every detection
    log("STEP 2  every detected cell, split into repeat and unique")
    log("")
    log("  %-26s %-6s %-14s %6s %7s %7s %8s"
        % ("species", "gene", "aligned", "bases", "repeat", "unique", "% unique"))
    log("  " + "-" * 84)
    focus = []
    for r in screen:
        if r.get("detected") != "yes":
            continue
        q = r["query"]
        n = qlen.get(q, 0)
        aligned = parse_ranges(r.get("query bases aligned", ""))
        rpos = set(x for x in rep.get(q, set()) if 1 <= x <= n)
        upos = set(range(1, n + 1)) - rpos
        in_rep = len(aligned & rpos)
        in_uni = len(aligned & upos)
        pct_uni = 100.0 * in_uni / len(upos) if upos else 0.0
        log("  %-26s %-6s %-14s %6d %7d %7d %7.1f%%"
            % (r["species"], r["gene"],
               (r.get("query bases aligned", "") or "-")[:14],
               len(aligned), in_rep, in_uni, pct_uni))
        if r["gene"] == a.gene:
            focus.append((r["species"], r["group"], len(aligned), in_rep, in_uni, pct_uni))
    log("")

    # ------------------------------------------------------------ focused summary
    log("STEP 3  %s: unique promoter body recovered, by species" % a.gene)
    log("")
    log("  %-26s %-16s %8s %8s %10s" % ("species", "group", "repeat", "unique", "% unique"))
    log("  " + "-" * 72)
    for sp, grp, tot, ir, iu, pu in focus:
        log("  %-26s %-16s %8d %8d %9.1f%%" % (sp, grp, ir, iu, pu))
    groups = {}
    for r in screen:
        if r["gene"] == a.gene:
            groups.setdefault(r["group"], set()).add(r["species"])
    undetected = [r["species"] for r in screen
                  if r["gene"] == a.gene and r.get("detected") != "yes"]
    named = {f[0] for f in focus}
    never = sorted({s for s in undetected if s not in named})
    if never:
        log("")
        log("  no %s detection at all, with any query:" % a.gene)
        for s in never:
            log("      %s" % s)
    log("")

    # ------------------------------------------- identity of the extracted sequences
    log("STEP 4  ungapped identity of the extracted Rhinolophus sequences")
    log("")
    files = {
        "R. hipposideros": os.path.join(a.extracted, "AGTR2_hit_Rhinolophus_hipposideros.fna"),
        "R. sinicus":      os.path.join(a.extracted, "AGTR2_hit_Rhinolophus_sinicus.fna"),
        "Rousettus 9-112": os.path.join(a.extracted, "AGTR2_query_region_Rousettus_9_112.fna"),
    }
    seqs = {k: read_fasta_seq(v) for k, v in files.items()}
    if any(v is None for v in seqs.values()):
        log("  EXTRACT_AGTR2_HITS.py has not been run, or its output is elsewhere.")
        log("  Run it first, then re-run this script, to get this section.")
        for k, v in files.items():
            if seqs[k] is None:
                log("    missing  %s" % v)
    else:
        for k, v in seqs.items():
            log("  %-16s %4d bp" % (k, len(v)))
        log("")
        keys = list(seqs)
        for i in range(len(keys)):
            for j in range(i + 1, len(keys)):
                s, n, pct = ungapped_identity(seqs[keys[i]], seqs[keys[j]])
                log("  %-16s vs %-16s  %3d/%-3d identical over the shorter, %.1f%%"
                    % (keys[i], keys[j], s, n, pct))
        log("")
        log("  NOTE  These are ungapped, position-by-position comparisons of the")
        log("        extracted sequences as written. They are NOT alignment identities")
        log("        and must not be quoted as such. The alignment identity reported by")
        log("        blastn is in SCREEN.tsv (identity %) and is the figure to cite.")
    log("")

    # Deliberately NOT results/ - see the note at the top of this file.
    outdir = a.extracted
    if not os.path.isdir(outdir):
        os.makedirs(outdir)
    out = os.path.join(outdir, "REPEAT_OVERLAP_report.txt")
    with io.open(out, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print("wrote %s" % out)


if __name__ == "__main__":
    main()
