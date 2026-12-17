#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cut out the AGTR2 promoter matches reported in Rhinolophus, for independent BLAST.

WHY THIS EXISTS

  SCREEN.tsv reports a detected AGTR2 promoter match in two of the four Rhinolophus
  species: R. hipposideros and R. sinicus. Both are short - 104 query bases over a
  110-column alignment, against queries of 1000 bp - and both score 60.8 bits against
  noise floors of 40.1 and 35.6. Every other Rhinolophus x AGTR2 cell in the screen is
  empty, and the FBP2 and ACE2 control promoters recover 97.5-100% of query in these
  same two assemblies.

  This script does two things and nothing else:

    1. Writes the matched genomic sequence to FASTA, on the strand it aligned on, so it
       can be searched against nr/nt by hand.
    2. Reads the chromosome name of the matched scaffold out of the assembly's own
       sequence report, so the question "is this even on the X?" is answered from NCBI's
       metadata rather than by assumption.

  It derives nothing, calls nothing, and changes no result file. The coordinates below
  are copied from results/SCREEN_hsps.tsv; this script asserts that they still match
  that file and stops if they do not.

OUTPUT
  extracted/AGTR2_hit_Rhinolophus_hipposideros.fna      110 bp, aligned strand
  extracted/AGTR2_hit_Rhinolophus_sinicus.fna           110 bp, aligned strand
  extracted/AGTR2_hit_<species>_pad500.fna              same, with 500 bp either side
  extracted/AGTR2_query_region_Rousettus_9_112.fna      the query bases that aligned
  extracted/EXTRACT_log.txt                             everything printed below
"""

import io
import json
import os
import sys
import zipfile
import argparse
import importlib.util

HERE = os.path.dirname(os.path.abspath(__file__))

# ----------------------------------------------------------------- what we are cutting
# Copied from results/SCREEN_hsps.tsv. Verified against that file at run time.
HITS = [
    {"species": "Rhinolophus_hipposideros", "assembly": "GCF_964194185.1",
     "scaffold": "NC_138062", "start": 7959900,   "end": 7960009,   "strand": "+"},
    {"species": "Rhinolophus_sinicus",      "assembly": "GCF_057876585.1",
     "scaffold": "NC_142515", "start": 126460762, "end": 126460871, "strand": "-"},
]

QUERY_LABEL = "AGTR2_promoter_Rousettus_aegyptiacus"
QUERY_START = 9     # 1-based inclusive, from SCREEN_hsps.tsv "query start"
QUERY_END   = 112   # 1-based inclusive, from SCREEN_hsps.tsv "query end"
PAD         = 500   # flank for the context copy


def load_table1(path):
    spec = importlib.util.spec_from_file_location("TABLE1", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def read_fasta_one(path):
    """Return (header, sequence) of the single record in a FASTA file."""
    head, seq = None, []
    with io.open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if head is not None:
                    break
                head = line[1:]
            else:
                seq.append(line)
    return head, "".join(seq).upper()


def write_fasta(path, header, seq, width=60):
    with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(">%s\n" % header)
        for i in range(0, len(seq), width):
            fh.write(seq[i:i + width] + "\n")


def verify_against_hsps(log):
    """Stop unless the coordinates above are still exactly what SCREEN_hsps.tsv says."""
    path = os.path.join(HERE, "results", "SCREEN_hsps.tsv")
    if not os.path.exists(path):
        sys.exit("ERROR: not found: %s" % path)
    want = {(h["species"], h["scaffold"], h["start"], h["end"], h["strand"]) for h in HITS}
    found = set()
    with io.open(path, encoding="utf-8") as fh:
        cols = fh.readline().rstrip("\n").split("\t")
        ix = {c: i for i, c in enumerate(cols)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(cols):
                continue
            if f[ix["query"]] != QUERY_LABEL or f[ix["in reported locus"]] != "yes":
                continue
            key = (f[ix["species"]], f[ix["scaffold"]],
                   int(f[ix["subject start"]]), int(f[ix["subject end"]]),
                   f[ix["strand"]])
            if key[0] in {h["species"] for h in HITS}:
                found.add(key)
                log("  SCREEN_hsps.tsv  %-26s %s:%d-%d (%s)  %s%% id, %s bits, aligned %s"
                    % (f[ix["species"]], f[ix["scaffold"]],
                       int(f[ix["subject start"]]), int(f[ix["subject end"]]), f[ix["strand"]],
                       f[ix["identity %"]], f[ix["bits"]], f[ix["aligned bases"]]))
    missing = want - found
    if missing:
        sys.exit("ERROR: coordinates in this script are not in SCREEN_hsps.tsv: %s"
                 % sorted(missing))
    log("  coordinates verified against SCREEN_hsps.tsv\n")


def chromosome_of(zip_path, scaffold, log):
    """Read the chromosome name of one scaffold out of the NCBI zip's sequence report."""
    if not os.path.exists(zip_path):
        return "zip not found: %s" % zip_path
    try:
        with zipfile.ZipFile(zip_path) as z:
            names = z.namelist()

            # Current NCBI datasets layout.
            for n in names:
                if n.endswith("sequence_report.jsonl"):
                    with z.open(n) as fh:
                        for raw in io.TextIOWrapper(fh, encoding="utf-8"):
                            raw = raw.strip()
                            if not raw:
                                continue
                            d = json.loads(raw)
                            accs = {d.get("refseqAccession"), d.get("genbankAccession")}
                            if scaffold in accs:
                                return ("chromosome %s, role %s, length %s"
                                        % (d.get("chrName", "?"),
                                           d.get("role", "?"),
                                           d.get("length", "?")))

            # Older layout: a tab-separated assembly report.
            for n in names:
                if n.endswith("_assembly_report.txt") or n.endswith("assembly_report.txt"):
                    with z.open(n) as fh:
                        for raw in io.TextIOWrapper(fh, encoding="utf-8", errors="replace"):
                            if raw.startswith("#"):
                                continue
                            f = raw.rstrip("\n").split("\t")
                            if len(f) > 6 and scaffold in (f[4], f[6]):
                                return ("chromosome %s, role %s, length %s"
                                        % (f[2], f[1], f[8] if len(f) > 8 else "?"))
            return "no sequence report in %s" % os.path.basename(zip_path)
    except Exception as e:
        return "could not read %s (%s)" % (os.path.basename(zip_path), e)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db-dir", default=os.environ.get("AGTR2_DB_DIR",
                    os.path.join(os.path.expanduser("~"), "bat_promoter_blast_databases")),
                    help="directory holding the per-species BLAST databases")
    ap.add_argument("--genomes", default=os.path.join(HERE, "..", "TABLE1", "genomes.tsv"),
                    help="genome list, for the assembly zip paths")
    ap.add_argument("--queries", default=os.path.join(HERE, "user_sequences"),
                    help="directory of the supplied promoter sequences")
    ap.add_argument("--table1", default=os.path.join(HERE, "..", "TABLE1", "TABLE1.py"),
                    help="shared module, for run()")
    ap.add_argument("--out", default=os.path.join(HERE, "extracted"),
                    help="output directory")
    a = ap.parse_args()

    for k in ("db_dir", "genomes", "queries", "table1", "out"):
        setattr(a, k, os.path.abspath(os.path.expanduser(getattr(a, k))))

    if not os.path.isdir(a.out):
        os.makedirs(a.out)

    lines = []

    def log(msg=""):
        print(msg)
        lines.append(msg)

    T = load_table1(a.table1)

    log("EXTRACT AGTR2 PROMOTER MATCHES IN RHINOLOPHUS")
    log("=" * 78)
    log("")
    log("db dir   %s" % a.db_dir)
    log("genomes  %s" % a.genomes)
    log("queries  %s" % a.queries)
    log("out      %s" % a.out)
    log("")
    log("STEP 1  verify the coordinates against the deposited HSP table")
    verify_against_hsps(log)

    # --------------------------------------------------------------- the zip paths
    genome_dir = os.path.dirname(a.genomes)
    zips = {}
    with io.open(a.genomes, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5:
                zips[f[0]] = os.path.normpath(os.path.join(genome_dir, f[4]))

    # --------------------------------------------------------------- the query region
    qpath = os.path.join(a.queries, QUERY_LABEL + ".fna")
    qhead, qseq = read_fasta_one(qpath)
    qregion = qseq[QUERY_START - 1:QUERY_END]
    log("STEP 2  the query bases that aligned")
    log("  query file     %s" % os.path.basename(qpath))
    log("  query header   %s" % qhead)
    log("  query length   %d bp" % len(qseq))
    log("  aligned range  %d-%d  (%d bp of query)" % (QUERY_START, QUERY_END, len(qregion)))
    out = os.path.join(a.out, "AGTR2_query_region_Rousettus_9_112.fna")
    write_fasta(out, "%s_%d_%d" % (QUERY_LABEL, QUERY_START, QUERY_END), qregion)
    log("  wrote          %s" % out)
    log("  sequence       %s" % qregion)
    log("")

    # --------------------------------------------------------------- the genomic hits
    log("STEP 3  cut the matched genomic sequence out of each assembly")
    log("")
    for h in HITS:
        sp = h["species"]
        db = os.path.join(a.db_dir, sp)
        span = h["end"] - h["start"] + 1
        log("  %s" % sp)
        log("    assembly   %s" % h["assembly"])
        log("    locus      %s:%d-%d (%s strand), %d bp"
            % (h["scaffold"], h["start"], h["end"], h["strand"], span))

        if not (os.path.exists(db + ".nal") or os.path.exists(db + ".nsq")
                or os.path.exists(db + ".00.nsq")):
            log("    SKIPPED    no BLAST database at %s" % db)
            log("               build it by running run_screen.sh, or pass --db-dir")
            log("")
            continue

        strand = "plus" if h["strand"] == "+" else "minus"

        # exact match
        cmd = ["blastdbcmd", "-db", db, "-entry", h["scaffold"],
               "-range", "%d-%d" % (h["start"], h["end"]), "-strand", strand]
        raw = T.run(cmd)
        seq = "".join(l.strip() for l in raw.splitlines()
                      if not l.startswith(">")).upper()
        name = "AGTR2_hit_%s.fna" % sp
        hdr = ("%s_%s_%d_%d_%s_strand AGTR2_promoter_match_%d_bp"
               % (sp, h["scaffold"], h["start"], h["end"], strand, len(seq)))
        write_fasta(os.path.join(a.out, name), hdr, seq)
        log("    extracted  %d bp" % len(seq))
        log("    wrote      %s" % os.path.join(a.out, name))
        log("    sequence   %s" % seq)

        # padded copy for context
        lo = max(1, h["start"] - PAD)
        hi = h["end"] + PAD
        try:
            raw2 = T.run(["blastdbcmd", "-db", db, "-entry", h["scaffold"],
                          "-range", "%d-%d" % (lo, hi), "-strand", strand])
            seq2 = "".join(l.strip() for l in raw2.splitlines()
                           if not l.startswith(">")).upper()
            name2 = "AGTR2_hit_%s_pad%d.fna" % (sp, PAD)
            write_fasta(os.path.join(a.out, name2),
                        "%s_%s_%d_%d_%s_strand_pad%d"
                        % (sp, h["scaffold"], lo, hi, strand, PAD), seq2)
            log("    padded     %d bp (%s:%d-%d)" % (len(seq2), h["scaffold"], lo, hi))
            log("    wrote      %s" % os.path.join(a.out, name2))
        except Exception as e:
            log("    padded     failed (%s)" % str(e).split("\n")[0])

        # what chromosome is this?
        where = chromosome_of(zips.get(sp, ""), h["scaffold"], log)
        log("    scaffold   %s -> %s" % (h["scaffold"], where))
        log("")

    # --------------------------------------------------------- the control scaffolds
    log("STEP 4  for comparison, where the control promoters landed in the same genomes")
    controls = {
        "Rhinolophus_hipposideros": [("ACE2", "NC_138046"), ("FBP2", "NC_138057")],
        "Rhinolophus_sinicus":      [("ACE2", "NC_142518"), ("FBP2", "NC_142516")],
    }
    for sp, items in controls.items():
        log("  %s" % sp)
        for gene, acc in items:
            log("    %-5s %s -> %s" % (gene, acc, chromosome_of(zips.get(sp, ""), acc, log)))
        log("")

    logpath = os.path.join(a.out, "EXTRACT_log.txt")
    with io.open(logpath, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print("wrote %s" % logpath)


if __name__ == "__main__":
    main()
