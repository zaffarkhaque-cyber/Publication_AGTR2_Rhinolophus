#!/usr/bin/env python3
"""
interrogate.py - search every genome with every query, protein and promoter, and say honestly what was
found, what was not, and what could not be decided.

This is the consolidation of several earlier screens, and each rule in it exists because a specific
error got past an earlier version:

  CLADE-MATCHED REFERENCES. A gene model is confirmed by reciprocal best hit against reference proteomes
  FROM ITS OWN CLADE. The human proteome names bird PPEF2 "PPEF1"; judging a bird gene by mammal
  references reported an annotated Calypte anna PPEF2 as absent. Bird models are confirmed against a
  bird proteome or not at all.

  AMBIGUOUS IS A RESULT. Where two references of the same clade disagree about what a model is, that is
  reported as undetermined. It is not evidence of loss.

  READTHROUGH NAMES COUNT. NCBI annotates fused loci with hyphenated names - SPESP1-NOX5 is SPESP1 fused
  to NOX5, not a rival gene - and such an entry scores identically to the gene itself. Treating it as a
  competitor discarded six genuine NOX5 remnants.

  PARALOGUES ARE NOT THE GENE, AND THEY OUTSCORE IT. AGTR1 over AGTR2, SLC36A1 over SLC36A3, PPEF1 over
  PPEF2, FBP1 over FBP2. Every candidate chain is examined, not only the best-scoring one.

  LOW COMPLEXITY IS FILTERED. DUST stays on: a promoter containing a poly-A tract otherwise matches
  poly-A runs throughout any genome, and those hits were reported as surviving promoter.

  ONE LOCUS ONLY. Hits are grouped by sequence, strand and position, and chained so no query base is
  counted twice. Summing every hit in a genome turned a 33 bp alignment into 1255 bits.

  PROMOTER RETENTION IS A PERCENTAGE. Absolute aligned base pairs are not comparable between clades when
  the available intergenic space differs - the Apus PPEF2 promoter is 108 bp because that is the entire
  distance to the neighbouring gene.

    python interrogate.py --genomes genomes.tsv --proteins proteins.tsv --promoters promoters.tsv \\
        --mammal-reference human.zip --mammal-reference2 rousettus.zip --out results \\
        --db-dir /path/to/blast_databases
"""
import argparse
import csv
import datetime
import os
import random
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import TABLE1 as T                                                       # noqa: E402

MIN_COVERAGE = 0.60
MIN_STOPS = 2
# The self-hit control: a query searched against the genome it was taken out of must come back as
# itself. Until now that control only asked for an INTACT call, and an INTACT call alone proved too
# weak - the Rousettus IL1F10 query self-hit its own genome at 55.9% identity across 32,024 bp,
# because the chain's first piece landed in the PARALOGUE IL1RN, 3 bp from IL1RN's own start, and
# its second piece landed in the true IL1F10 32 kb away. Collinear, well scoring, called INTACT, and
# not a gene. Every other self-hit in that genome ran 86.7-100.0% identity, so the failure stood out
# by 31 points and was invisible to the control as written.
#
# Hence two more tests. Both are bounds a correct self-hit cannot approach, not tuned thresholds:
# the point is to reject the impossible, not to grade the plausible.
SELF_MIN_PID = 0.90         # a query aligned to its own source sequence is near-identical
SELF_MAX_SPAN_X = 30        # model span, as a multiple of 3 x query residues (the minimum CDS)
#
# Why 30x is loose rather than tight: the real genes in this design, measured in their own source
# genome, run 4.7x (ACE) to 17.4x (USO1). The IL1F10 artefact was 70x. Anything between 17x and 70x
# is untested territory, so the bound sits well clear of every real gene here and still catches a
# model that cannot be one gene. It is a sanity bound on the SELF-HIT ROW ONLY and never touches a
# call in another genome, where true intron expansion is a real possibility and not an artefact.
STOP_EDGE, FLANK, FLANK_MIN_ID = 10, 15, 0.50
MIN_ALIGNED_FRAC = 0.10      # a promoter hit must align at least this fraction of its own query
MAX_EVALUE = 1e-5
GENOME_SHUFFLES = 10
FLOOR_SD = 3.0
MAX_MODELS = 10
SEED = 20261118

# INTERSPERSED REPEATS ARE NOT PROMOTER. DUST removes low complexity but not a repeat family: the human
# SPESP1-NOX5 promoter query carries a full Alu in its first ~300 bp, which is 30% of the query and is
# present at ~10^6 copies in any primate genome. Shuffling the query cannot catch this, because shuffling
# destroys the Alu and so lowers the floor the Alu hit then clears. What catches it is asking how many
# separate loci each query base is recovered from: an orthologous promoter is recovered from one.
REPEAT_MIN_LOCI = 10         # a query base found at this many separate loci carries no orthology signal
LOCUS_GAP = 10000            # hits this close on one sequence and strand are one locus, not two
# Caps, so a repeat query cannot return a million alignments. They are generous relative to what the
# metric needs - the question is only whether a query base exceeds REPEAT_MIN_LOCI loci - and a row
# records whether either cap was reached, so a saturated count is never read as an exact one.
MAX_TARGET_SEQS, MAX_HSPS = 2000, 500


def same_gene(name, target):
    """NCBI readthrough loci carry hyphenated names; SPESP1-NOX5 contains NOX5 and is not a rival."""
    return name == target or target in str(name).split("-")


def confident_stops(hsps):
    """Stops well inside an exon hit and flanked by well-matched sequence on both sides. A stop near a
    hit end, or in poorly matching flanks, is usually an alignment that has run into an intron."""
    out = []
    for h in hsps:
        q, s = h["qseq"], h["sseq"]
        for k in range(len(s)):
            if s[k] != "*" or k < STOP_EDGE or k > len(s) - STOP_EDGE - 1:
                continue
            ql, sl = q[max(0, k - FLANK):k], s[max(0, k - FLANK):k]
            qr, sr = q[k + 1:k + 1 + FLANK], s[k + 1:k + 1 + FLANK]
            il = sum(a == b for a, b in zip(ql, sl)) / max(1, len(sl))
            ir = sum(a == b for a, b in zip(qr, sr)) / max(1, len(sr))
            if min(il, ir) >= FLANK_MIN_ID:
                out.append((h, k))
    return out


def shuffle_dinuc(seq, rng):
    """The null for a promoter search: same bases, same dinucleotide usage, no order. A plain shuffle
    understates the floor, because GC content and dinucleotide bias alone buy a promoter some bit score.

    Base composition is preserved exactly. Dinucleotide counts are preserved to within one occurrence,
    since the walk may finish on a different terminal base than the input and so trade one dinucleotide
    for another - 1 in 1999 for a 2 kb sequence. test_interrogate.py pins that bound. A sequence of one
    repeated base has no order to destroy and is returned unchanged, which is correct, not a failure."""
    s = [c for c in seq.upper() if c in "ACGT"]
    if len(s) < 10:
        return "".join(s)
    edges = {}
    for a, b in zip(s, s[1:]):
        edges.setdefault(a, []).append(b)
    for k in edges:
        rng.shuffle(edges[k])
    out, cur = [s[0]], s[0]
    for _ in range(len(s) - 1):
        if not edges.get(cur):
            cur = rng.choice([k for k in edges if edges[k]] or list(edges))
        out.append(edges[cur].pop())
        cur = out[-1]
    return "".join(out)


def best_chain(hs):
    """One locus: grouped by sequence, strand and position, chained so no query base counts twice."""
    span = 10 * max(h["qe"] for h in hs)
    best = None
    for acc, strand in sorted({(h.get("acc", ""), h["strand"]) for h in hs}):
        side = sorted([h for h in hs if h.get("acc", "") == acc and h["strand"] == strand],
                      key=lambda h: min(h["ss"], h["se"]))
        i = 0
        while i < len(side):
            grp, anchor = [side[i]], min(side[i]["ss"], side[i]["se"])
            j = i + 1
            while j < len(side) and min(side[j]["ss"], side[j]["se"]) - anchor <= span:
                grp.append(side[j])
                j += 1
            # Query coverage as disjoint intervals, not a set of positions: the set version allocated
            # one Python int per covered base for every candidate chain, and a promoter matching
            # thousands of loci made that the largest thing in the process.
            chain, used = [], []
            for h in sorted(grp, key=lambda h: -h["bits"]):
                lo, hi = min(h["qs"], h["qe"]), max(h["qs"], h["qe"])
                if any(lo <= b and a <= hi for a, b in used):
                    continue
                chain.append(h)
                used.append((lo, hi))
            sc = sum(h["bits"] for h in chain)
            if best is None or sc > best[0]:
                best = (sc, chain, sorted(used), acc,
                        min(min(h["ss"], h["se"]) for h in chain),
                        max(max(h["ss"], h["se"]) for h in chain))
            i = j
    sc, chain, used, acc, lo, hi = best
    wid = sum(h["pid"] * h["alen"] for h in chain) / sum(h["alen"] for h in chain)
    alen = sum(b - a + 1 for a, b in used)      # disjoint by construction, so this is exact
    return alen, wid, sc, min(h["ev"] for h in chain), chain, acc, lo, hi, used


def merge(ivs):
    """Sorted, disjoint intervals covering the same positions as the input. Touching counts as joined,
    so (1,10) and (11,20) become (1,20)."""
    out = []
    for lo, hi in sorted(ivs):
        if out and lo <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return out


def locus_depth(hs, qlen):
    """For each query base, how many separate genomic loci it is recovered from, and how many loci there
    are in total. Hits are merged into a locus by sequence, strand and proximity, so one promoter broken
    into several alignments counts once, while a repeat family counts as the many places it occupies.

    Intervals and a difference array, not sets of positions. The set version held one Python int per
    covered base per locus, and NOX5_promoter_Rousettus returns over 7,000 loci - several million boxed
    integers alive at once, which exhausted a 6 GB WSL and killed a 23-genome run partway through."""
    loci = []
    for acc, strand in sorted({(h["acc"], h["strand"]) for h in hs}):
        side = sorted([h for h in hs if h["acc"] == acc and h["strand"] == strand],
                      key=lambda h: min(h["ss"], h["se"]))
        cur, cur_end = None, None
        for h in side:
            s, e = min(h["ss"], h["se"]), max(h["ss"], h["se"])
            qi = (min(h["qs"], h["qe"]), max(h["qs"], h["qe"]))
            if cur is not None and s - cur_end <= LOCUS_GAP:
                cur_end = max(cur_end, e)
                cur.append(qi)
            else:
                cur, cur_end = [qi], e
                loci.append(cur)
    diff = [0] * (qlen + 3)
    for ivs in loci:
        for lo, hi in merge(ivs):
            if hi < 1 or lo > qlen:
                continue
            diff[max(lo, 1)] += 1
            diff[min(hi, qlen) + 1] -= 1
    depth, run = [0] * (qlen + 2), 0
    for i in range(qlen + 2):
        run += diff[i]
        depth[i] = run
    return depth, len(loci)


def blastn_genome(qpath, db, threads):
    out = subprocess.run(["blastn", "-query", qpath, "-db", db, "-task", "blastn", "-evalue", "1e-3",
                          "-dust", "yes", "-soft_masking", "true", "-num_threads", str(threads),
                          "-max_target_seqs", str(MAX_TARGET_SEQS), "-max_hsps", str(MAX_HSPS),
                          "-outfmt", "6 sacc qstart qend sstart send pident length bitscore evalue"],
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True).stdout
    hs = []
    for ln in out.splitlines():
        f = ln.split("\t")
        if len(f) < 9:
            continue
        hs.append(dict(acc=f[0], qs=int(f[1]), qe=int(f[2]), ss=int(f[3]), se=int(f[4]),
                       pid=float(f[5]), alen=int(f[6]), bits=float(f[7]), ev=float(f[8]),
                       strand="+" if int(f[4]) >= int(f[3]) else "-"))
    if not hs:
        return (0, 0.0, 0.0, 1.0, [], "-", 0, 0, [], [])
    return best_chain(hs) + (hs,)


def blastn_seq(qpath, seq, threads):
    fd, sp = tempfile.mkstemp(suffix=".fna")
    with os.fdopen(fd, "w") as fh:
        fh.write(">s\n%s\n" % seq)
    try:
        out = subprocess.run(["blastn", "-query", qpath, "-subject", sp, "-task", "blastn",
                              "-evalue", "1e-3", "-dust", "yes", "-soft_masking", "true",
                              "-outfmt", "6 bitscore"],
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True).stdout
    finally:
        os.remove(sp)
    return max([float(l.split("\t")[0]) for l in out.splitlines() if l.strip()] or [0.0])


def read_tsv(path):
    """Comment lines are dropped before the header is read, so a file may explain itself at the top.

    The path is type-checked first. open() accepts an integer or a bool as a file descriptor, so a
    non-string here does not raise: open(False) is open(fd 0) and the process blocks on stdin for
    ever. That is exactly what happened when an argparse dest collided with --promoters, and a hang
    is far worse than an error because nothing says anything is wrong."""
    if not isinstance(path, str):
        sys.exit("ERROR: read_tsv needs a filename, got %r (%s). An argparse dest has probably "
                 "overwritten a path argument." % (path, type(path).__name__))
    lines = [l for l in open(T.fix_path(path), encoding="utf-8-sig")
             if l.strip() and not l.lstrip("﻿").startswith("#")]
    if not lines:
        sys.exit("ERROR: %s has no data rows" % os.path.basename(path))
    rows = list(csv.DictReader(lines, delimiter="\t"))
    if rows and None in rows[0]:
        sys.exit("ERROR: %s has rows with more columns than its header" % os.path.basename(path))
    return rows


def check_manifest_current(path):
    """Refuse to search from a manifest that no longer matches the design file it was built from.

    THIS ALREADY HAPPENED, TWICE, AND COST TWO FULL RUNS.

    parse_design.py is what turns the design file into the manifests. Editing the design file does
    nothing on its own: until parse_design.py is re-run, the manifests still describe the previous
    query set. A search then runs happily against the stale manifest, every control passes, and the
    results describe a design that no longer exists - IL37 still searched, PAX8, PSD4 and IL36RN
    silently absent, and nothing anywhere saying so. A stale run is the most dangerous failure mode
    in this pipeline precisely because its output looks complete.

    The check is on CONTENT, not timestamps. parse_design.py records the design file's md5 in each
    manifest's header, so the comparison is exact, order-independent, and immune to OneDrive
    touching mtimes. If the manifest has no recorded md5 it is from an older parse_design.py and is
    let through with a warning rather than blocking the run on a file format question."""
    want_md5 = want_src = None
    for ln in open(T.fix_path(path), encoding="utf-8-sig"):
        if not ln.startswith("#"):
            break
        m = re.search(r"Design file:\s*(\S+)", ln)
        if m:
            want_src = m.group(1)
        m = re.match(r"#\s+md5 ([0-9a-f]{32}),", ln)
        if m:
            want_md5 = m.group(1)
    if not (want_md5 and want_src):
        print("WARNING: %s records no design-file md5, so it cannot be checked against the design "
              "file. Re-run parse_design.py if you are not certain it is current."
              % os.path.basename(path))
        return
    # The manifest may have been written from either side of the WSL boundary, so the path it
    # records can be "<PATH>" or "<PATH>". T.fix_path converts Windows to Linux;
    # the reverse is done here. Without this the guard silently degrades to a warning whenever the
    # manifest and the run are on opposite sides - which is the case where a stale manifest is MOST
    # likely, so that is exactly the wrong moment to stop checking.
    cands = [want_src, T.fix_path(want_src)]
    m = re.match(r"^/mnt/([a-zA-Z])/(.*)$", want_src)
    if m:
        cands.append("%s:\\%s" % (m.group(1).upper(), m.group(2).replace("/", "\\")))
    src = next((c for c in cands if os.path.exists(c)), None)
    if src is None:
        print("WARNING: the design file %s named in %s is not there under any of the paths tried "
              "(%s), so the manifest cannot be checked against it."
              % (want_src, os.path.basename(path), ", ".join(cands)))
        return
    now = T.md5(src)
    if now != want_md5:
        sys.exit(
            "ERROR: %s is out of date - the design file has changed since it was built.\n"
            "  design file        %s\n"
            "  md5 now            %s\n"
            "  md5 in the manifest %s\n"
            "  manifest holds     %d quer%s\n\n"
            "The design file is the single source of truth, and the manifest is built from it by\n"
            "parse_design.py. Editing the design file alone changes nothing: this run would have\n"
            "searched the PREVIOUS query set and reported it as current.\n\n"
            "Run this first, then re-run the search:\n"
            "    python3 parse_design.py"
            % (os.path.basename(path), src, now, want_md5,
               len(read_tsv(path)), "y" if len(read_tsv(path)) == 1 else "ies"))


def main():
    ap = argparse.ArgumentParser(description="Interrogate genomes with protein and promoter queries")
    ap.add_argument("--genomes", default=os.path.join(HERE, "genomes.tsv"))
    ap.add_argument("--proteins", default=os.path.join(HERE, "proteins.tsv"))
    ap.add_argument("--promoters", default=os.path.join(HERE, "promoters.tsv"))
    ap.add_argument("--mammal-reference", required=True, help="human NCBI zip: protein.faa + GFF")
    ap.add_argument("--mammal-reference2", default=None, help="a second mammal reference, e.g. Rousettus")
    ap.add_argument("--bird-reference", default=None,
                    help="a bird NCBI zip with protein.faa + GFF. Without it, bird models cannot be "
                         "confirmed and are reported as UNCONFIRMED rather than called")
    ap.add_argument("--out", default=os.path.join(HERE, "results"))
    ap.add_argument("--db-dir", required=True)
    ap.add_argument("--proteome-db-dir", default=None)
    ap.add_argument("--species", default=None,
                    help="comma-separated species to search; the default is all of them")
    ap.add_argument("--clade", default=None,
                    help="search only genomes of this clade, as named in genomes.tsv (mammal, "
                         "bird). The reference proteomes are unaffected: they name the models and "
                         "are loaded whether or not a genome of their clade is searched.")
    ap.add_argument("--exclude", default=None,
                    help="comma-separated species to leave out, applied after --clade")
    # dest is NOT "promoters": that is already the path to promoters.tsv, and reusing it replaced
    # the filename with False. open(False) is open(file descriptor 0), so the run sat reading stdin
    # forever instead of failing - a hang rather than an error, which is the worst way to be wrong.
    ap.add_argument("--no-promoters", dest="do_promoters", action="store_false",
                    help="search proteins only. The promoter arm runs 11 searches per query per "
                         "genome for the shuffled noise floor and dominates the run time; when "
                         "only the protein manifest has changed there is nothing for it to add, "
                         "and PROMOTERS.tsv from the previous run is left untouched.")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--max-intron", type=int, default=1000000)
    ap.add_argument("--min-coverage", type=float, default=MIN_COVERAGE)
    a = ap.parse_args()

    out = T.fix_path(a.out)
    os.makedirs(os.path.join(out, "raw"), exist_ok=True)
    dbdir = T.fix_path(a.db_dir)
    pdbdir = T.fix_path(a.proteome_db_dir) if a.proteome_db_dir else dbdir
    rng = random.Random(SEED)
    start = datetime.datetime.now()

    # ---------------------------------------------------------------- references, by clade
    refs = {"mammal": [], "bird": []}
    specs = [("mammal", "HS", a.mammal_reference), ("mammal", "M2", a.mammal_reference2),
             ("bird", "AV", a.bird_reference)]
    for clade, tag, zp in specs:
        if not zp:
            continue
        sub = os.path.join(out, "ref_%s" % tag)
        os.makedirs(sub, exist_ok=True)
        print("Reading %s reference (%s) ..." % (clade, tag))
        prot, sym = T.load_reference(T.fix_path(zp), sub)
        # each reference gets its own proteome database directory, since build_proteome_db names every
        # database the same thing; the directory has to exist first, it does not create one
        pd = os.path.join(pdbdir, "proteome_%s" % tag)
        os.makedirs(pd, exist_ok=True)
        db = T.build_proteome_db(prot, pd)
        refs[clade].append((tag, db, sym))
    if not refs["mammal"]:
        sys.exit("ERROR: at least one mammal reference is required")
    print("references: mammal %s; bird %s"
          % (", ".join(t for t, _, _ in refs["mammal"]) or "none",
             ", ".join(t for t, _, _ in refs["bird"]) or "NONE - bird models will be UNCONFIRMED"))

    # Before anything is searched: are the manifests still the ones the design file implies? This
    # runs first because a stale-manifest run wastes the whole search and, worse, looks like a good
    # one when it finishes.
    for m in (a.genomes, a.proteins, a.promoters):
        if os.path.exists(T.fix_path(m)):
            check_manifest_current(m)

    genomes = read_tsv(a.genomes)
    want = [s.strip() for s in a.species.split(",")] if a.species else None
    drop = {s.strip() for s in a.exclude.split(",")} if a.exclude else set()
    todo = [g for g in genomes if want is None or g["species"] in want]
    if a.clade:
        todo = [g for g in todo if g["clade"] == a.clade]
    todo = [g for g in todo if g["species"] not in drop]
    if not todo:
        sys.exit("ERROR: no genome is left to search after --species/--clade/--exclude. "
                 "genomes.tsv holds: %s"
                 % ", ".join(sorted({g["species"] for g in genomes})))
    skipped = len(genomes) - len(todo)
    if skipped:
        print("searching %d of %d genomes; %d left out by --species/--clade/--exclude"
              % (len(todo), len(genomes), skipped))
    prots, proms = read_tsv(a.proteins), read_tsv(a.promoters)

    rows, prows, pinfo, xinfo = [], [], [], []
    for g in todo:
        sp, clade = g["species"], g["clade"]
        print("\n==== %s (%s)" % (sp, clade))
        db, src = T.build_db(sp, T.fix_path(g["path"]), dbdir)

        # ------------------------------------------------------------ proteins
        qfa = os.path.join(out, "raw", "%s_proteins.faa" % sp)
        with open(qfa, "w") as fh:
            for q in prots:
                s = list(T.read_fasta(os.path.join(HERE, q["file"])).values())[0]
                fh.write(">%s\n%s\n" % (q["name"], s))
        hs = T.parse_hsps(T.tblastn(qfa, db, a.threads, os.path.join(out, "raw", "%s.tblastn.tsv" % sp)))
        # Results that belong to different queries than the ones asked for. This is what a stale cache
        # looks like from here: alignments exist, but not one of them is keyed to a query in this run,
        # so every gene is reported ABSENT with no model and nothing says why. Checked per genome
        # rather than trusted, because the failure is silent and the output looks like a real result.
        mine = {q["name"] for q in prots}
        if hs and not (set(hs) & mine):
            sys.exit("ERROR: the tblastn output for %s holds alignments for %d quer(y/ies), none of "
                     "which are in this run.\n  found:  %s\n  wanted: %s\nThat is stale output from "
                     "an earlier query set. Delete %s and run again."
                     % (sp, len(hs), ", ".join(sorted(hs)[:3]) + (" ..." if len(hs) > 3 else ""),
                        ", ".join(sorted(mine)[:3]) + (" ..." if len(mine) > 3 else ""),
                        os.path.join(out, "raw")))
        for q in prots:
            qseq = list(T.read_fasta(os.path.join(HERE, q["file"])).values())[0]
            chains = T.chain_hsps(hs.get(q["name"], []), a.max_intron)[:MAX_MODELS]
            recs = {}
            for i, c in enumerate(chains):
                recs["m%d" % i] = "".join(h["sseq"].replace("-", "").replace("*", "X")
                                          for h in sorted(c["hsps"], key=lambda h: h["qs"]))
            use = refs.get(clade) or []
            verdicts = {}
            for tag, pdb, sym in use:
                verdicts[tag] = T.blastp_best(recs, pdb, a.threads, sym)
            keep, names = None, {}
            for i, c in enumerate(chains):
                called = {}
                for tag, _, _ in use:
                    b = verdicts[tag].get("m%d" % i)
                    called[tag] = (b[0] if b else "-",
                                   bool(b) and same_gene(b[0], q["gene"]) and
                                   not (b[2] and not same_gene(b[2], q["gene"]) and b[3] >= b[1]))
                names[i] = called
                if called and all(v for _, v in called.values()) and keep is None:
                    keep = i
            if not use:
                call, c = "UNCONFIRMED", (chains[0] if chains else None)
            elif keep is not None:
                c = chains[keep]
                cov = T.coverage(c["hsps"], len(qseq))
                stops = len(confident_stops(c["hsps"]))
                call = ("PSEUDOGENE" if stops >= MIN_STOPS else "INTACT") if cov >= a.min_coverage \
                    else "FRAGMENT"
            elif any(any(v for _, v in nm.values()) for nm in names.values()):
                call, c = "AMBIGUOUS", chains[max(names, key=lambda i: chains[i]["score"])]
            else:
                call, c = "ABSENT", (chains[0] if chains else None)
            # The row where the genome is the query's own source species is the positive control: the
            # query must be recovered whole from the genome it was taken out of. Marking it here is what
            # caught a promoter labelled Myotis lucifugus that self-hit a Myotis myotis genome at 100%.
            rows.append([sp, clade, g["accession"], q["name"], q["gene"], q["clade"],
                         q.get("role", "claim"),
                         "SELF-HIT" if q.get("source species") == sp else "", call,
                         "%.1f" % (sum(h["pid"] * h["alen"] for h in c["hsps"]) /
                                   sum(h["alen"] for h in c["hsps"])) if c else "-",
                         "%.0f%%" % (100 * T.coverage(c["hsps"], len(qseq))) if c else "-",
                         len(c["hsps"]) if c else 0,
                         len(confident_stops(c["hsps"])) if c else 0,
                         "%s:%d-%d" % (c["acc"], c["lo"], c["hi"]) if c else "-",
                         "; ".join("%s=%s" % (t, names.get(chains.index(c), {}).get(t, ("-",))[0])
                                   for t, _, _ in use) if c and use else "-",
                         len(chains)])
            xinfo.append(dict(sp=sp, clade=clade, name=q["name"], gene=q["gene"], call=call,
                              role=q.get("role", "claim"), qclade=q.get("clade", ""),
                              selfhit=q.get("source species") == sp,
                              cov=T.coverage(c["hsps"], len(qseq)) if c else 0.0,
                              # Carried so the self-hit control can test the recovered MODEL and not
                              # just the call. qaa is the query length in residues, so
                              # span / (3 * qaa) is how many times longer the model is than the
                              # shortest CDS that could encode the query - the number that exposes a
                              # chain which has reached across into a neighbouring gene.
                              pid=(sum(h["pid"] * h["alen"] for h in c["hsps"]) /
                                   sum(h["alen"] for h in c["hsps"])) if c else 0.0,
                              span=(c["hi"] - c["lo"]) if c else 0,
                              pieces=len(c["hsps"]) if c else 0,
                              qaa=len(qseq)))
            print("  %-30s %-12s %s" % (q["name"], call,
                                        ("%s:%d-%d" % (c["acc"], c["lo"], c["hi"])) if c else ""))

        # ------------------------------------------------------------ promoters
        for q in (proms if a.do_promoters else []):
            qpath = os.path.join(HERE, q["file"])
            qlen = int(q["length"])
            alen, pid, bits, ev, chain, acc, lo, hi, usedq, allhs = blastn_genome(qpath, db, a.threads)
            sh = []
            for _ in range(GENOME_SHUFFLES):
                fd, p = tempfile.mkstemp(suffix=".fna")
                s = list(T.read_fasta(qpath).values())[0]
                with os.fdopen(fd, "w") as fh:
                    fh.write(">sh\n%s\n" % shuffle_dinuc(s, rng))
                try:
                    sh.append(blastn_genome(p, db, a.threads)[2])
                finally:
                    os.remove(p)
            mean = sum(sh) / len(sh) if sh else 0.0
            sd = (sum((x - mean) ** 2 for x in sh) / max(1, len(sh) - 1)) ** 0.5 if len(sh) > 1 else 0.0
            floor = max(max(sh) if sh else 0.0, mean + FLOOR_SD * sd)
            # How much of the best locus is sequence that this genome holds only there. A query base
            # recovered from REPEAT_MIN_LOCI separate loci is a repeat, and a call resting on those
            # bases is a call about repeat content, not about a surviving promoter.
            depth, nloci = locus_depth(allhs, qlen)
            nuniq = sum(1 for lo, hi in usedq for i in range(lo, min(hi, qlen) + 1)
                        if depth[i] < REPEAT_MIN_LOCI)
            repq = sum(1 for i in range(1, qlen + 1) if depth[i] >= REPEAT_MIN_LOCI)
            frac = alen / float(qlen) if qlen else 0.0
            ufrac = nuniq / float(qlen) if qlen else 0.0
            above = bits > floor and ev < MAX_EVALUE
            call = ("DETECTED" if ufrac >= MIN_ALIGNED_FRAC else
                    "REPEAT_ONLY" if frac >= MIN_ALIGNED_FRAC else "NOT_DETECTED") \
                if above else "NOT_DETECTED"
            # Saturation is per subject sequence: BLAST stops at MAX_HSPS alignments against any one
            # sequence, so a subject sitting exactly on that number means the locus count is a floor,
            # not a measurement. Comparing the total against the product of the two caps would
            # practically never fire and would report a saturated count as exact.
            persub = {}
            for h in allhs:
                persub[h["acc"]] = persub.get(h["acc"], 0) + 1
            capped = "yes" if (persub and max(persub.values()) >= MAX_HSPS) or \
                              len(persub) >= MAX_TARGET_SEQS else "no"
            selfhit = q.get("source species") == sp
            pinfo.append(dict(sp=sp, clade=clade, name=q["name"], gene=q["gene"],
                              qclade=q["clade"], role=q.get("role", "claim"),
                              selfhit=selfhit, call=call, frac=frac, ufrac=ufrac, nloci=nloci))
            prows.append([sp, clade, q["name"], q["gene"], q["clade"], q.get("role", "claim"),
                          "SELF-HIT" if selfhit else "", qlen, alen,
                          "%.0f%%" % (100 * frac), nuniq, "%.0f%%" % (100 * ufrac),
                          nloci, repq, capped, "%.1f" % pid, "%.0f" % bits, "%.1g" % ev,
                          "%.0f" % floor, call,
                          "%s:%d-%d" % (acc, lo, hi) if alen else "-"])
            print("  %-30s %-12s %4d/%d bp (%.0f%%), unique %d bp (%.0f%%), %d loci, %.1f%% id, E %.1g"
                  % (q["name"], call, alen, qlen, 100 * frac, nuniq, 100 * ufrac, nloci, pid, ev))

    w = lambda n: open(os.path.join(out, n), "w", encoding="utf-8", newline="\n")
    with w("PROTEINS.tsv") as fh:
        cw = csv.writer(fh, delimiter="\t", lineterminator="\n")
        cw.writerow(["species", "genome clade", "accession", "query", "gene", "query clade",
                     "role", "self-hit", "call", "identity %", "coverage", "pieces",
                     "confident stops", "location", "reference calls", "chains examined"])
        cw.writerows(rows)
    # With --no-promoters the previous PROMOTERS.tsv is kept rather than overwritten with an empty
    # table: a run that searched no promoters must not erase the run that did.
    with (w("PROMOTERS.tsv") if a.do_promoters else open(os.devnull, "w")) as fh:
        cw = csv.writer(fh, delimiter="\t", lineterminator="\n")
        cw.writerow(["species", "genome clade", "query", "gene", "query clade", "role", "self-hit",
                     "query bp",
                     "aligned bp", "% of query", "unique bp", "% unique of query", "loci",
                     "repetitive query bp", "hit cap reached", "identity %", "bit score", "E-value",
                     "noise floor", "call", "location"])
        cw.writerows(prows)
    with w("RUN_LOG.txt") as fh:
        fh.write("interrogate.py md5 %s\n" % T.md5(os.path.abspath(__file__)))
        fh.write("TABLE1.py md5 %s\n" % T.md5(os.path.join(HERE, "TABLE1.py")))
        fh.write("command: %s\n" % " ".join(sys.argv))
        # The manifests and every query file, by checksum. genomes.tsv carries the md5 of the design
        # file the whole analysis was written from, so this chains the results back to that one file:
        # results -> query FASTAs -> manifests -> design file, with nothing retyped in between.
        fh.write("\ninputs by md5\n")
        for m in ("genomes.tsv", "proteins.tsv", "promoters.tsv"):
            p = os.path.join(HERE, m)
            if os.path.exists(p):
                fh.write("  %-28s %s\n" % (m, T.md5(p)))
        for q in prots + proms:
            p = os.path.join(HERE, q["file"])
            if os.path.exists(p):
                fh.write("  %-28s %s  %s\n" % (q["name"], T.md5(p), q.get("role", "")))
        for ln in open(os.path.join(HERE, "genomes.tsv"), encoding="utf-8-sig"):
            if ln.startswith("#") and ("design file" in ln.lower() or "md5" in ln.lower()):
                fh.write("  from %s" % ln.lstrip("# "))
        fh.write("\n")
        fh.write("seed %d, %d genome shuffles, min coverage %.2f, min stops %d\n"
                 % (SEED, GENOME_SHUFFLES, a.min_coverage, MIN_STOPS))
        fh.write("promoter call needs bits > floor, E < %g, and >= %.0f%% of the query recovered from "
                 "sequence held at fewer than %d loci\n"
                 % (MAX_EVALUE, 100 * MIN_ALIGNED_FRAC, REPEAT_MIN_LOCI))
        fh.write("repeat accounting: locus gap %d bp, max_target_seqs %d, max_hsps %d\n"
                 % (LOCUS_GAP, MAX_TARGET_SEQS, MAX_HSPS))
        fh.write("references: mammal %s; bird %s\n"
                 % (", ".join(t for t, _, _ in refs["mammal"]),
                    ", ".join(t for t, _, _ in refs["bird"]) or "NONE"))
        fh.write("started %s, finished %s\n" % (start.isoformat(timespec="seconds"),
                                                datetime.datetime.now().isoformat(timespec="seconds")))
        for g in todo:
            fh.write("%-28s %-7s %s\n" % (g["species"], g["clade"], g["accession"]))
    # ------------------------------------------------------------------ controls
    # Written as a file of its own, with a verdict, because these are the checks that decide whether the
    # negatives in this run mean anything. A promoter that cannot be recovered from the genome it was
    # taken out of has nothing to say about any other genome; and a clade where no control promoter is
    # ever recovered is a clade where "not detected" cannot be told apart from the assay not working.
    fails, notes = [], []
    with w("CONTROLS.txt") as fh:
        def say(s=""):
            fh.write(s + "\n")

        say("CONTROLS for interrogate.py md5 %s" % T.md5(os.path.abspath(__file__)))
        say("Finished %s" % datetime.datetime.now().isoformat(timespec="seconds"))
        say("These are pass/fail checks on the assay, not results. Read them before the tables.")
        say()

        say("1. SELF-HIT, PROTEINS - every protein query must be recovered from its own source genome")
        say("   as itself: INTACT, at near-perfect identity, in a model of a plausible length.")
        say("   An INTACT call alone is not enough. A chain can be collinear, score well and be")
        say("   called INTACT while its first piece sits in a PARALOGUE and its later pieces sit in")
        say("   the true gene, and the two can be tens of kb apart. Against its own genome that")
        say("   shows up unmistakably: identity falls far below 100%% and the model is many times")
        say("   longer than the gene can be. So the self-hit is tested three ways.")
        say("     identity    >= %.0f%% - a query aligned to its own source sequence is near-identical;"
            % (100 * SELF_MIN_PID))
        say("                   anything lower means part of the alignment is to something else.")
        say("     span        <= %d x (3 x query residues) - the shortest CDS that could encode the"
            % SELF_MAX_SPAN_X)
        say("                   query. Introns inflate this, so the bound is loose; it is there to")
        say("                   catch a model that cannot be one gene, not to police intron size.")
        say("     call        INTACT.")
        seen = [x for x in xinfo if x["selfhit"]]
        for x in sorted(seen, key=lambda x: x["name"]):
            floor_bp = 3 * max(x["qaa"], 1)
            ratio = x["span"] / float(floor_bp) if x["span"] else 0.0
            why = []
            if x["call"] != "INTACT":
                why.append("call is %s" % x["call"])
            if x["pid"] < 100 * SELF_MIN_PID:
                why.append("identity %.1f%% is below %.0f%%" % (x["pid"], 100 * SELF_MIN_PID))
            if ratio > SELF_MAX_SPAN_X:
                why.append("model spans %s bp, %.0fx the %s bp minimum CDS for %d residues - the "
                           "chain has almost certainly reached into a neighbouring gene"
                           % (format(x["span"], ","), ratio, format(floor_bp, ","), x["qaa"]))
            ok = not why
            say("   %-46s %-24s %-12s %5.1f%% id  %3.0f%% cov  %9s bp  %2d pieces  %5.1fx  %s"
                % (x["name"], x["sp"], x["call"], x["pid"], 100 * x["cov"],
                   format(x["span"], ","), x["pieces"], ratio, "PASS" if ok else "FAIL"))
            for w in why:
                say("      FAIL: %s" % w)
            if not ok:
                fails.append("self-hit %s in %s: %s" % (x["name"], x["sp"], "; ".join(why)))
        if not seen:
            notes.append("no protein query had a genome of its own species in this run, so the "
                         "protein self-hit control did not run")
            say("   NOT RUN: no protein query's source species is among the genomes searched.")
        say()

        say("2. CONTROL GENES, EVERY GENOME - a control gene is one no claim is made about, so it must")
        say("   be found intact in every genome searched. This is the check that speaks to the")
        say("   objection this analysis has already met once: that an absence is an assembly artefact.")
        say("   A genome that cannot return a control gene intact is not a genome a loss can be")
        say("   claimed in, and the losses reported for it should be withdrawn, not explained.")
        # A control GENE passes in a genome when ANY of its queries recovers it intact, not when every
        # query does. A gene can have several queries from several clades - SELE has three here - and a
        # mammal query failing in a bird genome is query divergence, not a defect in that assembly.
        # Scoring every query in every genome would fail the control for exactly the reason the design
        # already gives NOX5 and PPEF2 two queries each.
        say("   A gene counts as recovered in a genome if ANY of its queries returns it intact.")
        cg = sorted({x["gene"] for x in xinfo if x["role"] == "control"})
        if not cg:
            notes.append("no protein query is declared a control, so no genome in this run is shown "
                         "to be capable of returning a gene intact")
            say("   NOT RUN: no protein query is declared a control.")
        suspect = set()
        # A control gene is assessed in a genome only if one of its queries comes from that genome's
        # clade. ACE has a human query and no bird one, so asking it to be recovered intact from a
        # parrot tests how far a mammal protein reaches, not whether the parrot assembly is sound -
        # the same reason the bird SELE promoter is never asked to be found in a bat.
        qclade = {}
        for q in prots:
            qclade.setdefault(q["gene"], set()).add(q["clade"])
        for gene in cg:
            rows_g = [x for x in xinfo if x["gene"] == gene and x["role"] == "control"]
            have = qclade.get(gene, set())
            skipped = sorted({x["sp"] for x in rows_g
                              if x["clade"] not in have}) if have else []
            rows_g = [x for x in rows_g if not have or x["clade"] in have]
            if skipped:
                say("   %-10s NOT ASSESSED in %d genome(s) with no %s query of this gene: %s"
                    % (gene, len(skipped),
                       " or ".join(sorted({c for c in ("mammal", "bird") if c not in have})),
                       ", ".join(skipped)))
                notes.append("control gene %s was not assessed in %d genome(s) because it has no "
                             "query from their clade: %s"
                             % (gene, len(skipped), ", ".join(skipped)))
            if not rows_g:
                continue
            qs = sorted({x["name"] for x in rows_g})
            gsp = sorted({x["sp"] for x in rows_g})
            good, bad = [], []
            for sp2 in gsp:
                cells = [x for x in rows_g if x["sp"] == sp2]
                (good if any(x["call"] == "INTACT" for x in cells) else bad).append((sp2, cells))
            say("   %-10s recovered intact in %d of %d genomes, from %d quer%s  %s"
                % (gene, len(good), len(gsp), len(qs), "y" if len(qs) == 1 else "ies",
                   "PASS" if not bad else "FAIL"))
            for q in qs:
                cells = [x for x in rows_g if x["name"] == q]
                n = sum(1 for x in cells if x["call"] == "INTACT")
                say("      %-46s intact in %2d of %2d" % (q, n, len(cells)))
            for sp2, cells in bad:
                say("      NOT RECOVERED in %-24s %s" % (sp2, "; ".join(
                    "%s=%s %.0f%%" % (x["name"].split("_protein_")[-1], x["call"], 100 * x["cov"])
                    for x in cells)))
                suspect.add(sp2)
            if bad:
                fails.append("control gene %s is not recovered intact in %s by any query - no loss "
                             "should be claimed in %s until that is explained"
                             % (gene, ", ".join(s for s, _ in bad),
                                "those genomes" if len(bad) > 1 else "that genome"))
        # Genomes that failed any control gene, named once, since that is the per-genome verdict a
        # reader needs: it decides which rows of the results table can be believed at all.
        suspect = sorted(suspect)
        if suspect:
            say("   Genomes failing at least one control gene: %s" % ", ".join(suspect))
        elif cg:
            say("   Every genome returned every control gene intact.")
        say()

        say("3. SELF-HIT, PROMOTERS - every promoter query must be recovered from its own source "
            "species.")
        seen = [p for p in pinfo if p["selfhit"]]
        for p in sorted(seen, key=lambda p: p["name"]):
            ok = p["call"] == "DETECTED"
            say("   %-46s %-24s %-12s %3.0f%% of query, %3.0f%% unique, %d loci  %s"
                % (p["name"], p["sp"], p["call"], 100 * p["frac"], 100 * p["ufrac"], p["nloci"],
                   "PASS" if ok else "FAIL"))
            if not ok:
                fails.append("%s is %s in its own genome %s" % (p["name"], p["call"], p["sp"]))
        if not seen:
            notes.append("no promoter query had a genome of its own species in this run, so the "
                         "promoter self-hit control did not run")
            say("   NOT RUN: no promoter query's source species is among the genomes searched.")
        say()

        say("4. CONTROL PROMOTERS - a control carries no claim. Its job is to show the assay lights up")
        say("   in its clade at all, so that a negative elsewhere in that clade means something.")
        say("   SCORED WITHIN ITS OWN CLADE ONLY. The bird SELE promoter is the positive control for")
        say("   the bird genomes and is never asked to be recovered from a mammal, and the mammal")
        say("   ones are never asked to be recovered from a bird. Those cross-clade cells are")
        say("   measured and printed in section 7, where nothing is scored and nothing is expected.")
        ctrls = sorted({p["name"] for p in pinfo if p["role"] == "control"})
        if not a.do_promoters:
            # A proteins-only run searched no promoters, so there is nothing for a promoter control
            # to license. Calling that a failure puts a FAIL on a run that did exactly what it was
            # asked to, and a spurious FAIL is as corrosive as a missed one: it teaches a reader to
            # skim past them.
            say("   NOT RUN: --no-promoters was used, so no promoter was searched and no promoter")
            say("   control was needed. PROMOTERS.tsv is unchanged from the run that did search")
            say("   them, and nothing in this run re-tested it.")
            notes.append("promoter sections not run: this was a proteins-only search")
        elif not ctrls:
            fails.append("no control promoter was declared, so no promoter negative in this run can be "
                         "separated from the assay failing")
            say("   FAIL: no promoter query is declared a control.")
        for nm in ctrls:
            same = [p for p in pinfo if p["name"] == nm and p["clade"] == p["qclade"]]
            det = [p for p in same if p["call"] == "DETECTED"]
            other = [p for p in det if not p["selfhit"]]
            # A control can only be judged against genomes of its own clade other than its source. On
            # a --species subset there may be none, and that is "not assessed", not a failure: calling
            # it a failure says the control is broken when the run simply did not search anything it
            # could be measured on.
            testable = [p for p in same if not p["selfhit"]]
            say("   %s" % nm)
            say("      detected in %d of %d genomes of its own clade: %s"
                % (len(det), len(same), ", ".join(sorted(p["sp"] for p in det)) or "NONE"))
            if not testable:
                qcl = next((p["qclade"] for p in pinfo if p["name"] == nm), "its own")
                say("      NOT ASSESSED: this run searched no %s genome other than its own source, "
                    "so there is nothing to measure this control against." % qcl)
                notes.append("control %s was not assessed: no %s genome other than its own source "
                             "was searched" % (nm, qcl))
                continue
            ok = bool(other)
            say("      detected in a genome other than its own source: %s  %s"
                % ("yes" if ok else "NO", "PASS" if ok else "FAIL"))
            if not ok:
                fails.append("control %s is recovered only from its own source genome, so it cannot "
                             "license a negative in any other species" % nm)
            miss = sorted(p["sp"] for p in same if p["call"] != "DETECTED")
            if miss:
                say("      not detected in: %s" % ", ".join(miss))
                say("      A promoter negative in those genomes cannot be read as loss of that "
                    "promoter, because a retained gene's promoter is not recovered there either.")
        say()

        say("5. NEGATIVE CONTROL PROMOTERS - a query whose expected answer is 'not detected'. Scored")
        say("   across the clade it did NOT come from, which is where the assay is being asked whether")
        say("   it lights up for any promoter at ~300 My. Its own clade is the claim and is not scored.")
        negs = sorted({p["name"] for p in pinfo if p["role"] == "negative control"})
        if not negs:
            notes.append("no negative control promoter was declared, so nothing in this run tests "
                         "whether the assay produces spurious promoter positives")
            say("   NOT RUN: no promoter query is declared a negative control.")
        for nm in negs:
            mine = [p for p in pinfo if p["name"] == nm and p["selfhit"]]
            cross = [p for p in pinfo if p["name"] == nm and p["clade"] != p["qclade"]]
            spur = [p for p in cross if p["call"] == "DETECTED"]
            say("   %s" % nm)
            # A negative control that cannot be found in its own genome proves nothing by being absent
            # elsewhere: "not detected everywhere" would then just mean the query is unusable.
            if mine:
                ok = mine[0]["call"] == "DETECTED"
                say("      recovered from its own genome %-24s %-12s  %s"
                    % (mine[0]["sp"], mine[0]["call"], "PASS" if ok else "FAIL"))
                if not ok:
                    fails.append("negative control %s is %s in its own genome, so its absence "
                                 "elsewhere carries no information" % (nm, mine[0]["call"]))
            else:
                say("      no genome of its own species in this run, so it has no self-hit  FAIL")
                fails.append("negative control %s has no genome of its own species, so it cannot be "
                             "shown to be findable at all" % nm)
            say("      not detected in %d of %d genomes of the other clade"
                % (len(cross) - len(spur), len(cross)))
            if spur:
                say("      SPURIOUS POSITIVE in: %s  FAIL"
                    % ", ".join(sorted(p["sp"] for p in spur)))
                fails.append("negative control %s was detected in %s, where it should not be - the "
                             "assay produces positives across clades and no promoter negative in this "
                             "run can be read as loss" % (nm, ", ".join(sorted(p["sp"] for p in spur))))
            elif cross:
                say("      no spurious positive in the other clade  PASS")
            own = [p for p in pinfo if p["name"] == nm and p["clade"] == p["qclade"]
                   and not p["selfhit"]]
            det = [p for p in own if p["call"] == "DETECTED"]
            say("      within its own clade (REPORTED, NOT SCORED - this is the claim): detected in "
                "%d of %d" % (len(det), len(own)))
            if own:
                say("         detected:     %s" % (", ".join(sorted(p["sp"] for p in det)) or "none"))
                say("         not detected: %s"
                    % (", ".join(sorted(p["sp"] for p in own if p["call"] != "DETECTED")) or "none"))
        say()

        say("6. CLADE COVER - every clade carrying a promoter claim needs a control from that clade.")
        claim_cl = {p["qclade"] for p in pinfo if p["role"] == "claim"}
        ctrl_cl = {p["qclade"] for p in pinfo if p["role"] == "control"}
        for cl in sorted(claim_cl):
            ok = cl in ctrl_cl
            say("   claims from %-8s control from %-8s  %s" % (cl, cl if ok else "NONE",
                                                               "PASS" if ok else "FAIL"))
            if not ok:
                fails.append("promoter claims are made from %s queries but no %s control promoter "
                             "exists" % (cl, cl))
        say()

        say("7. CROSS-CLADE, EVERY QUERY - reported, not scored (a declared negative control would be")
        say("   scored in section 5). A promoter from one clade searched in the other.")
        say("   This is NOT assumed to be negative for a query that carries a claim. The Rousettus")
        say("   NOX5 promoter aligned 99 bp at 78% identity in a parrot, so a blanket claim that ~300")
        say("   My leaves nothing alignable is false for at least one of these, and the numbers are")
        say("   given instead of an assumption.")
        for nm in sorted({p["name"] for p in pinfo}):
            cross = [p for p in pinfo if p["name"] == nm and p["clade"] != p["qclade"]]
            det = [p for p in cross if p["call"] == "DETECTED"]
            if cross:
                say("   %-46s detected in %d of %d genomes of the other clade%s"
                    % (nm, len(det), len(cross),
                       (": " + ", ".join(sorted(p["sp"] for p in det))) if det else ""))
        say()

        say("VERDICT: %s" % ("ALL CONTROLS PASSED" if not fails else "FAILED"))
        for f in fails:
            say("   FAIL: %s" % f)
        for n in notes:
            say("   NOTE: %s" % n)
        if fails:
            say()
            say("Do not read the tables as results until these are resolved. Each failure above names "
                "a claim that the assay cannot presently support.")

    print("\nResults in %s: PROTEINS.tsv, PROMOTERS.tsv, CONTROLS.txt, RUN_LOG.txt" % out)
    print("CONTROLS: %s" % ("all passed" if not fails else
                            "%d FAILED - read CONTROLS.txt before the tables" % len(fails)))
    for f in fails:
        print("  FAIL: %s" % f)
    if not refs["bird"]:
        print("NOTE: no bird reference was given, so every bird protein row is UNCONFIRMED. Supply one "
              "with --bird-reference before reading anything into the bird calls.")
    print("THIS RUN: interrogate.py md5 %s, finished %s"
          % (T.md5(os.path.abspath(__file__)), datetime.datetime.now().isoformat(timespec="seconds")))


if __name__ == "__main__":
    main()
