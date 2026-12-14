#!/usr/bin/env python3
"""
INTERGENIC.py - dual-bait scan of the PLS3-SLC6A14 intergenic region for any remaining AGTR2 sequence.

Question: in a genome where AGTR2 is not found, is there a decayed REMNANT (pseudogene) left between the
flanking genes, or is the locus deleted outright?

Method:
  1. The PLS3-SLC6A14 interval is located in each assembly by the TABLE1 method (tblastn + collinear chaining +
     reciprocal-best-hit orthology against the complete human proteome) and its DNA is read straight from the
     assembly. Nothing is downloaded from a browser, so every interval has an assembly accession and coordinates.
  2. Baits are AGTR2 coding sequences supplied by the user as nucleotide FASTA (--bait-dna). Each is validated
     (ATG start, terminal stop, length a multiple of 3, no internal stop, A/C/G/T only) and translated here; the
     run log records the md5 of every DNA and protein sequence.
  3. Each bait protein is searched against each interval with tblastn (protein vs translated DNA). tblastn is used
     rather than blastn because a remnant decaying for tens of millions of years loses nucleotide identity long
     before it loses protein-level similarity - the sensitive direction for a claim of absence.
  4. NOISE FLOOR, measured not assumed: each interval is shuffled --shuffles times preserving its dinucleotide
     composition (Altschul & Erickson 1985), and is also scanned reversed (not complemented: real sequence with
     its repeats and low-complexity tracts intact, but no coding sense). The floor is the greatest of the highest
     shuffled score, the shuffled mean + 3 SD, and the reversed-sequence score.
  5. E-VALUES on a common footing: every sequence is searched in its own tblastn call (BLAST+ pools several
     sequences given together into one search space), and every E-value is rescaled to a fixed --search-space,
     so no result depends on what else was searched and a short interval is not held to a looser threshold.
  6. DETECTION LIMIT, so that absence means something: the bait coding DNA is mutated at increasing rates, under a
     substitution-only model and a model with 1-nt insertions/deletions (frameshifts), embedded in shuffled
     interval sequence, and scanned. --det-reps replicates per rate give a detection RATE; the limit is the
     highest divergence at which >= 95% of replicates are detected (and every lower rate also is).

Controls, printed first and written to INTERGENIC_controls.txt:
  INTACT   species whose AGTR2 is intact must score far above their noise floor (the scan works).
  REMNANT  species whose AGTR2 is a pseudogene must still be detected (the scan finds decayed sequence).
           Without this control a negative result in another species means nothing.
  FLOOR    every species' observed floor from shuffled and reversed sequence.
  N        N content of each interval, so an absence cannot be confused with an assembly gap.

Usage:
  python INTERGENIC.py --reference human.zip --genomes genomes.tsv --out results --bait-dna AGTR2_bait_DNA.fna
        [--db-dir DIR] [--proteome-db-dir DIR] [--species A,B,C] [--shuffles 100] [--det-reps 50]
        [--indel-frac 0.10] [--search-space 2500000] [--threads 8]
Requires: Python 3.8+, NCBI BLAST+, matplotlib (for the figure only), and TABLE1.py in the same folder.
"""
import argparse
import concurrent.futures
import datetime
import hashlib
import importlib.util
import os
import random
import re
import shutil
import statistics
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
# TABLE1.py supplies the gene-finding method (tblastn + chaining + reciprocal-best-hit orthology). It may sit
# beside this script or in a sibling TABLE1 folder, so that each figure can have its own directory.
_CANDIDATES = [os.path.join(HERE, "TABLE1.py"),
               os.path.join(os.path.dirname(HERE), "TABLE1", "TABLE1.py"),
               os.path.join(os.path.dirname(HERE), "TABLE1.py")]
_T1 = next((p for p in _CANDIDATES if os.path.exists(p)), None)
if _T1 is None:
    sys.exit("ERROR: TABLE1.py not found. Looked in:\n  " + "\n  ".join(_CANDIDATES) +
             "\nPut TABLE1.py beside this script or in a sibling TABLE1 folder.")
_spec = importlib.util.spec_from_file_location("TABLE1", _T1)
T = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(T)

BAIT_GENE = "AGTR2"
# finer steps where detection is lost: 20-30% (frameshift model) and 40-50% (substitution model)
DIVERGENCE = [0.0, 0.10, 0.20, 0.225, 0.25, 0.275, 0.30, 0.35, 0.40, 0.425, 0.45, 0.475, 0.50, 0.55, 0.60]
MODELS = ("substitutions", "substitutions+indels")
EVAL_MAX = 1e-3     # a remnant must also be significant in its own right, not just above the shuffled floor
DETECT_RATE = 0.95  # detection limit = highest divergence detected in at least this fraction of replicates
BG_LEN = 200000     # length of shuffled background each simulated remnant is embedded in

GENETIC_CODE = dict(zip([a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
                        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))


def md5s(s):
    return hashlib.md5(s.encode()).hexdigest()


def rng_for(seed, label):
    """An independent random stream derived from the master seed and a name. Used per interval for the shuffles,
    so an interval's noise floor does not depend on which other species are in the run or their order. (The
    highest floor and the detection limit DO depend on the set of intervals analysed.)"""
    return random.Random(int(md5s("%d:%s" % (seed, label))[:16], 16))


def flank_layout(p, q):
    """PLS3 (p) and SLC6A14 (q) gene models on one scaffold, compared with human, where PLS3 precedes SLC6A14
    and both lie on the same strand. 'Precedes' is read along the genes' own strand."""
    where = "PLS3 (%s) %d-%d, SLC6A14 (%s) %d-%d" % (p["strand"], p["lo"], p["hi"], q["strand"], q["lo"], q["hi"])
    if p["strand"] != q["strand"]:
        return "REARRANGED vs human: PLS3 and SLC6A14 on opposite strands; " + where
    if (p["strand"] == "+") != (p["hi"] < q["lo"]):
        return "REARRANGED vs human: SLC6A14 precedes PLS3 on their strand; " + where
    return "as in human (PLS3 then SLC6A14, same strand); " + where


def detected(m, fl):
    """A remnant is called only if it beats the noise floor AND is significant on its own, with its E-value on
    the common search space. Either test alone lets through chance alignments in a long interval."""
    return m["nident"] > fl and m["length"] > 0 and m["evalue_c"] < EVAL_MAX


def read_fasta(path):
    """[(name, full header, sequence)] in file order. name = first word of the header."""
    recs = []
    for ln in open(path, encoding="utf-8", errors="replace"):
        ln = ln.strip()
        if ln.startswith(">"):
            recs.append([ln[1:].split()[0] if ln[1:].split() else "", ln[1:].strip(), ""])
        elif recs and ln:
            recs[-1][2] += "".join(ln.split()).upper()
    names = [r[0] for r in recs]
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        sys.exit("ERROR: duplicate record name(s) in %s: %s" % (path, ", ".join(dup)))
    return [tuple(r) for r in recs]


def load_bait_dna(path):
    """Validate and translate user-supplied AGTR2 coding sequences. Stops on any problem."""
    out = {}
    recs = read_fasta(path)
    if not recs:
        sys.exit("ERROR: no FASTA records in %s" % path)
    for name, header, s in recs:
        bad = []
        odd = sorted(set(s) - set("ACGT"))
        if odd:
            bad.append("non-ACGT characters %s" % "".join(odd))
        if len(s) % 3:
            bad.append("length %d nt is not a multiple of 3" % len(s))
        if not s.startswith("ATG"):
            bad.append("does not start with ATG")
        aa = "".join(GENETIC_CODE.get(s[i:i + 3], "X") for i in range(0, len(s) - len(s) % 3, 3))
        if not aa.endswith("*"):
            bad.append("does not end with a stop codon")
        if "*" in aa[:-1]:
            bad.append("internal stop codon at residue %s" %
                       ", ".join(str(i + 1) for i, c in enumerate(aa[:-1]) if c == "*"))
        if bad:
            sys.exit("ERROR: bait %s in %s: %s" % (name, path, "; ".join(bad)))
        prot = aa[:-1]
        out[name] = dict(protein=prot, cds=s[:-3], header=header,
                         info="user-supplied coding DNA in %s, record '%s'; %d nt, DNA md5 %s; translated %d aa, "
                              "protein md5 %s" % (os.path.basename(path), header, len(s), md5s(s), len(prot),
                                                  md5s(prot)))
    return out


def dna_of(db, acc, lo, hi, strand="+"):
    s = T.run(["blastdbcmd", "-db", db, "-entry", acc, "-range", "%d-%d" % (lo, hi),
               "-strand", "plus" if strand == "+" else "minus", "-outfmt", "%s"])
    return "".join(s.split()).upper()


BACK = {"A": "GCT", "C": "TGT", "D": "GAT", "E": "GAA", "F": "TTT", "G": "GGT", "H": "CAT", "I": "ATT",
        "K": "AAA", "L": "CTT", "M": "ATG", "N": "AAT", "P": "CCT", "Q": "CAA", "R": "CGT", "S": "TCT",
        "T": "ACT", "V": "GTT", "W": "TGG", "Y": "TAT"}


def backtranslate(prot):
    """Coding DNA for a bait supplied as protein only (--baits), for the detection-limit simulation. One fixed
    codon per residue. Not used when --bait-dna supplies the real coding sequence."""
    return "".join(BACK.get(c, "NNN") for c in prot)


def dinuc_shuffle(seq, rng):
    """Altschul-Erickson (1985) shuffle: same length, same count of every dinucleotide (so also the same base
    composition), but no real sequence. Random Eulerian walk through the dinucleotide graph."""
    if len(seq) < 3:
        return seq
    first, last = seq[0], seq[-1]
    succ = {}
    for x, y in zip(seq, seq[1:]):
        succ.setdefault(x, []).append(y)
    verts = [v for v in succ if v != last]
    while True:                                  # choose a last exit from every vertex, forming a tree to `last`
        lastedge = {v: rng.choice(succ[v]) for v in verts}
        ok = True
        for v in verts:
            seen, u = set(), v
            while u != last:
                if u in seen:
                    ok = False
                    break
                seen.add(u)
                u = lastedge[u]
            if not ok:
                break
        if ok:
            break
    order = {}
    for v, lst in succ.items():
        lst = list(lst)
        if v in lastedge:
            lst.remove(lastedge[v])
            rng.shuffle(lst)
            lst.append(lastedge[v])
        else:
            rng.shuffle(lst)
        order[v] = lst
    pos = dict.fromkeys(order, 0)
    out, u = [first], first
    for _ in range(len(seq) - 1):
        nxt = order[u][pos[u]]
        pos[u] += 1
        out.append(nxt)
        u = nxt
    return "".join(out)


def mutate(seq, rate, rng, indel_frac=0.0):
    """Each A/C/G/T site carries an event with probability `rate`. With probability `indel_frac` the event is a
    1-nt insertion or deletion (equal odds; a frameshift), otherwise a substitution. N positions are left alone."""
    out = []
    for c in seq:
        if c in "ACGT" and rng.random() < rate:
            if indel_frac and rng.random() < indel_frac:
                if rng.random() < 0.5:
                    continue                                  # 1-nt deletion
                out.append(c)
                out.append(rng.choice("ACGT"))                # 1-nt insertion
                continue
            out.append(rng.choice([x for x in "ACGT" if x != c]))
        else:
            out.append(c)
    return "".join(out)


def scan(baits, subjects, threads, space, all_hsps=False):
    """tblastn every bait against every subject. subjects: {name: dna}.
    Each subject is searched in its OWN tblastn call. With several sequences in one -subject file, BLAST+ treats
    them as one database, so every E-value (and which weak hits are reported at all) would depend on the total
    length of whatever else was in the call. One subject per call gives each interval, each shuffled replicate and
    each simulated remnant its own statistics, so no result depends on which other sequences are analysed.
    all_hsps False: the single best HSP per pair (-max_hsps 1), {(bait, name): metrics}. This is what is plotted.
    all_hsps True : every HSP per pair, {(bait, name): [metrics, ...]}, for counting a fragmented remnant.
    evalue_c is the E-value rescaled from the subject's own length to a FIXED search space of `space` nucleotides
    (E is proportional to the search space), so every subject meets the same threshold."""
    if not subjects:
        return {}
    tmpdir = tempfile.mkdtemp(prefix="intergenic_")
    qry = os.path.join(tmpdir, "baits.faa")
    with open(qry, "w") as fh:
        for n, s in baits.items():
            fh.write(">%s\n%s\n" % (n, s))
    fmt = "6 qseqid sseqid nident bitscore evalue pident length sstart send qstart qend"

    def one(item):
        i, (name, seq) = item
        sub = os.path.join(tmpdir, "s%d.fna" % i)
        with open(sub, "w") as fh:
            fh.write(">%s\n%s\n" % (name, seq))
        cmd = ["tblastn", "-query", qry, "-subject", sub, "-evalue", "10", "-outfmt", fmt, "-num_threads", "1"]
        if not all_hsps:
            cmd[-2:-2] = ["-max_hsps", "1"]
        try:
            return name, len(seq), T.run(cmd)
        finally:
            os.remove(sub)

    res = {}
    try:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, threads)) as ex:
            for name, slen, out in ex.map(one, enumerate(subjects.items())):
                for ln in out.splitlines():
                    f = ln.split("\t")
                    if len(f) < 11:
                        continue
                    k = (f[0], name)
                    ev = float(f[4])
                    m = dict(nident=int(f[2]), bits=float(f[3]), evalue=ev, pident=float(f[5]),
                             length=int(f[6]), sstart=int(f[7]), send=int(f[8]), qstart=int(f[9]),
                             qend=int(f[10]), evalue_c=ev * space / max(1, slen))
                    if all_hsps:
                        res.setdefault(k, []).append(m)
                    elif k not in res or m["nident"] > res[k]["nident"]:
                        res[k] = m
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)
    return res


def blank():
    return dict(nident=0, bits=0.0, evalue=float("nan"), evalue_c=float("nan"), pident=0.0, length=0,
                sstart=0, send=0, qstart=0, qend=0)


def covered(hsps):
    """Number of bait residues covered by the union of the given HSPs' query ranges."""
    pos = set()
    for h in hsps:
        pos.update(range(min(h["qstart"], h["qend"]), max(h["qstart"], h["qend"]) + 1))
    return len(pos)


def fmt_e(e):
    return "-" if e != e else ("%.1g" % e)


# ============================================================================ main
def main():
    ap = argparse.ArgumentParser(description="PLS3-SLC6A14 intergenic scan for AGTR2 remnants")
    ap.add_argument("--reference", required=True)
    ap.add_argument("--genomes", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--db-dir", default=None)
    ap.add_argument("--proteome-db-dir", default=None)
    src = ap.add_mutually_exclusive_group()
    src.add_argument("--bait-dna", default=None,
                     help="AGTR2 coding sequences (ATG ... stop) as nucleotide FASTA, one record per bait; the first "
                          "word of each header labels the bait in the figure. Validated and translated here; the "
                          "same DNA is used for the detection-limit simulation. Recommended.")
    src.add_argument("--baits", default=None,
                     help="bait PROTEINS as FASTA (older input). The detection-limit simulation then uses DNA "
                          "reverse-translated from each protein.")
    ap.add_argument("--bait-species", default="Myotis_myotis,Apus_apus",
                    help="only used when neither --bait-dna nor --baits is given: species whose AGTR2 is taken "
                         "from their own assemblies as baits")
    ap.add_argument("--species", default=None, help="comma-separated subset to scan and plot (default: all)")
    ap.add_argument("--shuffles", type=int, default=100, help="dinucleotide-shuffled replicates per interval")
    ap.add_argument("--det-reps", type=int, default=50, help="replicates per divergence level per model")
    ap.add_argument("--indel-frac", type=float, default=0.10,
                    help="fraction of simulated mutation events that are 1-nt indels in the indel model")
    ap.add_argument("--search-space", type=int, default=2500000,
                    help="fixed search space (nt) every E-value is rescaled to; should be >= the longest interval")
    ap.add_argument("--seed", type=int, default=20261117)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--blast-bin", default=None)
    ap.add_argument("--max-intron", type=int, default=1000000)
    ap.add_argument("--min-coverage", type=float, default=0.60)
    a = ap.parse_args()
    start = datetime.datetime.now()
    if a.blast_bin:
        os.environ["PATH"] = T.fix_path(a.blast_bin) + os.pathsep + os.environ["PATH"]
    for t in ("tblastn", "blastp", "makeblastdb", "blastdbcmd"):
        if not shutil.which(t):
            sys.exit("ERROR: %s not found (install NCBI BLAST+ or give --blast-bin)" % t)
    # check every input file up front: locating the intervals takes minutes, so fail before that, not after
    for lbl, p in (("--reference", a.reference), ("--genomes", a.genomes), ("--baits", a.baits),
                   ("--bait-dna", a.bait_dna)):
        if p and not os.path.exists(T.fix_path(p)):
            sys.exit("ERROR: %s file not found: %s" % (lbl, p))
    user_dna = load_bait_dna(T.fix_path(a.bait_dna)) if a.bait_dna else None
    if user_dna:
        print("Baits (validated coding DNA, translated here):")
        for b, v in user_dna.items():
            print("  %-28s %4d nt -> %4d aa" % (b, len(v["cds"]) + 3, len(v["protein"])))
        print()
    out = T.fix_path(a.out)
    dbdir = T.fix_path(a.db_dir) if a.db_dir else os.path.join(out, "blast_dbs")
    for d in (out, dbdir, os.path.join(out, "raw_tblastn")):
        os.makedirs(d, exist_ok=True)
    ref = T.fix_path(a.reference)

    # ---------------------------------------------------------------- reference and queries (TABLE1 method)
    prot, sym = T.load_reference(ref, out)
    queries, qacc = {}, {}
    for g in T.GENES:
        p = T.best_protein(g, prot, sym)
        if not p:
            sys.exit("ERROR: %s not in the reference annotation" % g)
        queries[g], qacc[g] = prot[p], p
    qfa = os.path.join(out, "INTERGENIC_queries.faa")
    with open(qfa, "w") as fh:
        for g in T.GENES:
            fh.write(">%s\n%s\n" % (g, queries[g]))
    qtag = T.md5(qfa)[:10]
    pdbdir = os.path.expanduser(T.fix_path(a.proteome_db_dir)) if a.proteome_db_dir else dbdir
    os.makedirs(pdbdir, exist_ok=True)
    pdb = T.build_proteome_db(prot, pdbdir)

    genomes = []
    for ln in open(T.fix_path(a.genomes), encoding="utf-8"):
        if ln.strip() and not ln.startswith("#"):
            f = [x.strip() for x in ln.rstrip("\n").split("\t")]
            acc, zp = "", f[3]
            if len(f) >= 5:
                acc, zp = (f[3], f[4]) if re.match(r"GC[AF]_\d+\.\d+$", f[3]) else (f[4], f[3])
            genomes.append(dict(sp=f[0], group=f[1], expect=f[2], acc=acc, zip=T.fix_path(zp)))
    wantlist = [x.strip() for x in a.species.split(",")] if a.species else None   # order is kept: it is the figure's
    want = set(wantlist) if wantlist else None
    # bait species are only needed when the baits are taken from the assemblies themselves
    baits_wanted = [] if (a.bait_dna or a.baits) else [x.strip() for x in a.bait_species.split(",")]
    todo = [g for g in genomes if want is None or g["sp"] in want or g["sp"] in baits_wanted]
    unknown = [s for s in (wantlist or []) if s not in {g["sp"] for g in genomes}]
    if unknown:
        sys.exit("ERROR: --species names not in %s: %s" % (os.path.basename(a.genomes), ", ".join(unknown)))

    # ---------------------------------------------------------------- locate the interval in each assembly
    print("Locating PLS3-SLC6A14 intervals (TABLE1 method)\n")
    iv, baitseq, baitdna, prov, status = {}, {}, {}, {}, {}
    for g in todo:
        sp = g["sp"]
        if not os.path.exists(g["zip"]):
            status[sp] = "SKIPPED - file not found"
            print("  %-28s %s" % (sp, status[sp]))
            continue
        try:
            db, prov[sp] = T.build_db(sp, g["zip"], dbdir)
        except Exception as e:
            status[sp] = "SKIPPED - %s" % str(e).splitlines()[0]
            print("  %-28s %s" % (sp, status[sp]))
            continue
        r = T.evaluate(sp, db, queries, qfa, qtag, pdb, sym, out, a)
        t2 = r.get("agtr2")
        if sp in baits_wanted:
            if not t2:
                sys.exit("ERROR: bait species %s has no AGTR2 model to take a bait from" % sp)
            baitseq[sp] = "".join(h["sseq"].replace("-", "").replace("*", "X")
                                  for h in sorted(t2["hsps"], key=lambda h: h["qs"]))
            baitdna[sp] = dna_of(db, t2["acc"], t2["lo"], t2["hi"], t2["strand"])
            print("  %-28s BAIT SOURCE  AGTR2 %d aa, locus %d bp" % (sp, len(baitseq[sp]), len(baitdna[sp])))
        info = r.get("interval")
        if not info or "len" not in info:
            status[sp] = ("no interval - PLS3 and SLC6A14 are not on one scaffold" if not info
                          else "interval " + info.get("note", "not read"))
            print("  %-28s %s" % (sp, status[sp]))
            continue
        # where the genome-wide AGTR2 model sits, and how far it is from this interval, so that a zero bar can
        # never be confused with absence from the genome (written to INTERGENIC.tsv)
        where, gap = "-", "-"
        if t2:
            where = "%s:%d-%d" % (t2["acc"], t2["lo"], t2["hi"])
            if t2["acc"] == info["acc"]:
                gap = 0 if info["lo"] <= t2["lo"] and t2["hi"] <= info["hi"] else \
                    (info["lo"] - t2["hi"] if t2["hi"] < info["lo"] else t2["lo"] - info["hi"])
            else:
                gap = "different scaffold"
        # Gene order and orientation of the flanks, compared with human (PLS3 then SLC6A14, both on one strand).
        # Recorded for every species and never used to include or exclude one.
        layout = flank_layout(r["flank"][T.FLANKS[0]], r["flank"][T.FLANKS[1]])
        iv[sp] = dict(db=db, acc=info["acc"], lo=info["lo"], hi=info["hi"], bp=info["len"],
                      n=info["n"], nrun=info["nrun"], inside=info["agtr2_inside"],
                      call=r["call"], where=where, gap=gap, layout=layout,
                      dna=dna_of(db, info["acc"], info["lo"], info["hi"]))
        status[sp] = "ok"
        print("  %-28s %s:%d-%d  %s bp, %d N (longest %d), AGTR2 call %s, genome-wide AGTR2 model %s (distance %s)"
              % (sp, info["acc"], info["lo"], info["hi"], format(info["len"], ","), info["n"], info["nrun"],
                 r["call"], where, gap))
        print("  %-28s flanks: %s" % ("", layout))
    missing = [s for s in baits_wanted if s not in baitseq]
    if missing:
        sys.exit("ERROR: bait species not available: %s" % ", ".join(missing))
    if not iv:
        sys.exit("ERROR: no interval could be read in any genome")

    # ---------------------------------------------------------------- baits, and the DNA each one's simulation uses
    if user_dna:
        baitseq = {b: v["protein"] for b, v in user_dna.items()}
        simdna = {b: v["cds"] for b, v in user_dna.items()}
        simsrc = {b: "the user-supplied coding DNA (stop codon removed)" for b in user_dna}
        baitinfo = {b: v["info"] for b, v in user_dna.items()}
    elif a.baits:
        bf = T.fix_path(a.baits)
        baitseq = {n: s for n, h, s in read_fasta(bf)}
        if not baitseq:
            sys.exit("ERROR: no sequences found in %s" % bf)
        simdna = {}
        simsrc = {b: "DNA reverse-translated from the bait protein, one fixed codon per residue" for b in baitseq}
        baitinfo = {b: "user-supplied protein in %s (%d aa, md5 %s)" % (os.path.basename(bf), len(s), md5s(s))
                    for b, s in baitseq.items()}
    else:
        simdna = dict(baitdna)
        simsrc = {b: "the AGTR2 locus DNA read from the %s assembly" % b for b in baitseq}
        baitinfo = {b: "extracted from the %s assembly by the TABLE1 method (%d aa, md5 %s)"
                       % (b, len(s), md5s(s)) for b, s in baitseq.items()}
    for b in baitseq:
        print("  bait %-28s %4d aa; simulation uses %s" % (b, len(baitseq[b]), simsrc[b]))

    # ---------------------------------------------------------------- scan, floor, detection limit
    lref = a.search_space                       # FIXED common search space, not dependent on the species in the run
    if max(v["bp"] for v in iv.values()) > lref:
        print("  NOTE: an interval is longer than --search-space; its E-values are rescaled DOWN (less strict)")
    print("\nScanning (tblastn, one sequence per call; E-values rescaled to a fixed %s bp search space; %d "
          "dinucleotide-shuffled replicates and 1 reversed copy per interval)" % (format(lref, ","), a.shuffles))
    real = scan(baitseq, {s: iv[s]["dna"] for s in iv}, a.threads, lref)
    allh = scan(baitseq, {s: iv[s]["dna"] for s in iv}, a.threads, lref, all_hsps=True)
    frag = {}
    for k, hs in allh.items():
        sig = [h for h in hs if h["evalue_c"] < EVAL_MAX]
        frag[k] = (len(sig), covered(sig))
    floor, fstat, pool = {}, {}, {}
    BATCH = 20                                  # shuffled replicates held in memory at once (each is its own call)
    for s in iv:
        rng = rng_for(a.seed, "floor:" + s)
        scores = {b: [] for b in baitseq}
        rv = {b: 0 for b in baitseq}
        for b0 in range(0, a.shuffles, BATCH):
            subs = {}
            for i in range(b0, min(a.shuffles, b0 + BATCH)):
                subs["shuf_%d" % i] = dinuc_shuffle(iv[s]["dna"], rng)
                if i == 0:
                    pool[s] = subs["shuf_0"]    # reused as background for the detection-limit simulation
            if b0 == 0:
                subs["reversed"] = iv[s]["dna"][::-1]
            sh = scan(baitseq, subs, a.threads, lref)
            for b in baitseq:
                scores[b] += [sh[(b, k)]["nident"] if (b, k) in sh else 0 for k in subs if k != "reversed"]
                if "reversed" in subs and (b, "reversed") in sh:
                    rv[b] = sh[(b, "reversed")]["nident"]
            del subs, sh
        floor[s], fstat[s] = {}, {}
        for b in baitseq:
            v, rvb = scores[b], rv[b]
            mu = sum(v) / len(v)
            sd = (sum((x - mu) ** 2 for x in v) / max(1, len(v) - 1)) ** 0.5
            # the observed maximum of a few shuffles underestimates the tail, so take the highest of the observed
            # maximum, a 3-SD upper bound, and the reversed real sequence. A score must beat THAT to count.
            floor[s][b] = int(round(max(max(v), mu + 3 * sd, rvb)))
            fstat[s][b] = dict(mu=mu, sd=sd, mx=max(v), nhit=sum(1 for x in v if x > 0), rev=rvb)
        print("  %-28s floor %s" % (s, ", ".join(
            "%s %d (shuffled mean %.1f, sd %.1f, max %d, %d/%d with a hit; reversed %d)"
            % (b.split("_")[0], floor[s][b], fstat[s][b]["mu"], fstat[s][b]["sd"], fstat[s][b]["mx"],
               fstat[s][b]["nhit"], a.shuffles, fstat[s][b]["rev"]) for b in baitseq)))

    print("\nDetection limit (%d replicates per level; bait coding DNA mutated and embedded in %s bp of shuffled "
          "interval sequence)" % (a.det_reps, format(BG_LEN, ",")))
    det, lim = {}, {}
    pool_names = sorted(pool)                   # fixed order, independent of the order species were processed
    for b in baitseq:
        srcdna = simdna.get(b) or backtranslate(baitseq[b])
        gl = max(floor[s][b] for s in floor)
        det[b], lim[b] = {}, {}
        for model in MODELS:
            rng = rng_for(a.seed, "detect:%s:%s" % (b, model))
            ifr = 0.0 if model == "substitutions" else a.indel_frac
            subs, key_of = {}, {}
            for d in DIVERGENCE:
                for r in range(a.det_reps):
                    bgsrc = pool[pool_names[r % len(pool_names)]]
                    st = rng.randrange(0, max(1, len(bgsrc) - BG_LEN))
                    bg = bgsrc[st:st + BG_LEN]
                    half = len(bg) // 2
                    k = "%s_%03d_%03d" % ("sub" if ifr == 0 else "ind", int(round(d * 1000)), r)
                    subs[k] = bg[:half] + mutate(srcdna, d, rng, ifr) + bg[half:]
                    key_of[(model, d, r)] = k
            sc = scan({b: baitseq[b]}, subs, a.threads, lref)
            del subs
            det[b][model] = []
            for d in DIVERGENCE:
                ms = [sc.get((b, key_of[(model, d, r)]), blank()) for r in range(a.det_reps)]
                hit = sum(1 for m in ms if detected(m, gl))
                det[b][model].append((d, a.det_reps, hit, statistics.median(m["nident"] for m in ms),
                                      statistics.median(m["bits"] for m in ms)))
            best = 0.0
            for d, n, hit, mn, mb in det[b][model]:
                if hit / n >= DETECT_RATE:
                    best = d
                else:
                    break
            lim[b][model] = best
            print("  %-28s %-22s detected in >= %.0f%% of replicates up to %.1f%% divergence (global floor %d)"
                  % (b, model, 100 * DETECT_RATE, 100 * best, gl))

    # ---------------------------------------------------------------- outputs
    # the figure follows the order given on the command line; without --species, the genome-list order
    order = [s for s in wantlist if s in iv] if wantlist else [g["sp"] for g in todo if g["sp"] in iv]
    baits = list(baitseq)
    PER_BAIT = ("identical residues", "bit score", "E-value", "E-value (common search space)", "% identity",
                "aligned aa", "noise floor", "shuffled mean", "shuffled SD", "shuffled max",
                "shuffled replicates with a hit", "reversed-sequence score", "significant HSPs",
                "bait residues covered by significant HSPs", "above floor")
    with open(os.path.join(out, "INTERGENIC.tsv"), "w") as fh:
        fh.write("species\tassembly accession\tscaffold\tinterval start\tinterval end\t"
                 "interval bp\tN in interval\tlongest N run\tAGTR2 in this interval\t"
                 "AGTR2 genome-wide call\tgenome-wide AGTR2 model\tdistance from interval (bp)\t"
                 + "\t".join("%s: %s" % (b, c) for b in baits for c in PER_BAIT)
                 + "\tPLS3 and SLC6A14 orientation vs human\n")    # last, so earlier column numbers are unchanged
        for s in order:
            v = iv[s]
            row = [s, T.accession(prov.get(s, "")), v["acc"], v["lo"], v["hi"], v["bp"], v["n"], v["nrun"],
                   v["inside"], v["call"], v["where"], v["gap"]]
            for b in baits:
                m = real.get((b, s), blank())
                fs = fstat[s][b]
                nf, cov = frag.get((b, s), (0, 0))
                row += [m["nident"], "%.0f" % m["bits"], fmt_e(m["evalue"]) if m["length"] else "-",
                        fmt_e(m["evalue_c"]) if m["length"] else "-", "%.1f" % m["pident"], m["length"],
                        floor[s][b], "%.1f" % fs["mu"], "%.1f" % fs["sd"], fs["mx"],
                        "%d/%d" % (fs["nhit"], a.shuffles), fs["rev"], nf, cov,
                        "yes" if detected(m, floor[s][b]) else "no"]
            row.append(v["layout"])
            fh.write("\t".join(map(str, row)) + "\n")
        for g in todo:
            if g["sp"] not in iv and g["sp"] in status:
                fh.write("%s\t%s\t-\t-\t-\t-\t-\t-\t%s%s\n" % (
                    g["sp"], T.accession(prov.get(g["sp"], "")), status[g["sp"]],
                    "\t-" * (4 + len(PER_BAIT) * len(baits))))

    with open(os.path.join(out, "INTERGENIC_detection_limit.tsv"), "w") as fh:
        fh.write("bait\tmodel\tdivergence from bait (%)\treplicates\tdetected\tdetection rate\t"
                 "median identical residues\tmedian bit score\n")
        for b in baits:
            for model in MODELS:
                for d, n, hit, mn, mb in det[b][model]:
                    fh.write("%s\t%s\t%.1f\t%d\t%d\t%.2f\t%.1f\t%.0f\n" % (b, model, 100 * d, n, hit, hit / n,
                                                                           mn, mb))

    # ---------------------------------------------------------------- controls
    L = ["CONTROLS"]
    # Everything below is about THIS interval only. A species counts as a control only if its AGTR2 lies
    # between the flanking genes; every other species is simply one whose interval was scanned.
    inside = lambda s: str(iv[s]["inside"]).startswith("yes")
    intact = [s for s in order if iv[s]["call"] == "FOUND" and inside(s)]
    remnant = [s for s in order if iv[s]["call"] == "FOUND_DISRUPTED" and inside(s)]
    gone = [s for s in order if s not in intact and s not in remnant]
    for name, group, need in (("INTACT  (intact AGTR2 lies in this interval; the scan must find it)", intact, True),
                              ("REMNANT (an AGTR2 pseudogene lies in this interval; the scan must still find it)",
                               remnant, True)):
        L.append("  " + name)
        if not group:
            L.append("      none in this run" + ("   <-- WITHOUT THIS CONTROL A NEGATIVE MEANS NOTHING"
                                                 if "REMNANT" in name else ""))
        for s in group:
            hit = {b: detected(real.get((b, s), blank()), floor[s][b]) for b in baits}
            L.append("      %-28s %s  %s" % (s, ", ".join("%s %d (floor %d)" % (b.split("_")[0],
                     real.get((b, s), blank())["nident"], floor[s][b]) for b in baits),
                     "PASS" if any(hit.values()) == need else "FAIL"))
    L.append("  SCANNED, NO AGTR2 IN THE INTERVAL (genome-wide AGTR2 model, if any, and its distance)")
    for s in gone:
        above = [b for b in baits if detected(real.get((b, s), blank()), floor[s][b])]
        L.append("      %-28s %s  %s  [AGTR2 %s, model %s, distance %s]" % (
            s, ", ".join("%s %d (floor %d)" % (b.split("_")[0], real.get((b, s), blank())["nident"], floor[s][b])
                         for b in baits),
            "no remnant above floor" if not above else "REMNANT DETECTED by " + ", ".join(above),
            iv[s]["call"], iv[s]["where"], iv[s]["gap"]))
    L.append("  DETECTION LIMIT (what a negative excludes; >= %.0f%% of %d replicates detected)"
             % (100 * DETECT_RATE, a.det_reps))
    for b in baits:
        for model in MODELS:
            L.append("      %-28s %-22s a remnant up to %.1f%% diverged from this bait would have been detected"
                     % (b, model, 100 * lim[b][model]))
    L.append("  FLANK ORIENTATION (human: PLS3 then SLC6A14, same strand; recorded, not used to select species)")
    for s in order:
        L.append("      %-28s %s" % (s, iv[s]["layout"]))
    L.append("  ASSEMBLY GAPS (an absence inside a gap would not count)")
    for s in order:
        L.append("      %-28s %s bp interval, %d N, longest run %d" % (s, format(iv[s]["bp"], ","), iv[s]["n"],
                                                                       iv[s]["nrun"]))
    txt = "\n".join(L)
    print("\n" + txt)
    open(os.path.join(out, "INTERGENIC_controls.txt"), "w").write(txt + "\n")

    # ---------------------------------------------------------------- methods + log
    tver = T.run(["tblastn", "-version"]).splitlines()[0]
    gl = {b: max(floor[s][b] for s in floor) for b in baits}
    meth = (
        "METHODS (intergenic scan)\nGenerated by INTERGENIC.py from this run.\n\n"
        "The PLS3-SLC6A14 intergenic region was located in each assembly without using its annotation: the human "
        "RefSeq proteins PLS3 (%s) and SLC6A14 (%s) were searched with tblastn (%s), hits were chained into "
        "collinear gene models, and orthology was assigned by reciprocal best hit against the complete human "
        "proteome. Where both flanking orthologues lay on one scaffold, the DNA between them was read directly "
        "from the assembly, and its length, total N content and longest run of N recorded. The strand and order "
        "of the two flanking genes were compared with human, where PLS3 precedes SLC6A14 on the same strand; this "
        "was recorded for every species and not used to select species (differing from human in this run: %s).\n\n"
        "Baits.\n%s\nEach bait was searched against each interval with tblastn (protein against translated DNA), "
        "which retains sensitivity to diverged remnants that nucleotide comparison loses. The score plotted is the "
        "number of identical amino acids in the best-scoring alignment (one HSP per bait and interval); bit "
        "scores, E-values, alignment lengths, and the number of significant HSPs and the bait residues they cover "
        "together (to capture a remnant fragmented by frameshifts) are in INTERGENIC.tsv.\n\n"
        "E-values. Every sequence (each interval, each shuffled or reversed replicate, each simulated remnant) "
        "was searched in its own tblastn call, because BLAST+ treats several sequences supplied together as one "
        "database, which would make every E-value, and which weak alignments are reported at all, depend on what "
        "else was searched. BLAST therefore computed each E-value on that sequence's own length (alignments "
        "reported up to E = 10). For the significance test each E-value was rescaled to a fixed search space of "
        "%s bp, longer than any interval, by multiplying it by (%s / sequence length), so that every sequence "
        "meets the same threshold.\n\n"
        "Criterion for a remnant. A hit was counted as a remnant only if it both exceeded the noise floor defined "
        "below AND had a rescaled E < %g; either test on its own admits chance alignments in a long interval. The "
        "noise floor was measured rather than assumed: each interval was shuffled %d times preserving its "
        "dinucleotide composition (Altschul and Erickson 1985) and was also scanned in reverse orientation without "
        "complementing (real sequence, with its repeats and low-complexity tracts, but no coding sense). The "
        "floor is the greatest of the highest shuffled score, the mean plus three standard deviations of the "
        "shuffled scores, and the reversed-sequence score (highest per-interval floor: %s). Per-interval values "
        "are in INTERGENIC.tsv.\n\n"
        "Detection limit. Each bait's coding sequence was mutated at %s of sites under two models: substitutions "
        "only, and substitutions with %.0f%% of events being 1-nt insertions or deletions (frameshifts). Each "
        "mutated sequence was embedded in %s bp of dinucleotide-shuffled interval sequence and put through the "
        "same scan and criterion, %d replicates per rate and model. The detection limit is the highest divergence "
        "at which at least %.0f%% of replicates were detected, every lower rate also meeting that standard: %s. "
        "The simulation used: %s.\n\n"
        "Controls. Species whose AGTR2 is intact and species whose AGTR2 is a pseudogene were both required to "
        "meet the criterion; the pseudogene species establish that the scan detects decayed sequence, without "
        "which a negative result would be uninterpretable.\n\n"
        "Reproducibility. Master random seed %d. Each interval's shuffles draw from their own random stream, "
        "derived from the master seed and the interval's name, so an interval's noise floor does not depend on "
        "which other species are included in a run; with one sequence per search, neither do its alignment "
        "scores or E-values. The highest per-interval floor, and the detection limit (which uses that floor, "
        "with shuffled background drawn from the intervals in the run), do depend on the set of intervals "
        "analysed.\n" % (
            qacc["PLS3"], qacc["SLC6A14"], tver,
            ", ".join(s for s in order if iv[s]["layout"].startswith("REARRANGED")) or "none",
            "\n".join("  %s: %s" % (b, baitinfo.get(b, "source not recorded")) for b in baits),
            format(lref, ","), format(lref, ","),
            EVAL_MAX, a.shuffles,
            ", ".join("%s %d identical residues" % (b, gl[b]) for b in baits),
            ", ".join("%g%%" % (100 * d) for d in DIVERGENCE[1:]), 100 * a.indel_frac, format(BG_LEN, ","),
            a.det_reps, 100 * DETECT_RATE,
            "; ".join("%s: %s %.1f%%" % (b, m, 100 * lim[b][m]) for b in baits for m in MODELS),
            "; ".join("%s, %s" % (b, simsrc[b]) for b in baits),
            a.seed))
    open(os.path.join(out, "INTERGENIC_methods.txt"), "w").write(meth)
    with open(os.path.join(out, "INTERGENIC_run_log.txt"), "w") as fh:
        fh.write("INTERGENIC.py md5 %s\nTABLE1.py md5 %s (%s)\nstarted %s finished %s\n%s\n" % (
            T.md5(os.path.abspath(__file__)), T.md5(_T1), _T1,
            start.isoformat(timespec="seconds"), datetime.datetime.now().isoformat(timespec="seconds"), tver))
        fh.write("command: %s\nseed %d, shuffles %d, detection replicates %d, indel fraction %g, "
                 "search space %d nt, one sequence per tblastn call\n" % (
                     " ".join(sys.argv), a.seed, a.shuffles, a.det_reps, a.indel_frac, a.search_space))
        if a.bait_dna:
            fh.write("bait DNA file md5 %s (%s)\n" % (T.md5(T.fix_path(a.bait_dna)), a.bait_dna))
        for b in baits:
            fh.write("bait %s: %s\n" % (b, baitinfo.get(b, "-")))
        fh.write("\n")
        for s in order:
            fh.write("%-28s %s %s:%d-%d\n" % (s, T.accession(prov.get(s, "")), iv[s]["acc"], iv[s]["lo"], iv[s]["hi"]))
        fh.write("\n" + txt + "\n")

    # ---------------------------------------------------------------- figure
    try:
        figure(out, order, baits, iv, real, floor, [g for g in genomes])
    except ImportError:
        print("\n(matplotlib not installed - figure skipped; INTERGENIC.tsv has the numbers)")
    print("\nResults in %s: INTERGENIC.tsv, INTERGENIC_controls.txt, INTERGENIC_methods.txt, "
          "INTERGENIC_detection_limit.tsv, INTERGENIC_run_log.txt, INTERGENIC_scan.png/.pdf" % out)


DARKRED = "#8B1A1A"
BARCOL = ["#2E7DF7", "#FFD21E", "#21918c", "#e6550d"]


def figure(out, order, baits, iv, real, floor, genomes):
    """The published figure: grouped bars, one group per species, one bar per bait, value labels, a dashed
    noise-floor line, and the Chiroptera / Aves split. Species appear in the order given on the command line."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cls = {g["sp"]: ("Aves" if g["group"] in ("Hummingbirds", "Other birds") else "Chiroptera") for g in genomes}
    n, nb = len(order), max(1, len(baits))
    w = 0.74 / nb
    fig, ax = plt.subplots(figsize=(max(9.5, 1.45 * n + 2.5), 6.6))

    allys = []
    for j, b in enumerate(baits):
        xs = [i + (j - (nb - 1) / 2) * w for i in range(n)]
        ys = [real.get((b, s), blank())["nident"] for s in order]
        allys += ys
        ax.bar(xs, ys, width=w, color=BARCOL[j % len(BARCOL)], edgecolor="black", linewidth=0.8,
               label="$\\it{%s}$ bait" % b.replace("_", "\\ "), zorder=3)
    top = max(allys + [10])
    ymax = 50 * (int(top * 1.12 / 50) + 1)
    for j, b in enumerate(baits):
        xs = [i + (j - (nb - 1) / 2) * w for i in range(n)]
        for x, y in zip(xs, [real.get((b, s), blank())["nident"] for s in order]):
            ax.text(x, y + ymax * 0.012, str(y), ha="center", va="bottom", fontsize=8.5, color="#333333", zorder=4)

    # the line is the HIGHEST per-interval floor; each interval's own floor is in INTERGENIC.tsv
    gl = max(max(floor[s].values()) for s in order) if order else 0
    ax.axhline(gl, ls="--", color="#C00000", lw=1.4, zorder=2)
    ax.text(n - 0.45, gl + ymax * 0.012, "Noise floor (highest interval)", color="#C00000", fontsize=9,
            style="italic", va="bottom", ha="right", zorder=4)

    first_bird = next((i for i, s in enumerate(order) if cls.get(s) == "Aves"), None)
    if first_bird:
        ax.axvline(first_bird - 0.5, color="#BBBBBB", ls=":", lw=1.3, zorder=1)
        ax.text((first_bird - 1) / 2, -0.165, "Chiroptera", transform=ax.get_xaxis_transform(),
                ha="center", fontsize=10.5, fontweight="bold", color=DARKRED)
        ax.text((first_bird + n - 1) / 2, -0.165, "Aves", transform=ax.get_xaxis_transform(),
                ha="center", fontsize=10.5, fontweight="bold", color=DARKRED)

    ax.set_xticks(range(n))
    ax.set_xticklabels(["%s. %s" % (s.split("_")[0][0], s.split("_", 1)[1].replace("_", " ")) for s in order],
                       fontsize=10.5, fontweight="bold", fontstyle="italic")
    ax.set_ylim(0, ymax)
    ax.set_xlim(-0.65, n - 0.35)
    ax.set_ylabel("Identical amino acids\n(best tblastn alignment)",
                  fontsize=11, fontweight="bold", color=DARKRED)
    ax.set_title("AGTR2 Intergenic Dual-Bait Scan", fontsize=14, fontweight="bold", color=DARKRED, pad=16)
    ax.grid(axis="y", ls="--", alpha=0.45, zorder=0)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(frameon=False, fontsize=10, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "INTERGENIC_scan.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(out, "INTERGENIC_scan.pdf"), bbox_inches="tight")


if __name__ == "__main__":
    main()
