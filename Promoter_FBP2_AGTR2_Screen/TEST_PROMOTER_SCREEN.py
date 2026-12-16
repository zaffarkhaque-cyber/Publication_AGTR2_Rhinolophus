#!/usr/bin/env python3
"""Self-test for PROMOTER_SCREEN.py. Runs in about a second and needs no BLAST and no genomes.

It checks the parts that decide the result and the part that writes it out. The reporting step is
included deliberately: it runs at the very end of a long search, so a fault there costs the whole
run. Everything here is synthetic; it tests the code, not the biology.

    python3 TEST_PROMOTER_SCREEN.py
"""

import datetime
import io
import importlib.util
import os
import random
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


P = load("PROMOTER_SCREEN", os.path.join(HERE, "PROMOTER_SCREEN.py"))
T = load("TABLE1", os.path.join(HERE, "..", "TABLE1", "TABLE1.py"))

FAIL = []


def check(name, cond, detail=""):
    print("  %-62s %s%s" % (name, "ok" if cond else "FAIL", "" if cond else "   " + detail))
    if not cond:
        FAIL.append(name)


REAL_HEADERS = [
    (">GCF_014176215.1_ncbiRefSeq_XM_016159011.2 range=NW_023416312.1:70843053-70844052 "
     "5'pad=0 3'pad=0 strand=+ repeatMasking=none", "GCF_014176215.1", "NW_023416312.1",
     70843053, 70844052, 1000, "+", "XM_016159011.2"),
    (">GCF_020740795.1_ncbiRefSeq_XM_051643371.1 range=NC_067312.1:47351598-47352227 "
     "5'pad=0 3'pad=0 strand=+ repeatMasking=none", "GCF_020740795.1", "NC_067312.1",
     47351598, 47352227, 630, "+", "XM_051643371.1"),
    (">GCF_020740795.1_ncbiRefSeq_XM_051630604.1 range=NC_067293.1:3727313-3728312 "
     "5'pad=0 3'pad=0 strand=- repeatMasking=none", "GCF_020740795.1", "NC_067293.1",
     3727313, 3728312, 1000, "-", "XM_051630604.1"),
]


def test_headers():
    print("\n1. UCSC headers - the provenance the whole analysis rests on")
    for h, asm, scaf, lo, hi, span, strand, tx in REAL_HEADERS:
        u = P.ucsc_range(h[1:])
        ok = (u and u["assembly"] == asm and u["scaffold"] == scaf and u["lo"] == lo
              and u["hi"] == hi and u["span"] == span and u["strand"] == strand
              and u["transcript"] == tx)
        check("parses %s %s:%d-%d (%s)" % (tx, scaf, lo, hi, strand), ok, repr(u))
    check("a header with no range= yields None", P.ucsc_range("just a label") is None)
    # regression: a header carrying a label in front of the UCSC text must still give the
    # assembly. When it did not, the figure drew the wrong query for one whole panel.
    pre = P.ucsc_range("MyLabel stuff | UCSC header: GCF_014176215.1_ncbiRefSeq_XM_016159011.2 "
                       "range=NW_023416312.1:70843053-70844052 strand=+ repeatMasking=none")
    check("assembly is found even when the header carries a label first",
          pre and pre["assembly"] == "GCF_014176215.1" and pre["span"] == 1000, repr(pre))

    # regression: the two real Hipposideros armiger headers. The AGTR2 model is served from
    # ncbiRefSeqPredicted, not ncbiRefSeq, because the gene is pseudogenised and has no curated
    # model. A pattern that demanded 'ncbiRefSeq_' lost the transcript for precisely the genes this
    # study is about, and recorded '-' in the provenance table where an accession belongs.
    pred = P.ucsc_range("GCA_001890085.1_ncbiRefSeqPredicted_XM_019634537.1 "
                        "range=JXIK01001719.1:101127-102126 5'pad=0 3'pad=0 strand=- "
                        "repeatMasking=none")
    check("a predicted-track transcript is read, not dropped",
          pred and pred["transcript"] == "XM_019634537.1"
          and pred["track"] == "ncbiRefSeqPredicted" and pred["span"] == 1000, repr(pred))
    cur = P.ucsc_range("GCA_001890085.1_ncbiRefSeq_XM_019668783.1 "
                       "range=JXIK01000540.1:182007-183006 5'pad=0 3'pad=0 strand=- "
                       "repeatMasking=none")
    check("a curated-track transcript still reads, and the track is recorded as such",
          cur and cur["transcript"] == "XM_019668783.1" and cur["track"] == "ncbiRefSeq"
          and cur["span"] == 1000, repr(cur))

    # GCA/GCF pairing. UCSC serves the GenBank copy of the Hipposideros armiger assembly while the
    # genome list names the RefSeq copy. Without this the self-hit control - the one check that a
    # query came from the genome it names - silently skips those queries.
    check("the GenBank and RefSeq copies of one submission share a core",
          P.assembly_core("GCA_001890085.1") == P.assembly_core("GCF_001890085.2") == "001890085")
    check("two different assemblies do not share a core",
          P.assembly_core("GCF_014176215.1") != P.assembly_core("GCF_020740795.1"))
    check("a missing or malformed accession yields no core, never a false match",
          P.assembly_core("-") == "" and P.assembly_core(None) == ""
          and P.assembly_core("001890085.1") == "")


def test_reading(tmp):
    print("\n2. Reading a query, and the guards that stop a bad one being searched")
    good = os.path.join(tmp, "good.fna")
    P.write_fasta(good, "x", "ACGT" * 50)
    h, s = P.read_one_fasta(good)
    check("reads a clean sequence", s == "ACGT" * 50 and len(s) == 200)

    amb = os.path.join(tmp, "amb.fna")
    io.open(amb, "w").write(">x\nACGTNACGT\n")
    rc = run_exits(P.read_one_fasta, amb)
    check("refuses a sequence containing N", rc)

    two = os.path.join(tmp, "two.fna")
    io.open(two, "w").write(">a\nACGT\n>b\nACGT\n")
    check("refuses a file with two sequences", run_exits(P.read_one_fasta, two))

    low = os.path.join(tmp, "low.fna")
    io.open(low, "w").write(">x\nacgtacgt\n")
    _, s = P.read_one_fasta(low)
    check("upper-cases lowercase input (UCSC returns lowercase)", s == "ACGTACGT")


def run_exits(fn, *args):
    try:
        fn(*args)
    except SystemExit:
        return True
    except Exception:
        return False
    return False


def test_shuffle():
    print("\n3. Dinucleotide shuffle - the null the detection threshold is built on")
    rng = random.Random(1)
    seq = "".join(rng.choice("ACGT") for _ in range(1000))

    def dinucs(s):
        d = {}
        for a, b in zip(s, s[1:]):
            d[a + b] = d.get(a + b, 0) + 1
        return d

    same_len = same_di = same_mono = True
    moved = 0
    for i in range(20):
        sh, how = P.dinuc_shuffle(seq, random.Random(100 + i))
        if len(sh) != len(seq):
            same_len = False
        if dinucs(sh) != dinucs(seq):
            same_di = False
        if sorted(sh) != sorted(seq):
            same_mono = False
        if how != "dinucleotide-preserving":
            same_di = False
        if sh != seq:
            moved += 1
    check("length preserved over 20 shuffles", same_len)
    check("base composition preserved", same_mono)
    check("dinucleotide composition preserved exactly", same_di)
    check("the shuffle actually rearranges the sequence", moved >= 19, "%d of 20 differed" % moved)

    a, _ = P.dinuc_shuffle(seq, random.Random(7))
    b, _ = P.dinuc_shuffle(seq, random.Random(7))
    check("same seed gives the same shuffle (reproducible floors)", a == b)

    gc = "GCGCGCGCGC" * 50
    sh, _ = P.dinuc_shuffle(gc, random.Random(3))
    check("a low-complexity query still shuffles to the same composition",
          sorted(sh) == sorted(gc))


def test_intervals():
    print("\n4. Interval merging and locus grouping")
    check("merges overlapping", P.merge_intervals([(1, 10), (5, 20)]) == [(1, 20)])
    check("merges abutting", P.merge_intervals([(1, 10), (11, 20)]) == [(1, 20)])
    check("keeps a gap", P.merge_intervals([(1, 10), (20, 30)]) == [(1, 10), (20, 30)])
    check("empty stays empty", P.merge_intervals([]) == [])

    def hsp(acc, slo, shi, qs, qe, bits, ev=1e-30, pid=80.0):
        return dict(acc=acc, s_lo=slo, s_hi=shi, qs=qs, qe=qe, bits=bits, evalue=ev,
                    pid=pid, alen=qe - qs + 1, strand="+")

    hs = [hsp("chr1", 1000, 1300, 1, 301, 300),
          hsp("chr1", 2000, 2300, 320, 620, 280),
          hsp("chr1", 900000, 900300, 1, 301, 250),
          hsp("chr2", 500, 800, 1, 301, 200)]
    loci = P.group_loci(hs, P.LOCUS_WINDOW)
    check("two nearby alignments become one locus", len(loci) == 3, "got %d" % len(loci))
    best = loci[0]
    check("best locus is the highest summed bits", abs(best["bits"] - 580.0) < 1e-6)
    check("best locus spans both alignments", best["lo"] == 1000 and best["hi"] == 2300)
    check("aligned bases sum the query coverage", best["aligned"] == 602,
          "got %d" % best["aligned"])

    overlap = [hsp("chr1", 1000, 1300, 1, 300, 300), hsp("chr1", 1100, 1400, 200, 500, 290)]
    lo2 = P.group_loci(overlap, P.LOCUS_WINDOW)
    check("overlapping query ranges are not double-counted", lo2[0]["aligned"] == 500,
          "got %d" % lo2[0]["aligned"])

    weak = [hsp("chr1", 1000, 1050, 1, 51, 40, ev=1.0)]
    check("an alignment failing E is dropped", P.group_loci(weak, P.LOCUS_WINDOW) == [])
    short = [hsp("chr1", 1000, 1050, 1, 51, 40, ev=1e-30)]
    check("an alignment shorter than %d bp is dropped" % P.MIN_ALIGNED,
          P.group_loci(short, P.LOCUS_WINDOW) == [])


def test_parse():
    print("\n5. BLAST output parsing")
    txt = ("q\tNC_1\t1\t300\t5000\t5299\t1e-50\t400\t88.5\t300\n"
           "q\tNC_1\t1\t300\t9299\t9000\t1e-40\t350\t85.0\t300\n"
           "garbage line\n")
    rows = P.parse_blastn(txt)
    check("two alignments parsed, junk ignored", len(rows) == 2)
    check("plus strand read correctly", rows[0]["strand"] == "+" and rows[0]["s_lo"] == 5000)
    check("minus strand normalised lo<hi", rows[1]["strand"] == "-"
          and rows[1]["s_lo"] == 9000 and rows[1]["s_hi"] == 9299)


def test_report(tmp):
    print("\n6. The reporting step - runs at the end of a long search, so it must not fail")
    out = os.path.join(tmp, "results")
    os.makedirs(os.path.join(out, "raw_blastn"), exist_ok=True)

    genomes = os.path.join(tmp, "genomes.tsv")
    io.open(genomes, "w", newline="\n").write(
        "# test\n"
        "Rousettus_aegyptiacus\tOther bats\tyes\tGCF_014176215.1\t/nowhere/r.zip\n"
        "Rhinolophus_sinicus\tRhinolophus\tno\tGCF_057876585.1\t/nowhere/s.zip\n"
        "Apus_apus\tOther birds\tyes\tGCF_020740795.1\t/nowhere/a.zip\n")

    rng = random.Random(5)
    queries = []
    for label, gene, hdr, ln in [
            ("AGTR2_promoter_Rousettus_aegyptiacus", "AGTR2", REAL_HEADERS[0][0][1:], 1000),
            ("FBP2_promoter_Apus_apus", "FBP2", REAL_HEADERS[1][0][1:], 630)]:
        seq = "".join(rng.choice("ACGT") for _ in range(ln))
        path = os.path.join(tmp, label + ".fna")
        P.write_fasta(path, hdr, seq)
        queries.append(dict(label=label, gene=gene, path=path, header=hdr, seq=seq, len=ln,
                            md5=T.md5(path), ucsc=P.ucsc_range(hdr),
                            gc=100.0 * sum(seq.count(c) for c in "GC") / ln))

    order = ["Rousettus_aegyptiacus", "Rhinolophus_sinicus", "Apus_apus"]
    byname = {"Rousettus_aegyptiacus": dict(sp="Rousettus_aegyptiacus", group="Other bats",
                                            acc="GCF_014176215.1", zip="x"),
              "Rhinolophus_sinicus": dict(sp="Rhinolophus_sinicus", group="Rhinolophus",
                                          acc="GCF_057876585.1", zip="x"),
              "Apus_apus": dict(sp="Apus_apus", group="Other birds",
                                acc="GCF_020740795.1", zip="x")}

    def locus(acc, lo, hi, aligned, pid, bits, cov, n=1):
        return dict(acc=acc, strand="+", lo=lo, hi=hi, bits=bits, best_e=1e-40,
                    aligned=aligned, cov=cov, n=n, pid=pid)

    rows = []
    # self-hits, which the control must pass
    rows.append(dict(sp="Rousettus_aegyptiacus", group="Other bats", acc="GCF_014176215.1",
                     q=queries[0], detected=True,
                     best=locus("NW_023416312.1", 70843053, 70844052, 1000, 100.0, 1800.0,
                                [(1, 1000)]),
                     floor=40.0, floor_note="10 shuffles, best 40.0, mean 20.0, SD 5.0",
                     region="NW_023416312.1:70833053-70854052", note=""))
    rows.append(dict(sp="Apus_apus", group="Other birds", acc="GCF_020740795.1",
                     q=queries[1], detected=True,
                     best=locus("NC_067312.1", 47351598, 47352227, 630, 100.0, 1100.0,
                                [(1, 630)]),
                     floor=38.0, floor_note="10 shuffles, best 38.0, mean 19.0, SD 4.0",
                     region="NC_067312.1:47341598-47362227", note=""))
    # a partial hit, a not-detected-with-floor, and a nothing-at-all
    rows.append(dict(sp="Rhinolophus_sinicus", group="Rhinolophus", acc="GCF_057876585.1",
                     q=queries[1], detected=True,
                     best=locus("NC_142516.1", 100, 900, 480, 77.4, 520.0, [(50, 300), (310, 538)], n=2),
                     floor=61.0, floor_note="10 shuffles, best 61.0, mean 30.0, SD 8.0",
                     region="NC_142516.1:1-10900", note=""))
    rows.append(dict(sp="Rhinolophus_sinicus", group="Rhinolophus", acc="GCF_057876585.1",
                     q=queries[0], detected=False,
                     best=locus("NC_142516.1", 5000, 5150, 120, 71.0, 58.0, [(1, 120)]),
                     floor=77.0, floor_note="10 shuffles, best 77.0, mean 41.0, SD 12.0",
                     region="NC_142516.1:1-15150",
                     note="best locus did not beat the noise floor"))
    rows.append(dict(sp="Apus_apus", group="Other birds", acc="GCF_020740795.1",
                     q=queries[0], detected=False, best=None, floor=0.0,
                     floor_note="not computed - nothing to compare",
                     note="no alignment reached E < 1e-05 over >= 100 bp"))
    rows.append(dict(sp="Rousettus_aegyptiacus", group="Other bats", acc="GCF_014176215.1",
                     q=queries[1], detected=False, best=None, floor=0.0,
                     floor_note="not computed - nothing to compare",
                     note="no alignment reached E < 1e-05 over >= 100 bp"))

    for r in rows:
        if r["best"]:
            io.open(os.path.join(out, "raw_blastn", "%s.%s.tsv" % (r["sp"], r["q"]["label"])),
                    "w", newline="\n").write(
                "%s\t%s\t1\t300\t%d\t%d\t1e-40\t%0.1f\t%0.1f\t300\n"
                % (r["q"]["label"], r["best"]["acc"], r["best"]["lo"], r["best"]["lo"] + 299,
                   r["best"]["bits"], r["best"]["pid"])
                + "%s\tOTHER_SCAFFOLD\t1\t150\t10\t159\t1e-08\t60.0\t70.0\t150\n" % r["q"]["label"])

    class A(object):
        pass
    a = A()
    a.out, a.task, a.shuffles = out, "blastn", 10
    a.genomes, a.table1 = genomes, os.path.join(HERE, "..", "TABLE1", "TABLE1.py")

    P.report(a, T, queries, order, byname, rows, [], datetime.datetime.now(), lambda p: p)

    # SCREEN_queries.tsv gained an 'annotation track' column, so that a window taken from a
    # predicted gene model is on the record as predicted rather than curated.
    expected = {"SCREEN.tsv": 22, "SCREEN_queries.tsv": 13, "SCREEN_hsps.tsv": 13}
    for name, ncol in expected.items():
        path = os.path.join(out, name)
        if not os.path.exists(path):
            check("%s written" % name, False)
            continue
        lines = [l for l in io.open(path, encoding="utf-8").read().splitlines() if l]
        widths = set(len(l.split("\t")) for l in lines)
        check("%-22s %d columns, %d rows, all rows the same width"
              % (name, ncol, len(lines) - 1),
              widths == {ncol}, "widths seen: %s" % sorted(widths))
    for name in ("SCREEN_controls.txt", "SCREEN_methods.txt", "SCREEN_run_log.txt"):
        path = os.path.join(out, name)
        check("%-22s written and not empty" % name,
              os.path.exists(path) and os.path.getsize(path) > 200)

    tsv = io.open(os.path.join(out, "SCREEN.tsv"), encoding="utf-8").read()
    check("a not-detected row is written, not skipped", tsv.count("\tno\t") >= 3)
    check("'% of query aligned' is computed", "76.2" in tsv or "100.0" in tsv)
    check("query bases aligned are recorded as intervals", "50-300,310-538" in tsv)

    ctl = io.open(os.path.join(out, "SCREEN_controls.txt"), encoding="utf-8").read()
    check("self-hit control present and passing", "PASS - every query recovered itself" in ctl)
    check("controls state the differing query lengths", "630 bp" in ctl and "1000 bp" in ctl)
    check("controls explain the repeat column", "query bases aligned" in ctl)
    check("controls state the search was symmetric", "SYMMETRY" in ctl)

    meth = io.open(os.path.join(out, "SCREEN_methods.txt"), encoding="utf-8").read()
    check("methods name every query with its md5",
          all(q["md5"] in meth for q in queries))
    check("methods carry the UCSC transcripts", "XM_016159011.2" in meth)
    check("methods say promoters were not derived computationally",
          "not derived computationally" in meth)
    check("methods do NOT claim a TSS or ATG anchor",
          "transcription start" not in meth.lower() and "start codon" not in meth.lower())

    log = io.open(os.path.join(out, "SCREEN_run_log.txt"), encoding="utf-8").read()
    check("run log records the script md5", "PROMOTER_SCREEN.py md5" in log)
    check("run log records the genome-list content md5", "content md5" in log)
    check("run log reproduces each query's UCSC header", "repeatMasking=none" in log)


def main():
    tmp = tempfile.mkdtemp(prefix="screen_test_")
    try:
        test_headers()
        test_reading(tmp)
        test_shuffle()
        test_intervals()
        test_parse()
        test_report(tmp)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("\n" + "=" * 70)
    if FAIL:
        print("FAILED %d check(s):" % len(FAIL))
        for f in FAIL:
            print("   %s" % f)
        sys.exit(1)
    print("ALL CHECKS PASSED - PROMOTER_SCREEN.py is safe to run against the genomes")


if __name__ == "__main__":
    main()
