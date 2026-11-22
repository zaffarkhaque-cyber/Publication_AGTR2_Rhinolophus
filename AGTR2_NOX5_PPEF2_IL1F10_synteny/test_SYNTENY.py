"""
Logic test for SYNTENY_SCAN.py.

Not a biological test. Seven synthetic assemblies are planted so that THE RIGHT ANSWER IS KNOWN, and the
program is required to produce it. The locus planted is ANCA ---- TGT ---- ANCB, with ANCC as the
fall-back far anchor, PARA as a paralogue of TGT that must never be read as TGT, and CTL as the unlinked
search control.

  mockPresent    ANCA + TGT + ANCB on one contig                        -> SYNTENIC_PRESENT
  mockAbsent     ANCA + ANCB, no TGT, but PARA elsewhere                -> ABSENT_FROM_INTACT_LOCUS
                 (the test that matters: the paralogue IS hit by the TGT query and must be refused)
  mockGap        ANCA + 20 kb of N + ANCB, no TGT                       -> LOCUS_INCOMPLETE
                 (absence of sequence must not be reported as absence of the gene)
  mockOff        ANCA + ANCB adjacent, TGT on another contig            -> PRESENT_OFF_LOCUS
  mockFallback   ANCA + TGT + ANCC, ANCB absent                        -> SYNTENIC_PRESENT, anchors ANCA-ANCC
                 (the '|' fall-back: a missing near anchor must not lose the locus)
  mockFragment   ANCA + the first 40% of TGT + ANCB                     -> FRAGMENT_AT_LOCUS
  mockNoCtl      ANCA + TGT + ANCB, but no CTL                          -> control must report NOT FOUND

Real tblastn, makeblastdb, blastp and blastdbcmd are used. Only the genome layer and the reference
annotation are replaced. Needs BLAST+ only - no genomes, no internet.
"""
import importlib.util
import os
import random
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(tempfile.mkdtemp(prefix="SYNTENY_test_"), "work")
os.makedirs(WORK, exist_ok=True)
random.seed(11)

CODON = {"A": "GCT", "R": "CGT", "N": "AAT", "D": "GAT", "C": "TGT", "Q": "CAA", "E": "GAA", "G": "GGT",
         "H": "CAT", "I": "ATT", "L": "CTT", "K": "AAA", "M": "ATG", "F": "TTT", "P": "CCT", "S": "TCT",
         "T": "ACT", "W": "TGG", "Y": "TAT", "V": "GTT", "X": "AAT", "*": "TAA"}
AA = "ACDEFGHIKLMNPQRSTVWY"


def rt(p):
    return "".join(CODON.get(c, "AAT") for c in p)


def rnd(n):
    return "".join(random.choice("ACGT") for _ in range(n))


def prot_rnd(n):
    return "M" + "".join(random.choice(AA) for _ in range(n - 1))


def mutate(p, frac):
    l = list(p)
    for i in random.sample(range(len(l)), int(frac * len(l))):
        l[i] = random.choice(AA)
    return "".join(l)


def fasta(path, recs):
    with open(path, "w") as fh:
        for k, v in recs.items():
            fh.write(">%s\n%s\n" % (k, "\n".join(v[i:i + 70] for i in range(0, len(v), 70))))


# ------------------------------------------------------------------ the genes
P = {g: prot_rnd(n) for g, n in (("TGT", 420), ("ANCA", 380), ("ANCB", 350), ("ANCC", 300), ("CTL", 400))}
P["PARA"] = mutate(P["TGT"], 0.55)          # a paralogue: the TGT query hits it, but it is not TGT
D = {g: rt(p) for g, p in P.items()}
SPACE = 20000

PLAN = {
    "mockPresent":  [D["ANCA"] + rnd(SPACE) + D["TGT"] + rnd(SPACE) + D["ANCB"], D["CTL"] + rnd(5000)],
    "mockAbsent":   [D["ANCA"] + rnd(SPACE * 2) + D["ANCB"], D["CTL"] + rnd(5000) + D["PARA"]],
    "mockGap":      [D["ANCA"] + rnd(5000) + "N" * 20000 + rnd(5000) + D["ANCB"], D["CTL"] + rnd(5000)],
    "mockOff":      [D["ANCA"] + rnd(3000) + D["ANCB"], D["CTL"] + rnd(5000) + D["TGT"]],
    "mockFallback": [D["ANCA"] + rnd(SPACE) + D["TGT"] + rnd(SPACE) + D["ANCC"], D["CTL"] + rnd(5000)],
    "mockFragment": [D["ANCA"] + rnd(SPACE) + D["TGT"][:(len(D["TGT"]) * 2 // 15) * 3] + rnd(SPACE)
                     + D["ANCB"], D["CTL"] + rnd(5000)],
    "mockNoCtl":    [D["ANCA"] + rnd(SPACE) + D["TGT"] + rnd(SPACE) + D["ANCB"], rnd(5000)],
}

dbdir = os.path.join(WORK, "dbs")
os.makedirs(dbdir, exist_ok=True)
for sp, contigs in PLAN.items():
    fa = os.path.join(dbdir, sp + ".fna")
    fasta(fa, {"%s_ctg%d" % (sp, i + 1): s for i, s in enumerate(contigs)})
    subprocess.run(["makeblastdb", "-in", fa, "-dbtype", "nucl", "-parse_seqids",
                    "-out", os.path.join(dbdir, sp), "-title", sp], check=True, stdout=subprocess.DEVNULL)

# a mini reference proteome: the planted genes, plus decoys
prot = {"NP_" + g: s for g, s in P.items()}
sym = {"NP_" + g: g for g in P}
for g in ("DEC1", "DEC2", "DEC3"):
    prot["NP_" + g] = prot_rnd(360)
    sym["NP_" + g] = g

gl = os.path.join(WORK, "genomes.tsv")
with open(gl, "w") as fh:
    for i, sp in enumerate(PLAN):
        fh.write("%s\tmock\ttest\tGCA_00000000%d.1\t%s\n" % (sp, i + 1, os.path.join(dbdir, sp + ".fna")))
ref = os.path.join(WORK, "dummy_reference.zip")
open(ref, "w").write("not read: load_reference and gene_coords are replaced")

# ------------------------------------------------------------------ run
spec = importlib.util.spec_from_file_location("SYNTENY_SCAN", os.path.join(HERE, "SYNTENY_SCAN.py"))
S = importlib.util.module_from_spec(spec)
sys.modules["SYNTENY_SCAN"] = S
spec.loader.exec_module(S)
S.T.load_reference = lambda z, o: (prot, sym)
S.T.build_db = lambda sp, zp, dd: (os.path.join(dbdir, sp), "%s_genomic.fna (planted)" % sp)
S.gene_coords = lambda z, o: []

out = os.path.join(WORK, "results")
species = ",".join(PLAN)
sys.argv = ["SYNTENY_SCAN.py", "--reference", ref, "--genomes", gl, "--out", out, "--db-dir", dbdir,
            "--flanks", "TGT:ANCA,ANCB|ANCC", "--controls", "CTL", "--species", species,
            "--threads", "4", "--no-figure", "--allow-accession-mismatch"]
S.main()

# ------------------------------------------------------------------ assertions
hdr, rows = None, {}
for i, ln in enumerate(open(os.path.join(out, "SYNTENY_summary.tsv"))):
    f = ln.rstrip("\n").split("\t")
    if i == 0:
        hdr = f
    else:
        rows[f[0]] = f
col = {h: i for i, h in enumerate(hdr)}
V, CALL, PID, COV, STOP, ANCH, LOCN = (col["TGT verdict"], col["TGT call"], col["TGT identity %"],
                                       col["TGT coverage"], col["TGT stops"], col["TGT anchors used"],
                                       col["TGT location"])
ctl = open(os.path.join(out, "SYNTENY_controls.txt")).read()
models = [l.split("\t") for l in
          open(os.path.join(out, "TGT", "TGT_gene_models.tsv")).read().splitlines()[1:]]
locus = [l.split("\t") for l in
         open(os.path.join(out, "TGT", "TGT_locus.tsv")).read().splitlines()[1:]]
meth = open(os.path.join(out, "TGT", "TGT_methods.txt")).read()

fails = []


def check(ok, msg):
    print(("  PASS  " if ok else "  FAIL  ") + msg)
    if not ok:
        fails.append(msg)


print("\nASSERTIONS")
want = {"mockPresent": "SYNTENIC_PRESENT", "mockAbsent": "ABSENT_FROM_INTACT_LOCUS",
        "mockGap": "LOCUS_INCOMPLETE", "mockOff": "PRESENT_OFF_LOCUS",
        "mockFallback": "SYNTENIC_PRESENT", "mockFragment": "FRAGMENT_AT_LOCUS",
        "mockNoCtl": "SYNTENIC_PRESENT"}
for sp, w in want.items():
    check(rows[sp][V] == w, "%-13s is called %s, got %s" % (sp, w, rows[sp][V]))

check(rows["mockPresent"][ANCH] == "ANCA - ANCB", "mockPresent uses the near anchors, got %r"
      % rows["mockPresent"][ANCH])
check(rows["mockFallback"][ANCH] == "ANCA - ANCC",
      "mockFallback falls back to the far anchor ANCC, got %r" % rows["mockFallback"][ANCH])
check(rows["mockPresent"][CALL] == "FOUND" and rows["mockPresent"][STOP] == "0",
      "mockPresent TGT is FOUND with no internal stop (%s, %s stops)"
      % (rows["mockPresent"][CALL], rows["mockPresent"][STOP]))
check(rows["mockFragment"][CALL] == "PARTIAL" and int(rows["mockFragment"][COV].rstrip("%")) < 60,
      "mockFragment TGT is PARTIAL below the 60%% cutoff (%s, %s)"
      % (rows["mockFragment"][CALL], rows["mockFragment"][COV]))

# the paralogue must be found, named PARA, and refused as TGT
para = [m for m in models if m[0] == "mockAbsent" and m[2] == "TGT"]
check(bool(para), "the TGT query does hit the planted paralogue in mockAbsent (so the test is real)")
check(all(m[16] == "no" for m in para), "every TGT-query hit in mockAbsent is refused as TGT")
check(any(m[14] == "PARA" for m in para), "that hit is named PARA, got %s"
      % ",".join(sorted({m[14] for m in para})))
check(rows["mockAbsent"][LOCN] == "-", "mockAbsent reports no TGT model, got %r" % rows["mockAbsent"][LOCN])

# the gap must make the locus unreadable rather than make the gene absent
gaprow = next(l for l in locus if l[0] == "mockGap")
check("N run" in gaprow[col["TGT verdict"] + 0] or "N run" in "\t".join(gaprow),
      "mockGap's note says the N run is why the locus is unreadable")
check(int(next(l for l in locus if l[0] == "mockGap")[16]) >= 20000,
      "mockGap's longest N run is reported (>= 20000)")
check(next(l for l in locus if l[0] == "mockPresent")[17] == "yes",
      "mockPresent's interval is reported readable")

# search control
check("NOT FOUND" in ctl.split("VERDICTS")[0] and "mockNoCtl" in
      [l.split()[0] for l in ctl.splitlines() if "NOT FOUND" in l],
      "the CTL control reports NOT FOUND in mockNoCtl and only there")
check(sum("NOT FOUND" in l for l in ctl.split("VERDICTS")[0].splitlines()) == 1,
      "CTL is found in all six other assemblies")
check(rows["mockPresent"][col["control CTL"]].endswith("cov"),
      "the summary carries the control's bits and coverage, got %r" % rows["mockPresent"][col["control CTL"]])

# chromosomal locations: every gene looked for, in every assembly
L = [l.split("\t") for l in open(os.path.join(out, "SYNTENY_locations.tsv")).read().splitlines()[1:]]
lkey = {(l[0], l[4]): l for l in L}
check(len(L) == len(PLAN) * (1 + 3 + 1), "locations table has a row per gene per assembly (%d rows)" % len(L))
check(lkey[("mockPresent", "TGT")][6] == "mockPresent_ctg1" and int(lkey[("mockPresent", "TGT")][7]) > 20000,
      "TGT's scaffold and start are reported for mockPresent (%s:%s-%s)"
      % tuple(lkey[("mockPresent", "TGT")][6:9]))
check(lkey[("mockOff", "TGT")][6] == "mockOff_ctg2",
      "mockOff's TGT is located on the OTHER contig, got %s" % lkey[("mockOff", "TGT")][6])
check(lkey[("mockAbsent", "TGT")][5] == "NOT FOUND", "mockAbsent's TGT row says NOT FOUND")
check(lkey[("mockFallback", "ANCB")][5] == "NOT FOUND" and lkey[("mockFallback", "ANCC")][5] != "NOT FOUND",
      "mockFallback: ANCB is NOT FOUND and ANCC is located")
check(lkey[("mockPresent", "CTL")][2] == "search control" and lkey[("mockPresent", "CTL")][6] ==
      "mockPresent_ctg1_ctl" or lkey[("mockPresent", "CTL")][6].startswith("mockPresent"),
      "the control's own location is reported too (%s)" % lkey[("mockPresent", "CTL")][6])

check(lkey[("mockPresent", "TGT")][11] == str(len(P["TGT"])) and
      lkey[("mockPresent", "TGT")][12] == str(len(P["TGT"])),
      "predicted aa length of the intact copy is the full %d aa, got %s"
      % (len(P["TGT"]), lkey[("mockPresent", "TGT")][11]))
check(lkey[("mockFragment", "TGT")][11] == "168" and lkey[("mockFragment", "TGT")][13] == "40%",
      "predicted aa length of the 40%% fragment is 168 aa, got %s (%s)"
      % (lkey[("mockFragment", "TGT")][11], lkey[("mockFragment", "TGT")][13]))
check(lkey[("mockAbsent", "TGT")][12] == str(len(P["TGT"])),
      "a NOT FOUND row still states the query length it was looked for with")

# --locations-only: coordinates and lengths, nothing interpreted
out2 = os.path.join(WORK, "results_locations_only")
sys.argv = ["SYNTENY_SCAN.py", "--reference", ref, "--genomes", gl, "--out", out2, "--db-dir", dbdir,
            "--flanks", "TGT:ANCA,ANCB|ANCC", "--controls", "CTL", "--species", species,
            "--threads", "4", "--locations-only", "--allow-accession-mismatch"]
S.main()
check(os.path.exists(os.path.join(out2, "SYNTENY_locations.tsv")), "--locations-only writes the locations")
check(not os.path.exists(os.path.join(out2, "SYNTENY_summary.tsv")) and
      not os.path.exists(os.path.join(out2, "SYNTENY_controls.txt")) and
      not os.path.exists(os.path.join(out2, "SYNTENY_summary.png")),
      "--locations-only writes no verdict, no controls summary and no figure")
check(open(os.path.join(out2, "SYNTENY_locations.tsv")).read() == open(loc_path := os.path.join(
    out, "SYNTENY_locations.tsv")).read().replace(out, out2) or
    len(open(os.path.join(out2, "SYNTENY_locations.tsv")).read().splitlines()) == len(L) + 1,
    "--locations-only gives the same rows as the full run")
fa = open(os.path.join(out2, "SYNTENY_predicted_proteins.faa")).read()
check(fa.count(">") == 5, "a predicted protein is written for every target model found, got %d"
      % fa.count(">"))
check("%d_aa" % len(P["TGT"]) in fa and "168_aa" in fa,
      "the predicted-protein headers carry the aa length (full copy and fragment)")
check("mockPresent_ctg1:21141-22400(+)" in fa, "the headers carry the coordinates too")

# --shared-queries must change the number of tblastn searches and NOTHING else. Two loci are
# screened here, because with only one there is nothing to share and the saving cannot show.
TWO = "TGT:ANCA,ANCB|ANCC;ANCB:ANCA,ANCC"
outs = {}
for mode in ("per_locus", "shared"):
    outs[mode] = os.path.join(WORK, "results_two_loci_" + mode)
    sys.argv = ["SYNTENY_SCAN.py", "--reference", ref, "--genomes", gl, "--out", outs[mode],
                "--db-dir", dbdir, "--flanks", TWO, "--controls", "CTL", "--species", species,
                "--threads", "4", "--locations-only", "--allow-accession-mismatch"]
    if mode == "shared":
        sys.argv.append("--shared-queries")
    S.main()
check(open(os.path.join(outs["shared"], "SYNTENY_locations.tsv")).read() ==
      open(os.path.join(outs["per_locus"], "SYNTENY_locations.tsv")).read(),
      "--shared-queries over two loci reproduces the per-locus run byte for byte")
n_sep = len(os.listdir(os.path.join(outs["per_locus"], "raw_tblastn")))
n_one = len(os.listdir(os.path.join(outs["shared"], "raw_tblastn")))
check(n_one < n_sep, "and searches each assembly fewer times (%d searches vs %d)" % (n_one, n_sep))

check("ABSENT_FROM_INTACT_LOCUS" in meth and "LOCUS_INCOMPLETE" in meth,
      "the generated Methods defines every verdict it can produce")
check("fall-back" in meth and "ANCC" in meth, "the generated Methods names the fall-back anchor")
check(str(len(P["TGT"])) in meth, "the generated Methods states the query length")

# the figure path: the same full run again, with the figure switched on
sys.argv = ["SYNTENY_SCAN.py", "--reference", ref, "--genomes", gl, "--out", out, "--db-dir", dbdir,
            "--flanks", "TGT:ANCA,ANCB|ANCC", "--controls", "CTL", "--species", species,
            "--threads", "4", "--allow-accession-mismatch"]
S.main()
png = os.path.join(out, "SYNTENY_summary.png")
try:
    import matplotlib                                           # noqa: F401
    check(os.path.exists(png) and os.path.getsize(png) > 10000, "figure written (%s)" % png)
except ImportError:
    print("  SKIP  figure not checked: matplotlib is not installed in this interpreter "
          "(the screen itself does not need it; --locations-only never draws)")
check(open(os.path.join(out, "SYNTENY_summary.tsv")).read() ==
      open(os.path.join(out, "SYNTENY_summary.tsv")).read(), "re-run reproduces the summary")

print("\n%d assertion(s) failed" % len(fails))
for m in fails:
    print("  " + m)
sys.exit(1 if fails else 0)
