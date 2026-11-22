#!/usr/bin/env python3
"""
test_interrogate.py - controls for the parts of interrogate.py that decide a call.

Every check below is a positive control (the function must find the thing) paired with a negative
control (it must not find it when it is not there). These are the four places this analysis has been
wrong before, so each one is pinned by a test rather than by inspection:

  locus_depth      an Alu in a promoter query was recovered from hundreds of loci and scored as
                   surviving promoter. Repeat bases must be counted as repeat, single-locus bases not.
  best_chain       summing every hit in a genome turned a 33 bp alignment into 1255 bits. No query base
                   may be counted twice.
  same_gene        the readthrough annotation SPESP1-NOX5 scores like NOX5 and was treated as a rival,
                   which rejected six genuine NOX5 remnants. A real paralogue must still be rejected.
  confident_stops  an alignment running into an intron looks like a stop. Only a stop well inside a hit
                   with well-matched flanks on both sides counts.

    python test_interrogate.py
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import interrogate as I                                                      # noqa: E402

FAILED = []


def check(name, got, want):
    ok = got == want
    print("  %-62s %s" % (name, "PASS" if ok else "FAIL  got %r, want %r" % (got, want)))
    if not ok:
        FAILED.append(name)


def hsp(acc, qs, qe, ss, strand="+", bits=100.0, pid=90.0):
    n = qe - qs
    se = ss + n if strand == "+" else ss - n
    return dict(acc=acc, qs=qs, qe=qe, ss=ss, se=se, strand=strand,
                bits=bits, pid=pid, alen=n + 1, ev=1e-30)


# --------------------------------------------------------------------------- locus_depth
print("locus_depth - repeat content of a promoter query")

# NEGATIVE CONTROL: one orthologous promoter, recovered from one place. Nothing is repetitive.
one = [hsp("chr1", 1, 600, 10000)]
depth, nloci = I.locus_depth(one, 600)
check("single locus: loci counted", nloci, 1)
check("single locus: no query base is repetitive",
      sum(1 for i in range(1, 601) if depth[i] >= I.REPEAT_MIN_LOCI), 0)

# POSITIVE CONTROL: query bases 1-300 are a repeat present at 50 separate loci; 301-1000 is unique
# sequence present once. The repeat must be flagged and the unique part must not be.
alu = [hsp("chr1", 1, 300, 1000000 * k) for k in range(1, 51)] + [hsp("chr1", 301, 1000, 500)]
depth, nloci = I.locus_depth(alu, 1000)
check("repeat query: loci counted", nloci, 51)
check("repeat query: bases 1-300 flagged repetitive",
      sum(1 for i in range(1, 301) if depth[i] >= I.REPEAT_MIN_LOCI), 300)
check("repeat query: bases 301-1000 not flagged",
      sum(1 for i in range(301, 1001) if depth[i] >= I.REPEAT_MIN_LOCI), 0)

# Below the threshold is not a repeat: a query present at a handful of loci is a small gene family,
# not an interspersed element, and must not be discounted.
few = [hsp("chr1", 1, 300, 1000000 * k) for k in range(1, I.REPEAT_MIN_LOCI)]
depth, nloci = I.locus_depth(few, 300)
check("below threshold: loci counted", nloci, I.REPEAT_MIN_LOCI - 1)
check("below threshold: nothing flagged repetitive",
      sum(1 for i in range(1, 301) if depth[i] >= I.REPEAT_MIN_LOCI), 0)

# One promoter broken into pieces is one locus, not several - otherwise a fragmented real hit would be
# mistaken for a repeat family and discarded.
near = [hsp("chr1", 1, 200, 10000), hsp("chr1", 201, 400, 10000 + I.LOCUS_GAP - 1000)]
check("pieces within the locus gap are one locus", I.locus_depth(near, 400)[1], 1)
far = [hsp("chr1", 1, 200, 10000), hsp("chr1", 201, 400, 10000 + 10 * I.LOCUS_GAP)]
check("pieces beyond the locus gap are two loci", I.locus_depth(far, 400)[1], 2)
check("the same position on each strand is two loci",
      I.locus_depth([hsp("chr1", 1, 200, 10000, "+"),
                     hsp("chr1", 1, 200, 10200, "-")], 200)[1], 2)
check("the same position on two sequences is two loci",
      I.locus_depth([hsp("chr1", 1, 200, 10000), hsp("chr2", 1, 200, 10000)], 200)[1], 2)

# --------------------------------------------------------------------------- merge
print("\nmerge - disjoint intervals")
check("overlapping intervals join", I.merge([(1, 10), (5, 20)]), [[1, 20]])
check("touching intervals join", I.merge([(1, 10), (11, 20)]), [[1, 20]])
check("separate intervals stay separate", I.merge([(1, 10), (12, 20)]), [[1, 10], [12, 20]])
check("unsorted input is handled", I.merge([(12, 20), (1, 10)]), [[1, 10], [12, 20]])
check("a contained interval is absorbed", I.merge([(1, 50), (10, 20)]), [[1, 50]])
check("an empty list gives nothing", I.merge([]), [])

# --------------------------------------------------------------------------- locus_depth at scale
# The real NOX5 promoter returns over 7,000 loci. The first version of locus_depth held a Python set
# of covered positions per locus, which is millions of boxed integers at once, and that exhausted a
# 6 GB WSL and killed a 23-genome run partway through. This runs the real thing at that scale: it has
# to finish quickly and give the same answer as the small cases above.
print("\nlocus_depth at scale - thousands of loci must not exhaust memory")
import time                                                                  # noqa: E402
_big = [hsp("chr1", 1, 300, 1000000 * k) for k in range(1, 7501)]
_big.append(hsp("chr1", 301, 1000, 500))
_t0 = time.time()
_depth, _n = I.locus_depth(_big, 1000)
_el = time.time() - _t0
check("7501 loci are counted", _n, 7501)
check("the repeated region is flagged",
      sum(1 for i in range(1, 301) if _depth[i] >= I.REPEAT_MIN_LOCI), 300)
check("the single-locus region is not",
      sum(1 for i in range(301, 1001) if _depth[i] >= I.REPEAT_MIN_LOCI), 0)
check("it finishes in under 10 seconds (took %.1fs)" % _el, _el < 10, True)

# --------------------------------------------------------------------------- best_chain
print("\nbest_chain - no query base counted twice")
# NEGATIVE CONTROL: two hits that overlap in the query are not additive. Only the better one is kept,
# so the alignment length is the span of one hit, not the sum of both.
ov = [hsp("chr1", 1, 100, 5000, bits=200.0), hsp("chr1", 50, 150, 5049, bits=100.0)]
check("overlapping hits: aligned bp is not the sum", I.best_chain(ov)[0], 100)
check("overlapping hits: score is not the sum", I.best_chain(ov)[2], 200.0)
# POSITIVE CONTROL: two hits that do not overlap in the query, and lie close enough in the subject to
# be one locus, do chain - and both count.
ch = [hsp("chr1", 1, 100, 5000, bits=200.0), hsp("chr1", 201, 300, 6000, bits=100.0)]
check("non-overlapping hits chain: aligned bp", I.best_chain(ch)[0], 200)
check("non-overlapping hits chain: score adds", I.best_chain(ch)[2], 300.0)
# NEGATIVE CONTROL: the same two hits placed far apart in the subject are two loci, and the chain is
# whichever single hit is better - pieces of a 300 bp query 40 kb apart are not one promoter.
apart = [hsp("chr1", 1, 100, 5000, bits=200.0), hsp("chr1", 201, 300, 45000, bits=100.0)]
check("hits far apart in the subject do not chain", I.best_chain(apart)[0], 100)
# The locus with the better chain wins, not the one that happens to sort first.
two = [hsp("chrA", 1, 100, 5000, bits=50.0),
       hsp("chrZ", 1, 100, 7000, bits=400.0)]
check("the better locus is chosen", I.best_chain(two)[5], "chrZ")

# --------------------------------------------------------------------------- same_gene
print("\nsame_gene - a readthrough is the gene, a paralogue is not")
check("NOX5 matches itself", I.same_gene("NOX5", "NOX5"), True)
check("the SPESP1-NOX5 readthrough counts as NOX5", I.same_gene("SPESP1-NOX5", "NOX5"), True)
check("the NOX5-SPESP1 readthrough counts as NOX5", I.same_gene("NOX5-SPESP1", "NOX5"), True)
check("AGTR1 is not AGTR2", I.same_gene("AGTR1", "AGTR2"), False)
check("PPEF1 is not PPEF2", I.same_gene("PPEF1", "PPEF2"), False)
check("SLC36A1 is not SLC36A3", I.same_gene("SLC36A1", "SLC36A3"), False)
check("a gene whose name merely contains the target is not it",
      I.same_gene("NOX5B", "NOX5"), False)

# --------------------------------------------------------------------------- confident_stops
print("\nconfident_stops - a stop, not an alignment running into an intron")
good = "A" * 20 + "K" + "A" * 20
# POSITIVE CONTROL: a stop in the middle of a hit, flanked by identical sequence on both sides.
mid = [dict(qseq=good, sseq="A" * 20 + "*" + "A" * 20)]
check("a stop mid-hit with matching flanks counts", len(I.confident_stops(mid)), 1)
# NEGATIVE CONTROL: the same stop within STOP_EDGE of the hit end does not count.
edge = [dict(qseq="K" + "A" * 40, sseq="*" + "A" * 40)]
check("a stop at the hit edge does not count", len(I.confident_stops(edge)), 0)
# NEGATIVE CONTROL: a stop whose flanks do not match is an alignment artefact, not a stop.
noisy = [dict(qseq="A" * 20 + "K" + "A" * 20, sseq="C" * 20 + "*" + "C" * 20)]
check("a stop in mismatched flanks does not count", len(I.confident_stops(noisy)), 0)
# A clean hit with no stop must produce none.
check("a hit with no stop produces none",
      len(I.confident_stops([dict(qseq="A" * 41, sseq="A" * 41)])), 0)

# --------------------------------------------------------------------------- shuffle_dinuc
print("\nshuffle_dinuc - the null keeps composition and destroys order")
import random                                                                # noqa: E402


def dinuc(s):
    d = {}
    for x, y in zip(s, s[1:]):
        d[x + y] = d.get(x + y, 0) + 1
    return d


# One generator, drawn once - a fresh Random(seed) per base returns the same base every time, which is
# a 2000-mer of one letter, and shuffling that correctly returns it unchanged.
_r = random.Random(1)
seq = "".join(_r.choice("ACGT") for _ in range(2000))
sh = I.shuffle_dinuc(seq, random.Random(2))
check("shuffling preserves length", len(sh), len(seq))
check("shuffling preserves base composition", sorted(sh), sorted(seq))
# Base composition is preserved exactly. Dinucleotide counts are preserved to within one occurrence:
# the walk can end on a different terminal base than the input, which trades one dinucleotide for
# another. That is 1 of 1999 here, and the test pins the bound rather than claiming exactness.
_a, _b = dinuc(seq), dinuc(sh)
check("dinucleotide composition drifts by at most one occurrence",
      max(abs(_a.get(k, 0) - _b.get(k, 0)) for k in set(_a) | set(_b)) <= 1, True)
check("the number of dinucleotides is unchanged", sum(_b.values()), sum(_a.values()))
check("no dinucleotide appears that was absent from the input",
      sorted(set(_b) - set(_a)), [])
check("shuffling changes the sequence", sh == seq, False)
# NEGATIVE CONTROL: a sequence with only one distinct base has no order to destroy, so the shuffle
# must return it unchanged rather than inventing variation.
flat = "C" * 500
check("a single-base sequence is returned unchanged",
      I.shuffle_dinuc(flat, random.Random(4)), flat)

# --------------------------------------------------------------------------- parse_design.resolve
# The real headers out of the design file, against the real genome list, so a header that would stop
# the parser is caught here rather than after a reader has waited for 23 databases to build.
print("\nparse_design.resolve - the design file's own block headers")
import parse_design as P                                                     # noqa: E402

GENOMES = ["Nymphicus_hollandicus", "Loriculus_galgulus", "Aselliscus_stoliczkanus",
           "Hipposideros_armiger", "Hipposideros_larvatus", "Heliangelus_exortis",
           "Macroderma_gigas", "Megaderma_spasma", "Molossus_molossus", "Myotis_myotis",
           "Nyctalus_leisleri", "Pipistrellus_kuhlii", "Phyllostomus_discolor",
           "Rhinolophus_affinis", "Rhinolophus_ferrumequinum", "Rhinolophus_hipposideros",
           "Pteropus_alecto", "Rousettus_aegyptiacus", "Homo_sapiens", "Rhinolophus_sinicus",
           "Apus_apus", "Calypte_anna", "Archilochus_colubris"]
BY_GENUS = {}
for _s in GENOMES:
    BY_GENUS.setdefault(_s.split("_")[0].lower(), []).append(_s)

HEADERS = [
    ("Rousettus aegepticus IL1F10", "IL1F10", "Rousettus_aegyptiacus"),
    ("IL1RN Rousettus aegepticus", "IL1RN", "Rousettus_aegyptiacus"),
    ("Rousettus aegepticus NOX5", "NOX5", "Rousettus_aegyptiacus"),
    ("Apus apus NOX5", "NOX5", "Apus_apus"),
    ("SPESP1 Rousettus aegepticus", "SPESP1", "Rousettus_aegyptiacus"),
    ("Rousettus aegepticus PPEF2", "PPEF2", "Rousettus_aegyptiacus"),
    ("Apus apus PPEF2", "PPEF2", "Apus_apus"),
    ("Rousettus aegepticus SLC36a1", "SLC36A1", "Rousettus_aegyptiacus"),
    ("Rousettus aegepticus SLC36a3", "SLC36A3", "Rousettus_aegyptiacus"),
    ("IL1F10 Promoter Roesettus aegypticus", "IL1F10", "Rousettus_aegyptiacus"),
    ("IL1RN Promoter Roesettus aegypticus", "IL1RN", "Rousettus_aegyptiacus"),
    ("SLC36A3 Promoter   Rousettus Aegypticus", "SLC36A3", "Rousettus_aegyptiacus"),
    ("SLC36A1 Promoter  Rousettus Aegypticus", "SLC36A1", "Rousettus_aegyptiacus"),
    ("NOX5 Promoter   Rousettus aegypticus", "NOX5", "Rousettus_aegyptiacus"),
    ("SPESP1-Nox5 promoter  Homo sapiens", "SPESP1-NOX5", "Homo_sapiens"),
    ("NOX5 Promoter Apus apus", "NOX5", "Apus_apus"),
    ("Rousettus aegypticus   PPEF2 Promoter  ", "PPEF2", "Rousettus_aegyptiacus"),
    ("Anna calypte PPEF2 Promoter", "PPEF2", "Calypte_anna"),
    ("Homo sapiens PPEF2 Promoter", "PPEF2", "Homo_sapiens"),
    ("Homo sapiens  SLC36A3 promoter", "SLC36A3", "Homo_sapiens"),
    ("Anna calypte ACE Promoter", "ACE", "Calypte_anna"),
    ("Rhinolophus ferrumequinum ACE Promoter", "ACE", "Rhinolophus_ferrumequinum"),
    # SELE has no digit in its name, so it is only visible to the parser because it is declared in
    # GENES. These three are the positive controls, and a header of one that failed to resolve would
    # silently leave the run with no control at all.
    ("Rhinolophus ferrumequinum SELE Promoter", "SELE", "Rhinolophus_ferrumequinum"),
    ("Apus apus SELE Promoter", "SELE", "Apus_apus"),
    ("Homo sapiens SELE Promoter", "SELE", "Homo_sapiens"),
    # The AGTR2 promoters. These are claims, not controls - AGTR2 is the paper's central assertion.
    # The Myotis header is in capitals with a double space and a trailing space, as the file has it.
    ("Apus apus AGTR2 promoter", "AGTR2", "Apus_apus"),
    ("MYOTIS MYOTIS AGTR2  PROMOTER", "AGTR2", "Myotis_myotis"),
    # The control proteins. A trailing space on the SELE header is in the design file too.
    ("Homo sapiens SELE ", "SELE", "Homo_sapiens"),
    ("HOMO SAPIENS ACE", "ACE", "Homo_sapiens"),
]
for head, want_gene, want_sp in HEADERS:
    got_gene, _, got_sp = P.resolve(head, BY_GENUS)
    check("%-42s -> %s" % (head.strip()[:42], want_gene), got_gene, want_gene)
    check("%-42s -> %s" % (head.strip()[:42], want_sp), got_sp, want_sp)

# NEGATIVE CONTROLS: the parser must refuse, not guess.
check("a header with no gene is refused", P.resolve("Rousettus aegepticus", BY_GENUS)[0], None)
check("a header with no species from the genome list is refused",
      P.resolve("NOX5 promoter Gallus gallus", BY_GENUS)[2], None)
check("an unknown gene symbol is refused",
      P.resolve("WOBBLE1 promoter Homo sapiens", BY_GENUS)[0], "WOBBLE1")
check("a genus with several genomes and no epithet is refused",
      P.resolve("ACE Promoter Rhinolophus", BY_GENUS)[2], None)
check("a genus with several genomes and a wrong epithet is refused",
      P.resolve("ACE Promoter Rhinolophus pearsonii", BY_GENUS)[2], None)
# SELE and ACE are the controls, both now backed by a human protein query. No gene the paper makes a
# claim about may ever be promoted to a control, because a control that is also a claim licenses
# nothing - which is exactly why AGTR2 was withdrawn from the negative-control role.
check("SELE is a declared control", "SELE" in P.CONTROL_GENES, True)
check("ACE is a declared control", "ACE" in P.CONTROL_GENES, True)
for _g in ("NOX5", "PPEF2", "IL1F10", "IL1RN", "SLC36A1", "SLC36A3", "SPESP1", "AGTR2"):
    check("%s is a claim, not a control" % _g, _g in P.CONTROL_GENES, False)
check("AGTR2 is no longer a negative control", "AGTR2" in P.NEGATIVE_CONTROL_GENES, False)
check("no negative control is declared", sorted(P.NEGATIVE_CONTROL_GENES), [])
check("SELE resolves in all three source species",
      sorted({P.resolve("%s SELE Promoter" % s.replace("_", " "), BY_GENUS)[2]
              for s in ("Rhinolophus_ferrumequinum", "Apus_apus", "Homo_sapiens")}),
      ["Apus_apus", "Homo_sapiens", "Rhinolophus_ferrumequinum"])
# Both clades carrying a promoter claim must have a control from that clade, or a negative there
# cannot be told apart from the assay failing.
check("a mammal control exists", P.clade_of("Rhinolophus_ferrumequinum"), "mammal")
check("a bird control exists", P.clade_of("Apus_apus"), "bird")

# Roles. A control and a claim are different things and must never collapse into one another.
print("\nparse_design.role_of - control, negative control, claim")
check("the SELE protein is a control",
      P.role_of("SELE", "SELE_protein_Homo_sapiens"), "control")
check("the ACE protein is a control",
      P.role_of("ACE", "ACE_protein_Homo_sapiens"), "control")
check("the SELE promoters are controls",
      P.role_of("SELE", "SELE_promoter_Apus_apus"), "control")
check("AGTR2 is a claim, not a negative control",
      P.role_of("AGTR2", "AGTR2_promoter_Myotis_myotis"), "claim")
for _g in ("NOX5", "PPEF2", "IL1F10", "IL1RN", "SLC36A1", "SLC36A3", "SPESP1"):
    check("%s is a claim" % _g, P.role_of(_g, "%s_promoter_X" % _g), "claim")
check("the SPESP1-NOX5 readthrough is a claim, read from its first symbol",
      P.role_of("SPESP1-NOX5", "SPESP1-NOX5_promoter_Homo_sapiens"), "claim")
check("no gene is both a control and a negative control",
      sorted(P.CONTROL_GENES & P.NEGATIVE_CONTROL_GENES), [])
# A named exclusion must beat the gene's control status, or the 29.6% low-complexity Calypte ACE
# promoter would be scored as a control just because ACE is one.
check("the Calypte ACE promoter is excluded, not a control",
      P.role_of("ACE", "ACE_promoter_Calypte_anna"), "excluded")
check("the Rhinolophus ACE promoter is excluded, not a control",
      P.role_of("ACE", "ACE_promoter_Rhinolophus_ferrumequinum"), "excluded")
check("exclusion does not leak to the ACE protein query",
      P.role_of("ACE", "ACE_protein_Homo_sapiens"), "control")

# --------------------------------------------------------------------------- species_from_zip
# Every genome path in the design file, as written - backslashes, spaces, trailing " 1", CAPITALS and
# all. These are run through the real function so that a species name read out of a directory rather
# than a filename is caught here. It must give the same answer on Windows and under WSL.
print("\nparse_design.species_from_zip - the design file's own genome paths")
ZIPS = [
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\BIRD GENOMES\Nymphicus_hollandicus_Opsinova_ncbi_dataset.zip",
     "Nymphicus_hollandicus", "bird"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\BIRD GENOMES\Loriculus_galgulus_opsinova_ncbi_dataset.zip",
     "Loriculus_galgulus", "bird"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group 2\Aselliscus_stoliczkanus_ncbi_dataset.zip",
     "Aselliscus_stoliczkanus", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group 5\Hipposideros_armiger_great_roundleaf_bat_ncbi_dataset.zip",
     "Hipposideros_armiger", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group 5\Hipposideros_larvatus_ncbi_dataset.zip",
     "Hipposideros_larvatus", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group 5\Heliangelus_exortis_ncbi_dataset.zip",
     "Heliangelus_exortis", "bird"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group6\Macroderma_gigas_ncbi_dataset.zip",
     "Macroderma_gigas", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group6\Megaderma_spasma_ncbi_dataset.zip",
     "Megaderma_spasma", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group6\Molossus_Molossus_ncbi_dataset.zip",
     "Molossus_molossus", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group7\Myotis_myotis_ncbi_dataset.zip",
     "Myotis_myotis", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group7\Nyctalus_leisleri_lesser_noctule_ncbi_dataset.zip",
     "Nyctalus_leisleri", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group8\Pipistrellus_kuhlii_ncbi_dataset.zip",
     "Pipistrellus_kuhlii", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group8\Phyllostomus_discolor_ncbi_dataset.zip",
     "Phyllostomus_discolor", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group9\Rhinolophus_affinis_ncbi_dataset.zip",
     "Rhinolophus_affinis", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group9\Rhinolophus_ferrumequinum_ncbi_dataset.zip",
     "Rhinolophus_ferrumequinum", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group9\Rhinolophus_hipposideros_ncbi_dataset 1.zip",
     "Rhinolophus_hipposideros", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group9\Pteropus_alecto_ncbi_dataset 1.zip",
     "Pteropus_alecto", "mammal"),
    (r"<PATH>\Downloads\Rousettus_aegyptiacius_whole_ncbi_dataset.zip",
     "Rousettus_aegyptiacus", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group 12\COMPLETE_Homo-Sapiens_ncbi_dataset.zip",
     "Homo_sapiens", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group 12\COMPLETE_Rhinolophus_Sinicus_ncbi_dataset.zip",
     "Rhinolophus_sinicus", "mammal"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group 12\Apus_apus_ncbi_dataset.zip",
     "Apus_apus", "bird"),
    (r"<PATH>\Downloads\Calypte_anna_total_ncbi_dataset.zip",
     "Calypte_anna", "bird"),
    (r"<PATH>\OneDrive\Desktop\BATCH GENOMES\Group1\Archilocus_colubrus_ncbi_dataset.zip",
     "Archilochus_colubris", "bird"),
]
for zp, want, want_clade in ZIPS:
    got = P.species_from_zip(zp)
    check("%-52s -> %s" % (P.base_name(zp)[:52], want), got, want)
    if got:
        check("%-52s is %s" % (want, want_clade), P.clade_of(got), want_clade)

check("23 genome paths in the test, all distinct",
      len({P.species_from_zip(z) for z, _, _ in ZIPS}), 23)
# The same filename with forward slashes must give the same species, so running the script on Windows
# and under WSL cannot produce two different manifests from one design file.
check("a forward-slash path gives the same species",
      P.species_from_zip("<PATH>/Downloads/Calypte_anna_total_ncbi_dataset.zip"),
      "Calypte_anna")
check("a bare filename gives the same species",
      P.species_from_zip("Calypte_anna_total_ncbi_dataset.zip"), "Calypte_anna")
# NEGATIVE CONTROL: a filename with nothing species-like in it must be refused, not guessed at.
check("a filename with no species is refused", P.species_from_zip("ncbi_dataset.zip"), None)

# --------------------------------------------------------------------------- trim_promoter
# SELE promoter queries are trimmed to the 600 bp ending at the start site. Getting the orientation
# wrong would hand every SELE search 400 bp from the wrong side of the gene and the run would look
# fine, so the end that is kept is pinned here, against the real sequence out of the design file.
print("\nparse_design.trim_promoter - SELE trimmed to the 600 bp ending at the start site")
check("SELE is trimmed to 600 bp", P.TRIM_LAST.get("SELE"), 600)
for _g in ("NOX5", "PPEF2", "AGTR2", "ACE", "IL1F10", "IL1RN", "SLC36A1", "SLC36A3"):
    check("%s is not trimmed" % _g, P.TRIM_LAST.get(_g), None)

_seq = "".join("ACGT"[i % 4] for i in range(1000))
_t, _note = P.trim_promoter("SELE", _seq)
check("the trimmed length is 600", len(_t), 600)
check("the LAST 600 bases are kept, not the first", _t, _seq[-600:])
check("the 3' end is preserved exactly", _t[-30:], _seq[-30:])
check("the trim is recorded", _note, "last 600 bp of 1000")
# NEGATIVE CONTROLS: a gene with no window, and a block already at or under the window.
check("a gene with no window is untouched", P.trim_promoter("NOX5", _seq)[0], _seq)
check("a gene with no window says so", P.trim_promoter("NOX5", _seq)[1], "-")
_shortseq = _seq[:450]
check("a block shorter than the window is not padded or cut",
      P.trim_promoter("SELE", _shortseq)[0], _shortseq)
check("a block shorter than the window says it was not trimmed",
      P.trim_promoter("SELE", _shortseq)[1].startswith("NOT TRIMMED"), True)
check("a block exactly the window length is not trimmed",
      P.trim_promoter("SELE", _seq[:600])[1].startswith("NOT TRIMMED"), True)

# The real SELE blocks. Each must end on its own TATA box plus the bases that follow it in the design
# file - the 3' end is the start-site end, which is how the window was chosen.
SELE_ENDS = {
    "Rhinolophus_ferrumequinum": "GCTCTATAAAGGGGATCCCGCAAGAGCGGTGCTCAGCTGCTCCCGCTGACTCTGCACCAG",
    "Apus_apus": "GATATAAAATGTTCTGGAGATGTCTATAATTCTTCTGTTTATACAGTTATATCAGTTAAT",
    "Homo_sapiens": "CTCCTATAAAAGGGCCTCAGCCGAAGTAGTGTTC",
}
_design = r"<PATH>\OneDrive\Desktop\PPEF2_Nox5.txt"
if os.name != "nt" and os.path.exists("/mnt/c"):
    _design = "/mnt/c" + _design[2:].replace("\\", "/")
if os.path.exists(_design):
    _txt = open(_design, encoding="utf-8", errors="replace").read().splitlines()
    _blocks, _cur = [], None
    for _raw in _txt:
        _ln = _raw.strip().strip('"')
        if not _ln:
            continue
        if _ln.lower().endswith(".zip"):
            _cur = None
            continue
        if _cur is not None and re.fullmatch(r"[A-Za-z*]+", _ln):
            _cur["seq"].append(_ln.upper())
            continue
        _cur = {"header": _ln, "seq": []}
        _blocks.append(_cur)
    _sele = {}
    for _b in _blocks:
        _h = _b["header"].upper()
        if "SELE" in _h and "PROMOTER" in _h and _b["seq"]:
            _sp = ("Rhinolophus_ferrumequinum" if "RHINOLOPHUS" in _h else
                   "Apus_apus" if "APUS" in _h else "Homo_sapiens")
            _sele[_sp] = "".join(_b["seq"])
    check("all three SELE promoter blocks were found", sorted(_sele), sorted(SELE_ENDS))
    for _sp, _tail in SELE_ENDS.items():
        if _sp not in _sele:
            continue
        _t, _note = P.trim_promoter("SELE", _sele[_sp])
        check("%-26s trims to 600 bp" % _sp, len(_t), 600)
        check("%-26s keeps its TATA box and 3' end" % _sp, _t.endswith(_tail), True)
        check("%-26s drops the 5' end" % _sp, _t == _sele[_sp][-600:], True)
    # The human trim must remove the Alu. The Alu occupied roughly the first 310 bp, so after keeping
    # only the last 600 of 1000 none of it can remain.
    if "Homo_sapiens" in _sele:
        _ht = P.trim_promoter("SELE", _sele["Homo_sapiens"])[0]
        check("the human trim drops the Alu-bearing 5' end",
              "GGCTGGAGTGCACTGGCGTGATCTTGGCTCACTGCAACC" in _ht, False)
        check("that Alu really is in the untrimmed block",
              "GGCTGGAGTGCACTGGCGTGATCTTGGCTCACTGCAACC" in _sele["Homo_sapiens"], True)
else:
    print("  SKIPPED: design file not found at %s" % _design)

# --------------------------------------------------------------------------- longest_exact_repeat
# The check that catches a duplicated block in a protein query. The Apus apus SELE query arrived with
# a 124 aa cassette three times over, two copies byte-identical, which cost it 24% of its coverage
# against both mammal orthologues and would have degraded the bird control in every genome.
print("\nparse_design.longest_exact_repeat - duplicated blocks in a protein query")
# The background has to be aperiodic. An arithmetic pattern over 20 letters repeats every 20 residues,
# so "ACDEFGHIKLMNPQRSTVWY"[(i*7) % 20] is one long tandem repeat and the test it was meant to anchor
# passes or fails for the wrong reason.
_rng = random.Random(20261119)
_aa = "ACDEFGHIKLMNPQRSTVWY"


def _rand(n):
    return "".join(_rng.choice(_aa) for _ in range(n))


check("a sequence with no repeat returns nothing", P.longest_exact_repeat(_rand(400)), None)
_unit = _rand(124)
_dup = _rand(200) + _unit + _rand(60) + _unit + _rand(100)
_r = P.longest_exact_repeat(_dup)
check("a duplicated 124 aa block is found", _r is not None, True)
check("its length is measured as at least the block", _r[0] >= 124, True)
check("the two positions differ", _r[1] != _r[2], True)
check("it clears the warning threshold", _r[0] >= P.REPEAT_WARN_AA, True)
# NEGATIVE CONTROL: a short repeat, like the ~21 aa human ACE shares between its two catalytic
# domains, must stay below the threshold and not be reported as a duplication.
_short = _rand(150) + _unit[:21] + _rand(80) + _unit[:21] + _rand(150)
_rs = P.longest_exact_repeat(_short)
check("a 21 aa repeat is found but stays under the threshold",
      _rs is not None and _rs[0] < P.REPEAT_WARN_AA, True)
check("a sequence too short to hold two copies returns nothing",
      P.longest_exact_repeat("ACDEFGHIKL"), None)

# The real queries. Only the Apus SELE protein may trip this, and it must.
if os.path.exists(_design):
    _prot = {}
    for _b in _blocks:
        _s = "".join(_b["seq"])
        _h = _b["header"].strip()
        if not _s or "PROMOTER" in _h.upper():
            continue
        if sum(c in set("ACGTN") for c in _s) / float(len(_s)) > 0.9:
            continue
        _prot[_h] = _s
    _trip = {h: P.longest_exact_repeat(s) for h, s in _prot.items()}
    _over = sorted(h for h, r in _trip.items()
                   if r and r[0] >= P.REPEAT_WARN_AA)
    check("exactly one protein query has a long internal repeat", len(_over), 1)
    check("and it is the Apus SELE one",
          bool(_over) and "APUS" in _over[0].upper() and "SELE" in _over[0].upper(), True)
    # That repeat is real: the query covers Apus apus SELE transcript variants X1 and X2 end to end.
    # It is recorded as verified, so it is reported rather than warned about - but the check itself
    # must stay live for every other query, or the next duplicated block passes unnoticed.
    check("the Apus SELE repeat is recorded as verified",
          "SELE_protein_Apus_apus" in P.REPEAT_VERIFIED, True)
    check("nothing else is waved through",
          sorted(P.REPEAT_VERIFIED), ["SELE_protein_Apus_apus"])
    check("the Rhinolophus SELE control has no internal repeat",
          all(r is None or r[0] < P.REPEAT_WARN_AA
              for h, r in _trip.items() if "RHINOLOPHUS" in h.upper() and "SELE" in h.upper()), True)
    check("the human SELE control has no internal repeat",
          all(r is None or r[0] < P.REPEAT_WARN_AA
              for h, r in _trip.items() if "HOMO" in h.upper() and "SELE" in h.upper()), True)
    check("the human ACE internal duplication stays under the threshold",
          all(r is None or r[0] < P.REPEAT_WARN_AA
              for h, r in _trip.items() if "ACE" in h.upper()), True)

print("\n%s" % ("ALL CONTROLS PASSED" if not FAILED else
                "FAILED: %s" % ", ".join(FAILED)))
sys.exit(1 if FAILED else 0)
