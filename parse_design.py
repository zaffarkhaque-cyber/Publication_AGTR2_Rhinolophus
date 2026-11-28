#!/usr/bin/env python3
"""
parse_design.py - turn one hand-written design file into the manifests the screens consume.

The design file holds the genome zips, then named sequence blocks. This reads it and writes:

    genomes.tsv            species, clade, role, accession (read from the zip), path
    queries/<name>.fna     one FASTA per sequence block
    proteins.tsv           the protein queries, with the clade each came from
    promoters.tsv          the nucleotide queries, with the clade each came from

Nothing is retyped and nothing is guessed silently. Each block is classified as DNA or protein by its
own composition, the species is read from the block header, and every decision is printed so it can be
checked before anything is searched. Where the species or clade cannot be read with confidence the
script says so and exits rather than inventing one.

    python parse_design.py PPEF2_Nox5.txt
"""
import csv
import datetime
import hashlib
import os
import re
import subprocess
import sys
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import TABLE1 as T                                                          # noqa: E402

# The design file holds Windows paths, and the screens run under WSL, where "C:\..." exists only after
# it is rewritten as /mnt/c/... . fix_path is TABLE1's, deliberately: one converter for the whole
# project, so this script cannot disagree with the one that goes on to build the databases. The path
# written into genomes.tsv stays exactly as the design file gives it, and each consumer converts, so
# the manifest can still be read against the design file line by line.
DNA = set("ACGTN")

# Clade is needed because a query must be judged against a reference from its own clade: the human
# proteome names bird PPEF2 "PPEF1", which is how an annotated hummingbird gene was reported as absent.
BIRD_GENERA = {"apus", "calypte", "archilochus", "heliangelus", "selasphorus", "nymphicus",
               "loriculus", "taeniopygia", "falco", "anser", "branta", "gymnogyps", "nipponia",
               "aptenodytes", "acanthiza", "ptilotula", "lichenostomus", "phylidonyris",
               "trichoglossus", "gallus"}

# How a zip filename becomes a species name. Anything not matched here is reported, never guessed.
STRIP = ("ncbi_dataset", "complete", "opsinova", "great", "roundleaf", "bat", "lesser", "noctule",
         "whole", "dataset")


# A download's filename is not authority on spelling. These corrections keep one species under one name
# across every analysis, so a BLAST database built once is reused rather than rebuilt under a variant.
SPELLING = {"Rousettus_aegyptiacius": "Rousettus_aegyptiacus",
            "Rousettus_aegepticus": "Rousettus_aegyptiacus",
            "Archilocus_colubrus": "Archilochus_colubris"}

# The same for a genus written in a block header. A header spelling has to resolve onto a genus that is
# actually in the genome list, because a query with no genome of its own species has no self-hit control.
GENUS_FIX = {"roesettus": "rousettus", "rosettus": "rousettus", "archilocus": "archilochus",
             "calypte": "calypte", "anna": "calypte"}

# Gene names are declared, not inferred. The pattern below needs a digit in the name, so ACE, MAVS and
# any other digitless symbol is invisible to it and the block was dropped. Rather than loosen the pattern
# - which would then read "Promoter" or a species epithet as a gene - the vocabulary is written out, and
# a header naming anything outside it stops the script.
GENES = {"ACE", "ACE2", "AGTR1", "AGTR2", "FBP1", "FBP2", "GLCE", "IL1F10", "IL1RN", "IL36RN",
         "IL37", "MAVS", "NAAA", "NOX5", "PAX8", "PPEF1", "PPEF2", "PSD4", "SELE", "SLC36A1",
         "SLC36A2", "SLC36A3", "SPESP1", "USO1"}

# A control gene is one the analysis makes no claim about. Its job is to show the assay lights up at all
# in the clade being searched, so that a negative elsewhere in that clade can be read as loss rather
# than as the assay failing. Declared here, carried into the manifests, and checked in CONTROLS.txt.
#
# SELE is the control. It is outside every claim this paper makes, and the design file supplies it from
# three places - Rhinolophus ferrumequinum, Apus apus and Homo sapiens - so both clades that carry a
# promoter claim have a control of their own clade. The bat and bird queries are the ones that license
# the negatives; the human query covers one genome that is also the mammal reference.
#
# ACE was tried first and rejected: the Calypte anna ACE promoter is largely repeat - a long GGGATGGG
# tandem array plus poly-A and poly-C/T runs - so most of it cannot carry an orthology signal, and a
# control with little unique sequence left proves nothing when it succeeds and is uninterpretable when
# it fails. ACE stays in GENES so its blocks still parse, but it carries no role here.
#
# NOTE: there is no SELE protein query, so this run assumes SELE is retained in every species searched
# rather than showing it. A SELE protein query would turn that assumption into a measurement.
CONTROL_GENES = {"SELE", "ACE"}

# Queries whose gene is a control but which must not be used as one. A control's value is that it
# cannot fail for an uninteresting reason, so a query that can fail for one is worse than no control.
# The Calypte anna ACE promoter is 29.6% low complexity by dustmasker - a long GGGATGGG tandem array
# plus poly-A and poly-C/T runs - against 3-9% for every other promoter in this design. The
# R. ferrumequinum ACE promoter is 6.6% and would serve; it is excluded here only because ACE was
# withdrawn as a promoter control, and promoting it back is a matter of deleting one line.
NOT_CONTROL_QUERIES = {"ACE_promoter_Calypte_anna",
                       "ACE_promoter_Rhinolophus_ferrumequinum"}

# A NEGATIVE control would be a query whose expected answer is "not detected", scored across the clade
# it did not come from, to test whether the assay lights up for any promoter at ~300 My.
#
# AGTR2 was tried in this role and withdrawn, correctly. AGTR2 is the paper's central claim, and a
# query cannot be both the claim and the control that licenses it: whichever way the cross-clade cells
# came out, the result would have been assumed rather than shown. The AGTR2 promoters stay in the run
# as claims, which is what they are.
#
# The cross-clade behaviour of every query is still reported in CONTROLS.txt, section 6 - measured and
# printed, with no expectation attached. If a negative control is added later it must be a gene outside
# every claim, and it must pass its own self-hit, because a query that cannot be found even in the
# genome it was taken out of makes "not detected" meaningless rather than informative.
NEGATIVE_CONTROL_GENES = set()

# Controls can also be declared one query at a time, by the name parse_design gives them
# (GENE_kind_Genus_species). This matters because a gene can be a sound control in one clade and a
# useless one in another: the Rhinolophus ferrumequinum ACE promoter is ordinary sequence, while the
# Calypte anna ACE promoter for the same gene is mostly tandem repeat. Naming the query rather than the
# gene keeps the good one and excludes the bad one. Example:
#     CONTROL_QUERIES = {"ACE_promoter_Rhinolophus_ferrumequinum"}
CONTROL_QUERIES = set()
GENE_RE = re.compile(r"[A-Za-z]{2,}\d[A-Za-z0-9]*")
# A readthrough query keeps both symbols, so it matches the readthrough annotation it is named after
# rather than one half of it: interrogate.py treats SPESP1-NOX5 and NOX5 as the same locus.
PAIR_RE = re.compile(r"\b([A-Za-z]{2,}\d[A-Za-z0-9]*)-([A-Za-z]{2,}\d[A-Za-z0-9]*)\b")


def base_name(path):
    """The last component of a path written with either separator.

    os.path.basename does not split on a backslash under Linux, so a Windows path out of the design
    file came back whole and the species was read out of the directory names - every genome under
    BATCH GENOMES\\Group9 became the species "<PATH>\\...\\group9\\rhinolophus". Splitting on
    both separators explicitly means the result does not depend on which platform the script runs on."""
    return re.split(r"[\\/]", path.strip().rstrip("\\/"))[-1]


def species_from_zip(path):
    stem = re.sub(r"\.zip$", "", base_name(path), flags=re.I)
    stem = re.sub(r"[\(\)\[\]]", " ", stem)
    words = [w for w in re.split(r"[\s_\-.]+", stem) if w and not w.isdigit()]
    words = [w for w in words if w.lower() not in STRIP]
    if len(words) < 2:
        return None
    name = "%s_%s" % (words[0].capitalize(), words[1].lower())
    return SPELLING.get(name, name)


def clade_of(species):
    return "bird" if species.split("_")[0].lower() in BIRD_GENERA else "mammal"


def accession_of(path):
    try:
        names = zipfile.ZipFile(T.fix_path(path)).namelist()
    except Exception as e:
        return "UNREADABLE (%s)" % e
    accs = sorted({m.group(0) for n in names for m in [re.search(r"GC[AF]_\d+\.\d+", n)] if m})
    gcf = [a for a in accs if a.startswith("GCF_")]
    return (gcf or accs or ["NONE"])[0]


# Promoter queries trimmed to a window ending at the transcription start site. The start site is the
# 3' end of every promoter block in the design file - established from the TATA box, which sits 30 bp
# from the 3' end of the human SELE block and 56-58 bp from the 3' end of the bat and bird ones - so a
# window of N bases means the last N of the block.
#
# SELE is trimmed to 600 because that is the interval the promoter is characterised over. It also
# removes an Alu: the first ~310 bp of the human SELE block aligned to the human SPESP1-NOX5 promoter
# block over 312 bp at 83% identity (E = 3e-92), two unrelated loci sharing an interspersed repeat.
# After the trim that alignment is gone and the query's low-complexity content falls from 6.2% to 0.0%.
#
# The trim is applied here, to the sequence read out of the design file, so the design file stays the
# single source and its md5 still accounts for every base searched. Each promoter row records the
# untrimmed block length and md5 next to the trimmed ones, so the trim itself can be checked.
TRIM_LAST = {"SELE": 600}


def trim_promoter(gene, seq):
    """Returns (sequence to search, a note for the manifest). A block shorter than its window is left
    alone and says so, rather than being silently padded or reported as if it had been trimmed."""
    n = TRIM_LAST.get(gene.split("-")[0])
    if n is None:
        return seq, "-"
    if len(seq) <= n:
        return seq, "NOT TRIMMED: block is %d bp, which is not longer than the %d bp window" \
            % (len(seq), n)
    return seq[-n:], "last %d bp of %d" % (n, len(seq))


def role_of(gene, name):
    """control (expected to be found), negative control (expected not to be, across the other clade),
    or claim. A gene cannot be both a control and a claim: a control that is also a claim licenses
    nothing, so the two sets are checked for overlap at import rather than at reading time."""
    head = gene.split("-")[0]
    if name in NOT_CONTROL_QUERIES:
        return "excluded"
    if name in CONTROL_QUERIES or head in CONTROL_GENES:
        return "control"
    if head in NEGATIVE_CONTROL_GENES:
        return "negative control"
    return "claim"


_both = CONTROL_GENES & NEGATIVE_CONTROL_GENES
if _both:
    raise SystemExit("parse_design.py: %s is declared both a control and a negative control"
                     % ", ".join(sorted(_both)))


def resolve(header, by_genus):
    """Read a gene and a source species out of one block header.

    Returns (gene, genus, species), with None for anything that could not be read with confidence -
    the caller reports those and stops rather than assigning a block to a species it guessed at.
    by_genus maps a lowercase genus to the species of that genus present in the genome list, so a
    query can only resolve onto a species this run actually searches; that is what makes the self-hit
    control possible. Where a genus holds several genomes the header must carry a matching epithet."""
    words = [w for w in re.split(r"[\s,]+", re.sub(r"[^A-Za-z0-9 ]", " ", header)) if w]
    pair = PAIR_RE.search(header)
    if pair and pair.group(1).upper() in GENES and pair.group(2).upper() in GENES:
        gene = "%s-%s" % (pair.group(1).upper(), pair.group(2).upper())
    else:
        gene = next((w.upper() for w in words if w.upper() in GENES or GENE_RE.fullmatch(w)), None)
    genus = next((GENUS_FIX.get(w.lower(), w.lower()) for w in words
                  if GENUS_FIX.get(w.lower(), w.lower()) in by_genus), None)
    species = None
    if genus is not None:
        cands = by_genus[genus]
        if len(cands) == 1:
            species = cands[0]
        else:
            eps = {c.split("_")[1].lower(): c for c in cands}
            for w in words:
                hit = [e for e in eps if e[:5] == w.lower()[:5]]
                if len(hit) == 1:
                    species = eps[hit[0]]
                    break
    return gene, genus, species


# A protein query holding a long EXACT internal repeat is almost always a duplicated block rather than
# biology: real tandem domains accumulate substitutions. The Apus apus SELE query arrived with a 124 aa
# cassette present three times, two of the copies byte-identical, which took its coverage against both
# mammal orthologues from 99% to 75% - in every genome searched, 124 query residues could never be
# covered, so a healthy genome could be called FRAGMENT and fail the control. Human ACE legitimately
# repeats ~21 aa across its two catalytic domains, so the threshold sits well above that.
REPEAT_WARN_AA = 50

# Queries whose internal repeat has been checked against the public annotation and is real. The check
# above stays on for everything else; this records the verification instead of silencing it.
#
# SELE_protein_Apus_apus holds a 124 aa CCP/sushi cassette three times. It was queried against NCBI nr
# and returns 100% query cover against Apus apus selectin E transcript variants X1 (XM_051625072.1)
# and X2 (XM_051625073.1), so the array is in the annotated gene model and not a duplication made while
# building the design file. Variants X3 (XM_051625074.1) and X4 (XM_051625075.1) carry fewer copies and
# the query aligns to them in two pieces - max score 962 against total 1651 - which is what a shorter
# splice form of a repeat array looks like. Other birds return 97-100% query cover (Ciconia boyciana
# 84% identity, Falco rusticolus 82%, parrots 79-80%), so bird genomes carry the array too and the
# query is not capped on coverage where it is used.
REPEAT_VERIFIED = {"SELE_protein_Apus_apus"}


def longest_exact_repeat(seq, lo=20):
    """(length, first position, second position) of the longest substring occurring twice, or None.
    Binary search on length, since the answer is monotone: if no repeat of length L exists, none of
    length L+1 does either."""
    if len(seq) < 2 * lo:
        return None
    best = None
    a, b = lo, len(seq) - 1
    while a <= b:
        mid = (a + b) // 2
        seen, found = {}, None
        for i in range(len(seq) - mid + 1):
            sub = seq[i:i + mid]
            if sub in seen:
                found = (mid, seen[sub] + 1, i + 1)
                break
            seen[sub] = i
        if found:
            best = found
            a = mid + 1
        else:
            b = mid - 1
    return best


def dust_masked(path):
    """Base pairs of the query that DUST calls low complexity, measured once per query rather than
    guessed. A promoter made largely of a poly-A tract or a GGGATGGG tandem array cannot be recovered
    from any genome on its own merit, and the reader is entitled to see how much of each query that is.
    Returns None if dustmasker is not installed, which is reported rather than silently scored as zero."""
    try:
        out = subprocess.run(["dustmasker", "-in", path, "-outfmt", "acclist"],
                             stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
                             text=True, check=True).stdout
    except Exception:
        return None
    n = 0
    for ln in out.splitlines():
        f = ln.split("\t")
        if len(f) >= 3 and f[0].startswith(">"):
            try:
                n += abs(int(f[2]) - int(f[1])) + 1
            except ValueError:
                continue
    return n


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    src = os.path.abspath(os.path.expanduser(sys.argv[1]))
    text = open(src, encoding="utf-8", errors="replace").read().splitlines()

    # Provenance, written into all three manifests. The design file is the source of every sequence and
    # every genome path in this analysis, so its checksum belongs in the outputs: without it a reader
    # can check the queries against the manifests but cannot check the manifests against the file they
    # came from, and an edit to the design file leaves no trace. Each query also carries its own md5.
    prov = ["# Written by parse_design.py, md5 %s" % T.md5(os.path.abspath(__file__)),
            "# Design file: %s" % src,
            "#   md5 %s, %d lines, modified %s"
            % (T.md5(src), len(text),
               datetime.datetime.fromtimestamp(os.path.getmtime(src)).isoformat(timespec="seconds")),
            "# Parsed %s" % datetime.datetime.now().isoformat(timespec="seconds"),
            "# Nothing here is retyped: sequences come from the design file, accessions are read from",
            "# inside each zip, and every row can be checked back against the md5 above.",
            "# Promoter trim windows applied (last N bases, the start site being the 3' end): %s"
            % (", ".join("%s=%d bp" % (g, n) for g, n in sorted(TRIM_LAST.items())) or "none")]
    print("Design file %s\n  md5 %s, %d lines" % (src, T.md5(src), len(text)))

    zips, blocks, cur = [], [], None
    for raw in text:
        ln = raw.strip().strip('"')
        if not ln:
            continue
        if ln.lower().endswith(".zip"):
            zips.append(ln)
            cur = None
            continue
        # A sequence line is one unbroken run of letters; a header always carries a space, because it
        # names a gene and a species. Requiring a minimum length instead silently dropped the last line
        # of two promoters - 1 bp and 8 bp - and shortened the queries without saying so.
        if cur is not None and re.fullmatch(r"[A-Za-z*]+", ln):
            cur["seq"].append(ln.upper())
            continue
        cur = dict(header=ln, seq=[])
        blocks.append(cur)

    blocks = [b for b in blocks if b["seq"]]
    if not zips or not blocks:
        sys.exit("ERROR: found %d genome path(s) and %d sequence block(s)" % (len(zips), len(blocks)))

    # ---------------------------------------------------------------- genomes
    print("GENOMES")
    rows, bad = [], []
    for z in zips:
        sp = species_from_zip(z)
        if sp is None or not os.path.exists(T.fix_path(z)):
            bad.append((z, "no species name could be read from the filename" if sp is None
                        else "file not found at %s" % T.fix_path(z)))
            continue
        cl = clade_of(sp)
        acc = accession_of(z)
        rows.append([sp, cl, "test", acc, z])
        print("  %-28s %-7s %-18s %s" % (sp, cl, acc, base_name(z)))
    if bad:
        # The two failures are reported apart. Lumping them together as "could not read a species name,
        # or the file is missing" printed the same line for all 23 genomes when the only thing wrong was
        # that Windows paths had not been rewritten for WSL, and said nothing about which it was.
        print("\n%d genome path(s) could not be used:" % len(bad))
        for z, why in bad:
            print("  %s\n      %s" % (z, why))
        if all("not found" in why for _, why in bad):
            print("\nEvery path failed the same way. If this is WSL, check that /mnt/c is mounted and "
                  "that the drive letter in the design file is right; a single typo in a folder name "
                  "would not make all of them fail.")
        sys.exit("Fix those lines in %s and run again." % os.path.basename(src))
    dup = {r[0] for r in rows if [x[0] for x in rows].count(r[0]) > 1}
    if dup:
        sys.exit("ERROR: the same species appears twice: %s" % ", ".join(sorted(dup)))

    with open(os.path.join(HERE, "genomes.tsv"), "w", encoding="utf-8", newline="") as fh:
        fh.write("\n".join(prov) + "\n")
        fh.write("# clade decides which reference proteome judges a model: a bird gene judged against a\n"
                 "# mammal proteome is how an annotated Calypte anna PPEF2 was reported as absent.\n")
        fh.write("species\tclade\trole\taccession\tpath\n")   # not a comment: it is the header row
        csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(rows)

    # ---------------------------------------------------------------- queries
    # The genus of a query has to be one of the genera in the genome list above. That is not pedantry:
    # a query whose own species is absent from the run has no self-hit, and the self-hit is the only
    # control that proves a query is the sequence it is labelled as - it is what caught a promoter
    # labelled Myotis lucifugus that was in fact Myotis myotis.
    # A query resolves to a species, not a genus. Four Rhinolophus genomes are in this run, so
    # "ACE_promoter_Rhinolophus" would not say which one the query came from and its self-hit could not
    # be checked. Where a genus holds one genome the epithet is not needed; where it holds several, the
    # header must supply one that matches, or the block is reported rather than assigned.
    by_genus, clade_of_sp = {}, {r[0]: r[1] for r in rows}
    for r in rows:
        by_genus.setdefault(r[0].split("_")[0].lower(), []).append(r[0])
    os.makedirs(os.path.join(HERE, "queries"), exist_ok=True)
    # Sequences are kept beside the rows rather than in them: the manifests are written with
    # extrasaction="raise" so that a stray key is an error, and that guard is worth keeping.
    prots, proms, unclear, seq_of = [], [], [], {}
    print("\nQUERIES")
    for b in blocks:
        seq = "".join(b["seq"])
        frac = sum(c in DNA for c in seq) / float(len(seq))
        kind = "promoter" if frac > 0.9 else "protein"
        gene, genus, species = resolve(b["header"], by_genus)
        if gene is None or species is None:
            unclear.append((b["header"], gene, genus, species,
                            by_genus.get(genus or "", [])))
            continue
        cl = clade_of_sp[species]
        name = "%s_%s_%s" % (gene, kind, species)
        block, bmd5 = seq, hashlib.md5(seq.encode()).hexdigest()
        trim = "-"
        if kind == "promoter":
            seq, trim = trim_promoter(gene, seq)
        p = os.path.join(HERE, "queries", name + ".fna")
        with open(p, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(">%s %s | %s | from the design file %s%s\n"
                     % (name, gene, b["header"], os.path.basename(src),
                        "" if trim == "-" else " | %s" % trim))
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
        # Rows are dicts keyed by column name, not lists. Adding the role column shifted every index
        # that the summary below reads, and an index that still parses but points one column over is a
        # wrong number with no error.
        row = {"name": name, "gene": gene, "kind": kind, "clade": cl,
               "role": role_of(gene, name),
               "source species": species, "length": len(seq),
               "md5": hashlib.md5(seq.encode()).hexdigest(), "file": "queries/%s.fna" % name}
        seq_of[name] = seq
        if kind == "promoter":
            dm = dust_masked(p)
            row["block bp"] = len(block)
            row["block md5"] = bmd5
            row["trim"] = trim
            row["dust masked bp"] = "-" if dm is None else dm
            row["dust masked %"] = "-" if dm is None else "%.0f%%" % (100.0 * dm / len(seq))
            proms.append(row)
        else:
            prots.append(row)
        print("  %-46s %-12s %-8s %-7s %5d %s  %s%s%s"
              % (name, gene, row["role"], cl, len(seq), "bp" if kind == "promoter" else "aa",
                 row["md5"][:12],
                 ("   DUST %s" % row["dust masked %"]) if kind == "promoter" else "",
                 ("   %s" % trim) if trim != "-" else ""))
    if unclear:
        print("\nCould not resolve a gene and a source species from these headers:")
        for h, gene, genus, species, cands in unclear:
            if gene is None and genus is None:
                why = "no recognised gene and no genus from the genome list"
            elif gene is None:
                why = "no recognised gene"
            elif genus is None:
                why = "no genus from the genome list"
            else:
                why = ("genus %s has %d genomes and no epithet in the header matches one of: %s"
                       % (genus, len(cands), ", ".join(c.split("_")[1] for c in sorted(cands))))
            print("  %r\n      %s" % (h, why))
        print("\nA gene must be one of: %s" % ", ".join(sorted(GENES)))
        print("A source species must be one of the %d genomes listed above." % len(rows))
        sys.exit("Rename those headers in %s, or add the gene to GENES in this script, and run again."
                 % os.path.basename(src))
    allnames = [r["name"] for r in prots] + [r["name"] for r in proms]
    clash = sorted({n for n in allnames if allnames.count(n) > 1})
    if clash:
        sys.exit("ERROR: two blocks produce the same query name, so one FASTA would overwrite the "
                 "other: %s" % ", ".join(clash))

    base = ["name", "gene", "kind", "clade", "role", "source species", "length", "md5", "file"]
    for fn, data, hdr in (("proteins.tsv", prots, base),
                          ("promoters.tsv", proms,
                           base + ["block bp", "block md5", "trim",
                                   "dust masked bp", "dust masked %"])):
        with open(os.path.join(HERE, fn), "w", encoding="utf-8", newline="") as fh:
            fh.write("\n".join(prov) + "\n")
            fh.write("# role: control = expected to be found, and must be, or the negatives in its\n"
                     "# clade mean nothing; claim = what the paper asserts; excluded = carried through\n"
                     "# the run but used for nothing, with the reason in parse_design.py.\n")
            if fn == "promoters.tsv":
                fh.write("# length and md5 describe the sequence actually searched. Where 'trim' is not\n"
                         "# '-', that is shorter than the block in the design file, and 'block bp' and\n"
                         "# 'block md5' describe the untrimmed block so the trim can be checked. The\n"
                         "# start site is the 3' end of each block, so a trim keeps the last N bases.\n")
            w = csv.DictWriter(fh, fieldnames=hdr, delimiter="\t", lineterminator="\n",
                               extrasaction="raise")
            w.writeheader()
            w.writerows(data)

    print("\n%d genome(s), %d protein quer(y/ies), %d promoter quer(y/ies)"
          % (len(rows), len(prots), len(proms)))
    print("Wrote genomes.tsv, proteins.tsv, promoters.tsv and queries/")
    flagged, known = [], []
    for r in prots:
        rep = longest_exact_repeat(seq_of[r["name"]])
        if rep and rep[0] >= REPEAT_WARN_AA:
            (known if r["name"] in REPEAT_VERIFIED else flagged).append((r, rep))
    if known:
        print("\nInternal repeats checked against the public annotation and kept:")
        for r, (L, p1, p2) in known:
            print("  %-46s %d aa repeated at %d and %d - verified, see REPEAT_VERIFIED in "
                  "parse_design.py" % (r["name"], L, p1, p2))
    if flagged:
        print("\nWARNING: these protein queries contain a long EXACT internal repeat that has not "
              "been checked. A real repeat array is ordinary - selectins have one - but a duplicated "
              "block looks the same here, and every residue of a spurious copy is a residue no "
              "genome can cover twice, which lowers coverage and can turn an intact gene into a "
              "FRAGMENT call. Query it against the public annotation: if the query covers the "
              "annotated transcript end to end, the array is real and belongs in REPEAT_VERIFIED.")
        for r, (L, p1, p2) in flagged:
            print("  %-46s %d aa repeated exactly at %d and %d  (%d aa protein)"
                  % (r["name"], L, p1, p2, r["length"]))
            print("  %-46s   without one copy it would be %d aa" % ("", r["length"] - L))
            if r["role"] == "control":
                print("  %-46s   THIS IS A CONTROL. Resolve it before trusting the control section "
                      "of CONTROLS.txt." % "")

    trimmed = [r for r in proms if r["trim"] != "-"]
    if trimmed:
        print("\nTRIMMED promoter queries (the start site is the 3' end of the block, so the last N "
              "bases are kept):")
        for r in trimmed:
            print("  %-46s %s" % (r["name"], r["trim"]))
            print("  %-46s   block md5 %s -> searched md5 %s"
                  % ("", r["block md5"][:12], r["md5"][:12]))
    short = [r for r in proms if r["length"] < 300]
    if short:
        print("\nNOTE: these promoter queries are short, which limits what a negative can exclude:")
        for r in short:
            print("  %-46s %d bp" % (r["name"], r["length"]))
    if any(r["dust masked bp"] == "-" for r in proms):
        print("\nWARNING: dustmasker was not found, so the low-complexity content of each promoter "
              "query is unmeasured. Install BLAST+ command line tools or read those columns as unknown.")
    else:
        heavy = [r for r in proms if r["dust masked bp"] > 0.25 * r["length"]]
        if heavy:
            print("\nNOTE: more than a quarter of these promoter queries is low complexity, so the "
                  "sequence available to carry an orthology signal is much shorter than the query:")
            for r in heavy:
                print("  %-46s %5d bp, %s masked"
                      % (r["name"], r["length"], r["dust masked %"]))
    pg = {r["gene"] for r in prots}
    mg = {r["gene"] for r in proms}
    print("\nGenes with a protein query but no promoter: %s" % (", ".join(sorted(pg - mg)) or "none"))
    print("Genes with a promoter but no protein query: %s" % (", ".join(sorted(mg - pg)) or "none"))
    print()
    for r in proms:
        if r["role"] == "control":
            print("  %-46s CONTROL: carries no claim; must be recovered, to show the assay works "
                  "in %ss at all." % (r["name"], r["clade"]))
        elif r["role"] == "negative control":
            other = "bird" if r["clade"] == "mammal" else "mammal"
            print("  %-46s NEGATIVE CONTROL: must NOT be recovered from the %s genomes; its own "
                  "clade is the claim." % (r["name"], other))
        elif r["role"] == "excluded":
            print("  %-46s EXCLUDED: searched and reported, but carries neither a claim nor a "
                  "control." % r["name"])
    unpaired = sorted(g for g in mg - pg
                      if not any(r["gene"] == g and r["role"] != "claim" for r in proms))
    if unpaired:
        print("\n  No protein query and not declared a control: %s. Nothing pairs these with a gene "
              "status, so either add a protein query, declare the gene a control, or drop the blocks."
              % ", ".join(unpaired))

    # Every clade that carries a claim needs a control promoter of its own. Without one, a negative in
    # that clade cannot be separated from the assay simply not working there.
    claim_clades = {r["clade"] for r in proms if r["role"] == "claim"}
    ctrl_clades = {r["clade"] for r in proms if r["role"] == "control"}
    gap = sorted(claim_clades - ctrl_clades)
    if gap:
        print("\nWARNING: promoter claims are made in %s but no control promoter comes from %s. A "
              "negative there cannot be told apart from the assay failing in that clade."
              % (", ".join(gap), "it" if len(gap) == 1 else "them"))


if __name__ == "__main__":
    main()
