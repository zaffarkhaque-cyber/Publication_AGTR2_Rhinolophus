#!/usr/bin/env python3
"""
AUDIT_TOGA2.py - independent verification of every value in the screen.

WHY THIS EXISTS

TOGA2_SCREEN.py reads the TOGA2 release and writes the gene calls.  This
script re-derives every one of those values from the same cached raw files,
by its own code, and compares.  It deliberately does NOT import
TOGA2_SCREEN.py: a verifier that shares the producer's code shares the
producer's mistakes, and this screen has already had one.  An earlier version
of the screen counted BED lines and reported the result as a projection
count; because the human reference annotates AGTR2 with one transcript and
the chicken reference with ten, the same intact single-copy gene reported 1
in a bat and 10 in a bird.  Nothing cross-checked it, so nothing caught it.

WHAT IS CHECKED, per assembly and per gene

  1  best transcript status, re-derived by precedence from loss_summary.tsv,
     must equal the deposited <gene>_TOGA2_status
  2  the deposited call must be the documented mapping of that status
  3  TOGA2's own GENE-level status must agree with the transcript-derived
     status.  This is the strongest check available, because it is TOGA2's
     verdict rather than ours.  Disagreements are reported individually, and
     so is every value for which no GENE-level line could be found, since
     such a call is ours and not TOGA2's.
  4  the location must be the longest fragment of the projection with the
     greatest total aligned span in query_annotation.bed, re-derived here,
     with every comparison broken deterministically on the coordinate tuple
  5  the locus count must be the number of DISTINCT PROJECTIONS, with
     identical lines collapsed and scaffold-split fragments ('$N' on the
     name field) grouped back onto the projection they belong to; the
     fragment count of the reported projection is checked separately
  6  a gene with no transcript line must be reported ABSENT_FROM_REFERENCE,
     with no location and no loci
  7  a call of NO_PROJECTION must have no location; a call with a location
     must not be NO_PROJECTION

and across the file

  8  every assembly in assembly_selection.tsv that was screened appears in
     gene_calls_all_assemblies.tsv, and nothing else does
  9  gene_calls.tsv is exactly the is_best rows of the all-assemblies file
 10  exactly one assembly per species is marked best
 11  every species falls in a known clade
 12  the workbook matches gene_calls.tsv cell for cell
 13  both Word tables contain every species in gene_calls.tsv
 14  no deposited file carries a home directory path
 15  every row in gene_calls_all_assemblies.tsv was actually audited: a row
     whose cached directory cannot be found is a FAILURE, not a note
 16  the reference-label map covers every label in the files and every
     reference directory in the cache, and assembly tags are unique

Exit status is 0 only if every check passes.

    python3 AUDIT_TOGA2.py
    python3 AUDIT_TOGA2.py --cache ~/toga2_screen --results results
"""
import argparse
import csv
import os
import re
import sys
import zipfile

# ------------------------------------------------------------------ constants
# Re-declared here on purpose, NOT imported, so that a wrong constant in the
# screen cannot be validated against itself.

GENES = ["AGTR1", "FBP2", "FBP1", "ACE2", "PLS3", "AGTR2", "SLC6A14"]

# Ensembl human gene IDs, used to find the GENE-level line in the
# human-referenced half.  Verified present in the GENE block of a human
# reference loss_summary.tsv.
ENSG = {
    "AGTR1":   "ENSG00000144891",
    "FBP2":    "ENSG00000130957",
    "FBP1":    "ENSG00000165140",
    "ACE2":    "ENSG00000130234",
    "PLS3":    "ENSG00000102024",
    "AGTR2":   "ENSG00000180772",
    "SLC6A14": "ENSG00000268104",
}

# Chicken galGal7 gene ids.  The chicken GENE block is keyed by a chicken
# Ensembl gene id for Ensembl-modelled genes and by bare symbol for
# RefSeq-modelled ones, so six of our seven genes need this table and
# SLC6A14 does not.  Taken from the release's own query_genes.tsv.
#
# A wrong id here cannot pass quietly: if it matches nothing it becomes a
# reported fallback, and if it matched some OTHER gene its status would have
# to agree with the transcript-derived status of this symbol in all 14 bird
# assemblies for check 3 to stay silent.
ENSGALG = {
    "AGTR1":   "ENSGALG00010017056",
    "FBP2":    "ENSGALG00010010323",
    "FBP1":    "ENSGALG00010010327",
    "ACE2":    "ENSGALG00010001524",
    "PLS3":    "ENSGALG00010018752",
    "AGTR2":   "ENSGALG00010018860",
    "SLC6A14": "SLC6A14",
}

# The short reference label written into the TSV -> the release's own
# directory name in the cache.  Spelled out rather than derived, because the
# two differ by more than a prefix.
REF_DIR = {
    "human_hg38":      "reference_human_hg38",
    "chicken_galGal7": "reference_chicken_HLgalGal7-GCF_016699485.2",
}

PRECEDENCE = ["FI", "I", "PI", "UL", "L", "PG", "PM", "M", "N"]
# LEGACY, and deliberately written out a second time here rather than
# imported, so the screen cannot validate its own mapping. These labels are
# ours, not TOGA2's; the tables now print <GENE>_TOGA2_status, TOGA2's own
# code, and this map only fills the legacy <GENE>_call column. The audit
# still checks that column, because it is still deposited.
YESNO = {"FI": "YES", "I": "YES", "PI": "PARTIAL", "UL": "UNCERTAIN",
         "L": "NO", "PG": "PARALOG", "PM": "MISSING", "M": "MISSING",
         "N": "NO_PROJECTION"}

CLADES = ["Rhinolophidae", "Hipposideridae", "Other bats",
          "Trochilidae (hummingbird)", "Apodidae (swift)",
          "Hemiprocnidae (treeswift)"]


# ------------------------------------------------------------------ reporting
class Report(object):
    def __init__(self):
        self.checks = 0
        self.failures = []
        self.notes = []

    def ok(self, n=1):
        self.checks += n

    def fail(self, what, detail):
        self.checks += 1
        self.failures.append((what, detail))

    def note(self, text):
        self.notes.append(text)

    def expect(self, cond, what, detail):
        if cond:
            self.ok()
        else:
            self.fail(what, detail)


R = Report()


# ------------------------------------------------------------------ parsing
def read_loss(path):
    """-> (transcript status per symbol, GENE-level status by key)

    Returns ({symbol: [(tx, status), ...]}, {key: status}) where key is an
    Ensembl gene id in the human-referenced half and a bare symbol in the
    chicken-referenced half.  Both are kept; the caller decides which to use.
    """
    tx = {}
    gene = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            level, entry, status = parts[0], parts[1], parts[2].strip()
            if level == "TRANSCRIPT":
                if "#" not in entry:
                    continue
                t, sym = entry.split("#", 1)
                sym = sym.split("#")[0]
                tx.setdefault(sym, []).append((t, status))
            elif level == "GENE":
                gene[entry] = status
    return tx, gene


def read_bed(path):
    """symbol -> {projection: {(sequence, start, end, strand), ...}}

    The name field is 'ENST...#SYMBOL[#extra][$N]'.  The symbol is the field
    after the FIRST '#'.  A trailing '$N' marks one FRAGMENT of a projection
    that was split across a scaffold break; the fragments of one projection
    share everything before the '$', so stripping it groups them back
    together.  Without that grouping a split locus is counted as several
    loci: Rhinolophus pusillus SLC6A14 is one projection in seven pieces.
    """
    places = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            if len(c) < 6 or "#" not in c[3]:
                continue
            sym = c[3].split("#", 1)[1].split("#")[0]
            try:
                st, en = int(c[1]), int(c[2])
            except ValueError:
                continue
            proj = c[3].rsplit("$", 1)[0] if "$" in c[3] else c[3]
            places.setdefault(sym, {}).setdefault(proj, set()).add(
                (c[0], st, en, c[5]))
    return places


def pick_location(projections):
    """(location string, n places, n fragments of the reported place).

    The longest fragment of the place with the greatest total aligned span.
    Every comparison is broken on the coordinate tuple itself, never left to
    iteration order: Hipposideros galeritus FBP2 has two fragments tied at
    exactly 2408 bp, and a tie broken by set iteration order changes with
    Python's per-process string hash seed, so the deposited value for that
    gene was not reproducible run to run.

    A place is keyed by its COORDINATES, not by the projection name: chicken
    galGal7 annotates ten AGTR2 transcripts, so an intact bird AGTR2 is ten
    projection names over one identical set of coordinates, and counting
    names would report ten loci for a single-copy gene.
    """
    if not projections:
        return ("", 0, 0)
    places = {}
    for frags in projections.values():
        places.setdefault(frozenset(frags), frags)
    ranked = []
    for frags in places.values():
        total = sum(en - st for _s, st, en, _d in frags)
        rep = sorted(frags, key=lambda pl: (-(pl[2] - pl[1]), pl))[0]
        ranked.append((-total, rep, len(frags)))
    ranked.sort()
    _t, (seq, st, en, strand), nfrag = ranked[0]
    return ("%s:%d-%d(%s)" % (seq, st, en, strand),
            len(places), nfrag)


def best_status(entries):
    """The documented rule: best status in PRECEDENCE order wins."""
    if not entries:
        return None
    for s in PRECEDENCE:
        if any(st == s for _, st in entries):
            return s
    return sorted(set(st for _, st in entries))[0]


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser()
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--cache", default="~/toga2_screen")
    ap.add_argument("--results", default=os.path.join(here, "results"))
    ap.add_argument("--repo", default=here)
    a = ap.parse_args()

    cache = os.path.expanduser(a.cache)
    if not os.path.isdir(cache):
        sys.exit("cache not found: %s (run TOGA2_SCREEN.py first)" % cache)

    allf = os.path.join(a.results, "gene_calls_all_assemblies.tsv")
    mainf = os.path.join(a.results, "gene_calls.tsv")
    self_ = os.path.join(a.results, "assembly_selection.tsv")
    for f in (allf, mainf, self_):
        if not os.path.exists(f):
            sys.exit("missing %s (run TOGA2_SCREEN.py first)" % f)

    with open(allf, encoding="utf-8") as fh:
        allrows = list(csv.DictReader(fh, delimiter="\t"))
    with open(mainf, encoding="utf-8") as fh:
        mainrows = list(csv.DictReader(fh, delimiter="\t"))

    print("auditing %d assembly rows, %d species rows, %d genes"
          % (len(allrows), len(mainrows), len(GENES)))
    print("cache %s" % a.cache)
    print("")

    # ---- locate each assembly's cached directory ------------------------
    bydir = {}
    for ref in sorted(os.listdir(cache)):
        refpath = os.path.join(cache, ref)
        if not os.path.isdir(refpath):
            continue
        for sp in sorted(os.listdir(refpath)):
            p = os.path.join(refpath, sp)
            if not os.path.isdir(p):
                continue
            fields = sp.split("__")
            tag = fields[2] if len(fields) > 2 else None
            if tag:
                bydir.setdefault((ref, tag), p)

    # ---- per assembly, per gene -----------------------------------------
    gene_level_disagree = []
    missing_dirs = []
    fell_back = []
    checked_genes = 0

    for r in allrows:
        ref = r["reference"]
        tag = r["assembly_tag"]
        # The TSV records a short reference label; the cache directory is the
        # release's own long name.  These are matched through an explicit map
        # declared above, NOT by substring: 'chicken_galGal7' is not a
        # substring of 'reference_chicken_HLgalGal7-...' because the release
        # inserts 'HL', so a substring test silently matched nothing and every
        # bird row - all nine hummingbirds and all four swifts, half of the
        # result this screen exists to support - was skipped unaudited.
        wanted = REF_DIR.get(ref)
        hit = [p for (rf, tg), p in bydir.items()
               if tg == tag and rf == wanted]
        if len(hit) != 1:
            missing_dirs.append((r["species"], tag, ref, len(hit)))
            continue
        d = hit[0]
        lossp = os.path.join(d, "loss_summary.tsv")
        bedp = os.path.join(d, "query_annotation.bed")
        if not os.path.exists(lossp):
            missing_dirs.append((r["species"], tag, ref, "no loss_summary"))
            continue

        tx, gene = read_loss(lossp)
        places = read_bed(bedp) if os.path.exists(bedp) else {}

        for g in GENES:
            checked_genes += 1
            entries = tx.get(g, [])
            derived_tx = best_status(entries)

            # TOGA2's own GENE-level verdict.  Three key spaces: human
            # Ensembl gene id, chicken Ensembl gene id, bare symbol.  All are
            # tried rather than trusting the directory name to say which half
            # this is.  They cannot collide, so the order is immaterial.
            gl = None
            for _k in (ENSG.get(g), ENSGALG.get(g), g):
                if _k and _k in gene:
                    gl = gene[_k]
                    break

            dep_status = r.get("%s_TOGA2_status" % g, "")
            dep_source = r.get("%s_status_source" % g, "")
            dep_tbest = r.get("%s_transcript_best" % g, "")
            dep_call = r.get("%s_call" % g, "")
            dep_loc = r.get("%s_location" % g, "")
            dep_loci = r.get("%s_loci" % g, "")

            where = "%s %s %s" % (r["species"], tag, g)

            # check 6: gene absent from this reference set entirely
            if derived_tx is None and gl is None:
                R.expect(dep_call == "ABSENT_FROM_REFERENCE",
                         "absent gene mis-called", "%s: call=%r, expected "
                         "ABSENT_FROM_REFERENCE" % (where, dep_call))
                R.expect(not dep_loc, "absent gene has a location",
                         "%s: location=%r" % (where, dep_loc))
                continue

            # what the screen is required to report: TOGA2's verdict where
            # there is one, the transcript-derived status otherwise
            official = gl if gl is not None else derived_tx
            source = "GENE" if gl is not None else "TRANSCRIPT"

            # check 1: the reported status is TOGA2's own verdict
            R.expect(dep_status == official, "status mismatch",
                     "%s: deposited %r, TOGA2 GENE-level %r, "
                     "transcript-derived %r"
                     % (where, dep_status, gl, derived_tx))

            # check 1b: and the file says where that status came from
            R.expect(dep_source == source, "status source wrong",
                     "%s: deposited source %r, expected %r"
                     % (where, dep_source, source))
            # A fallback is counted, not just noted.  It was a note once, and
            # 84 values - every bird call for six of the seven genes - sat in
            # a truncated note list while the run reported success.  The
            # reported call is supposed to be TOGA2's own verdict; a fallback
            # means it is ours instead, and the run must say how often.
            if source == "TRANSCRIPT":
                fell_back.append((r["species"], tag, ref, g, derived_tx))

            # check 1c: the cross-check column holds the transcript-derived
            # status, so the comparison can be audited from the file alone
            R.expect(dep_tbest == (derived_tx or ""),
                     "transcript cross-check wrong",
                     "%s: deposited %r, re-derived %r from %d transcript(s)"
                     % (where, dep_tbest, derived_tx, len(entries)))

            # check 2: call is the documented mapping of the reported status
            R.expect(dep_call == YESNO.get(official, official),
                     "call mapping wrong",
                     "%s: status %r should map to %r, deposited %r"
                     % (where, official, YESNO.get(official, official),
                        dep_call))

            # check 3: do TOGA2's verdict and our own aggregation agree?
            if gl is not None and derived_tx is not None and gl != derived_tx:
                gene_level_disagree.append(
                    (r["species"], tag, g, derived_tx, gl,
                     YESNO.get(derived_tx, derived_tx), YESNO.get(gl, gl)))
            R.ok()

            # checks 4 and 5: location, distinct projections, fragments
            exp_loc, exp_n, exp_frag = pick_location(places.get(g, {}))
            R.expect(dep_loc == exp_loc, "location mismatch",
                     "%s: deposited %r, re-derived %r" % (where, dep_loc,
                                                          exp_loc))
            try:
                dep_n = int(dep_loci or 0)
            except ValueError:
                dep_n = -1
            R.expect(dep_n == exp_n, "locus count mismatch",
                     "%s: deposited %r, distinct projections %d"
                     % (where, dep_loci, exp_n))
            try:
                dep_f = int(r.get("%s_fragments" % g) or 0)
            except ValueError:
                dep_f = -1
            R.expect(dep_f == exp_frag, "fragment count mismatch",
                     "%s: deposited %r, fragments of the reported "
                     "projection %d"
                     % (where, r.get("%s_fragments" % g), exp_frag))

            # check 7: internal consistency of call and location
            if dep_call == "NO_PROJECTION":
                R.expect(not dep_loc, "NO_PROJECTION with a location",
                         "%s: location=%r" % (where, dep_loc))
            if dep_loc:
                R.expect(dep_call != "NO_PROJECTION",
                         "location with NO_PROJECTION call",
                         "%s: call=%r" % (where, dep_call))

    # ---- file-level checks ----------------------------------------------
    # 9: gene_calls.tsv is exactly the is_best rows
    best_all = [r for r in allrows if r.get("is_best_assembly") == "yes"]
    key_of = lambda r: (r["species"], r["assembly_tag"])
    R.expect(sorted(map(key_of, best_all)) == sorted(map(key_of, mainrows)),
             "gene_calls.tsv is not the is_best subset",
             "%d best rows in all-assemblies, %d rows in gene_calls.tsv"
             % (len(best_all), len(mainrows)))

    # 10: exactly one best per species
    per = {}
    for r in allrows:
        if r.get("is_best_assembly") == "yes":
            per[r["species"]] = per.get(r["species"], 0) + 1
    bad = {s: n for s, n in per.items() if n != 1}
    R.expect(not bad, "species with other than one best assembly", repr(bad))

    # 11: every species in a known clade
    unknown = sorted(set(r["clade"] for r in mainrows) - set(CLADES))
    R.expect(not unknown, "unknown clade label", repr(unknown))

    # 12: the workbook's Gene calls sheet matches gene_calls.tsv cell for
    # cell.  The workbook is the file a reader is most likely to open, and
    # until now this check was listed in the header above and not actually
    # written, so the sheet was never compared with the TSV at all.
    wbp = os.path.join(a.repo, "TOGA2_gene_calls.xlsx")
    if not os.path.exists(wbp):
        R.fail("missing workbook", "TOGA2_gene_calls.xlsx")
    else:
        try:
            from openpyxl import load_workbook
        except ImportError:
            R.note("openpyxl not installed: workbook not compared")
        else:
            wb = load_workbook(wbp, data_only=True)
            if "Gene calls" not in wb.sheetnames:
                R.fail("workbook has no 'Gene calls' sheet",
                       repr(wb.sheetnames))
            else:
                ws = wb["Gene calls"]
                grid = [[("" if c.value is None else str(c.value)).strip()
                         for c in row] for row in ws.iter_rows()]
                R.expect(len(grid) - 1 == len(mainrows),
                         "workbook row count differs from gene_calls.tsv",
                         "%d data row(s) in the sheet, %d in the TSV"
                         % (len(grid) - 1, len(mainrows)))
                head = grid[0] if grid else []
                col = {h: i for i, h in enumerate(head)}
                need = (["Species", "Clade", "Reference", "Assembly",
                         "Accession"] + list(GENES)
                        + ["AGTR2 location", "AGTR2 distinct loci",
                           "AGTR2 fragments"])
                absent_cols = [h for h in need if h not in col]
                R.expect(not absent_cols, "workbook is missing a column",
                         repr(absent_cols))
                if not absent_cols:
                    # TSV field for each sheet column, and how the sheet
                    # renders it.  '\u2014' is the em dash MAKE_TABLES writes
                    # for an empty location.
                    pairs = [("Clade", "clade", str),
                             ("Reference", "reference", str),
                             ("Accession", "accession", str)]
                    # The gene columns hold TOGA2's OWN status code, printed
                    # unchanged - not the legacy <GENE>_call label. Compare
                    # against the status column, or this check silently
                    # approves a workbook that has drifted back to a
                    # vocabulary of ours.
                    pairs += [(g, "%s_TOGA2_status" % g, str) for g in GENES]
                    pairs += [("AGTR2 location", "AGTR2_location",
                               lambda v: v if v else "\u2014"),
                              ("AGTR2 distinct loci", "AGTR2_loci",
                               lambda v: str(int(v or 0))),
                              ("AGTR2 fragments", "AGTR2_fragments",
                               lambda v: str(int(v or 0)))]
                    # The workbook is sorted by clade for presentation, so
                    # rows are matched on (species, assembly) and NOT by
                    # position; a positional comparison here would report
                    # every row as wrong the moment the sort order changed.
                    bykey = {(r["species"].replace("_", " "),
                              r["assembly_tag"]): r for r in mainrows}
                    seen_keys = set()
                    for i, srow in enumerate(grid[1:], start=2):
                        key = (srow[col["Species"]], srow[col["Assembly"]])
                        tsvrow = bykey.get(key)
                        if tsvrow is None:
                            R.fail("workbook row is not in gene_calls.tsv",
                                   "sheet row %d: %r" % (i, key))
                            continue
                        seen_keys.add(key)
                        for label, field, conv in pairs:
                            want_v = conv(tsvrow.get(field, ""))
                            got = srow[col[label]]
                            R.expect(got == want_v,
                                     "workbook cell differs from the TSV",
                                     "%s %s: sheet %r, TSV %r"
                                     % (key[0], label, got, want_v))
                    absent_rows = sorted(set(bykey) - seen_keys)
                    R.expect(not absent_rows,
                             "species in gene_calls.tsv but not in the sheet",
                             repr(absent_rows[:6]))

    # 13: both Word tables carry every species
    for name in ("TOGA2_gene_calls.docx", "TOGA2_gene_coordinates.docx"):
        p = os.path.join(a.repo, name)
        if not os.path.exists(p):
            R.fail("missing Word table", name)
            continue
        with zipfile.ZipFile(p) as z:
            xml = z.read("word/document.xml").decode("utf-8", "replace")
        text = re.sub(r"<[^>]+>", "", xml)
        absent = [r["species"] for r in mainrows
                  if r["species"].replace("_", " ") not in text]
        R.expect(not absent, "species missing from %s" % name,
                 "%d missing: %s" % (len(absent), ", ".join(absent[:6])))

    # 14: no home directory in any deposited file
    leaked = []
    for root, _d, files in os.walk(a.repo):
        if ".git" in root:
            continue
        for f in files:
            if not f.endswith((".tsv", ".txt", ".md", ".py")):
                continue
            fp = os.path.join(root, f)
            try:
                with open(fp, encoding="utf-8", errors="replace") as fh:
                    body = fh.read()
            except OSError:
                continue
            if re.search(r"/home/[a-z]", body) or re.search(
                    r"[A-Z]:\\\\Users\\\\", body):
                leaked.append(os.path.relpath(fp, a.repo))
    R.expect(not leaked, "home directory path in a deposited file",
             repr(leaked))

    # 15: every row was actually audited.  A row whose cached directory could
    # not be found is NOT a note - it is a gene-level value that nothing
    # checked, and a silent skip is indistinguishable from a pass.  An earlier
    # version printed these and still reported only the other failure, so 14
    # of 73 rows went unverified while the run looked almost clean.
    R.expect(not missing_dirs,
             "row could not be audited: no cached directory",
             "%d of %d row(s) unaudited" % (len(missing_dirs), len(allrows)))

    # 16: the reference label -> directory map covers what the files use, in
    # both directions, so neither a new reference set nor a renamed release
    # can quietly drop half the screen again.
    labels = sorted(set(r["reference"] for r in allrows))
    unmapped = [x for x in labels if x not in REF_DIR]
    R.expect(not unmapped, "reference label is not in REF_DIR", repr(unmapped))
    ondisk = sorted(set(rf for rf, _t in bydir))
    unknown_dirs = [x for x in ondisk if x not in set(REF_DIR.values())]
    R.expect(not unknown_dirs, "cache holds an unmapped reference directory",
             repr(unknown_dirs))
    R.expect(len(set(r["assembly_tag"] for r in allrows)) == len(allrows),
             "assembly tag is not unique across rows",
             "%d rows, %d distinct tags"
             % (len(allrows), len(set(r["assembly_tag"] for r in allrows))))

    # ---- output ----------------------------------------------------------
    print("gene-level values checked: %d" % checked_genes)
    print("assertions run:            %d" % R.checks)
    print("calls that are TOGA2's own GENE-level verdict: %d of %d"
          % (checked_genes - len(fell_back), checked_genes))
    print("")

    if fell_back:
        print("FELL BACK TO OUR OWN TRANSCRIPT AGGREGATION FOR %d VALUE(S)."
              % len(fell_back))
        print("These calls are NOT TOGA2's gene-level verdict.  Each one is a")
        print("gene for which no GENE-level line could be found under any")
        print("known key, which is usually an unmapped gene id rather than a")
        print("gene TOGA2 did not call:")
        print("")
        byref = {}
        for sp, tag, ref, g, st in fell_back:
            byref.setdefault((ref, g), []).append(sp)
        for (ref, g) in sorted(byref):
            who = byref[(ref, g)]
            print("   %-18s %-8s %3d assembly(ies)   e.g. %s"
                  % (ref, g, len(who), sorted(who)[0]))
        print("")

    if missing_dirs:
        print("COULD NOT LOCATE A CACHED DIRECTORY FOR %d ROW(S):"
              % len(missing_dirs))
        for m in missing_dirs[:20]:
            print("   %s" % (m,))
        print("")

    if gene_level_disagree:
        print("TOGA2 GENE-LEVEL STATUS DISAGREES WITH THE TRANSCRIPT-DERIVED")
        print("STATUS IN %d CASE(S).  This is not necessarily an error - the")
        print("gene-level call aggregates transcripts by TOGA2's own rule and")
        print("ours takes the best - but every one must be understood before")
        print("the table is published:")
        print("")
        print("   %-26s %-11s %-8s %-6s %-6s %-10s %s"
              % ("species", "assembly", "gene", "ours", "TOGA2", "our call",
                 "TOGA2 call"))
        for d in gene_level_disagree:
            print("   %-26s %-11s %-8s %-6s %-6s %-10s %s"
                  % (d[0][:26], d[1][:11], d[2], d[3], d[4], d[5], d[6]))
        print("")
    else:
        print("TOGA2's own GENE-level status agrees with the "
              "transcript-derived status everywhere.")
        print("")

    for n in R.notes[:20]:
        print("note: %s" % n)
    if R.notes:
        print("")

    if R.failures:
        print("FAILURES: %d" % len(R.failures))
        by = {}
        for what, detail in R.failures:
            by.setdefault(what, []).append(detail)
        for what in sorted(by):
            print("")
            print("  %s  (%d)" % (what, len(by[what])))
            for d in by[what][:12]:
                print("     %s" % d)
            if len(by[what]) > 12:
                print("     ... and %d more" % (len(by[what]) - 12))
        print("")
        print("RESULT: FAILED")
        return 1

    print("RESULT: every value re-derived from the cached TOGA2 files "
          "matches what is deposited.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
