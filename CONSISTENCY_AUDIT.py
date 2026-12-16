#!/usr/bin/env python3
"""Audit the deposited tables for terminology and call consistency.

A manuscript that reports one locus in four analyses has to say the same thing about it
every time. This script is the check. It reads only deposited result tables, states every
disagreement it finds, and exits non-zero if there is one, so that a disagreement cannot
be missed by reading past it.

It asserts nothing of its own. Every line it prints names the file a value came from, so
any finding can be taken straight back to its source and confirmed by hand.

    python3 CONSISTENCY_AUDIT.py            # report
    python3 CONSISTENCY_AUDIT.py --quiet    # findings only, no passing sections

Exit status: 0 no disagreement, 1 at least one, 2 a table could not be read.
"""

import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# --------------------------------------------------------------------------------------
# The controlled vocabulary.
#
# Three sets of words are in use across the deposited tables for what is one question: is
# the gene there, is it broken, is it gone. They are listed here rather than guessed at,
# and mapped onto three neutral states so that tables written in different vocabularies
# can be compared at all. That mapping is the only interpretive step in this script, and
# it is on this page, where a reader can disagree with it.
# --------------------------------------------------------------------------------------

PRESENT, BROKEN, GONE, UNKNOWN = "present", "broken", "gone", "unknown"

VOCABULARIES = {
    "A  FOUND / FOUND_DISRUPTED / NOT_FOUND": {
        "FOUND": PRESENT, "FOUND_DISRUPTED": BROKEN, "NOT_FOUND": GONE,
    },
    "B  INTACT / PSEUDOGENE / NO_AGTR2": {
        "INTACT": PRESENT, "PSEUDOGENE": BROKEN, "NO_AGTR2": GONE,
    },
    "C  yes / no": {"yes": PRESENT, "no": GONE},
}

WORD_TO_STATE = {}
for _vocab, _m in VOCABULARIES.items():
    for _w, _s in _m.items():
        WORD_TO_STATE.setdefault(_w, _s)

# Every deposited table that carries a call, with the column holding it. Kept as data so
# that adding an analysis to the audit is one line here and nothing else.
#
# The last field says whether the table's call may be compared with the others. Three of
# these ask one question of one thing - is the AGTR2 coding sequence present, broken or
# gone - so they must agree, and any disagreement is a finding. The promoter screen does
# not: it asks whether a defined window of upstream sequence is recoverable, which is a
# different assay on a different piece of DNA, and it answers once per query rather than
# once per gene, so one species carries three AGTR2 rows that are entitled to differ.
# Comparing it with the others produced 43 findings on a repository that has none - every
# one of them an artefact of treating two assays as one. Its vocabulary is still audited
# in section 1; only the cross-analysis comparison excludes it.
COMPARABLE, SEPARATE_ASSAY = True, False

CALL_TABLES = [
    ("TABLE1/results/TABLE1.tsv", "\t", "species", "AGTR2 call", "AGTR2", COMPARABLE),
    ("AGTR2_Genomic_Orthology/results/ORTHOLOGY.tsv", "\t", "species", "call", "AGTR2",
     COMPARABLE),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/INTERGENIC.tsv", "\t",
     "species", "AGTR2 genome-wide call", "AGTR2", COMPARABLE),
    ("Promoter_FBP2_AGTR2_Screen/results/SCREEN.tsv", "\t", "species", "detected", None,
     SEPARATE_ASSAY),
]

TABLE1 = "TABLE1/results/TABLE1.tsv"
STOP_MAP = "TABLE1/results/TABLE1_stop_codon_map.tsv"


def read_table(relpath, sep):
    """Rows of a deposited table as dicts, comment lines dropped."""
    path = os.path.join(HERE, relpath)
    if not os.path.exists(path):
        return None
    with open(path, newline="", encoding="utf-8", errors="replace") as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    if not lines:
        return []
    return list(csv.DictReader(lines, delimiter=sep))


def gene_column(row):
    """The gene a row is about, whichever of the usual spellings the table uses."""
    for key in ("gene", "locus"):
        if key in row and row[key]:
            return row[key].strip()
    return None


class Report:
    def __init__(self, quiet):
        self.quiet = quiet
        self.findings = 0
        self.unreadable = 0

    def head(self, text):
        print("\n" + text)
        print("=" * len(text))

    def ok(self, text):
        if not self.quiet:
            print("    ok      " + text)

    def note(self, text):
        if not self.quiet:
            print("            " + text)

    def finding(self, text):
        self.findings += 1
        print("    FINDING " + text)

    def missing(self, relpath):
        self.unreadable += 1
        print("    MISSING " + relpath + " - not audited")


# --------------------------------------------------------------------------------------
# 1. Which vocabulary each table speaks
# --------------------------------------------------------------------------------------

def audit_vocabulary(rep):
    rep.head("1. Call vocabulary in each deposited table")
    rep.note("One question - present, broken or gone - asked in more than one set of")
    rep.note("words. Different words are not an error; the same word meaning two things")
    rep.note("would be, and so would a word this page has never been told about.")
    rep.note("")
    unknown_words = []
    for relpath, sep, _sp, callcol, _gene, comparable in CALL_TABLES:
        rows = read_table(relpath, sep)
        if rows is None:
            rep.missing(relpath)
            continue
        words = sorted({r[callcol].strip() for r in rows
                        if r.get(callcol) and r[callcol].strip()})
        speaks = [name for name, m in VOCABULARIES.items() if set(words) <= set(m)]
        label = speaks[0].split()[0] if speaks else "?"
        mark = "" if comparable else "   (separate assay, see section 2)"
        print("    %-1s  %-58s %s%s" % (label, relpath, " / ".join(words), mark))
        for w in words:
            if w not in WORD_TO_STATE:
                unknown_words.append((relpath, w))
    if unknown_words:
        rep.note("")
        for relpath, w in unknown_words:
            rep.finding("call word not in any vocabulary on this page: %r in %s"
                        % (w, relpath))
            rep.note("            add it to VOCABULARIES before trusting any comparison "
                     "involving this table")


# --------------------------------------------------------------------------------------
# 2. Does every analysis say the same thing about the same gene in the same species
# --------------------------------------------------------------------------------------

def audit_calls(rep):
    rep.head("2. The same gene in the same species, analysis by analysis")
    skipped = [t[0] for t in CALL_TABLES if not t[5]]
    for s in skipped:
        rep.note("not compared here: %s" % s)
    if skipped:
        rep.note("It measures recovery of an upstream window, once per query, not whether")
        rep.note("the coding sequence is intact. Holding it against the three that do")
        rep.note("would be comparing two assays, not checking one for consistency.")
        rep.note("")

    seen = {}
    for relpath, sep, spcol, callcol, fixed_gene, comparable in CALL_TABLES:
        if not comparable:
            continue
        rows = read_table(relpath, sep)
        if rows is None:
            continue
        for r in rows:
            sp = (r.get(spcol) or "").strip()
            gene = fixed_gene or gene_column(r)
            word = (r.get(callcol) or "").strip()
            if not sp or not gene or not word:
                continue
            state = WORD_TO_STATE.get(word)
            if state is None:
                continue
            seen.setdefault((gene, sp), []).append((relpath, word, state))

    compared = {k: v for k, v in seen.items() if len(v) > 1}
    conflicts = 0
    for (gene, sp), entries in sorted(compared.items()):
        if len({e[2] for e in entries}) > 1:
            conflicts += 1
            rep.finding("%s in %s is called %s"
                        % (gene, sp, " and ".join(sorted({e[2] for e in entries}))))
            for relpath, word, state in entries:
                rep.note("              %-8s %-58s %s" % (state, relpath, word))
    print("    %d gene-species pair(s) appear in more than one table" % len(compared))
    if not conflicts:
        rep.ok("every one of them is called the same thing by every table that has it")
    else:
        rep.note("")
        rep.note("%d pair(s) disagree. A reviewer reading two figures sees both."
                 % conflicts)


# --------------------------------------------------------------------------------------
# 3. Shared inactivating mutations against the call Table 1 makes
# --------------------------------------------------------------------------------------

def audit_shared_stops(rep):
    rep.head("3. Shared inactivating mutations against the Table 1 call")
    rep.note("A stop codon at one residue in two species is the evidence that the gene")
    rep.note("was already dead in their common ancestor, and it is the centre of the")
    rep.note("hipposiderid argument. Any species carrying one must be called disrupted.")
    rep.note("This is checked against the deposited map rather than assumed.")
    rep.note("")

    rows = read_table(STOP_MAP, "\t")
    if rows is None:
        rep.missing(STOP_MAP)
        return
    t1 = read_table(TABLE1, "\t")
    if t1 is None:
        rep.missing(TABLE1)
        return

    species_cols = [c for c in rows[0]
                    if c not in ("event", "human position", "human residue", "shared by")]
    calls = {(r.get("species") or "").strip(): (r.get("AGTR2 call") or "").strip()
             for r in t1}

    shared = {sp: [] for sp in species_cols}
    for r in rows:
        if (r.get("event") or "").strip() != "STOP":
            continue
        carriers = [sp for sp in species_cols
                    if (r.get(sp) or "").strip().upper() in ("TAA", "TAG", "TGA")]
        if len(carriers) >= 2:
            for sp in carriers:
                shared[sp].append((r["human position"], sorted(set(carriers) - {sp})))

    total = sum(len(v) for v in shared.values())
    if not total:
        rep.ok("the map records no stop codon shared by two species")
        return

    for sp in species_cols:
        events = shared[sp]
        if not events:
            continue
        call = calls.get(sp)
        positions = ", ".join(p for p, _o in events)
        if call is None:
            rep.finding("%s carries shared stop(s) at %s but has no row in %s"
                        % (sp, positions, TABLE1))
        elif WORD_TO_STATE.get(call) == BROKEN:
            rep.ok("%-24s %d shared stop(s) at %-18s -> %s"
                   % (sp, len(events), positions, call))
        else:
            rep.finding("%s carries %d stop codon(s) shared with another species "
                        "(human position %s) and %s calls it %s"
                        % (sp, len(events), positions, TABLE1, call))
            for p, others in events:
                rep.note("              position %-5s also stopped in %s"
                         % (p, ", ".join(others)))

    deepest = max((len(o) + 1, p) for v in shared.values() for p, o in v)
    rep.note("")
    rep.note("            deepest shared event: human position %s, in %d species"
             % (deepest[1], deepest[0]))


# --------------------------------------------------------------------------------------
# 4. One spelling per species
# --------------------------------------------------------------------------------------

def audit_species_names(rep):
    rep.head("4. Species naming")
    names = set()
    for relpath, sep, spcol, _c, _g, _cmp in CALL_TABLES:
        rows = read_table(relpath, sep)
        if rows is None:
            continue
        for r in rows:
            sp = (r.get(spcol) or "").strip()
            if sp:
                names.add(sp)
    bad = sorted(n for n in names
                 if " " in n or "_" not in n or not n[:1].isupper()
                 or not n.replace("_", "").isalpha())
    print("    %d distinct species names across the audited tables" % len(names))
    if bad:
        for n in bad:
            rep.finding("species name not in Genus_species form: %r" % n)
    else:
        rep.ok("every name is Genus_species")

    folded = {}
    for n in names:
        folded.setdefault(n.lower().replace("_", " "), []).append(n)
    for _k, variants in sorted(folded.items()):
        if len(variants) > 1:
            rep.finding("one species under more than one spelling: %s"
                        % ", ".join(sorted(variants)))
    if not bad and all(len(v) == 1 for v in folded.values()):
        rep.ok("one spelling each, no variants")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quiet", action="store_true",
                    help="print findings only, omit the sections that pass")
    args = ap.parse_args()

    print("CONSISTENCY AUDIT")
    print("repository: %s" % HERE)

    rep = Report(args.quiet)
    audit_vocabulary(rep)
    audit_calls(rep)
    audit_shared_stops(rep)
    audit_species_names(rep)

    print("\n" + "=" * 78)
    if rep.unreadable:
        print("%d table(s) could not be read; the audit is incomplete." % rep.unreadable)
    if rep.findings:
        print("RESULT: %d finding(s). Nothing here is fixed by this script - each one is"
              % rep.findings)
        print("a decision about what the manuscript should say.")
        sys.exit(1)
    print("RESULT: no disagreement found.")
    sys.exit(2 if rep.unreadable else 0)


if __name__ == "__main__":
    main()
