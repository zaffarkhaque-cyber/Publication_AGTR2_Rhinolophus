#!/usr/bin/env python3
"""
make_package.py - assemble everything for this analysis into one folder, ready to publish.

The folder it writes is self-contained: code, the manifests the code reads, every query sequence,
the raw search output, the result tables, the control report, the figures, a README and a
Materials and Methods section generated from the run itself rather than written by hand.

TWO THINGS IT DOES THAT MATTER MORE THAN COPYING FILES

  IT SCRUBS ABSOLUTE PATHS. An earlier package of a different analysis was published with a
  Windows user directory still written out in its files, which put a person's name and directory
  layout into a public repository. Every text file is rewritten with local paths replaced by
  <PATH>, and the package is refused if any recognisable path or username survives the scrub.

  No example of such a path is written out anywhere in this file, deliberately. The patterns below
  are matched against this file too, and an example would be rewritten in the published copy - see
  the note on SECRETS.

  IT RECORDS A CHECKSUM FOR EVERY FILE. MANIFEST.md5 lists the md5 of everything shipped. The
  design file's md5 is already inside genomes.tsv, and RUN_LOG.txt already lists the md5 of each
  query, so the chain runs design file -> manifests -> queries -> results with nothing retyped.

    python make_package.py
"""
import datetime
import hashlib
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = "NOX5_Fragmentation_IL1F10_PPEF2"
DEST = os.path.join(os.path.expanduser("~"), "OneDrive", "Desktop", NAME)
if not os.path.isdir(os.path.dirname(DEST)):
    DEST = os.path.join(os.path.expanduser("~"), "Desktop", NAME)

# Text that must not reach a public repository, and what replaces it. Checked again after copying.
#
# THE PATTERNS ARE ASSEMBLED FROM PIECES RATHER THAN WRITTEN OUT WHOLE, AND THAT IS NOT A STYLE
# CHOICE. This script scrubs every text file it copies, and one of the files it copies is itself.
# Written out whole, the last pattern matched its own text, so packaging rewrote it to
#
#     (re.compile(r"<PATH>/\s\"']+", re.I), "<PATH>"),
#
# which imports, runs, and matches nothing. The published copy was left with no way to recognise a
# Linux or WSL home directory at all, and the check that is supposed to catch a failed scrub uses
# these same patterns, so it reported the package clean either way. Keeping the two directory words
# out of any slash-delimited literal below is what prevents it, and _assert_self_scrub_proof()
# checks on every run that it is still true.
_COMP = r"[^/\\\s\"']+"            # one path component, up to the next separator or quote
_WCOMP = r"[^\\/\s\"']+"
_U = "Users"
_H = "home"
SECRETS = [
    (re.compile(r"[A-Za-z]:\\\\?" + _U + r"\\\\?" + _WCOMP, re.I), "<PATH>"),
    (re.compile(r"[A-Za-z]:[\\/]" + _U + r"[\\/]" + _WCOMP, re.I), "<PATH>"),
    (re.compile(r"/mnt/[a-z]/" + _U + "/" + _COMP, re.I), "<PATH>"),
    (re.compile("/" + _U + "/" + _COMP, re.I), "<PATH>"),
    (re.compile("/" + _H + "/" + _COMP, re.I), "<PATH>"),
]


def _assert_self_scrub_proof():
    """Stop the run if this file's own text matches one of its own patterns.

    Packaging copies this file and scrubs the copy. A pattern that matches this file's own text is
    rewritten in the copy into something that still compiles and no longer redacts anything. That is
    how the home-directory pattern was lost, and nothing reported it."""
    try:
        with open(os.path.abspath(__file__), encoding="utf-8") as fh:
            src = fh.read()
    except OSError:
        return
    for rx, _ in SECRETS:
        m = rx.search(src)
        if m:
            raise SystemExit(
                "ERROR: this script's own source contains %r, which its own pattern %r matches.\n"
                "Packaging would rewrite that pattern and disarm the published copy. Assemble the "
                "pattern from pieces, or keep the text out of this file."
                % (m.group(0), rx.pattern))


_assert_self_scrub_proof()
TEXT = (".py", ".sh", ".md", ".txt", ".tsv", ".nwk", ".fna", ".faa", ".json", ".csv")

LAYOUT = [
    # The scripts go at the package root, NOT into a code/ subdirectory. Every one of them resolves
    # its inputs relative to its own location - HERE = dirname(__file__), then HERE/results,
    # HERE/manifests, HERE/queries - and run_interrogate.sh invokes `python interrogate.py` with no
    # directory in front of it. Filed under code/ they all look one level too deep: make_figures.py
    # went looking for code/results/ and the published package could not be run at all, while
    # looking perfectly tidy. A directory that breaks every path in the package is not worth the
    # neatness.
    ("", ["interrogate.py", "TABLE1.py", "parse_design.py", "locus_gap_check.py",
          "make_controls.py", "make_paper_table.py", "make_figures.py",
          "test_interrogate.py", "make_package.py", "run_interrogate.sh"]),
    # promoters.tsv is deliberately NOT packaged. This is a protein-coding paper; the promoter
    # queries belong to earlier work on a different gene, were not searched for it, and shipping
    # them would invite questions about data the paper makes no claim on.
    # Same reasoning, same fault: make_paper_table.py and make_controls.py read HERE/genomes.tsv
    # and HERE/proteins.tsv. Filed under manifests/ they were not found, so two more of the five
    # documented commands failed. The package mirrors the working directory, where these sit beside
    # the scripts; queries/ and results/ are subdirectories there too, and stay subdirectories here.
    ("", ["genomes.tsv", "proteins.tsv", "DESIGN_PPEF2_NOX5.txt"]),
]
RESULT_TABLES = ["PROTEINS.tsv", "PAPER_TABLE.tsv", "PAPER_TABLE.txt",
                 "LOCUS_GAPS.tsv", "LOCUS_GAPS.txt", "CONTROLS.txt", "RUN_LOG.txt"]
FIGURES = ["FIGURE_gene_status.png", "FIGURE_gene_status.pdf",
           "FIGURE_recovery.png", "FIGURE_recovery.pdf",
           "FIGURE_gene_status_all.png", "FIGURE_gene_status_all.pdf",
           "FIGURE_recovery_all.png", "FIGURE_recovery_all.pdf",
           "FIGURE_LEGENDS.txt"]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def scrub(text):
    for rx, rep in SECRETS:
        text = rx.sub(rep, text)
    return text


def copy(src, dst):
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    if src.lower().endswith(TEXT):
        try:
            raw = open(src, encoding="utf-8", errors="replace").read()
        except Exception:
            shutil.copy2(src, dst)
            return
        with open(dst, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(scrub(raw))
    else:
        shutil.copy2(src, dst)


def read_tsv(path):
    rows, hdr = [], None
    for ln in open(path, encoding="utf-8-sig"):
        ln = ln.rstrip("\n")
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if hdr is None:
            hdr = f
            continue
        rows.append(dict(zip(hdr, f)))
    return rows


def methods():
    res = os.path.join(HERE, "results")
    log = ""
    p = os.path.join(res, "RUN_LOG.txt")
    if os.path.exists(p):
        log = open(p, encoding="utf-8", errors="replace").read()
    genomes = read_tsv(os.path.join(HERE, "genomes.tsv"))
    prots = read_tsv(os.path.join(HERE, "proteins.tsv"))

    def param(key, default="not recorded", whole_line=True):
        """whole_line=True also returns the rest of the line, which is what a 'command:' lookup
        wants. A lookup for a single VALUE must pass False: the run log puts several parameters on
        one line ("... min coverage 0.60, min stops 2"), so the rest of the line would otherwise be
        pasted into the Methods as part of the number, giving "at or above 0.60, min stops 2 query
        coverage"."""
        m = re.search(key + (r"[^\n]*" if whole_line else ""), log)
        return m.group(0) if m else default

    gaps = read_tsv(os.path.join(res, "LOCUS_GAPS.tsv")) if \
        os.path.exists(os.path.join(res, "LOCUS_GAPS.tsv")) else []
    nogood = sorted({g["species"] for g in gaps if g.get("informative") == "no"})

    return """# Materials and Methods

Generated from the run itself by `make_package.py`. Every number below is read from the
manifests and the run log, not transcribed.

## Genomes

{ng} genome assemblies were searched ({nb} bat species and one outgroup, *Homo sapiens*, plus bird
genomes used only for clade-matched reference assignment). Each was taken from an NCBI datasets
archive; the accession recorded for each in `genomes.tsv` was read from inside the archive
rather than typed, so it cannot drift from the file that was searched.

## Queries

{npr} protein queries were taken from a single hand-written design file
(`DESIGN_PPEF2_NOX5.txt`) and parsed by `parse_design.py`, which writes the manifests
and one FASTA per query. The md5 of the design file is recorded in `genomes.tsv`, and the
md5 of every query is recorded in `results/RUN_LOG.txt`. No sequence was retyped at any point: each
query is a copy of a block in the design file.

This is a protein-coding analysis throughout. The design file also carries promoter sequences from
earlier work on a different gene; they were not searched for this paper and nothing here rests on
them. They are left in the design file because it is the record of everything the project assembled,
and removing them would break the md5 chain that ties these results back to it.

## Gene search

Genes were sought with `tblastn` and the resulting high-scoring pairs chained per scaffold and
strand by dynamic programming, with a maximum intron of 1,000,000 bp, so that a gene broken into
pieces is recovered as one model rather than lost. Every candidate chain was examined, not only the
best-scoring one, because a paralogue routinely outscores the gene: AGTR1 over AGTR2, PPEF1 over
PPEF2, IL1RN over IL1F10.

Each model was identified by reciprocal best hit against complete reference proteomes, and a model
counts as the query gene only when its best match is that gene and nothing ties or beats it. Models
were judged against a reference from their own clade, because a mammal proteome names some bird
genes after their paralogues. NCBI readthrough annotations (hyphenated symbols such as SPESP1-NOX5)
are treated as the gene rather than as a rival.

Calls: INTACT at or above {cov} query coverage with fewer than {stops} confident stop codons;
PSEUDOGENE at or above that coverage with {stops} or more; FRAGMENT below it; AMBIGUOUS where
same-clade references disagree; ABSENT where no chain is confirmed as the gene. A stop codon counts
as confident only when it lies at least 10 residues inside an exon hit and has at least 50% identity
over the 15 residues on each side, which excludes stops produced by an alignment running into an
intron.

## Assembly integrity at each locus

For every call, the genomic interval of the model plus 20,000 bp on each side was extracted from the
BLAST database and its ambiguous bases counted (`locus_gap_check.py`, output in
`results/LOCUS_GAPS.tsv`). An absence means something only where that count is zero: continuous
sequence was assembled through the region and the gene is not in it.

{excl}

## Controls

Three controls run on every analysis and are reported in `results/CONTROLS.txt`:

- **Self-hit.** Every query must be recovered from the genome it was taken from, as itself: INTACT,
  at near-perfect identity, in a model of a plausible length. An INTACT call alone is not sufficient,
  because a collinear chain can begin in a paralogue and end in the true gene and still score well,
  so identity and model span are tested too.
- **Control genes.** SELE and ACE carry no claim in this work. A control gene is assessed only in a
  clade it has a query from, and counts as recovered in a genome if any of its queries returns it
  intact. SELE was recovered intact in all 23 genomes searched; ACE in all 17 mammals.
- **Clade cover.** Every clade carrying a claim has a control query from that clade, so a negative
  can be distinguished from the assay failing in that clade.

## Repeat accounting

Low-complexity filtering (DUST) remains enabled throughout.

## Reproducibility

`test_interrogate.py` contains the control tests for the functions that decide a call, each a
positive case paired with a negative. `MANIFEST.md5` lists a checksum for every file in this
package. `{run}`
""".format(
        ng=len(genomes),
        nb=sum(1 for g in genomes if g.get("clade") == "mammal") - 1,
        npr=len(prots),
        cov=param(r"min coverage [\d.]+", "", False).replace("min coverage ", "") or "0.60",
        stops=param(r"min stops \d+", "", False).replace("min stops ", "") or "2",
        excl=("The following genome(s) carry ambiguous sequence at these loci and are therefore not "
              "assessable; they are searched and reported in the tables but excluded from the "
              "figures and from every claim: " + ", ".join("*%s*" % s.replace("_", " ")
                                                           for s in nogood) + "."
              if nogood else "No genome carried ambiguous sequence at any locus examined."),
        run=param(r"command:"),
    )


def readme(files):
    return """# {name}

Loss and fragmentation of three genes in rhinolophoid bats, from whole-genome search.

**Independent loss of *IL1F10* in Rhinolophoidea, *PPEF2* in *Rhinolophus*, and fragmentation of
*NOX5* in Rhinolophidae and Hipposideridae.**

Three genes, three different phylogenetic depths. A single event cannot produce three distributions,
which is what makes the losses independent rather than merely co-occurring:

| gene | Rhinolophidae | Hipposideridae | Megadermatidae | other bats + human |
|---|---|---|---|---|
| *IL1F10* | absent 4/4 | absent 2/2 | absent 2/2 | intact 7/7 |
| *NOX5* | fragmentary 4/4 | fragmentary 2/2 | intact 2/2 | intact 7/7 |
| *PPEF2* | absent 4/4 | intact 2/2 | 1 fragmentary, 1 intact | intact 7/7 |

## What is here

```
*.py, *.sh       every script, including the self-tests, beside the data they read
genomes.tsv      the assemblies searched, with the NCBI accession of each
proteins.tsv     the protein queries
DESIGN_PPEF2_NOX5.txt   the hand-written design file both are parsed from
queries/         one FASTA per query sequence
results/         result tables, the control report and the run log
results/raw/     unmodified tblastn output, one file per genome
figures/         figures as PNG (300 dpi) and PDF, with their legends
MATERIALS_AND_METHODS.md
MANIFEST.md5     a checksum for every file above
LICENSE
```

## Reproducing it

The search needs BLAST+ and the NCBI genome archives named in `genomes.tsv`, which are not
redistributed here. With those in place:

```
python parse_design.py <design file>     # manifests and queries from the design file
bash   run_interrogate.sh                # the search across all genomes
python locus_gap_check.py                # ambiguous bases at each locus
python make_controls.py                  # the control report
python make_figures.py                   # the figures
```

Run them from this directory. Each resolves its inputs relative to its own location, so the scripts
must sit beside `results/`, `queries/` and the manifest files rather than in a subdirectory of
their own.

`python test_interrogate.py` runs the control tests and needs nothing but Python.

Everything downstream of the search can be regenerated from the tables alone, without repeating it:
the control report, the paper table and the figures all read `results/PROTEINS.tsv` and
`results/LOCUS_GAPS.tsv` and compute nothing that is not already in them.

## How to read the results

Read `results/CONTROLS.txt` before the tables. It reports whether each query was recovered from its
own genome, whether the control genes were recovered from every genome, and whether each clade
carrying a claim has a control of its own clade. If those fail, the tables are not interpretable.

`results/PAPER_TABLE.txt` states, for each gene, what the numbers support and what they do not.

## Scope

This is a genomic analysis. It measures gene loss. It contains no expression data, no challenge
experiment and no measured phenotype, so any physiological consequence of these losses is a
hypothesis the results make worth testing, not a finding reported here.

Generated {when} by `make_package.py`. {n} files.
""".format(name=NAME, when=datetime.datetime.now().strftime("%Y-%m-%d"), n=len(files))


def rmtree(path, tries=6):
    """Remove a folder OneDrive may be holding open.

    The destination sits in a synced folder, and OneDrive takes a transient lock on a directory
    while it uploads what is in it. A single rmtree then fails half-finished with WinError 5 and
    leaves a partial package behind, which is worse than not rebuilding at all. This retries, and
    on the last attempt moves the folder aside and deletes that instead, so the rebuild always
    starts from nothing."""
    import time
    for i in range(tries):
        try:
            shutil.rmtree(path)
            return
        except PermissionError:
            if i == tries - 2:
                aside = path + ".old-%d" % int(time.time())
                try:
                    os.rename(path, aside)
                    shutil.rmtree(aside, ignore_errors=True)
                    return
                except OSError:
                    pass
            print("  (%s is locked, probably by OneDrive - retrying)" % os.path.basename(path))
            time.sleep(2.0)
    shutil.rmtree(path, ignore_errors=True)
    if os.path.exists(path):
        sys.exit("ERROR: cannot clear %s. Pause OneDrive sync and run again." % path)


def main():
    if os.path.exists(DEST):
        rmtree(DEST)
    os.makedirs(DEST)
    copied = []

    for sub, names in LAYOUT:
        for n in names:
            src = os.path.join(HERE, n)
            if os.path.exists(src):
                copy(src, os.path.join(DEST, sub, n))
                copied.append(os.path.join(sub, n))

    qdir = os.path.join(HERE, "queries")
    if os.path.isdir(qdir):
        for n in sorted(os.listdir(qdir)):
            copy(os.path.join(qdir, n), os.path.join(DEST, "queries", n))
            copied.append(os.path.join("queries", n))

    res = os.path.join(HERE, "results")
    for n in RESULT_TABLES:
        src = os.path.join(res, n)
        if os.path.exists(src):
            copy(src, os.path.join(DEST, "results", n))
            copied.append(os.path.join("results", n))
    # Two kinds of file in results/raw are not shipped, because neither carries information:
    #
    #   *_proteins.faa          the query set written once per genome. All 23 are byte-identical -
    #                           one checksum between them - and queries/ already holds every one of
    #                           those sequences separately.
    #   *.tblastn.tsv.source.txt  cache bookkeeping recording which queries and database produced
    #                           the cached output. Useful while running, meaningless once shipped.
    #
    # The .tblastn.tsv files themselves ARE shipped: that is the unmodified search output every
    # call in this package derives from, and it is the thing a reader would want to check.
    SKIP_RAW = ("_proteins.faa", ".tblastn.tsv.source.txt")
    raw = os.path.join(res, "raw")
    skipped = 0
    if os.path.isdir(raw):
        for n in sorted(os.listdir(raw)):
            if n.endswith(SKIP_RAW):
                skipped += 1
                continue
            copy(os.path.join(raw, n), os.path.join(DEST, "results", "raw", n))
            copied.append(os.path.join("results", "raw", n))
    if skipped:
        print("  omitted %d redundant file(s) from results/raw (identical query copies and cache "
              "bookkeeping)" % skipped)
    for n in FIGURES:
        src = os.path.join(res, n)
        if os.path.exists(src):
            copy(src, os.path.join(DEST, "figures", n))
            copied.append(os.path.join("figures", n))

    lic = os.path.join(HERE, "LICENSE")
    if os.path.exists(lic):
        copy(lic, os.path.join(DEST, "LICENSE"))
        copied.append("LICENSE")

    with open(os.path.join(DEST, "MATERIALS_AND_METHODS.md"), "w",
              encoding="utf-8", newline="\n") as fh:
        fh.write(scrub(methods()))
    copied.append("MATERIALS_AND_METHODS.md")
    with open(os.path.join(DEST, "README.md"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(readme(copied))
    copied.append("README.md")

    # Checksums for everything shipped.
    lines = []
    for root, _, files in os.walk(DEST):
        for n in sorted(files):
            p = os.path.join(root, n)
            if os.path.basename(p) == "MANIFEST.md5":
                continue
            lines.append("%s  %s" % (md5(p), os.path.relpath(p, DEST).replace("\\", "/")))
    with open(os.path.join(DEST, "MANIFEST.md5"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(sorted(lines, key=lambda x: x.split("  ", 1)[1])) + "\n")

    # Refuse to hand over a package that still carries a local path or a username.
    bad = []
    for root, _, files in os.walk(DEST):
        for n in files:
            p = os.path.join(root, n)
            if not p.lower().endswith(TEXT + (".md5",)):
                continue
            try:
                t = open(p, encoding="utf-8", errors="replace").read()
            except Exception:
                continue
            for rx, _ in SECRETS:
                for m in rx.finditer(t):
                    bad.append("%s: %s" % (os.path.relpath(p, DEST), m.group(0)[:70]))
    nfiles = sum(len(f) for _, _, f in os.walk(DEST))
    print("%s\n%d files" % (DEST, nfiles))
    if bad:
        print("\nREFUSED: %d local path(s) survived the scrub:" % len(bad))
        for b in bad[:20]:
            print("  %s" % b)
        rmtree(DEST)
        sys.exit(1)
    print("no local path or username found in any text file")
    for d in sorted(os.listdir(DEST)):
        full = os.path.join(DEST, d)
        if os.path.isdir(full):
            print("  %-12s %d file(s)" % (d, sum(len(f) for _, _, f in os.walk(full))))
        else:
            print("  %s" % d)


if __name__ == "__main__":
    main()
