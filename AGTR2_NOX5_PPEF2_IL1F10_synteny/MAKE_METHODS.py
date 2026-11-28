#!/usr/bin/env python3
"""
MAKE_METHODS.py - assemble MATERIALS_AND_METHODS.md from the files the run itself wrote.

Every number, version, accession and parameter in the output is read from SYNTENY_run_log.txt,
SYNTENY_controls.txt, SYNTENY_locations.tsv and the per-gene <GENE>_methods.txt that SYNTENY_SCAN.py
generates about its own run. No sentence states a figure that was typed here, so the Methods cannot
drift from what was executed: re-run the analysis with different parameters and this file changes
with it.

What it will NOT do is invent the parts a person has to write. Where the Methods needs a judgement -
why these species, what the result means - it emits a marked placeholder:

    <<WRITE: ...>>

and lists every one at the end of the run, so an unfinished section is impossible to miss and
impossible to submit by accident.

Usage:
  python MAKE_METHODS.py --run synteny_final --out MATERIALS_AND_METHODS.md
  [--table Locus_maps.xlsx] [--figures figures]
"""
import argparse
import csv
import datetime


def build_date():
    """The date this file claims to be generated on - SOURCE_DATE_EPOCH if set, else today.

    Same reasoning as the workbook: the Methods should say when it was made, and that stamp is
    also the thing that stops two runs over identical data producing identical files. Honouring
    SOURCE_DATE_EPOCH keeps both properties, so a deposit can be checksummed and verified.
    """
    import os as _os
    sde = (_os.environ.get("SOURCE_DATE_EPOCH") or "").strip()
    if sde.isdigit():
        return datetime.datetime.fromtimestamp(int(sde), datetime.timezone.utc).date()
    return datetime.date.today()
import hashlib
import os
import re
import sys


def read(path):
    try:
        return open(path, encoding="utf-8", errors="replace").read()
    except OSError:
        return ""


def md5(path):
    h = hashlib.md5()
    try:
        with open(path, "rb") as fh:
            for b in iter(lambda: fh.read(1 << 20), b""):
                h.update(b)
    except OSError:
        return "-"
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description="Generate the Methods from a run's own output")
    ap.add_argument("--run", required=True, help="the SYNTENY_SCAN.py --out directory")
    ap.add_argument("--out", default="MATERIALS_AND_METHODS.md")
    ap.add_argument("--table", default="Locus_maps.xlsx")
    ap.add_argument("--figures", default="figures")
    ap.add_argument("--genomes", default="genomes.tsv")
    ap.add_argument("--answers", default="METHODS_ANSWERS.md",
                    help="file supplying the passages that need human judgement, one per "
                         "'## key' heading (default: METHODS_ANSWERS.md)")
    a = ap.parse_args()
    if not os.path.isdir(a.run):
        sys.exit("ERROR: no such run directory: %s" % a.run)

    # Passages that cannot be derived from the run. They live in their own file rather than being
    # typed into the generated Methods, because this script overwrites that file on every run and a
    # hand-edit would be lost silently - which is the whole reason the placeholders existed.
    answers = {}
    if os.path.exists(a.answers):
        key, buf = None, []
        for ln in open(a.answers, encoding="utf-8-sig"):
            if ln.startswith("## "):
                if key:
                    answers[key] = "\n".join(buf).strip()
                key, buf = ln[3:].strip(), []
            elif key is not None:
                buf.append(ln.rstrip("\n"))
        if key:
            answers[key] = "\n".join(buf).strip()
        answers = {k: v for k, v in answers.items() if v}

    log = read(os.path.join(a.run, "SYNTENY_run_log.txt"))
    controls = read(os.path.join(a.run, "SYNTENY_controls.txt"))
    if not log:
        sys.exit("ERROR: no SYNTENY_run_log.txt in %s" % a.run)

    todo, L = [], []

    def W(what, key=None):
        """The passage, if it has been written; otherwise a placeholder and an entry in the list
        printed at the end of the run. A key with no text in the answers file is still a to-do, so
        deleting a section there reopens it rather than silently dropping it."""
        if key and answers.get(key):
            return answers[key]
        todo.append(what if not key else "%s  [%s in %s]" % (what, key, a.answers))
        return "<<WRITE: %s>>" % what

    # ---------------------------------------------------------------- facts, read from the log
    ver = next((l for l in log.splitlines() if l.startswith("tblastn:")), "")
    if not ver:
        ver = next((l for l in log.splitlines() if "tblastn" in l and "+" in l), "").strip()
    cmd = next((l[9:] for l in log.splitlines() if l.startswith("command:")), "")
    ref = next((l[11:] for l in log.splitlines() if l.startswith("reference:")), "")
    anchors = [l.strip() for l in log.splitlines() if re.match(r"^[A-Z0-9]+\s+\S+ - \[", l.strip())]
    queries, assemblies, section = [], [], None
    for l in log.splitlines():
        if l.strip() == "queries":
            section = "q"
            continue
        if l.strip() == "assemblies":
            section = "a"
            continue
        if not l.startswith("  "):
            section = None if l.strip() else section
            continue
        if section == "q":
            queries.append(l.strip())
        elif section == "a":
            assemblies.append(l.strip())

    # species and genes, from the locations table
    loc = os.path.join(a.run, "SYNTENY_locations.tsv")
    species, genes, targets = [], [], []
    if os.path.exists(loc):
        for r in csv.DictReader(open(loc, newline="", encoding="utf-8"), delimiter="\t"):
            if r["species"] not in species:
                species.append(r["species"])
            if r["gene"] not in genes:
                genes.append(r["gene"])
            if r["role"] == "target" and r["gene"] not in targets:
                targets.append(r["gene"])

    # one per-gene methods file carries the sentences common to every locus
    # One per-gene methods file carries the sentences that are identical for every locus. It is
    # written about ITS gene, so the gene's name and its own per-gene counts are removed here:
    # presenting one locus's numbers as if they described all fifteen would be false.
    per_gene, per_gene_of = "", ""
    for g in targets:
        p = os.path.join(a.run, g, "%s_methods.txt" % g)
        if os.path.exists(p):
            per_gene, per_gene_of = read(p), g
            break
    if per_gene:
        per_gene = re.sub(r"\b(?:a|an) %s orthologue\b" % re.escape(per_gene_of),
                          "an orthologue of the gene", per_gene)
        per_gene = re.sub(r"\b%s\b(?!_)" % re.escape(per_gene_of), "the gene", per_gene)
        per_gene = re.sub(r"the gene_shared_disruptions\.txt", "<GENE>_shared_disruptions.txt",
                          per_gene)
        # a count that is true of one locus only
        per_gene = re.sub(r"\s*The interval was readable in \d+ of \d+ assemblies\.", "", per_gene)

    # ---------------------------------------------------------------- the document
    L.append("# Materials and Methods")
    L.append("")
    L.append("*Generated by `MAKE_METHODS.py` from the output of the run itself on %s. Every "
             "parameter, version and accession below is read from that run's own files; nothing "
             "is transcribed by hand.*" % build_date().isoformat())
    L.append("")

    L.append("## Genome assemblies")
    L.append("")
    L.append(W("one sentence on why these %d assemblies and not others" % len(species), "panel"))
    L.append("")
    L.append("%d genome assemblies were screened. Each was obtained from NCBI under the accession "
             "listed below; no assembly sequence is redistributed with this repository, and the "
             "analysis reads each one directly from the downloaded NCBI archive." % len(species))
    L.append("")
    L.append("| species | assembly |")
    L.append("|---|---|")
    for s in assemblies:
        sp, _, prov = s.partition(" ")
        acc = re.match(r"(GC[AF]_\d+\.\d+)", prov.strip())
        L.append("| *%s* | %s |" % (sp.replace("_", " "), acc.group(1) if acc else prov.strip()))
    L.append("")

    L.append("## Query proteins")
    L.append("")
    L.append("Query proteins were taken from the annotation of %s by gene symbol. The protein "
             "used for each gene, with its accession and length:" % (ref or W("the reference")))
    L.append("")
    L.append("| gene | protein | length | reference locus |")
    L.append("|---|---|---|---|")
    for q in queries:
        # the log line is "GENE  <source text, with spaces>  <scaffold:start-end(strand)>"
        m = re.match(r"^(\S+)\s+(.*?)\s*(N[CWTZ]_[\w.]+:\d+-\d+\([+-]\))?$", q)
        if not m:
            continue
        gene, src, locus = m.group(1), m.group(2).strip(), m.group(3) or "-"
        acc = re.search(r"\b([NX]P_[\w.]+)\b", src)
        aa = re.search(r"\((\d+) aa\)", src)
        L.append("| %s | %s | %s | %s |" % (gene, acc.group(1) if acc else src,
                                            (aa.group(1) + " aa") if aa else "-", locus))
    L.append("")

    L.append("## Search, chaining and identification")
    L.append("")
    if per_gene:
        body = per_gene.split("\n\n")
        for para in body:
            p = para.strip().replace("\n", " ")
            if p.startswith("METHODS") or p.startswith("Generated by"):
                continue
            # "Anchors." is skipped: that paragraph names ONE locus's anchors, and the section
            # below lists all of them
            if p.startswith(("Search.", "Identification.", "Locus.", "Disruptions.")):
                L.append(p)
                L.append("")
    else:
        L.append(W("the search description - no per-gene methods file was found in the run"))
        L.append("")
    L.append("Software: %s." % (ver or W("the BLAST+ version")))
    L.append("")
    L.append("The exact command was:")
    L.append("")
    L.append("```")
    L.append(cmd or W("the command line"))
    L.append("```")
    L.append("")

    L.append("## Loci and anchors")
    L.append("")
    L.append("Each gene was bracketed by two anchor genes, chosen so that no anchor is itself a "
             "gene under test and no anchor is one the screen recovered unreliably. Fall-back "
             "anchors, separated by `|`, are used where the nearer one is not found:")
    L.append("")
    L.append("```")
    L.extend(anchors or [W("the anchor list")])
    L.append("```")
    L.append("")

    L.append("## Controls")
    L.append("")
    sc = controls.split("VERDICTS")[0].strip() if "VERDICTS" in controls else controls.strip()
    if sc:
        L.append("```")
        L.extend(sc.splitlines()[:24])
        L.append("```")
    else:
        L.append(W("the search controls"))
    L.append("")

    L.append("## Table and figure")
    L.append("")
    L.append("`MAKE_LOCUS_TABLE.py` builds the workbook and `MAKE_STATUS_HEATMAP.py` the figure, "
             "both from `SYNTENY_locations.tsv` and the per-gene disruption tables. "
             "`VERIFY_LOCUS_TABLE.py` re-derives every cell of the workbook from those files "
             "independently of the script that wrote it, and exits non-zero on any disagreement.")
    L.append("")
    L.append("Coverage is the fraction of the reference protein recovered by the chained tblastn "
             "model. It is bounded below 100% for proteins carrying low-complexity or "
             "transmembrane segments, which the default filter masks, so coverage is compared "
             "between species within a gene and never between genes.")
    L.append("")
    L.append(W("the Intact / Degraded cut-off used and the sensitivity statement - both are "
               "printed on the Results sheet of the workbook", "cutoff"))
    L.append("")

    L.append("## Data and code availability")
    L.append("")
    L.append("| file | md5 |")
    L.append("|---|---|")
    for f in sorted(os.listdir(".")):
        if f.endswith((".py", ".sh")) and os.path.isfile(f):
            L.append("| `%s` | %s |" % (f, md5(f)))
    for extra in (a.table,):
        if os.path.exists(extra):
            L.append("| `%s` | %s |" % (extra, md5(extra)))
    L.append("")
    L.append(W("the repository URL and, if archived, the Zenodo DOI", "availability"))
    L.append("")

    out = "\n".join(L) + "\n"
    open(a.out, "w", encoding="utf-8", newline="\n").write(out)
    print("wrote %s (%d lines)" % (os.path.abspath(a.out), len(L)))
    if todo:
        print("\n%d section(s) still need you - search the file for <<WRITE:" % len(todo))
        for t in todo:
            print("  - %s" % t)
    else:
        print("\nnothing left marked <<WRITE:")


if __name__ == "__main__":
    main()
