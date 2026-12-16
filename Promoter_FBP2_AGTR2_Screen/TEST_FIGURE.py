#!/usr/bin/env python3
"""Self-test for make_screen_figure.py, run with the same interpreter that draws the figure.

The point of this test is one specific failure. An earlier version of the figure script kept one
result per species per gene in a dictionary slot. With a single query per class that is fine. The
moment a SECOND query of the same class is added - which is exactly what the closest-relative
control does - the second silently overwrote the first and a whole panel was drawn from the wrong
query, while still looking entirely plausible. Nothing errored and no number was out of range.

So this test feeds the figure a table with TWO bat queries and checks that both are drawn, that
no species is dropped, and that a repeat-only alignment is separated from a real detection.

Run it with the interpreter that has matplotlib - the same one run_screen.sh will use:

    python3 TEST_FIGURE.py
"""

import io
import os
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "make_screen_figure.py")

HEAD = ["species", "group", "assembly", "query", "gene", "query source assembly",
        "query length bp", "detected", "scaffold", "locus start", "locus end", "strand",
        "aligned bases", "% of query aligned", "identity %", "best E", "summed bits",
        "noise floor bits", "alignments in locus", "query bases aligned", "noise floor detail",
        "note", "query repeat intervals", "query repeat %", "aligned bases in repeat",
        "% of aligned bases in repeat", "repeat explained"]

SPECIES = [("Rhinolophus_sinicus", "Rhinolophus", "GCF_057876585.1"),
           ("Hipposideros_armiger", "Hipposideridae", "GCF_001890085.2"),
           ("Rousettus_aegyptiacus", "Other bats", "GCF_014176215.1"),
           ("Apus_apus", "Other birds", "GCF_020740795.1")]

# Two BAT queries - the case that broke before - and one bird query, per gene.
# The Hipposideros queries deliberately carry GCA_001890085.1, the accession UCSC actually serves,
# while the genome list above carries GCF_001890085.2. They are the GenBank and RefSeq copies of one
# submission, and the figure has to recognise that. If it does not, the query's class cannot be
# resolved from its source assembly, and an earlier fallback then classed it by the species being
# SEARCHED - making it same-class everywhere, including in the bird panels.
QUERIES = [("AGTR2_promoter_Rousettus_aegyptiacus", "AGTR2", "GCF_014176215.1", 1000),
           ("AGTR2_promoter_Hipposideros_armiger", "AGTR2", "GCA_001890085.1", 1000),
           ("AGTR2_promoter_Apus_apus", "AGTR2", "GCF_020740795.1", 1000),
           ("FBP2_promoter_Rousettus_aegyptiacus", "FBP2", "GCF_014176215.1", 1000),
           ("FBP2_promoter_Hipposideros_armiger", "FBP2", "GCA_001890085.1", 1000),
           ("FBP2_promoter_Apus_apus", "FBP2", "GCF_020740795.1", 630),
           # A THIRD gene, bat-only: the control locus. The gene list used to be hardcoded as
           # ("FBP2", "AGTR2"), so a third gene was searched, scored, written into the result
           # table - and then silently left out of the figure, with no error and nothing missing
           # to the eye. A gene present in the table must appear in the figure or stop it.
           ("ACE2_promoter_Hipposideros_armiger", "ACE2", "GCA_001890085.1", 1000)]

FAIL = []


def check(name, cond, detail=""):
    print("  %-64s %s%s" % (name, "ok" if cond else "FAIL", "" if cond else "   " + detail))
    if not cond:
        FAIL.append(name)


def build(path):
    rows = []
    for sp, grp, asm in SPECIES:
        for q, gene, qsrc, qlen in QUERIES:
            # a repeat-only alignment for the Rhinolophus AGTR2 row with the bat query
            repeat_only = (sp == "Rhinolophus_sinicus" and gene == "AGTR2"
                           and qsrc == "GCF_014176215.1")
            # the query's own genome, comparing accessions the way the real pipeline must:
            # GCA_001890085.1 and GCF_001890085.2 are one assembly
            selfhit = asm[4:].split(".")[0] == qsrc[4:].split(".")[0]
            if selfhit:
                det, al, pid, bits = "yes", qlen, "100.0", "1804.0"
            elif repeat_only:
                det, al, pid, bits = "yes", 104, "73.6", "60.8"
            elif gene == "FBP2":
                det, al, pid, bits = "yes", int(qlen * 0.975), "80.0", "880.0"
            else:
                det, al, pid, bits = "no", 0, "-", "0.0"
            pct = 100.0 * al / qlen
            rows.append([sp, grp, asm, q, gene, qsrc, str(qlen), det,
                         "scaf1", "100", "1100", "+", str(al), "%.1f" % pct, pid,
                         "1e-40" if det == "yes" else "-", bits, "32.0", "1",
                         ("9-112" if repeat_only else ("1-%d" % al if al else "-")),
                         "10 shuffles", "", "1-197,205-252" if gene == "AGTR2" else "-",
                         "24.5" if gene == "AGTR2" else "0.0",
                         "104" if repeat_only else "0",
                         "100.0" if repeat_only else "-",
                         "yes" if repeat_only else "no"])
    with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(HEAD) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    return len(rows)


def main():
    tmp = tempfile.mkdtemp(prefix="figtest_")
    screen = os.path.join(tmp, "SCREEN_annotated.tsv")
    nrows = build(screen)
    # Describe the table from the table, not from a sentence written when it held two genes.
    # ACE2 deliberately has ONE bat query where FBP2 and AGTR2 have two, so "2 bat queries per
    # gene" was wrong the moment the third gene was added.
    pergene = {}
    for q, gene, qsrc, _ in QUERIES:
        pergene.setdefault(gene, []).append(qsrc)
    shape = ", ".join("%s %d" % (g, len(v)) for g, v in sorted(pergene.items()))
    print("\nsynthetic table: %d rows, %d species, %d queries (queries per gene: %s)"
          % (nrows, len(SPECIES), len(QUERIES), shape))

    out = os.path.join(tmp, "fig")
    p = subprocess.run([sys.executable, FIG, "--screen", screen, "--out", out],
                       capture_output=True, text=True)
    if p.returncode != 0:
        print(p.stdout)
        print(p.stderr)
        sys.exit("make_screen_figure.py exited %d" % p.returncode)
    o = p.stdout
    print("\n--- figure script output ---\n%s---\n" % o)

    print("checks")
    check("both PNG and PDF written",
          os.path.exists(out + ".png") and os.path.exists(out + ".pdf"))

    # the heart of it: both bat queries must survive into the drawing
    for q, gene, _, _ in QUERIES:
        check("%s is drawn" % q, q in o)

    # FBP2 and AGTR2: 3 bats x 2 bat queries + 1 bird x 1 bird query = 7 bars each -> 14.
    # ACE2 is bat-only: 3 bats x 1 query = 3, and the bird is blank by design -> 17 in all.
    check("every same-class row became a bar (17 expected)", "17 bars" in o,
          "output said: " + next((l for l in o.splitlines() if "bars from" in l), "?"))
    check("the third gene is drawn, not silently dropped",
          "ACE2" in o and "Genes drawn" in o,
          next((l for l in o.splitlines() if "Genes drawn" in l), "no gene list printed"))
    check("a bat-only gene leaves birds blank BY DESIGN, not as a lost result",
          "blank by design" in o and "gone astray" not in o)
    check("the repeat-only alignment is separated out", "1 repeat-only" in o)
    check("not-detected rows are still counted", "not detected'" in o or "'not detected'" in o)

    bat_lines = [l for l in o.splitlines() if " bat " in l]
    check("five bat query lines reported (2 + 2 + 1)", len(bat_lines) == 5,
          "got %d: %s" % (len(bat_lines), bat_lines))

    # The GCA/GCF pair above had to be resolved for this to come out right at all. Prove the
    # resolution is real and not an accident of the fallback, by taking it away: a query whose
    # source assembly is in no row must stop the figure, not be guessed at.
    broken = os.path.join(tmp, "SCREEN_unresolvable.tsv")
    with io.open(screen, encoding="utf-8") as fh:
        text = fh.read()
    with io.open(broken, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text.replace("\tGCA_001890085.1\t", "\tGCF_999999999.9\t"))
    q = subprocess.run([sys.executable, FIG, "--screen", broken,
                        "--out", os.path.join(tmp, "broken")],
                       capture_output=True, text=True)
    check("a query whose source assembly cannot be resolved stops the figure",
          q.returncode != 0 and "cannot be established" in (q.stderr + q.stdout),
          "exit %d: %s" % (q.returncode, (q.stderr + q.stdout).strip()[:200]))

    # --no-title: the submitted figure carries no title, the caption does. Check it draws, says so,
    # and does not quietly keep the title it was told to drop.
    nt = os.path.join(tmp, "fig_notitle")
    t = subprocess.run([sys.executable, FIG, "--screen", screen, "--out", nt, "--no-title"],
                       capture_output=True, text=True)
    check("--no-title draws the figure without error", t.returncode == 0,
          (t.stderr + t.stdout).strip()[:200])
    check("--no-title writes both files",
          os.path.exists(nt + ".png") and os.path.exists(nt + ".pdf"))
    check("--no-title says the caption carries the title", "Figure title: none" in t.stdout)
    check("--no-title still draws every gene", "ACE2" in t.stdout and "Genes drawn" in t.stdout)

    # Italic setting of gene symbols and binomials. A malformed mathtext string does not fail
    # quietly - matplotlib raises when the figure is saved - so the runs above already prove the
    # strings parse. These checks prove the right things are italicised and, just as important,
    # that a name carrying a character mathtext would reinterpret is left alone instead.
    import importlib.util
    spec = importlib.util.spec_from_file_location("figmod", FIG)
    figmod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(figmod)
    mi = figmod.mathit
    check("a gene symbol is italicised", mi("AGTR2") == "$\\it{AGTR2}$", mi("AGTR2"))
    check("a binomial is italicised with its space escaped",
          mi("Hipposideros armiger") == "$\\it{Hipposideros\\ armiger}$", mi("Hipposideros armiger"))
    check("an underscore would become a subscript, so the name is left upright",
          mi("FBP2_promoter_Apus_apus") == "FBP2_promoter_Apus_apus")
    check("a backslash or brace is left upright too",
          mi("A\\b") == "A\\b" and mi("x{y}") == "x{y}")
    check("empty text stays empty", mi("") == "")

    # A label that will not fit to the right of its bar is moved inside it, where it sits on the
    # bar's own fill. The palette runs from pale yellow to dark brown, so the text colour has to
    # follow the fill or half the moved labels become unreadable. These check the decision, not
    # the placement: placement is measured at draw time and is covered by the figure running.
    co = figmod.contrast_on
    check("light text on a dark fill", co("#6B1A1A") == "#FFFFFF", co("#6B1A1A"))
    check("dark text on a pale fill", co("#FFE08A") == "#231309", co("#FFE08A"))
    check("the two choices are the only ones offered",
          set(co(c) for c in ("#000000", "#FFFFFF", "#9B9B9B", "#D2691E", "#8B1A1A"))
          <= {"#FFFFFF", "#231309"})
    check("white and black are decided the obvious way",
          co("#000000") == "#FFFFFF" and co("#FFFFFF") == "#231309")

    print("\n" + "=" * 72)
    if FAIL:
        print("FAILED %d check(s):" % len(FAIL))
        for f in FAIL:
            print("   %s" % f)
        sys.exit(1)
    print("ALL CHECKS PASSED - a second same-class query is drawn, not swallowed")


if __name__ == "__main__":
    main()
