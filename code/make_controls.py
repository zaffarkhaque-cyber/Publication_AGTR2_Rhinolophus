#!/usr/bin/env python3
"""
make_controls.py - rebuild CONTROLS.txt from PROTEINS.tsv and PROMOTERS.tsv.

The control checks are a reading of the results tables, not a separate measurement, so they can be
regenerated without searching anything again. That matters: a 23-genome run takes hours, and a defect
in the reporting code should never cost the run. It did once - the control section raised KeyError
after every genome had finished, and only the fact that the tables are written before the controls
saved the results.

Run it on a finished results directory:

    python make_controls.py --out results

It reads results/PROTEINS.tsv and results/PROMOTERS.tsv, plus proteins.tsv and promoters.tsv for the
role of each query, and writes results/CONTROLS.txt. It computes nothing that is not already in those
files, so its answers cannot differ from the run's.
"""
import argparse
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import interrogate as I                                                      # noqa: E402

MIN_TEST = 1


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


def pct(s):
    try:
        return float(str(s).replace("%", ""))
    except ValueError:
        return 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=os.path.join(HERE, "results"))
    ap.add_argument("--proteins", default=os.path.join(HERE, "proteins.tsv"))
    ap.add_argument("--promoters", default=os.path.join(HERE, "promoters.tsv"))
    a = ap.parse_args()
    out = os.path.abspath(a.out)

    prot_man = {r["name"]: r for r in read_tsv(a.proteins)}
    prom_man = {r["name"]: r for r in read_tsv(a.promoters)}
    prot = read_tsv(os.path.join(out, "PROTEINS.tsv"))
    prom = read_tsv(os.path.join(out, "PROMOTERS.tsv"))
    print("read %d protein rows and %d promoter rows" % (len(prot), len(prom)))

    def role_of(r, man):
        return r.get("role") or man.get(r["query"], {}).get("role", "claim")

    def qclade(r, man):
        return r.get("query clade") or man.get(r["query"], {}).get("clade", "")

    fails, notes = [], []
    lines = []

    def say(s=""):
        lines.append(s)

    say("CONTROLS, rebuilt by make_controls.py md5 %s" % I.T.md5(os.path.abspath(__file__)))
    say("from PROTEINS.tsv md5 %s" % I.T.md5(os.path.join(out, "PROTEINS.tsv")))
    say("and  PROMOTERS.tsv md5 %s" % I.T.md5(os.path.join(out, "PROMOTERS.tsv")))
    say("These are pass/fail checks on the assay, not results. Read them before the tables.")
    say()

    # ---------------------------------------------------------------- 1 protein self-hits
    # The SAME three tests interrogate.py applies, not a weaker version. This script is a fallback
    # for a run whose reporting crashed, so if it tested less than the run does it would replace a
    # strong control report with a clean-looking weak one - the most dangerous possible outcome for
    # a controls file, and it already happened once. Everything the tests need is in the tables:
    # identity % and location from PROTEINS.tsv, query length from proteins.tsv. The thresholds are
    # imported from interrogate.py rather than restated, so they cannot drift from it.
    say("1. SELF-HIT, PROTEINS - every protein query must be recovered from its own source genome")
    say("   as itself: INTACT, at identity >= %.0f%%, in a model no more than %d x the shortest CDS"
        % (100 * I.SELF_MIN_PID, I.SELF_MAX_SPAN_X))
    say("   that could encode it. An INTACT call alone is not enough: a collinear chain can begin")
    say("   in a PARALOGUE and end in the true gene, score well, and still be called INTACT.")
    qaa = {name: int(r["length"]) for name, r in prot_man.items()
           if str(r.get("length", "")).strip().isdigit()}
    seen = [r for r in prot if r.get("self-hit")]
    for r in sorted(seen, key=lambda r: r["query"]):
        why = []
        if r["call"] != "INTACT":
            why.append("call is %s" % r["call"])
        try:
            pid = float(r.get("identity %") or 0)
        except ValueError:
            pid = 0.0
        if pid < 100 * I.SELF_MIN_PID:
            why.append("identity %.1f%% is below %.0f%%" % (pid, 100 * I.SELF_MIN_PID))
        m = re.match(r"^(.+):(\d+)-(\d+)$", r.get("location") or "")
        span = int(m.group(3)) - int(m.group(2)) if m else 0
        aa = qaa.get(r["query"], 0)
        ratio = span / float(3 * aa) if span and aa else 0.0
        if ratio > I.SELF_MAX_SPAN_X:
            why.append("model spans %s bp, %.0fx the %s bp minimum CDS for %d residues - the chain "
                       "has almost certainly reached into a neighbouring gene"
                       % (format(span, ","), ratio, format(3 * aa, ","), aa))
        say("   %-46s %-26s %-12s %5.1f%% id %5s cov %10s bp %5.1fx  %s"
            % (r["query"], r["species"], r["call"], pid, r.get("coverage", ""),
               format(span, ","), ratio, "PASS" if not why else "FAIL"))
        for w in why:
            say("      FAIL: %s" % w)
        if why:
            fails.append("self-hit %s in %s: %s" % (r["query"], r["species"], "; ".join(why)))
    if not seen:
        say("   NOT RUN: no protein query's source species is among the genomes searched.")
    say()

    # ---------------------------------------------------------------- 2 control genes
    say("2. CONTROL GENES, EVERY GENOME - a control gene is one no claim is made about, so it must")
    say("   be found intact in every genome searched. This is the check that speaks to the")
    say("   objection this analysis has already met once: that an absence is an assembly artefact.")
    say("   A genome that cannot return a control gene intact is not a genome a loss can be")
    say("   claimed in, and the losses reported for it should be withdrawn, not explained.")
    say("   A gene counts as recovered in a genome if ANY of its queries returns it intact, and a")
    say("   gene is only assessed in a clade it has a query from.")
    ctrl = [r for r in prot if role_of(r, prot_man) == "control"]
    have = {}
    for r in ctrl:
        have.setdefault(r["gene"], set()).add(qclade(r, prot_man))
    suspect = set()
    for gene in sorted({r["gene"] for r in ctrl}):
        rows_g = [r for r in ctrl if r["gene"] == gene]
        clades = have.get(gene, set())
        skipped = sorted({r["species"] for r in rows_g if r["genome clade"] not in clades})
        rows_g = [r for r in rows_g if r["genome clade"] in clades]
        if skipped:
            say("   %-10s NOT ASSESSED in %d genome(s) with no query of this gene from their "
                "clade: %s" % (gene, len(skipped), ", ".join(skipped)))
            notes.append("control gene %s was not assessed in %d genome(s): %s"
                         % (gene, len(skipped), ", ".join(skipped)))
        if not rows_g:
            continue
        qs = sorted({r["query"] for r in rows_g})
        gsp = sorted({r["species"] for r in rows_g})
        good, bad = [], []
        for sp in gsp:
            cells = [r for r in rows_g if r["species"] == sp]
            (good if any(r["call"] == "INTACT" for r in cells) else bad).append((sp, cells))
        say("   %-10s recovered intact in %d of %d genomes, from %d quer%s  %s"
            % (gene, len(good), len(gsp), len(qs), "y" if len(qs) == 1 else "ies",
               "PASS" if not bad else "FAIL"))
        for q in qs:
            cells = [r for r in rows_g if r["query"] == q]
            say("      %-46s intact in %2d of %2d"
                % (q, sum(1 for r in cells if r["call"] == "INTACT"), len(cells)))
        for sp, cells in bad:
            say("      NOT RECOVERED in %-26s %s"
                % (sp, "; ".join("%s=%s %s" % (r["query"].split("_protein_")[-1], r["call"],
                                               r.get("coverage", "")) for r in cells)))
            suspect.add(sp)
        if bad:
            fails.append("control gene %s is not recovered intact in %s by any query"
                         % (gene, ", ".join(s for s, _ in bad)))
    if suspect:
        say("   Genomes failing at least one control gene: %s" % ", ".join(sorted(suspect)))
    elif ctrl:
        say("   Every genome returned every control gene it was assessed for.")
    say()

    # ---------------------------------------------------------------- 3 promoter self-hits
    say("3. SELF-HIT, PROMOTERS - every promoter query must be recovered from its own source "
        "species.")
    seen = [r for r in prom if r.get("self-hit")]
    for r in sorted(seen, key=lambda r: r["query"]):
        ok = r["call"] == "DETECTED"
        say("   %-46s %-26s %-12s %4s of query, %4s unique, %s loci  %s"
            % (r["query"], r["species"], r["call"], r["% of query"], r["% unique of query"],
               r["loci"], "PASS" if ok else "FAIL"))
        if not ok:
            fails.append("%s is %s in its own genome %s" % (r["query"], r["call"], r["species"]))
    if not seen:
        say("   NOT RUN.")
    say()

    # ---------------------------------------------------------------- 4 control promoters
    say("4. CONTROL PROMOTERS - a control carries no claim. Its job is to show the assay lights up")
    say("   in its clade at all, so that a negative elsewhere in that clade means something.")
    say("   SCORED WITHIN ITS OWN CLADE ONLY: the bird control is never asked to be recovered from")
    say("   a mammal, nor a mammal control from a bird. Those cells are in section 6, unscored.")
    for nm in sorted({r["query"] for r in prom if role_of(r, prom_man) == "control"}):
        same = [r for r in prom if r["query"] == nm and r["genome clade"] == qclade(r, prom_man)]
        det = [r for r in same if r["call"] == "DETECTED"]
        testable = [r for r in same if not r.get("self-hit")]
        say("   %s" % nm)
        say("      detected in %d of %d genomes of its own clade: %s"
            % (len(det), len(same), ", ".join(sorted(r["species"] for r in det)) or "NONE"))
        if not testable:
            say("      NOT ASSESSED: no genome of its clade other than its own source was searched.")
            notes.append("control %s was not assessed" % nm)
            continue
        other = [r for r in det if not r.get("self-hit")]
        say("      detected in a genome other than its own source: %s  %s"
            % ("yes" if other else "NO", "PASS" if other else "FAIL"))
        if not other:
            fails.append("control %s is recovered only from its own source genome" % nm)
        miss = sorted(r["species"] for r in same if r["call"] != "DETECTED")
        if miss:
            say("      not detected in: %s" % ", ".join(miss))
            say("      A promoter negative in those genomes cannot be read as loss of that "
                "promoter.")
    say()

    # ---------------------------------------------------------------- 5 clade cover
    say("5. CLADE COVER - every clade carrying a promoter claim needs a control from that clade.")
    claim_cl = {qclade(r, prom_man) for r in prom if role_of(r, prom_man) == "claim"}
    ctrl_cl = {qclade(r, prom_man) for r in prom if role_of(r, prom_man) == "control"}
    for cl in sorted(x for x in claim_cl if x):
        ok = cl in ctrl_cl
        say("   claims from %-8s control from %-8s  %s" % (cl, cl if ok else "NONE",
                                                           "PASS" if ok else "FAIL"))
        if not ok:
            fails.append("promoter claims are made from %s queries but no %s control exists"
                         % (cl, cl))
    say()

    # ---------------------------------------------------------------- 6 cross-clade
    say("6. CROSS-CLADE, EVERY QUERY - reported, not scored. A promoter from one clade searched in")
    say("   the other. This is NOT assumed to be negative: the numbers are given instead.")
    for nm in sorted({r["query"] for r in prom}):
        cross = [r for r in prom if r["query"] == nm and r["genome clade"] != qclade(r, prom_man)]
        det = [r for r in cross if r["call"] == "DETECTED"]
        rep = [r for r in cross if r["call"] == "REPEAT_ONLY"]
        if cross:
            say("   %-46s detected in %d of %d, repeat-only in %d%s"
                % (nm, len(det), len(cross), len(rep),
                   (": " + ", ".join(sorted(r["species"] for r in det))) if det else ""))
    say()

    # ---------------------------------------------------------------- 7 repeat accounting
    say("7. REPEAT ACCOUNTING - calls that rest on interspersed repeat rather than on sequence held")
    say("   at one place. These would all have been DETECTED on aligned length and E-value alone.")
    ro = [r for r in prom if r["call"] == "REPEAT_ONLY"]
    say("   %d of %d promoter cells are REPEAT_ONLY." % (len(ro), len(prom)))
    for r in sorted(ro, key=lambda r: -pct(r["% of query"]))[:15]:
        say("      %-30s in %-26s %4s of query but %4s unique, %6s loci"
            % (r["query"], r["species"], r["% of query"], r["% unique of query"], r["loci"]))
    capped = [r for r in prom if r.get("hit cap reached") == "yes"]
    if capped:
        say("   %d cell(s) reached the BLAST hit cap, so their locus counts are a floor, not a "
            "measurement." % len(capped))
    say()

    say("VERDICT: %s" % ("ALL CONTROLS PASSED" if not fails else "%d FAILED" % len(fails)))
    for f in fails:
        say("   FAIL: %s" % f)
    for n in notes:
        say("   NOTE: %s" % n)

    p = os.path.join(out, "CONTROLS.txt")
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("\nWrote %s" % p)
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
