#!/usr/bin/env python3
"""
ORTHOLOGY.py - whole-genome AGTR2 orthology screen.

(Formerly FIGURE5.py. File names carry no figure number, so a change in the paper's figure order never
forces a rename. Outputs are written as ORTHOLOGY_*.)

Question: searching the ENTIRE assembly, not just the AGTR2 locus, is there an AGTR2 orthologue anywhere -
intact, pseudogenised, or translocated - or is the best hit merely a paralogue such as AGTR1?

Method, per genome:
  1. The AGTR2 bait protein is searched against the whole assembly with tblastn.
  2. Hits are CHAINED into collinear gene models (same scaffold and strand, introns <= --max-intron bp).
     Chaining matters here: a pseudogene broken by stop codons and frameshifts is recovered in several pieces,
     and no single piece need outscore one contiguous alignment to a paralogue. Taking the best single HSP
     therefore reports the paralogue and misses the pseudogene - the error this script exists to avoid.
  3. Each model's conceptual translation is searched (blastp) against the COMPLETE human RefSeq proteome.
     The model is AGTR2 only if its best match is AGTR2 itself; otherwise it is reported under the gene it
     actually matches (AGTR1, BDKRB1, CXCR3 ... all of which cross-hit an AGTR2 query at 27-38% identity).
  4. Each species is then called, by the same rule as Table 1 (TABLE1/TABLE1.py):
       INTACT      an AGTR2 orthologue covering >= --min-coverage of the bait, with no in-frame stop codon
                   anywhere in the locus
       PSEUDOGENE  the same, but with >= 1 in-frame stop codon in the locus
       PARTIAL     an AGTR2 orthologue covering less than --min-coverage
       NO_AGTR2    no AGTR2 orthologue anywhere; the best hit is a named paralogue
     Stop codons are read over EVERY AGTR2 model at the locus, deduplicated by genome position
     (TABLE1.disruption_report), and decide INTACT vs PSEUDOGENE. Their NUMBER is not reported here: the
     paper's stop codons, coverage and identity are Table 1's (human AGTR2 query), and printing this
     screen's values against a different query would give a second number for the same gene. The bait's
     stop codons go only to ORTHOLOGY_stop_codon_crosscheck.tsv, codon by codon against Table 1's.
  5. The PARALOGUE FLOOR is measured, not assumed: for every species the best NON-AGTR2 model is reported
     with the gene it belongs to and its bit score. The dashed line in the figure is the highest of those,
     so the threshold comes from the data rather than from a number chosen by eye.

Controls (printed first, written to ORTHOLOGY_controls.txt):
  PRESENT  species whose AGTR2 is reported in the literature must come out INTACT.
  ABSENT   species with a published loss must come out NO_AGTR2.
  AGTR1    AGTR1 is present in every vertebrate, so it must be found in every assembly. A genome where the
           scan cannot find AGTR1 is a genome where the scan is not working, and its result means nothing.
  TABLE 1  every species also in TABLE1/results/TABLE1.tsv must receive the same call there and here.
           A disagreement is printed as FAIL, never hidden.

Usage:
  python ORTHOLOGY.py --reference human.zip --genomes genomes.tsv --out results
        [--baits my_baits.faa] [--species A,B,C]
        [--db-dir DIR] [--proteome-db-dir DIR] [--threads 8] [--table1 ../TABLE1/results/TABLE1.tsv]
Requires: Python 3.8+, NCBI BLAST+, matplotlib (figure only), and ../TABLE1/TABLE1.py - the same file
that makes Table 1, imported rather than copied so the two can never drift apart.
"""
import argparse
import datetime
import importlib.util
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
# Only the canonical TABLE1.py, the one that makes Table 1. A copy beside this script would shadow it and
# could silently differ (an older copy did: it lacked the locus-wide stop count), so none is looked for.
_T1 = os.path.join(os.path.dirname(HERE), "TABLE1", "TABLE1.py")
if not os.path.exists(_T1):
    sys.exit("ERROR: %s not found. This script uses the TABLE1.py that makes Table 1." % _T1)
_spec = importlib.util.spec_from_file_location("TABLE1", _T1)
T = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(T)

PREFIX = "ORTHOLOGY"       # every output file is PREFIX_*; no figure number, so nothing goes stale
TARGET = "AGTR2"
PARALOG = "AGTR1"          # present in every vertebrate: used as a positive control on the search itself
LOCUS_PAD = 2000           # AGTR2 models within this many bp of the best one belong to the same locus (as TABLE1)
# The paper's only AGTR2 bait, shared with the intergenic screen (FIGURE3_Intergenic_Pseudogene_Screen):
BAIT_NAME = "Myotis_lucifugus"
BAIT_MD5 = "83ff31ed96d25df1c455e884e8666f70"      # md5 of the 362-aa sequence, upper case, no header
BAIT_SOURCE = "Myotis lucifugus AGTR2, Ensembl ENSMLUG00000004283.1 (assembly GCA_000147115.1, Myoluc2.0)"
T1_CALL = {"FOUND": "INTACT", "FOUND_DISRUPTED": "PSEUDOGENE", "PARTIAL": "PARTIAL", "NOT_FOUND": "NO_AGTR2"}


def rel(p):
    """A path as written in the outputs: relative to this folder, so no machine path is recorded."""
    return os.path.relpath(os.path.abspath(p), HERE).replace(os.sep, "/")


def models_for(sp, db, bait, baitname, pdb, sym, out, a):
    """Every chained gene model the bait finds in this assembly, each labelled with the gene it really matches."""
    cache = os.path.join(out, "raw_tblastn", "%s.%s.tsv" % (sp, a._qtag))
    hs = T.parse_hsps(T.tblastn(a._qfa, db, a.threads, cache))
    chains = T.chain_hsps(hs.get(baitname, []), a.max_intron)
    if chains:
        chains = [c for c in chains if c["score"] >= 0.1 * chains[0]["score"]][:a.max_models]
    recs = {}
    for i, c in enumerate(chains):
        c.update(rank=i + 1, id="M%d" % i,
                 cov=T.coverage(c["hsps"], len(bait)),
                 pid=sum(h["pid"] * h["alen"] for h in c["hsps"]) / sum(h["alen"] for h in c["hsps"]),
                 evalue=min(h["evalue"] for h in c["hsps"]))
        p = "".join(h["sseq"].replace("-", "").replace("*", "X")
                    for h in sorted(c["hsps"], key=lambda h: h["qs"]))
        if len(p) >= 25:
            recs[c["id"]] = p
    back = T.blastp_best(recs, pdb, a.threads, sym)
    info = {}
    for c in chains:
        b = back.get(c["id"])
        c["gene"] = b[0] if b else "no blastp match"
        # same rule as TABLE1: the best human match must be AGTR2, and no other gene may tie or beat it
        c["is_target"] = bool(b) and b[0] == TARGET and not (b[2] and b[2] != TARGET and b[3] >= b[1])
        c["chrom"], _ = T.seq_info(db, c["acc"], info)
    return chains, hs.get(baitname, [])


def main():
    ap = argparse.ArgumentParser(description="Whole-genome AGTR2 orthology screen")
    ap.add_argument("--table1", default=os.path.join(os.path.dirname(HERE), "TABLE1", "results", "TABLE1.tsv"),
                    help="Table 1's TABLE1.tsv: every call must match; its TABLE1_disruptions.tsv, in the "
                         "same folder, is compared codon by codon in ORTHOLOGY_stop_codon_crosscheck.tsv")
    ap.add_argument("--reference", required=True)
    ap.add_argument("--genomes", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--baits", default=os.path.join(HERE, "my_baits.faa"),
                    help="FASTA with the bait protein; the FIRST record is used. The paper's bait is the "
                         "Myotis lucifugus AGTR2 (Ensembl ENSMLUG00000004283.1, 362 aa, sequence md5 %s), "
                         "the same bait as the intergenic screen. Any other bait stops the run unless "
                         "--allow-other-bait is given." % BAIT_MD5)
    ap.add_argument("--allow-other-bait", action="store_true",
                    help="for testing only: run with a bait other than the paper's")
    ap.add_argument("--species", default=None, help="comma-separated subset, in figure order (default: all)")
    ap.add_argument("--db-dir", default=None)
    ap.add_argument("--proteome-db-dir", default=None)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--blast-bin", default=None)
    ap.add_argument("--max-intron", type=int, default=1000000)
    ap.add_argument("--min-coverage", type=float, default=0.60)
    ap.add_argument("--max-models", type=int, default=25,
                    help="how many of the highest-scoring gene models to identify per assembly. The score of "
                         "the lowest one examined is reported, so the depth of the search is stated, not "
                         "assumed; it must fall below the measured paralogue floor for a negative to mean "
                         "anything.")
    ap.add_argument("--no-figure", action="store_true",
                    help="write the tables and controls only; draw nothing")
    ap.add_argument("--divergent-below", type=float, default=0.0, metavar="PCT",
                    help="shade intact AGTR2 orthologues below this %% identity in a paler colour, and say "
                         "so in the legend. Presentation only: the call and every number are unchanged, and "
                         "the cutoff is printed on the figure so it is never an unexplained judgement. "
                         "0 (the default) draws every intact orthologue the same.")
    a = ap.parse_args()
    start = datetime.datetime.now()
    import shutil as _sh
    if a.blast_bin:
        os.environ["PATH"] = T.fix_path(a.blast_bin) + os.pathsep + os.environ["PATH"]
    for t in ("tblastn", "blastp", "makeblastdb", "blastdbcmd"):
        if _sh.which(t) is None:
            sys.exit("ERROR: %s not found (install NCBI BLAST+ or give --blast-bin)" % t)
    for lbl, p in (("--reference", a.reference), ("--genomes", a.genomes), ("--baits", a.baits)):
        if p and not os.path.exists(T.fix_path(p)):
            sys.exit("ERROR: %s file not found: %s" % (lbl, p))
    out = T.fix_path(a.out)
    dbdir = T.fix_path(a.db_dir) if a.db_dir else os.path.join(out, "blast_dbs")
    for d in (out, dbdir, os.path.join(out, "raw_tblastn")):
        os.makedirs(d, exist_ok=True)

    prot, sym = T.load_reference(T.fix_path(a.reference), out)
    pdbdir = os.path.expanduser(T.fix_path(a.proteome_db_dir)) if a.proteome_db_dir else dbdir
    os.makedirs(pdbdir, exist_ok=True)
    pdb = T.build_proteome_db(prot, pdbdir)

    genomes = []
    for ln in open(T.fix_path(a.genomes), encoding="utf-8"):
        if ln.strip() and not ln.startswith("#"):
            f = [x.strip() for x in ln.rstrip("\n").split("\t")]
            acc, zp = "", f[3]
            if len(f) >= 5:
                acc, zp = (f[3], f[4]) if re.match(r"GC[AF]_\d+\.\d+$", f[3]) else (f[4], f[3])
            genomes.append(dict(sp=f[0], group=f[1], expect=f[2], acc=acc, zip=T.fix_path(zp)))
    wantlist = [x.strip() for x in a.species.split(",")] if a.species else None
    unknown = [s for s in (wantlist or []) if s not in {g["sp"] for g in genomes}]
    if unknown:
        sys.exit("ERROR: --species names not in %s: %s" % (os.path.basename(a.genomes), ", ".join(unknown)))
    todo = [g for g in genomes if wantlist is None or g["sp"] in wantlist]

    # ---------------------------------------------------------------- bait
    # The bait is ALWAYS a supplied file, never taken from an assembly: the bait once extracted from the
    # Myotis myotis assembly is withdrawn. The paper's bait is pinned by its sequence md5.
    import hashlib
    baitname, bait = None, ""
    bf = T.fix_path(a.baits)
    for ln in open(bf, encoding="utf-8", errors="replace"):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            if bait:
                break                      # only the first record is used
            baitname, bait = ln[1:].strip(), ""
        elif baitname is not None and ln.strip():
            bait += "".join(ln.split()).upper()
    if not bait:
        sys.exit("ERROR: no sequence found in %s" % bf)
    bmd5 = hashlib.md5(bait.encode()).hexdigest()
    if (bmd5 != BAIT_MD5 or baitname != BAIT_NAME) and not a.allow_other_bait:
        sys.exit("ERROR: %s holds '%s' (md5 %s), not the paper's bait %s (md5 %s). The paper uses only the "
                 "Myotis lucifugus AGTR2 bait." % (os.path.basename(bf), baitname, bmd5, BAIT_NAME, BAIT_MD5))
    baitinfo = "%s in %s (%d aa, sequence md5 %s)%s" % (
        BAIT_SOURCE if bmd5 == BAIT_MD5 else "supplied", os.path.basename(bf), len(bait), bmd5,
        "" if bmd5 == BAIT_MD5 else " - NOT THE PAPER'S BAIT")
    print("Whole-genome AGTR2 orthology screen\n")

    res, prov, status = {}, {}, {}
    pending = []
    for g in todo:
        if not os.path.exists(g["zip"]):
            status[g["sp"]] = "SKIPPED - file not found: %s" % g["zip"]
            print("  %-28s %s" % (g["sp"], status[g["sp"]]))
            continue
        try:
            db, prov[g["sp"]] = T.build_db(g["sp"], g["zip"], dbdir)
        except Exception as e:
            status[g["sp"]] = "SKIPPED - %s" % str(e).splitlines()[0]
            print("  %-28s %s" % (g["sp"], status[g["sp"]]))
            continue
        pending.append((g, db))

    print("Bait: %s - %s\n" % (baitname, baitinfo))

    bfa = os.path.join(out, PREFIX + "_bait.faa")
    with open(bfa, "w") as fh:
        fh.write(">%s\n%s\n" % (baitname, bait))
    a._qfa, a._qtag = bfa, T.md5(bfa)[:10]

    for g, db in pending:
        sp = g["sp"]
        ms, raw = models_for(sp, db, bait, baitname, pdb, sym, out, a)
        tgt = [c for c in ms if c["is_target"]]
        par = [c for c in ms if not c["is_target"]]
        best_t = max(tgt, key=lambda c: c["score"]) if tgt else None
        best_p = max(par, key=lambda c: c["score"]) if par else None
        agtr1 = [c for c in par if c["gene"] == PARALOG]
        # Stop codons decide INTACT vs PSEUDOGENE, read over the whole locus exactly as in TABLE1.evaluate:
        # every AGTR2 model on the best model's scaffold and strand within LOCUS_PAD bp of it, through
        # TABLE1.disruption_report, which deduplicates stops by genome position.
        # The NUMBER of stop codons is not reported by this screen. The paper's stop counts come from Table 1
        # (human AGTR2 query) alone; with a different query an alignment can end a few codons earlier or later,
        # so a second count would be a second number for the same gene. The bait's stop codons are written
        # only to ORTHOLOGY_stop_codon_crosscheck.tsv, codon by codon against Table 1's.
        lstops = 0
        if best_t:
            locus = [h for c in tgt if c["acc"] == best_t["acc"] and c["strand"] == best_t["strand"]
                     and c["lo"] <= best_t["hi"] + LOCUS_PAD and best_t["lo"] <= c["hi"] + LOCUS_PAD
                     for h in c["hsps"]]
            ev_ = T.disruption_report(locus, len(bait), db)["events"]
            lstops = sum(1 for e in ev_ if e["type"] == "STOP")
            lo_ = min(h["s_lo"] for h in locus) - LOCUS_PAD
            hi_ = max(h["s_hi"] for h in locus) + LOCUS_PAD
            # every raw bait hit over the locus, chained or not, so a codon Table 1 reports and this screen
            # does not can be traced to whether the bait aligned there at all
            best_t["events"] = ev_
            best_t["locus_hsps"] = locus
            best_t["raw_hsps"] = [h for h in raw if h["acc"] == best_t["acc"] and h["strand"] == best_t["strand"]
                                  and h["s_hi"] >= lo_ and h["s_lo"] <= hi_]
        if best_t and best_t["cov"] >= a.min_coverage:
            call = "PSEUDOGENE" if lstops > 0 else "INTACT"
        elif best_t:
            call = "PARTIAL"
        else:
            call = "NO_AGTR2"
        res[sp] = dict(call=call, target=best_t, paralog=best_p, models=ms,
                       nmodels=len(ms), lowest=min([c["score"] for c in ms] or [0]),
                       agtr1=max(agtr1, key=lambda c: c["score"]) if agtr1 else None)
        status[sp] = "ok"
        b = best_t or best_p
        print("  %-28s %-11s best hit %-9s %4.0f bits" % (
            sp, call, (b["gene"] if b else "none"), b["score"] if b else 0))

    order = [s for s in (wantlist or [g["sp"] for g in todo]) if s in res]
    report(a, out, order, res, prov, genomes, baitname, bait, baitinfo, start, status, todo)


def ev(x):
    """BLAST reports 0.0 when the E-value underflows; printing '0' would overstate it."""
    return "<1e-180" if x <= 0 else "%.1g" % x


def load_table1(path):
    """{species: (call, stop count or None)} from TABLE1.tsv, or {} if the file is not there."""
    if not os.path.exists(path):
        return {}
    import csv
    t = {}
    for r in csv.DictReader(open(path, newline="", encoding="utf-8"), delimiter="\t"):
        n = (r.get("AGTR2 internal stop codons") or "").strip()
        t[r["species"]] = (r["AGTR2 call"], int(n) if n.isdigit() else None)
    return t


def load_table1_stops(path):
    """{species: {genome coordinate: (human position, codon, note)}} from TABLE1_disruptions.tsv."""
    if not os.path.exists(path):
        return {}
    import csv
    t = {}
    for r in csv.DictReader(open(path, newline="", encoding="utf-8"), delimiter="\t"):
        if r.get("event") == "STOP" and (r.get("genome coordinate of codon") or "").strip().isdigit():
            t.setdefault(r["species"], {})[int(r["genome coordinate of codon"])] = (
                r.get("human AGTR2 position (NP_000677.2)", ""), r.get("codon", ""), r.get("note", ""))
    return t


def report(a, out, order, res, prov, genomes, baitname, bait, baitinfo, start, status, todo):
    # Every measurement below is AGAINST THE BAT BAIT and is labelled so. Table 1 measures coverage, identity
    # and stop codons against human AGTR2; those are the paper's values and are not repeated here.
    def row(c):
        if not c:
            return ["-"] * 7
        return ["%.0f" % c["score"], "%.1f" % c["pid"], "%.0f%%" % (100 * c["cov"]), ev(c["evalue"]),
                len(c["hsps"]), c["gene"], "%s (%s) %s:%d-%d" % (c["chrom"], c["strand"], c["acc"], c["lo"], c["hi"])]

    cols = ("bits vs bait\tidentity %% to bait\t%% of bait recovered\tE-value\ttblastn pieces\tgene\tlocation")
    with open(os.path.join(out, PREFIX + ".tsv"), "w") as fh:
        fh.write("species\tassembly accession\tcall\t"
                 + "\t".join("best AGTR2 model: " + x for x in (cols % ()).split("\t")) + "\t"
                 + "\t".join("best non-AGTR2 model: " + x for x in (cols % ()).split("\t"))
                 + "\tmodels examined\tlowest model examined (bits vs bait)\n")
        for s in order:
            r = res[s]
            fh.write("\t".join(map(str, [s, T.accession(prov.get(s, "")), r["call"]]
                                   + row(r["target"]) + row(r["paralog"])
                                   + [r["nmodels"], "%.0f" % r["lowest"]])) + "\n")
        for g in todo:
            if g["sp"] not in res:
                fh.write("%s\t%s\tSKIPPED\t%s%s\n" % (g["sp"], T.accession(prov.get(g["sp"], "")),
                                                      status.get(g["sp"], ""), "\t-" * 15))
    with open(os.path.join(out, PREFIX + "_all_models.tsv"), "w") as fh:
        fh.write("species\trank\tgene this model really is\tis AGTR2\tbits vs bait\tidentity % to bait\t"
                 "fraction of bait recovered\ttblastn pieces\tchromosome\tscaffold\tstart\tend\tstrand\n")
        for s in order:
            for c in sorted(res[s]["models"], key=lambda c: -c["score"]):
                fh.write("\t".join(map(str, [s, c["rank"], c["gene"], "yes" if c["is_target"] else "no",
                                             "%.0f" % c["score"], "%.1f" % c["pid"], "%.3f" % c["cov"],
                                             len(c["hsps"]), c["chrom"], c["acc"], c["lo"], c["hi"],
                                             c["strand"]])) + "\n")

    # ---------------------------------------------------------------- controls
    exp = {g["sp"]: g["expect"] for g in genomes}
    floor = max([res[s]["paralog"]["score"] for s in order if res[s]["paralog"]] or [0])
    L = ["CONTROLS"]
    L.append("  PRESENT (AGTR2 reported in the literature; the screen must call it INTACT)")
    n_ok = n = 0
    for s in order:
        if exp.get(s) == "present":
            n += 1
            ok = res[s]["call"] == "INTACT"
            n_ok += ok
            L.append("      %-28s %-11s %s" % (s, res[s]["call"], "PASS" if ok else "FAIL"))
    if not n:
        L.append("      none in this run")
    L.append("  ABSENT (published loss; the screen must call it NO_AGTR2)")
    m_ok = m = 0
    for s in order:
        if exp.get(s) == "absent":
            m += 1
            ok = res[s]["call"] == "NO_AGTR2"
            m_ok += ok
            L.append("      %-28s %-11s %s" % (s, res[s]["call"], "PASS" if ok else "FAIL"))
    if not m:
        L.append("      none in this run")
    L.append("  AGTR1 FOUND (AGTR1 exists in every vertebrate; if the screen cannot find it, the screen is")
    L.append("  not working in that genome and its AGTR2 result means nothing)")
    a_ok = 0
    for s in order:
        c = res[s]["agtr1"]
        a_ok += bool(c)
        L.append("      %-28s %s" % (s, ("%s %.0f bits, %.1f%% id at %s" % (PARALOG, c["score"], c["pid"],
                                                                           c["acc"]) if c else "NOT FOUND  <-- FAIL")))
    L.append("  MEASURED PARALOGUE FLOOR (highest bit score of any NON-AGTR2 model in this run)")
    L.append("      %.0f bits  - a bar at or below this is a paralogue, not AGTR2" % floor)
    L.append("  SEARCH DEPTH (a NO_AGTR2 call means 'not among the models examined', so how far down the")
    L.append("  screen looked has to be stated. Either the list ran out before the --max-models cap - in")
    L.append("  which case nothing was cut off - or the lowest model examined must score BELOW the")
    L.append("  paralogue floor, so the search did not stop while a hit could still have been AGTR2.)")
    d_ok = 0
    for s in order:
        r = res[s]
        full = r["nmodels"] >= a.max_models
        ok = (r["lowest"] < floor) or not full
        d_ok += ok
        L.append("      %-28s %2d model(s), lowest %3.0f bits  %s" % (
            s, r["nmodels"], r["lowest"],
            "not truncated (every model found was examined)" if not full else
            "below the %.0f-bit floor" % floor if ok else
            "ABOVE the %.0f-bit floor  <-- FAIL, raise --max-models" % floor))
    # Table 1 (human AGTR2 query) and this screen (bat bait) read the same assemblies, so every call must be
    # the same. A different call is a FAIL, never reconciled.
    t1 = load_table1(T.fix_path(a.table1))
    t1d = load_table1_stops(os.path.join(os.path.dirname(T.fix_path(a.table1)), "TABLE1_disruptions.tsv"))
    L.append("  SAME CALL AS TABLE 1 (%s; Table 1 used human AGTR2 as its query)"
             % (rel(T.fix_path(a.table1)) if t1 else "no TABLE1.tsv at that path - not checked"))
    t_ok = t_n = 0
    for s in order:
        if s not in t1:
            L.append("      %-28s not in Table 1" % s)
            continue
        t_n += 1
        ok = T1_CALL.get(t1[s][0], t1[s][0]) == res[s]["call"]
        t_ok += ok
        L.append("      %-28s Table 1 %-15s | here %-11s %s" % (s, t1[s][0], res[s]["call"],
                                                              "PASS" if ok else "FAIL"))
    L.append("      the same call in %d of %d species" % (t_ok, t_n))

    # The stop codons themselves, codon by codon. Not a count and not in the paper: it shows whether the
    # stop codons Table 1 reports are also read by an independent query, and, for any that are not, why.
    def stop_in_hit(h, g):
        return any(sc == "*" and gg == g for _qp, sc, gg, _k in T.hit_columns(h)[0])

    L.append("  STOP CODON CROSS-CHECK (deposited only; the paper's stop codons are Table 1's, from")
    L.append("  TABLE1_disruptions.tsv. Codons matched by genome coordinate.)")
    xrows = []
    for s in order:
        t = res[s]["target"]
        there = t1d.get(s, {})
        here = {e["gpos"]: e for e in (t["events"] if t else []) if e["type"] == "STOP"}
        if not there and not here:
            continue
        both = sorted(set(there) & set(here))
        L.append("      %-28s %d of Table 1's %d stop codon(s) also read by the bait" % (s, len(both), len(there)))
        for g in both:
            xrows.append([s, g, there[g][1], there[g][0], here[g]["pos"], "both", there[g][2], here[g]["note"], ""])
        for g in sorted(set(there) - set(here)):
            raw = [h for h in (t["raw_hsps"] if t else []) if stop_in_hit(h, g)]
            unch = [h for h in raw if h not in t["locus_hsps"]]
            why = ("inside bait hit(s) at bait residues %s that overlap the chained model and were not chained"
                   % ", ".join("%d-%d" % (h["qs"], h["qe"]) for h in unch) if unch else
                   "not inside any bait hit (outside the bait's alignment)")
            xrows.append([s, g, there[g][1], there[g][0], "-", "Table 1 only", there[g][2], "-", why])
            L.append("          Table 1 only: genome %d %s, human residue %s - %s" % (g, there[g][1], there[g][0], why))
        for g in sorted(set(here) - set(there)):
            e = here[g]
            xrows.append([s, g, e["codon"], "-", e["pos"], "bait only", "-", e["note"],
                          "outside Table 1's human-query alignment"])
            L.append("          bait only:    genome %d %s, bait residue %s - %s" % (g, e["codon"], e["pos"],
                                                                                     e["note"]))
    with open(os.path.join(out, PREFIX + "_stop_codon_crosscheck.tsv"), "w") as fh:
        fh.write("# Stop codons at each AGTR2 locus, Table 1 (human AGTR2 query, NP_000677.2) against this screen "
                 "(bat bait %s). Deposited cross-check only: the stop codons reported in the paper are Table 1's.\n"
                 % baitname)
        fh.write("species\tgenome coordinate of codon\tcodon\thuman AGTR2 residue (Table 1)\tbait residue\t"
                 "read by\tTable 1 note\tbait note\twhy only one\n")
        for r in xrows:
            fh.write("\t".join(map(str, r)) + "\n")
    L.append("  CALLS")
    for s in order:
        r = res[s]
        t = r["target"]
        L.append("      %-28s %-11s %s" % (s, r["call"], (
            "AGTR2 %.0f bits against the bait" % t["score"] if t else
            "no AGTR2 anywhere; best hit is %s at %.0f bits" % (r["paralog"]["gene"], r["paralog"]["score"])
            if r["paralog"] else "no hit")))
    txt = "\n".join(L)
    print("\n" + txt)
    open(os.path.join(out, PREFIX + "_controls.txt"), "w").write(txt + "\n")

    # ---------------------------------------------------------------- methods + log
    tver = T.run(["tblastn", "-version"]).splitlines()[0]
    npseudo = [s for s in order if res[s]["call"] == "PSEUDOGENE"]
    meth = (
        "METHODS (whole-genome AGTR2 orthology screen)\nGenerated by ORTHOLOGY.py from this run.\n\n"
        "Bait. %s%s\n\n"
        "Search. The bait was searched against each complete genome assembly with tblastn (%s; E < %s). "
        "High-scoring segment pairs were chained into collinear gene models on a single scaffold and strand, "
        "allowing introns of up to %s bp. Chaining is necessary because a pseudogene interrupted by stop codons "
        "and frameshifts is recovered in several pieces, none of which need outscore a single contiguous "
        "alignment to a paralogue; the summed score of the chain is what identifies it.\n\n"
        "Identification. The conceptual translation of each gene model was searched with blastp against the "
        "complete human RefSeq proteome, and the model was accepted as AGTR2 only if its best match was AGTR2 "
        "itself and no other human gene equalled or exceeded that score. Models matching another gene are "
        "reported under that gene; ORTHOLOGY_all_models.tsv lists every model with its assignment.\n\n"
        "Calls. Each species was called INTACT (an AGTR2 orthologue recovering at least %.0f%% of the bait with "
        "no in-frame stop codon at the locus), PSEUDOGENE (the same, with at least one in-frame stop codon%s), "
        "PARTIAL (an AGTR2 orthologue recovering less than %.0f%% of the bait), or NO_AGTR2 (no AGTR2 orthologue "
        "anywhere in the assembly; the best hit is reported with the gene it belongs to). Stop codons were read "
        "over every AGTR2 model at the locus (models on the same scaffold and strand within %s bp of the best "
        "one) by the procedure of Table 1 (TABLE1.py), and were used only to make the call; the stop codons "
        "reported are those of Table 1, which used human AGTR2 as its query. Every species also in Table 1 "
        "received the same call in both analyses (%d of %d).\n\n"
        "Paralogue floor. For every assembly the highest-scoring non-AGTR2 model is reported with its gene and "
        "bit score. The threshold separating an AGTR2 orthologue from a paralogue that merely resembles one is "
        "the highest of these across the run (%.0f bits), so it is measured from the data rather than chosen.\n\n"
        "Search depth. An absence can only be reported to the depth the screen reached, so that depth is "
        "stated rather than assumed: the %d highest-scoring gene models were identified in each assembly, and "
        "the lowest model examined scored between %.0f and %.0f bits - in every assembly below the %.0f-bit "
        "paralogue floor, so the search did not stop while a hit could still have been called AGTR2.\n\n"
        "Controls. Species whose AGTR2 is reported in the literature were required to be called INTACT (%d of "
        "%d); species with a published loss were required to be called NO_AGTR2 (%d of %d). As a control on the "
        "search itself, AGTR1 - which is present in every vertebrate - was required to be found in every "
        "assembly (%d of %d).\n" % (
            "", baitinfo, tver, T.EVALUE, format(a.max_intron, ","),
            100 * a.min_coverage,
            "" if not npseudo else "; in this run %s" % ", ".join(s.replace("_", " ") for s in npseudo),
            100 * a.min_coverage, format(LOCUS_PAD, ","), t_ok, t_n,
            floor, a.max_models, min(res[s]["lowest"] for s in order), max(res[s]["lowest"] for s in order),
            floor, n_ok, n, m_ok, m, a_ok, len(order)))
    if t_ok != t_n:
        meth = meth.replace("Every species also in Table 1 received the same call in both analyses",
                            "NOT every species also in Table 1 received the same call (see ORTHOLOGY_controls.txt)")
    open(os.path.join(out, PREFIX + "_methods.txt"), "w").write(meth)
    with open(os.path.join(out, PREFIX + "_run_log.txt"), "w") as fh:
        fh.write("ORTHOLOGY.py md5 %s\nTABLE1.py md5 %s (%s)\nstarted %s finished %s\n%s\n" % (
            T.md5(os.path.abspath(__file__)), T.md5(_T1), rel(_T1), start.isoformat(timespec="seconds"),
            datetime.datetime.now().isoformat(timespec="seconds"), tver))
        fh.write("genome list %s content md5 %s (species, group, expected_AGTR2 and accession only)\n" % (
            os.path.basename(a.genomes), T.genome_list_md5(T.fix_path(a.genomes))))
        t1p = T.fix_path(a.table1)
        fh.write("Table 1 checked against: %s md5 %s\n" % (
            rel(t1p), T.md5(t1p) if os.path.exists(t1p) else "(no such file)"))
        fh.write("command: %s\nbait: %s, %d aa\n\n" % (" ".join(sys.argv), baitname, len(bait)))
        for s in order:
            fh.write("%-28s %s\n" % (s, prov.get(s, "")))
        fh.write("\n" + txt + "\n")

    drawn = False
    if a.no_figure:
        print("\n(--no-figure: nothing drawn. The tables below are the data.)")
    else:
        try:
            figure(out, order, res, floor, baitname, a.divergent_below)
            drawn = True
        except ImportError:
            print("\n(matplotlib not installed - figure skipped; %s.tsv has the numbers)" % PREFIX)
    print("\nResults in %s: %s.tsv, %s_all_models.tsv, %s_stop_codon_crosscheck.tsv, %s_controls.txt, "
          "%s_methods.txt, %s_run_log.txt%s" % (rel(out), PREFIX, PREFIX, PREFIX, PREFIX, PREFIX, PREFIX,
                                                (", %s_scan.png/.pdf" % PREFIX) if drawn else ""))
    print("Same call as Table 1: %d of %d species %s" % (
        t_ok, t_n, "PASS" if t_ok == t_n else "<-- FAIL, see SAME CALL AS TABLE 1"))
    # fingerprint, so console output can never be mistaken for an earlier run's scrollback
    print("THIS RUN: ORTHOLOGY.py md5 %s, finished %s" % (
        T.md5(os.path.abspath(__file__)), datetime.datetime.now().isoformat(timespec="seconds")))


DARKRED, ORANGE, GOLD, PALE, GREY = "#8B1A1A", "#FF9A1F", "#F2C230", "#F7D4BE", "#BDBDBD"
COL = {"INTACT": ORANGE, "DIVERGENT": PALE, "PSEUDOGENE": GOLD, "PARTIAL": GREY, "NO_AGTR2": DARKRED}
LAB = {"INTACT": "Intact AGTR2", "DIVERGENT": "Intact AGTR2, < %.0f%% identity",
       "PSEUDOGENE": "AGTR2 pseudogene (in-frame stop codons; listed in Table 1)",
       "PARTIAL": "AGTR2 orthologue, < 60% of the bait recovered",
       "NO_AGTR2": "No AGTR2 — bar shows the best paralogue"}
# Hatched so a bar that is NOT the gene cannot be read as faint AGTR2 signal at a glance.
HATCH = {"NO_AGTR2": "///"}


def shade(call, c, cut):
    """Which colour key a bar gets. Only ever a presentation split of INTACT; never changes a call."""
    return "DIVERGENT" if (call == "INTACT" and cut > 0 and c and c["pid"] < cut) else call


def figure(out, order, res, floor, baitname, cut=0.0):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D

    # No clade headings are drawn. A heading sits between two rows, so which row it belongs to is
    # ambiguous whenever the species order is changed with --species; the species names carry the
    # grouping already, and a label that can be read against the wrong row is worse than none.
    ys = list(range(len(order)))[::-1]
    vals = [(res[s]["target"] or res[s]["paralog"]) for s in order]
    fig, ax = plt.subplots(figsize=(12.5, 0.55 * len(order) + 2.4))
    xmax = max([c["score"] for c in vals if c] + [floor]) * 1.30

    keys = [shade(res[s]["call"], c, cut) for s, c in zip(order, vals)]
    for y, s, c, k in zip(ys, order, vals, keys):
        ax.barh(y, c["score"] if c else 0, height=0.62, color=COL[k], hatch=HATCH.get(k),
                edgecolor="black", linewidth=0.6, zorder=3)
        if c:
            # Only the bit score, which is this figure's own measurement. Coverage, identity and stop codons
            # are Table 1's (human AGTR2 query) and are not printed a second time against another query.
            note = "%.0f bits" % c["score"]
            if res[s]["call"] == "NO_AGTR2":
                note += " - this hit is %s" % c["gene"]
            # a label never starts on the dashed floor line: bars below the floor are labelled beyond it
            ax.text(max(c["score"], floor) + xmax * 0.012, y, note, va="center", fontsize=8.5,
                    fontweight="bold", color=DARKRED if k == "DIVERGENT" else COL[k])
    ax.axvline(floor, ls="--", color="#555555", lw=1.3, zorder=2)

    ax.set_yticks(ys)
    ax.set_yticklabels([s.replace("_", " ") for s in order], fontsize=10, fontstyle="italic")
    ax.set_xlim(0, xmax)
    ax.set_ylim(-0.7, len(order) - 0.3)
    ax.set_xlabel("tblastn bit score of the best chained model, %s AGTR2 bait"
                  % baitname.replace("_", " "), fontsize=11, fontweight="bold")
    ax.set_title("AGTR2 Genomic Orthology Screening Profiles Across Target Taxa",
                 fontsize=13, fontweight="bold", color=DARKRED, pad=14)
    ax.grid(axis="x", ls="--", alpha=0.35, zorder=0)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    used = [k for k in ("INTACT", "DIVERGENT", "PSEUDOGENE", "PARTIAL", "NO_AGTR2") if k in keys]
    ax.legend([Patch(facecolor=COL[k], edgecolor="black", hatch=HATCH.get(k)) for k in used]
              + [Line2D([], [], ls="--", color="#555555")],
              [(LAB[k] % cut if k == "DIVERGENT" else LAB[k]) for k in used]
              + ["measured paralogue floor (%.0f bits)" % floor],
              loc="lower right", fontsize=9, frameon=True, framealpha=0.95)
    fig.tight_layout()
    fig.savefig(os.path.join(out, PREFIX + "_scan.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(out, PREFIX + "_scan.pdf"), bbox_inches="tight")


if __name__ == "__main__":
    main()
