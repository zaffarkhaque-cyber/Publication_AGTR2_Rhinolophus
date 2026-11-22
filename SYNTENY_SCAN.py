#!/usr/bin/env python3
"""
SYNTENY_SCAN.py - locus-level synteny screen for NOX5, IL1F10 and PPEF2 (and any other gene), by the
TABLE1 method.

TABLE1.py asks one question about one gene: is AGTR2 missing from an intact PLS3-SLC6A14 interval?
This script asks that same question about any number of genes, each with its own named anchors:

  Cluster 1   IL1RN ---- IL1F10 ---- [IL36RN] ---- IL37      target IL1F10
  Cluster 2   SPESP1 ---- NOX5 ---- GLCE                      target NOX5
  Cluster 3   NAAA ---- PPEF2 ---- USO1                       target PPEF2
  Unlinked    ACE, SELE (other chromosomes)                   search controls

An anchor may be given FALL-BACKS with '|', outward from the target: IL1F10's near right anchor IL36RN
is itself unannotated in several assemblies, so IL36RN|IL37 means "bracket the locus with IL36RN if it
is there, otherwise reach out to IL37". The anchor pair actually used is reported per species, so no
interval is ever measured against an anchor that was not found.

Method, per gene, per genome:
  1. tblastn of the target protein and every anchor protein against the whole assembly (E < 1e-5).
     Queries come from the --reference annotation by gene symbol (use the Rousettus aegyptiacus
     assembly as the reference to query with bat proteins), or from --baits for any gene you want to
     supply by hand.
  2. Hits are chained into collinear gene models (one scaffold, one strand, introns <= --max-intron).
  3. Each model's conceptual translation is searched with blastp against the COMPLETE reference
     proteome. A model counts as its gene only if its best match is that gene itself and nothing ties
     or beats it - this is what stops a paralogue being read as a faint target.
  4. The locus is bracketed with the nearest available anchor pair on one scaffold, the DNA between
     them is read from the assembly, and its length, N content and longest N run are reported with
     whether a target orthologue lies inside.
  5. Verdict per species:
       SYNTENIC_PRESENT          target found between its anchors
       PRESENT_OFF_LOCUS         target found, but not inside the anchor interval
       FRAGMENT_AT_LOCUS         only a partial target orthologue (< --min-coverage) at the locus
       FRAGMENT_OFF_LOCUS        only a partial target orthologue, elsewhere
       ABSENT_FROM_INTACT_LOCUS  no target orthologue, anchor interval present and readable
       LOCUS_INCOMPLETE          no target orthologue and the locus cannot be read (anchor missing,
                                 anchors on different scaffolds, or an N run > --max-n-run), so
                                 absence of the gene cannot be told from absence of assembly
  6. Every in-frame stop codon and reading-frame change in each target copy is reported on query
     protein coordinates, and the ones shared between species are grouped.
  7. Search controls (--controls): genes on other chromosomes that every assembly must contain. A
     genome where the screen cannot find them is a genome where the screen is not working, and its
     ABSENT calls mean nothing.

Usage:
  python SYNTENY_SCAN.py --reference Rousettus.zip --genomes genomes.tsv --out synteny_results \
      --flanks "NOX5:SPESP1,GLCE;IL1F10:IL1RN,IL36RN|IL37;PPEF2:NAAA,USO1" \
      --controls ACE,SELE [--baits extra_queries.faa] [--species A,B,C] \
      [--db-dir DIR] [--proteome-db-dir DIR] [--threads 8] [--no-figure]

With --flanks left out, the two immediate protein-coding neighbours of each --genes symbol are read
out of the reference GFF instead, so the anchors still are not typed in from memory.

Requires: Python 3.8+, NCBI BLAST+, TABLE1.py beside this script, matplotlib (figure only).
Outputs: <out>/<GENE>/ per gene, SYNTENY_summary.tsv, SYNTENY_controls.txt, SYNTENY_summary.png/.pdf,
SYNTENY_run_log.txt.
"""
import argparse
import datetime
import difflib
import hashlib
import importlib.util
import io
import os
import re
import shutil
import sys
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
_CANDIDATES = [os.path.join(HERE, "TABLE1.py"),
               os.path.join(os.path.dirname(HERE), "TABLE1", "TABLE1.py"),
               os.path.join(os.path.dirname(HERE), "TABLE1.py")]
_T1 = next((p for p in _CANDIDATES if os.path.exists(p)), None)
if _T1 is None:
    sys.exit("ERROR: TABLE1.py not found. Looked in:\n  " + "\n  ".join(_CANDIDATES))
_spec = importlib.util.spec_from_file_location("TABLE1", _T1)
T = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(T)

# symbols that make poor synteny anchors: unnamed loci, non-coding families, antisense / readthrough
BAD_ANCHOR = re.compile(r"^(LOC\d|MIR|SNOR|RNU\d|RNA5|LINC|TRNA|SCARNA|VTRNA|RF\d)|-AS\d?$|-DT$|-IT\d?$")


# ============================================================================ queries
def read_baits(path):
    """{GENE: protein} from a FASTA whose record names are gene symbols (first word of the header)."""
    out, cur, buf = {}, None, []
    for ln in open(path, encoding="utf-8", errors="replace"):
        if ln.startswith(">"):
            if cur:
                out[cur] = "".join(buf)
            cur, buf = ln[1:].split()[0].strip().upper(), []
        elif cur:
            buf.append("".join(ln.split()).upper())
    if cur:
        out[cur] = "".join(buf)
    bad = [g for g, s in out.items() if len(s) < 50]
    if bad:
        sys.exit("ERROR: these --baits records are shorter than 50 aa: %s" % ", ".join(bad))
    return out


def gene_coords(zip_path, out):
    """[(seqid, start, end, strand, symbol, biotype)] for every gene in the reference GFF.
    Cached in out/reference_gene_coords.tsv, so the GFF is parsed once per reference."""
    cache = os.path.join(out, "reference_gene_coords.tsv")
    tag = "#%s\t%d" % (os.path.basename(zip_path), os.path.getsize(zip_path))
    if os.path.exists(cache):
        lines = open(cache, encoding="utf-8").read().splitlines()
        if lines and lines[0] == tag:
            return [(f[0], int(f[1]), int(f[2]), f[3], f[4], f[5])
                    for f in (l.split("\t") for l in lines[1:]) if len(f) == 6]
    with zipfile.ZipFile(zip_path) as z:
        gff = sorted([n for n in z.namelist() if n.endswith(".gff") or n.endswith(".gff3")],
                     key=lambda n: ("GCF_" not in n, n))
        if not gff:
            sys.exit("ERROR: no .gff in %s - re-download it with 'Annotation features (GFF)'" % zip_path)
        print("Reading gene coordinates from %s ..." % gff[0])
        rows = []
        for ln in io.TextIOWrapper(z.open(gff[0]), encoding="utf-8", errors="replace"):
            if ln.startswith("#") or "\tgene\t" not in ln:
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            g = re.search(r"(?:^|;)gene=([^;]+)", f[8])
            b = re.search(r"gene_biotype=([^;]+)", f[8])
            if g:
                rows.append((f[0], int(f[3]), int(f[4]), f[6], g.group(1).upper(),
                             b.group(1) if b else "unknown"))
    with open(cache, "w", encoding="utf-8") as fh:
        fh.write(tag + "\n")
        for r in rows:
            fh.write("%s\t%d\t%d\t%s\t%s\t%s\n" % r)
    return rows


def where(gene, rows):
    """The reference locus of a gene, for the record: 'NW_0234163xx:1-2(+)' or '' if unannotated."""
    hits = [r for r in rows if r[4] == gene]
    hits.sort(key=lambda r: (not r[0].startswith(("NC_", "NW_")), -(r[2] - r[1])))
    return "%s:%d-%d(%s)" % (hits[0][0], hits[0][1], hits[0][2], hits[0][3]) if hits else ""


def pick_flanks(gene, rows, queries_for, min_aa, skip):
    """The nearest usable protein-coding neighbour either side of `gene` in the reference annotation,
    for genes whose anchors were not named with --flanks."""
    hits = [r for r in rows if r[4] == gene]
    if not hits:
        near = difflib.get_close_matches(gene, sorted({r[4] for r in rows}), n=6, cutoff=0.6)
        sys.exit("ERROR: %s is not in the reference annotation.%s" % (gene, (
            "\n       Did you mean: " + ", ".join(near) + " ?") if near else
            "\n       Give its protein with --baits and its anchors with --flanks."))
    hits.sort(key=lambda r: (not r[0].startswith(("NC_", "NW_")), -(r[2] - r[1])))
    tgt = hits[0]
    chrom = sorted([r for r in rows if r[0] == tgt[0]], key=lambda r: (r[1], r[2]))
    i = chrom.index(tgt)

    def usable(r):
        if r[4] == gene or r[5] != "protein_coding" or BAD_ANCHOR.search(r[4]):
            return False
        q = queries_for(r[4])
        return bool(q) and len(q) >= min_aa

    def walk(step):
        found, j = [], i + step
        while 0 <= j < len(chrom) and len(found) <= skip:
            if usable(chrom[j]):
                found.append(chrom[j])
            j += step
        return found[skip] if len(found) > skip else None

    left, right = walk(-1), walk(1)
    if not left or not right:
        sys.exit("ERROR: could not find two usable neighbours for %s on %s (left=%s right=%s).\n"
                 "       Name them yourself: --flanks \"%s:GENEA,GENEB\"" % (
                     gene, tgt[0], left[4] if left else "-", right[4] if right else "-", gene))
    return [left[4]], [right[4]]


# ============================================================================ the locus, per species
def anchor_models(r, names, min_cov):
    """{anchor gene: [every orthologous model of it]} in this assembly, best score first.

    Every copy is kept, not just the best-scoring one. A gene with a processed retro-copy elsewhere
    in the genome can have that copy outscore its own locus - ANP32A beside SPESP1 is one - and
    taking the top score alone then anchors the locus tens of megabases away and reports the gene
    as off-locus. Which copy belongs to the locus is decided by `bracket`, from the anchors
    together, not by score in isolation.
    """
    out = {}
    for c in r["models"]:
        if c["query"] in names and c["ortholog"] and c["cov"] >= min_cov:
            out.setdefault(c["query"], []).append(c)
    for g in out:
        out[g].sort(key=lambda c: -c["score"])
    return out


def bracket(r, left, right, gene, db, a):
    """Bracket the locus with the nearest available anchor pair on one scaffold and read the interval.
    `left` / `right` are candidate lists, nearest anchor first, so a missing near anchor falls back to
    the next one out instead of silently dropping the locus."""
    found = anchor_models(r, set(left) | set(right), a.min_coverage)
    pair = None
    for li, L in enumerate(left):
        for ri, R in enumerate(right):
            if L not in found or R not in found:
                continue
            # Of every pairing of a copy of L with a copy of R on one scaffold, take the CLOSEST.
            # A locus is compact; a retro-copy of an anchor elsewhere in the genome is not part of
            # it. The rule looks only at the two anchors, never at where the target is, so it
            # cannot be accused of placing the anchors around the answer.
            cands = [(abs(cx["lo"] - cy["lo"]), cx, cy) for cx in found[L] for cy in found[R]
                     if cx["acc"] == cy["acc"]]
            if cands:
                cands.sort(key=lambda t: (t[0], -t[1]["score"] - t[2]["score"]))
                pair = (L, R, cands[0][1], cands[0][2], len(cands))
                break
        if pair:
            break
    if not pair:
        return dict(anchors_used="-", found=sorted(found), readable=False,
                    note="no anchor pair on one scaffold (found: %s)" % (", ".join(sorted(found)) or "none"))
    L, R, x, y, n_pairings = pair
    a1, a2 = sorted([x, y], key=lambda c: c["lo"])
    lo, hi = a1["hi"] + 1, a2["lo"] - 1
    iv = dict(anchors_used="%s - %s" % (L, R), found=sorted(found), acc=x["acc"], lo=lo, hi=hi,
              left=T.loc(x), right=T.loc(y),
              pairings="1" if n_pairings == 1 else "closest of %d copy pairings" % n_pairings)
    if hi < lo:
        iv.update(readable=False, note="anchors overlap or abut (%d-%d) - nothing between them" % (lo, hi))
        return iv
    if hi - lo + 1 > T.MAX_INTERVAL:
        iv.update(readable=False, note="interval longer than %s bp - not read" % format(T.MAX_INTERVAL, ","))
        return iv
    iv["len"], iv["n"], iv["nrun"] = T.interval_ns(db, x["acc"], lo, hi)
    iv["readable"] = iv["nrun"] <= a.max_n_run
    if not iv["readable"]:
        iv["note"] = "longest N run %d bp > --max-n-run %d" % (iv["nrun"], a.max_n_run)
    inside = [c for c in r["models"] if c["query"] == gene and c["ortholog"]
              and c["acc"] == x["acc"] and c["lo"] >= lo and c["hi"] <= hi]
    iv["inside"] = inside[0] if inside else None
    return iv


def best_models(r, gene, names, min_cov):
    """{gene: best orthologous model} for the target and every anchor, for the locations table.
    The target is reported even below --min-coverage (a fragment has a location too); anchors are not,
    because a partial anchor is not an anchor."""
    best = {}
    for c in r["models"]:
        if not c["ortholog"]:
            continue
        if c["query"] != gene and c["cov"] < min_cov:
            continue
        if c["query"] not in best or c["score"] > best[c["query"]]["score"]:
            best[c["query"]] = c
    return best


def predicted_protein(c):
    """The conceptual translation of a chained gene model: the aligned residues in query order, with
    gaps dropped and internal stops kept as '*' so they can be counted but not counted as residues."""
    return "".join(h["sseq"].replace("-", "") for h in sorted(c["hsps"], key=lambda h: h["qs"]))


def write_locations(path, order, genes, anchors, allres, ctrl, ctrlres, dbs, queries_all, a):
    """Every gene this run looked for, in every assembly: chromosome, coordinates, predicted length.

    Three lengths are given because they answer different questions and are easy to confuse:
      predicted aa length   residues actually recovered by tblastn (stop codons not counted)
      query aa length       the reference protein the search was done with
      genomic span bp       first to last base of the chained model, introns included
    """
    with open(path, "w") as fh:
        fh.write("species\tassembly accession\trole\tcluster (target gene)\tgene\tchromosome\tscaffold\t"
                 "start\tend\tstrand\tgenomic span bp\tpredicted aa length\tquery aa length\t"
                 "predicted / query %\tinternal stop codons\texon hits\tsummed bits\tidentity %\t"
                 "query coverage\tbest match in reference proteome\n")

        def row(sp, role, cluster, g, c):
            ql = len(queries_all.get(g, ""))
            if not c:
                fh.write("\t".join([sp, T.accession(dbs[sp][1]), role, cluster, g, "NOT FOUND"]
                                   + ["-"] * 6 + [str(ql)] + ["-"] * 6) + "\n")
                return
            p = predicted_protein(c)
            aa = len(p.replace("*", ""))
            fh.write("\t".join(map(str, [sp, T.accession(dbs[sp][1]), role, cluster, g, c["chrom"],
                                         c["acc"], c["lo"], c["hi"], c["strand"], c["hi"] - c["lo"] + 1,
                                         aa, ql, "%.0f%%" % (100.0 * aa / ql) if ql else "-",
                                         c["stops"] if "stops" in c else p.count("*"),
                                         len(c["hsps"]), "%.0f" % c["score"], "%.1f" % c["pid"],
                                         "%.3f" % c["cov"], c.get("best", "-")])) + "\n")

        for sp in order:
            for gene in genes:
                r = allres[gene][sp]
                best = best_models(r, gene, [gene] + anchors[gene][0] + anchors[gene][1], a.min_coverage)
                row(sp, "target", gene, gene, best.get(gene))
                for side, lab in ((anchors[gene][0], "anchor (left)"), (anchors[gene][1], "anchor (right)")):
                    for x in side:
                        row(sp, lab, gene, x, best.get(x))
            for cg in ctrl:
                row(sp, "search control", "-", cg, ctrlres.get(sp, {}).get(cg))


def write_predicted_proteins(path, order, genes, allres, a):
    """The predicted protein of every target model, so the lengths in the locations table can be checked
    and the sequences used elsewhere. '*' marks an in-frame stop, 'X' an unresolved residue."""
    with open(path, "w") as fh:
        for gene in genes:
            for sp in order:
                c = allres[gene][sp]["agtr2"]
                if not c:
                    continue
                p = predicted_protein(c)
                fh.write(">%s_%s %s:%d-%d(%s) %s %d_aa %d_stops %.1f%%_id %.0f%%_cov\n%s\n" % (
                    sp, gene, c["acc"], c["lo"], c["hi"], c["strand"], c["chrom"].replace(" ", "_"),
                    len(p.replace("*", "")), p.count("*"), c["pid"], 100 * c["cov"],
                    "\n".join(p[i:i + 70] for i in range(0, len(p), 70))))


def verdict(r, iv):
    """What this genome says about the gene at its own locus."""
    t = r["agtr2"]                      # evaluate() names the target model after AGTR2; generic here
    whole = bool(t) and r["call"] in ("FOUND", "FOUND_DISRUPTED")
    if whole:
        return "SYNTENIC_PRESENT" if iv.get("inside") else "PRESENT_OFF_LOCUS"
    if t:                               # PARTIAL: an orthologous but incomplete copy
        return "FRAGMENT_AT_LOCUS" if iv.get("inside") else "FRAGMENT_OFF_LOCUS"
    return "ABSENT_FROM_INTACT_LOCUS" if iv.get("readable") else "LOCUS_INCOMPLETE"


# ============================================================================ one gene, all genomes
def scan_gene(gene, left, right, genomes, dbs, queries_all, qsrc, pdb, sym, out, a, refloc):
    """Run the TABLE1 machinery for one target gene and write that gene's own output folder."""
    names = [gene] + left + right
    T.GENES = names
    T.TARGET, T.FLANKS = gene, (left[0], right[0])
    T.PARALOG = left[0]       # only used to say whether a leftover target hit sits on an anchor locus
    gdir = os.path.join(out, gene)
    os.makedirs(gdir, exist_ok=True)

    queries = {}
    for g in names:
        if g not in queries_all:
            sys.exit("ERROR: no protein for %s - it is not in the reference annotation; supply it with "
                     "--baits (a FASTA record named %s)" % (g, g))
        queries[g] = queries_all[g]
    if getattr(a, "_shared", None):
        # One query file for every gene of the run, so tblastn searches each assembly ONCE however
        # many genes are being screened: the cache is keyed by the query file, so each later gene
        # reads the same search instead of repeating it. The hits are then chained and identified
        # per gene exactly as before - only the number of searches changes, never a result.
        qfa, qtag = a._shared
        queries = {g: queries_all[g] for g in queries_all}
    else:
        qfa = os.path.join(gdir, "%s_queries.faa" % gene)
        with open(qfa, "w") as fh:
            for g in names:
                fh.write(">%s\n%s\n" % (g, queries[g]))
        qtag = T.md5(qfa)[:10]

    print("\n########## %s     %s - [%s] - %s" % (gene, "|".join(left), gene, "|".join(right)))
    for g in names:
        print("    query %-8s %-46s %s" % (g, qsrc[g], refloc.get(g, "")))

    res = {}
    for sp in [g["sp"] for g in genomes if g["sp"] in dbs]:
        db = dbs[sp][0]
        r = res[sp] = T.evaluate(sp, db, queries, qfa, qtag, pdb, sym, out, a)
        r.pop("interval", None)                       # recomputed below over ALL anchor candidates
        r["iv"] = bracket(r, left, right, gene, db, a)
        r["verdict"] = verdict(r, r["iv"])
        c = r["agtr2"]
        if a.locations_only:
            print("  %-28s %-46s %s" % (sp, T.loc(c), "%d aa of %d (%d stop(s))" % (
                len(predicted_protein(c).replace("*", "")), len(queries[gene]), c["stops"])
                if c else "not found"))
        else:
            print("  %-28s %-16s %-26s anchors %-18s %s" % (
                sp, r["call"], r["verdict"], r["iv"]["anchors_used"], T.loc(c)))

    if a.locations_only:                      # coordinates and lengths only - no calls, no figure
        with open(os.path.join(gdir, "%s_gene_models.tsv" % gene), "w") as fh:
            fh.write("species\tassembly accession\tquery\tmodel rank\tchromosome\tscaffold\tstart\tend\t"
                     "strand\texon hits\tquery coverage\tidentity %\tsummed bits\tinternal stop codons\t"
                     "predicted aa length\tbest match in reference proteome\torthologous to query\n")
            for g in genomes:
                for c in res.get(g["sp"], {}).get("models", []):
                    fh.write("\t".join(map(str, [
                        g["sp"], T.accession(dbs[g["sp"]][1]), c["query"], c["rank"], c["chrom"], c["acc"],
                        c["lo"], c["hi"], c["strand"], len(c["hsps"]), "%.3f" % c["cov"], "%.1f" % c["pid"],
                        "%.0f" % c["score"], c["stops"], len(predicted_protein(c).replace("*", "")),
                        c["best"], "yes" if c["ortholog"] else "no"])) + "\n")
        return res

    # ------------------------------------------------------------------ per-gene tables
    with open(os.path.join(gdir, "%s_locus.tsv" % gene), "w") as fh:
        fh.write("species\tassembly accession\tgroup\tsynteny verdict\t%s call\t%s location\t"
                 "%s coverage\t%s identity %%\t%s internal stop codons\t"
                 "%s separate tblastn hits (1 = continuous reading frame)\tanchors used\t"
                 "anchors found\tleft anchor location\tright anchor location\tinterval bp\tN in interval\t"
                 "longest N run\tinterval readable\t%s inside interval\tnote\t"
                 "if not found: best %s-query hit\tassembly file\n"
                 % (gene, gene, gene, gene, gene, gene, gene, gene))
        for g in genomes:
            sp = g["sp"]
            if sp not in dbs:
                fh.write("%s\t-\t%s\tSKIPPED%s\t%s\n" % (sp, g["group"], "\t-" * 18, g.get("skip", "not run")))
                continue
            r, iv = res[sp], res[sp]["iv"]
            t, bo = r["agtr2"], r.get("best_other")
            fh.write("\t".join(map(str, [
                sp, T.accession(dbs[sp][1]), g["group"], r["verdict"], r["call"], T.loc(t),
                "%.0f%%" % (100 * t["cov"]) if t else "-", "%.1f" % t["pid"] if t else "-",
                t["stops"] if t else "-", len(t["hsps"]) if t else "-",
                iv["anchors_used"], ",".join(iv["found"]) or "none",
                iv.get("left", "-"), iv.get("right", "-"), iv.get("len", "-"), iv.get("n", "-"),
                iv.get("nrun", "-"), "yes" if iv.get("readable") else "no",
                T.loc(iv["inside"]) if iv.get("inside") else "no", iv.get("note", "-"),
                "%s, %.1f%%, %s" % (bo[0]["best"], bo[0]["pid"], T.loc(bo[0])) if bo else "-",
                dbs[sp][1]])) + "\n")

    with open(os.path.join(gdir, "%s_gene_models.tsv" % gene), "w") as fh:
        fh.write("species\tassembly accession\tquery\tmodel rank\tchromosome\tscaffold\tstart\tend\tstrand\t"
                 "exon hits\tquery coverage\tidentity %\tsummed bits\tinternal stop codons\t"
                 "best match in reference proteome\tsecond best\torthologous to query\n")
        for g in genomes:
            for c in res.get(g["sp"], {}).get("models", []):
                fh.write("\t".join(map(str, [g["sp"], T.accession(dbs[g["sp"]][1]), c["query"], c["rank"],
                                             c["chrom"], c["acc"], c["lo"], c["hi"], c["strand"],
                                             len(c["hsps"]), "%.3f" % c["cov"], "%.1f" % c["pid"],
                                             "%.0f" % c["score"], c["stops"], c["best"], c["second"] or "-",
                                             "yes" if c["ortholog"] else "no"])) + "\n")

    # ------------------------------------------------------------------ stops / frame changes
    disr = {sp: r["disr"] for sp, r in res.items() if "disr" in r}
    with open(os.path.join(gdir, "%s_disruptions.tsv" % gene), "w") as fh:
        fh.write("species\t%s call\tevent\tquery %s position\tgenome coordinate of codon\tcodon\tnote\n"
                 % (gene, gene))
        for g in genomes:
            sp = g["sp"]
            if sp in disr:
                for e in disr[sp]["events"]:
                    fh.write("\t".join(map(str, [sp, res[sp]["call"], e["type"], e["pos"], e["gpos"],
                                                 e["codon"], e["note"]])) + "\n")
                if not disr[sp]["events"]:
                    fh.write("%s\t%s\tnone\t-\t-\t-\tcontinuous reading frame, no stop codon\n"
                             % (sp, res[sp]["call"]))
    with open(os.path.join(gdir, "%s_alignment.fasta" % gene), "w") as fh:
        fh.write(">query_%s\n%s\n" % (gene, queries[gene]))
        for g in genomes:
            if g["sp"] in disr:
                fh.write(">%s %s\n%s\n" % (g["sp"], res[g["sp"]]["call"], disr[g["sp"]]["proj"]))
    sh = T.shared_events({s: d for s, d in disr.items() if d["events"]})
    S = ["%s DISRUPTIONS ON QUERY %s COORDINATES (stops exact, frame changes within %d aa)"
         % (gene, gene, T.SHARE_WINDOW)]
    for typ, pos, sps in sh:
        S.append("  %-12s at %-9s in %d species: %s" % (typ, pos, len(sps), ", ".join(sps)))
    if not sh:
        S.append("  no stop codon or frame change in any %s copy" % gene)
    open(os.path.join(gdir, "%s_shared_disruptions.txt" % gene), "w").write("\n".join(S) + "\n")
    print("\n" + "\n".join(S))

    # ------------------------------------------------------------------ per-gene controls
    L = ["CONTROLS - %s" % gene,
         "  ANCHORS (the locus can only be read where an anchor pair is found on one scaffold; where it",
         "  is not, absence of the gene cannot be told from absence of assembly)"]
    n_read = 0
    for sp in res:
        iv = res[sp]["iv"]
        n_read += bool(iv.get("readable"))
        L.append("      %-28s %-18s %s" % (sp, iv["anchors_used"], (
            "%d bp, %d N, longest run %d  %s" % (iv["len"], iv["n"], iv["nrun"],
                                                 "readable" if iv["readable"] else "NOT readable")
            if "len" in iv else iv.get("note", "-"))))
    L.append("  interval readable in %d of %d assemblies" % (n_read, len(res)))
    L.append("  VERDICTS")
    for sp in res:
        L.append("      %-28s %-26s %s" % (sp, res[sp]["verdict"], res[sp]["call"]))
    open(os.path.join(gdir, "%s_controls.txt" % gene), "w").write("\n".join(L) + "\n")

    # ------------------------------------------------------------------ per-gene methods
    meth = (
        "METHODS (%s locus synteny screen)\nGenerated by SYNTENY_SCAN.py from this run.\n\n"
        "Queries. %s\n\n"
        "Anchors. The locus was bracketed with %s on one side and %s on the other%s. For each assembly "
        "the nearest pair of anchors recovered as orthologous models covering at least %.0f%% of their "
        "protein on a single scaffold was used, and the pair used is reported per species, so no interval "
        "is measured against an anchor that was not found.\n\n"
        "Search. Each query was searched against the whole assembly with tblastn (%s; E < %s). "
        "High-scoring segment pairs were chained into collinear gene models on one scaffold and strand, "
        "allowing introns of up to %s bp, and the conceptual translation of every model was searched with "
        "blastp against the complete reference proteome. A model was accepted as its query gene only if "
        "its best match was that gene itself and no other gene equalled or exceeded that score, so a "
        "paralogue cannot be reported as a weak orthologue.\n\n"
        "Locus. The DNA between the anchors was read from the assembly and its length, N content and "
        "longest N run reported, with whether a %s orthologue lay inside. Each species was then given a "
        "verdict: SYNTENIC_PRESENT (%s recovered between its anchors at >= %.0f%% coverage), "
        "PRESENT_OFF_LOCUS (recovered elsewhere), FRAGMENT_AT_LOCUS or FRAGMENT_OFF_LOCUS (an "
        "orthologous but incomplete copy), ABSENT_FROM_INTACT_LOCUS (no orthologue, with the anchor "
        "interval present and readable - longest N run at most %d bp) or LOCUS_INCOMPLETE (no orthologue "
        "and the locus not readable, so the result is uninformative). The interval was readable in %d of "
        "%d assemblies.\n\n"
        "Disruptions. Every in-frame stop codon at least %d residues inside its alignment, with the codon "
        "read back from the genome, and every change of reading frame between consecutive aligned "
        "residues, was reported on query protein coordinates; events at the same position in several "
        "species (stops exactly, frame changes within %d residues) are grouped in "
        "%s_shared_disruptions.txt.\n" % (
            gene,
            "; ".join("%s: %s" % (g, qsrc[g]) for g in names),
            " or ".join(left), " or ".join(right),
            "" if len(left) + len(right) == 2 else
            " (the fall-back anchors are used where the nearer one is not found)",
            100 * a.min_coverage, T.run(["tblastn", "-version"]).splitlines()[0], T.EVALUE,
            format(a.max_intron, ","), gene, gene, 100 * a.min_coverage, a.max_n_run, n_read, len(res),
            T.STOP_EDGE_AA, T.SHARE_WINDOW, gene))
    open(os.path.join(gdir, "%s_methods.txt" % gene), "w").write(meth)
    return res


# ============================================================================ search controls
def run_controls(ctrl, genomes, dbs, queries_all, pdb, sym, out, a):
    """Genes on other chromosomes that must be found in every assembly: a control on the SEARCH, not on
    the biology. A genome where these cannot be found is a genome where an absence means nothing."""
    for g in ctrl:
        if g not in queries_all:
            sys.exit("ERROR: control gene %s is not in the reference annotation; supply it with --baits" % g)
    qfa = os.path.join(out, "SYNTENY_control_queries.faa")
    with open(qfa, "w") as fh:
        for g in ctrl:
            fh.write(">%s\n%s\n" % (g, queries_all[g]))
    qtag = T.md5(qfa)[:10]
    res = {}
    print("\n########## search controls: %s" % ", ".join(ctrl))
    for sp in [g["sp"] for g in genomes if g["sp"] in dbs]:
        db = dbs[sp][0]
        hs = T.parse_hsps(T.tblastn(qfa, db, a.threads,
                                    os.path.join(out, "raw_tblastn", "%s.%s.tsv" % (sp, qtag))))
        models, recs = [], {}
        for g in ctrl:
            for i, c in enumerate(T.chain_hsps(hs.get(g, []), a.max_intron)[:5]):
                c.update(query=g, id="%s_%d" % (g, i), cov=T.coverage(c["hsps"], len(queries_all[g])),
                         pid=sum(h["pid"] * h["alen"] for h in c["hsps"]) / sum(h["alen"] for h in c["hsps"]))
                p = "".join(h["sseq"].replace("-", "").replace("*", "X")
                            for h in sorted(c["hsps"], key=lambda h: h["qs"]))
                if len(p) >= 25:
                    recs[c["id"]] = p
                models.append(c)
        back = T.blastp_best(recs, pdb, a.threads, sym)
        info = {}
        for c in models:
            b = back.get(c["id"])
            c["best"] = b[0] if b else "no blastp match"
            c["ortholog"] = bool(b) and b[0] == c["query"] and not (b[2] and b[2] != c["query"] and b[3] >= b[1])
            c["chrom"], _ = T.seq_info(db, c["acc"], info)
        res[sp] = {}
        for g in ctrl:
            ok = [c for c in models if c["query"] == g and c["ortholog"] and c["cov"] >= a.min_coverage]
            res[sp][g] = max(ok, key=lambda c: c["score"]) if ok else None
        print("  %-28s %s" % (sp, "   ".join(
            "%s %s" % (g, "%.0f bits, %.0f%% cov" % (res[sp][g]["score"], 100 * res[sp][g]["cov"])
                       if res[sp][g] else "NOT FOUND  <-- the search is not working here")
            for g in ctrl)))
    return res


# ============================================================================ figure
VCOL = {"SYNTENIC_PRESENT": "#FF9A1F", "PRESENT_OFF_LOCUS": "#F2C230",
        "FRAGMENT_AT_LOCUS": "#F7D4BE", "FRAGMENT_OFF_LOCUS": "#E8E0C8",
        "ABSENT_FROM_INTACT_LOCUS": "#8B1A1A", "LOCUS_INCOMPLETE": "#BFBFBF", "SKIPPED": "#FFFFFF"}
VLAB = {"SYNTENIC_PRESENT": "Present, between its anchors",
        "PRESENT_OFF_LOCUS": "Present, not at the locus",
        "FRAGMENT_AT_LOCUS": "Fragment only, at the locus",
        "FRAGMENT_OFF_LOCUS": "Fragment only, elsewhere",
        "ABSENT_FROM_INTACT_LOCUS": "Absent from an intact, readable locus",
        "LOCUS_INCOMPLETE": "Locus unreadable - uninformative"}
VHATCH = {"ABSENT_FROM_INTACT_LOCUS": "///", "LOCUS_INCOMPLETE": "xxx"}
ORDER = ["SYNTENIC_PRESENT", "PRESENT_OFF_LOCUS", "FRAGMENT_AT_LOCUS", "FRAGMENT_OFF_LOCUS",
         "ABSENT_FROM_INTACT_LOCUS", "LOCUS_INCOMPLETE"]


def figure(out, order, genes, allres, anchors, ctrlres, ctrl):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle, Patch

    ncol = len(genes) + (1 if ctrl else 0)
    fig, ax = plt.subplots(figsize=(3.0 + 2.9 * ncol, 0.48 * len(order) + 3.4))
    used = []
    for xi, gene in enumerate(genes):
        for yi, sp in enumerate(order):
            r = allres[gene].get(sp)
            v = r["verdict"] if r else "SKIPPED"
            if v not in used:
                used.append(v)
            y = len(order) - 1 - yi
            ax.add_patch(Rectangle((xi, y), 0.92, 0.84, facecolor=VCOL[v], hatch=VHATCH.get(v),
                                   edgecolor="black", linewidth=0.6))
            if r and r["agtr2"]:
                lab = "%.0f%% id, %.0f%% cov" % (r["agtr2"]["pid"], 100 * r["agtr2"]["cov"])
                if r["agtr2"]["stops"]:
                    lab += ", %d stop(s)" % r["agtr2"]["stops"]
                ax.text(xi + 0.46, y + 0.42, lab, ha="center", va="center", fontsize=7, fontweight="bold")
    if ctrl:
        xi = len(genes)
        for yi, sp in enumerate(order):
            y = len(order) - 1 - yi
            got = ctrlres.get(sp, {})
            ok = all(got.get(g) for g in ctrl)
            ax.add_patch(Rectangle((xi, y), 0.92, 0.84, facecolor="#FFFFFF" if ok else "#8B1A1A",
                                   hatch=None if ok else "///", edgecolor="black", linewidth=0.6))
            ax.text(xi + 0.46, y + 0.42, "/".join("%s" % ("+" if got.get(g) else "FAIL") for g in ctrl),
                    ha="center", va="center", fontsize=7.5, fontweight="bold",
                    color="black" if ok else "white")
    ax.set_xlim(-0.05, ncol - 0.05)
    ax.set_ylim(-0.3, len(order) + 0.1)
    ax.set_xticks([i + 0.46 for i in range(ncol)])
    labs = ["$\\it{%s}$\n%s – • – %s" % (g, "|".join(anchors[g][0]), "|".join(anchors[g][1])) for g in genes]
    if ctrl:
        labs.append("search control\n%s" % " / ".join(ctrl))
    ax.set_xticklabels(labs, fontsize=9.5)
    ax.set_yticks([len(order) - 1 - i + 0.42 for i in range(len(order))])
    ax.set_yticklabels([s.replace("_", " ") for s in order], fontsize=9.5, fontstyle="italic")
    ax.set_title("Locus-level synteny screen: is the gene where it should be?",
                 fontsize=12.5, fontweight="bold", color="#8B1A1A", pad=14)
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_visible(False)
    ax.tick_params(length=0)
    keys = [k for k in ORDER if k in used]
    ax.legend([Patch(facecolor=VCOL[k], hatch=VHATCH.get(k), edgecolor="black") for k in keys],
              [VLAB[k] for k in keys], loc="upper center", bbox_to_anchor=(0.5, -0.07),
              ncol=2, fontsize=9, frameon=True)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "SYNTENY_summary.png"), dpi=300, bbox_inches="tight")
    fig.savefig(os.path.join(out, "SYNTENY_summary.pdf"), bbox_inches="tight")


# ============================================================================ main
def main():
    ap = argparse.ArgumentParser(description="Locus-level synteny screen for any gene (TABLE1 method)")
    ap.add_argument("--reference", required=True,
                    help="NCBI zip with protein.faa and the GFF; the queries and the proteome that "
                         "identifies every gene model both come from it (use Rousettus_aegyptiacus "
                         "GCF_014176215.1 to query with bat proteins)")
    ap.add_argument("--genomes", required=True, help="same format as genomes.tsv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--genes", default=None,
                    help="target symbols, comma-separated. Default: the targets named in --flanks")
    ap.add_argument("--flanks", default=None,
                    help="anchors per gene, nearest first, fall-backs with '|': "
                         "\"NOX5:SPESP1,GLCE;IL1F10:IL1RN,IL36RN|IL37;PPEF2:NAAA,USO1\". "
                         "Genes with no entry get their two annotated neighbours from the GFF.")
    ap.add_argument("--controls", default=None,
                    help="genes elsewhere in the genome that every assembly must contain, e.g. ACE,SELE")
    ap.add_argument("--baits", default=None,
                    help="FASTA of query proteins, records named by gene symbol; these override the "
                         "reference annotation for those genes")
    ap.add_argument("--flank-skip", type=int, default=0,
                    help="with GFF-derived anchors: use the Nth usable neighbour out (0 = nearest)")
    ap.add_argument("--min-flank-aa", type=int, default=150)
    ap.add_argument("--species", default=None, help="comma-separated subset, in figure order (default: all)")
    ap.add_argument("--db-dir", default=None, help="where the genome BLAST databases live (NOT in OneDrive)")
    ap.add_argument("--proteome-db-dir", default=None, help="under WSL keep this on the Linux filesystem")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--blast-bin", default=None)
    ap.add_argument("--max-intron", type=int, default=1000000)
    ap.add_argument("--min-coverage", type=float, default=0.60)
    ap.add_argument("--max-n-run", type=int, default=10000,
                    help="an N run longer than this makes the interval unreadable, so a missing gene is "
                         "reported LOCUS_INCOMPLETE rather than as a loss")
    ap.add_argument("--shared-queries", action="store_true",
                    help="search every gene of the run against each assembly in ONE tblastn pass "
                         "instead of one pass per locus. Use it when screening many genes - the "
                         "hits are chained and identified per gene exactly as before, so no result "
                         "changes, only the number of searches")
    ap.add_argument("--allow-accession-mismatch", action="store_true")
    ap.add_argument("--no-figure", action="store_true", help="tables and controls only; draw nothing")
    ap.add_argument("--locations-only", action="store_true",
                    help="write only what was found and where: chromosome, coordinates, predicted "
                         "protein length and every gene model. No verdicts, no controls summary, no "
                         "figure - the interpretation is left to you")
    a = ap.parse_args()
    start = datetime.datetime.now()

    if a.blast_bin:
        os.environ["PATH"] = T.fix_path(a.blast_bin) + os.pathsep + os.environ["PATH"]
    for t in ("tblastn", "blastp", "makeblastdb", "blastdbcmd"):
        if shutil.which(t) is None:
            sys.exit("ERROR: %s not found (install NCBI BLAST+ or give --blast-bin)" % t)
    for lbl, p in (("--reference", a.reference), ("--genomes", a.genomes), ("--baits", a.baits)):
        if p and not os.path.exists(T.fix_path(p)):
            sys.exit("ERROR: %s file not found: %s" % (lbl, p))
    out = T.fix_path(a.out)
    dbdir = T.fix_path(a.db_dir) if a.db_dir else os.path.join(out, "blast_dbs")
    for d in (out, dbdir, os.path.join(out, "raw_tblastn")):
        os.makedirs(d, exist_ok=True)
    ref = T.fix_path(a.reference)

    # ---------------------------------------------------------------- anchors
    anchors = {}
    for part in (a.flanks or "").split(";"):
        if part.strip():
            g, fl = part.split(":", 1)
            xs = [x.strip().upper() for x in fl.split(",")]
            if len(xs) != 2:
                sys.exit("ERROR: --flanks needs exactly two sides per gene, e.g. "
                         "\"IL1F10:IL1RN,IL36RN|IL37\" - got %r" % part)
            anchors[g.strip().upper()] = ([y for y in xs[0].split("|") if y],
                                          [y for y in xs[1].split("|") if y])
    genes = [g.strip().upper() for g in a.genes.split(",")] if a.genes else list(anchors)
    if not genes:
        sys.exit("ERROR: name the targets with --genes, or give them anchors with --flanks")
    ctrl = [g.strip().upper() for g in (a.controls or "").split(",") if g.strip()]

    # ---------------------------------------------------------------- queries
    prot, sym = T.load_reference(ref, out)
    pdbdir = os.path.expanduser(T.fix_path(a.proteome_db_dir)) if a.proteome_db_dir else dbdir
    os.makedirs(pdbdir, exist_ok=True)
    pdb = T.build_proteome_db(prot, pdbdir)
    rows = gene_coords(ref, out)
    baits = read_baits(T.fix_path(a.baits)) if a.baits else {}

    queries_all, qsrc = {}, {}

    def add_query(g):
        if g in queries_all:
            return queries_all[g]
        if g in baits:
            queries_all[g] = baits[g]
            qsrc[g] = "%s (%d aa, md5 %s)" % (os.path.basename(a.baits), len(baits[g]),
                                              hashlib.md5(baits[g].encode()).hexdigest()[:10])
        else:
            p = T.best_protein(g, prot, sym)
            if not p:
                return None
            queries_all[g] = prot[p]
            qsrc[g] = "%s from the reference annotation (%d aa)" % (p, len(prot[p]))
        return queries_all[g]

    for g in genes + ctrl:
        if add_query(g) is None:
            near = difflib.get_close_matches(g, sorted(set(sym.values())), n=6, cutoff=0.6)
            sys.exit("ERROR: no protein for %s in the reference annotation.%s\n"
                     "       Either use the symbol the annotation uses, or supply the sequence with "
                     "--baits (a FASTA record named %s)." % (
                         g, ("\n       Did you mean: " + ", ".join(near) + " ?") if near else "", g))
    for g in genes:
        if g not in anchors:
            anchors[g] = pick_flanks(g, rows, lambda x: add_query(x), a.min_flank_aa, a.flank_skip)
        for side in anchors[g]:
            for x in side:
                if add_query(x) is None:
                    sys.exit("ERROR: anchor %s (for %s) has no protein in the reference annotation; "
                             "supply it with --baits or name another anchor" % (x, g))
    refloc = {g: where(g, rows) for g in queries_all}

    # ---------------------------------------------------------------- genomes
    genomes = []
    for ln in open(T.fix_path(a.genomes), encoding="utf-8"):
        if ln.strip() and not ln.startswith("#"):
            f = [x.strip() for x in ln.rstrip("\n").split("\t")]
            if len(f) < 4:
                sys.exit("ERROR: bad line in %s (need species, group, expectation, accession, zip):\n%s"
                         % (a.genomes, ln))
            acc, zp = "", f[3]
            if len(f) >= 5:
                acc, zp = (f[3], f[4]) if re.match(r"GC[AF]_\d+\.\d+$", f[3]) else (f[4], f[3])
            genomes.append(dict(sp=f[0], group=f[1], expect=f[2], acc=acc, zip=T.fix_path(zp)))
    want = [x.strip() for x in a.species.split(",")] if a.species else None
    unknown = [s for s in (want or []) if s not in {g["sp"] for g in genomes}]
    if unknown:
        sys.exit("ERROR: --species names not in %s: %s" % (os.path.basename(a.genomes), ", ".join(unknown)))
    if want:
        genomes = sorted([g for g in genomes if g["sp"] in want], key=lambda g: want.index(g["sp"]))

    print("Locus-level synteny screen\n")
    for g in genes:
        print("  %-10s %s - [%s] - %s" % (g, "|".join(anchors[g][0]), g, "|".join(anchors[g][1])))
    if ctrl:
        print("  %-10s %s" % ("controls", ", ".join(ctrl)))
    print("")

    dbs = {}
    for g in genomes:
        if not os.path.exists(g["zip"]):
            g["skip"] = "SKIPPED - file not found: %s" % g["zip"]
            print("  %-28s %s" % (g["sp"], g["skip"]))
            continue
        try:
            db, prov = T.build_db(g["sp"], g["zip"], dbdir)
        except Exception as e:
            g["skip"] = "SKIPPED - %s" % str(e).splitlines()[0]
            print("  %-28s %s" % (g["sp"], g["skip"]))
            continue
        got = T.accession(prov)
        if g["acc"] and got != g["acc"] and not a.allow_accession_mismatch:
            sys.exit("ERROR: %s is listed as %s but %s contains %s. Fix one of them, or pass "
                     "--allow-accession-mismatch." % (g["sp"], g["acc"], os.path.basename(g["zip"]), got))
        dbs[g["sp"]] = (db, prov)
    if not dbs:
        sys.exit("ERROR: no usable assemblies - check the last column of %s" % a.genomes)

    a._shared = None
    if a.shared_queries:
        need = sorted({g for cl in genes for g in [cl] + anchors[cl][0] + anchors[cl][1]})
        sq = os.path.join(out, "SYNTENY_all_queries.faa")
        with open(sq, "w") as fh:
            for g in need:
                fh.write(">%s\n%s\n" % (g, queries_all[g]))
        a._shared = (sq, T.md5(sq)[:10])
        print("One tblastn pass per assembly over %d proteins (%s)\n"
              % (len(need), ", ".join(need)))

    ctrlres = run_controls(ctrl, genomes, dbs, queries_all, pdb, sym, out, a) if ctrl else {}
    allres = {g: scan_gene(g, anchors[g][0], anchors[g][1], genomes, dbs, queries_all, qsrc, pdb, sym,
                           out, a, refloc) for g in genes}

    # ---------------------------------------------------------------- locations
    order = [g["sp"] for g in genomes if g["sp"] in dbs]
    loc_tsv = os.path.join(out, "SYNTENY_locations.tsv")
    write_locations(loc_tsv, order, genes, anchors, allres, ctrl, ctrlres, dbs, queries_all, a)
    faa = os.path.join(out, "SYNTENY_predicted_proteins.faa")
    write_predicted_proteins(faa, order, genes, allres, a)

    def run_log(extra=""):
        with open(os.path.join(out, "SYNTENY_run_log.txt"), "w") as fh:
            fh.write("SYNTENY_SCAN.py md5 %s\nTABLE1.py md5 %s (%s)\nstarted %s finished %s\n%s\n" % (
                T.md5(os.path.abspath(__file__)), T.md5(_T1), _T1, start.isoformat(timespec="seconds"),
                datetime.datetime.now().isoformat(timespec="seconds"),
                T.run(["tblastn", "-version"]).splitlines()[0]))
            fh.write("command: %s\nreference: %s\n\n" % (" ".join(sys.argv), os.path.basename(ref)))
            for g in genes:
                fh.write("%-10s %s - [%s] - %s\n" % (g, "|".join(anchors[g][0]), g, "|".join(anchors[g][1])))
            fh.write("\nqueries\n")
            for g in sorted(queries_all):
                fh.write("  %-8s %-46s %s\n" % (g, qsrc[g], refloc.get(g, "")))
            fh.write("\nassemblies\n")
            for sp in order:
                fh.write("  %-28s %s\n" % (sp, dbs[sp][1]))
            fh.write("\n" + extra + "\n")

    if a.locations_only:
        run_log("--locations-only: coordinates, predicted protein lengths and gene models only.")
        print("\nResults in %s:\n  SYNTENY_locations.tsv          every gene in every assembly: "
              "chromosome, scaffold, start, end, strand, genomic span, predicted aa length, query aa "
              "length, internal stops, exon hits, bits, identity, coverage\n"
              "  SYNTENY_predicted_proteins.faa the predicted protein of every target model\n"
              "  <GENE>/<GENE>_gene_models.tsv  every model of every query, not just the best one\n"
              "  SYNTENY_run_log.txt            versions, checksums, queries, assembly provenance" % out)
        print("THIS RUN: SYNTENY_SCAN.py md5 %s, finished %s" % (
            T.md5(os.path.abspath(__file__)), datetime.datetime.now().isoformat(timespec="seconds")))
        return

    # ---------------------------------------------------------------- summary
    with open(os.path.join(out, "SYNTENY_summary.tsv"), "w") as fh:
        fh.write("species\tassembly accession\tgroup\t"
                 + "\t".join("%s verdict\t%s call\t%s identity %%\t%s coverage\t%s stops\t%s anchors used\t"
                             "%s chromosome\t%s location" % ((g,) * 8) for g in genes)
                 + ("\t" + "\t".join("control %s" % g for g in ctrl) if ctrl else "") + "\n")
        for g in genomes:
            sp = g["sp"]
            if sp not in dbs:
                fh.write("%s\t-\t%s\tSKIPPED%s\n" % (sp, g["group"],
                                                     "\t-" * (8 * len(genes) + len(ctrl) - 1)))
                continue
            cells = []
            for gn in genes:
                r = allres[gn][sp]
                t = r["agtr2"]
                cells += [r["verdict"], r["call"], "%.1f" % t["pid"] if t else "-",
                          "%.0f%%" % (100 * t["cov"]) if t else "-", t["stops"] if t else "-",
                          r["iv"]["anchors_used"], t["chrom"] if t else "-", T.loc(t)]
            for cg in ctrl:
                c = ctrlres.get(sp, {}).get(cg)
                cells.append("%.0f bits, %.0f%% cov" % (c["score"], 100 * c["cov"]) if c else "NOT FOUND")
            fh.write("\t".join(map(str, [sp, T.accession(dbs[sp][1]), g["group"]] + cells)) + "\n")

    C = ["SEARCH CONTROLS (%s: present in every one of these genomes, so a genome where the screen cannot"
         % ", ".join(ctrl), "find them is a genome where the screen is not working and an absence means "
         "nothing)"] if ctrl else []
    for sp in order:
        if ctrl:
            C.append("  %-28s %s" % (sp, "   ".join(
                "%s %s" % (cg, "%.0f bits, %.0f%% cov" % (ctrlres[sp][cg]["score"],
                                                          100 * ctrlres[sp][cg]["cov"])
                           if ctrlres[sp][cg] else "NOT FOUND  <-- FAIL") for cg in ctrl)))
    C.append("")
    C.append("VERDICTS")
    C.append("  %-28s %s" % ("species", "  ".join("%-26s" % g for g in genes)))
    for sp in order:
        C.append("  %-28s %s" % (sp, "  ".join("%-26s" % allres[g][sp]["verdict"] for g in genes)))
    for gn in genes:
        tally = {}
        for sp in order:
            tally[allres[gn][sp]["verdict"]] = tally.get(allres[gn][sp]["verdict"], 0) + 1
        C.append("  %-10s %s" % (gn, ", ".join("%s %d" % (k, tally[k]) for k in ORDER if k in tally)))
    txt = "\n".join(C)
    print("\n" + txt)
    open(os.path.join(out, "SYNTENY_controls.txt"), "w").write(txt + "\n")

    drawn = False
    if not a.no_figure:
        try:
            figure(out, order, genes, allres, anchors, ctrlres, ctrl)
            drawn = True
        except ImportError:
            print("\n(matplotlib not installed - figure skipped; SYNTENY_summary.tsv has the numbers)")

    run_log(txt)
    print("\nResults in %s: SYNTENY_summary.tsv, SYNTENY_locations.tsv (every gene's chromosome, "
          "coordinates and predicted protein length in every assembly), SYNTENY_predicted_proteins.faa, "
          "SYNTENY_controls.txt%s, SYNTENY_run_log.txt, and one folder per gene (%s)" % (
              out, ", SYNTENY_summary.png/.pdf" if drawn else "", ", ".join(genes)))
    print("THIS RUN: SYNTENY_SCAN.py md5 %s, finished %s" % (
        T.md5(os.path.abspath(__file__)), datetime.datetime.now().isoformat(timespec="seconds")))


if __name__ == "__main__":
    main()
