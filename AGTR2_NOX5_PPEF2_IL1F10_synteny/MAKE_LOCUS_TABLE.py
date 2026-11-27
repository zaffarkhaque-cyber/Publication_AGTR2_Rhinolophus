#!/usr/bin/env python3
"""
MAKE_LOCUS_TABLE.py - build the publication locus-map workbook from SYNTENY_SCAN.py output.

One sheet per cluster. Rows are species, columns are the genes of that cluster in the order they sit
in the reference, read in the target gene's own orientation, so each row is a map of the locus:

    IL37 - IL36RN - [IL1F10] - IL1RN - PSD4 - PAX8
    SPESP1 - [NOX5] - GLCE
    NAAA - [PPEF2] - USO1

Each gene gets two columns: where it is, and how long the predicted protein is. Where every gene of a
cluster sits on one scaffold - the normal case - that scaffold is named once in its own column and the
cells carry coordinates alone; a gene found on a DIFFERENT scaffold carries its scaffold inline and is
marked, because that is exactly the case a reader must not miss.

Several input files may be given, and a later one overrides an earlier one for the same species and
gene. That is how a cluster re-run with different parameters is folded in without losing the rest; the
file each cluster came from, and the command that made it, are recorded on the Provenance sheet.

Usage:
  python MAKE_LOCUS_TABLE.py --out Locus_maps.xlsx \
      synteny_results/SYNTENY_locations_maxintron1Mb.tsv \
      synteny_results/SYNTENY_locations.tsv
  [--coords synteny_results/reference_gene_coords.tsv] [--log synteny_results/SYNTENY_run_log.txt]

Requires: openpyxl.
"""
import argparse
import csv
import datetime
import os
import re
import sys

from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

FONT = "Arial"
HEAD_FILL = PatternFill("solid", fgColor="1F3864")      # dark blue header band
GENE_FILL = PatternFill("solid", fgColor="D9E2F3")      # anchor gene header
TGT_FILL = PatternFill("solid", fgColor="FFD966")       # the target gene
TGT_CELL = PatternFill("solid", fgColor="FFF2CC")       # target columns in the body
MISS_FILL = PatternFill("solid", fgColor="F2F2F2")      # not found
OFF_FILL = PatternFill("solid", fgColor="FCE4D6")       # found on another scaffold
THIN = Side(style="thin", color="BFBFBF")
BOX = Border(left=THIN, right=THIN, top=THIN, bottom=THIN)
OFF_MARK = "‡"                                     # double dagger


def read_locations(paths):
    """{(cluster, species, gene): row}, later files overriding earlier ones; plus the orders seen."""
    rows, species, clusters, source = {}, [], {}, {}
    for p in paths:
        with open(p, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                cl, sp, g = r["cluster (target gene)"], r["species"], r["gene"]
                rows[(cl, sp, g)] = r
                if sp not in species:
                    species.append(sp)
                if cl != "-":
                    clusters.setdefault(cl, [])
                    if g not in clusters[cl]:
                        clusters[cl].append(g)
                    source[cl] = os.path.basename(p)
                if r["role"] == "target":
                    r["_is_target"] = True
    return rows, species, clusters, source


def read_coords(path):
    """{SYMBOL: (seqid, start, end, strand)} from the reference GFF cache SYNTENY_SCAN.py wrote."""
    out = {}
    if not path or not os.path.exists(path):
        return out
    for ln in open(path, encoding="utf-8"):
        if ln.startswith("#"):
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) == 6 and f[5] == "protein_coding":
            g = f[4]
            if g not in out or (int(f[2]) - int(f[1])) > (out[g][2] - out[g][1]):
                out[g] = (f[0], int(f[1]), int(f[2]), f[3])
    return out


def gene_order(cluster, genes, coords):
    """The genes of a cluster in reference order, read in the target's own orientation.
    Genes the reference does not place keep the order they were given in, at the end."""
    placed = [g for g in genes if g in coords]
    rest = [g for g in genes if g not in coords]
    rev = cluster in coords and coords[cluster][3] == "-"
    placed.sort(key=lambda g: coords[g][1], reverse=rev)
    return placed + rest


def fmt_span(r):
    return "%s–%s (%s)" % (format(int(r["start"]), ","), format(int(r["end"]), ","), r["strand"])


def build(wb, cluster, genes, species, rows, coords, src):
    tgt = cluster
    ws = wb.create_sheet(("%s locus" % cluster)[:31])
    ws.sheet_view.showGridLines = False

    ws["A1"] = "%s locus" % cluster
    ws["A1"].font = Font(FONT, size=14, bold=True, color="1F3864")
    ws["A2"] = " – ".join(("[%s]" % g if g == tgt else g) for g in genes)
    ws["A2"].font = Font(FONT, size=10, italic=True, color="595959")
    ws["A3"] = ("Coordinates are of the chained tblastn model, on the assembly named in each row. "
                "Predicted aa is the number of residues the model recovers; the reference protein's "
                "length is given under each gene name.")
    ws["A3"].font = Font(FONT, size=8, color="808080")

    first = 5                                   # header band row
    ws.cell(first, 1, "Species").font = Font(FONT, bold=True, color="FFFFFF")
    ws.cell(first, 2, "Assembly").font = Font(FONT, bold=True, color="FFFFFF")
    ws.cell(first, 3, "Chromosome (scaffold)").font = Font(FONT, bold=True, color="FFFFFF")
    for c in (1, 2, 3):
        ws.cell(first, c).fill = HEAD_FILL
        ws.cell(first, c).alignment = Alignment("left", "center", wrap_text=True)
        ws.cell(first, c).border = BOX
        ws.merge_cells(start_row=first, start_column=c, end_row=first + 1, end_column=c)

    col = {}
    c = 4
    for g in genes:
        col[g] = c
        ql = next((r["query aa length"] for (cl, sp, gg), r in rows.items()
                   if cl == cluster and gg == g and r["query aa length"] not in ("", "-")), "?")
        ws.merge_cells(start_row=first, start_column=c, end_row=first, end_column=c + 1)
        h = ws.cell(first, c, "%s\n(query %s aa)" % (g, ql))
        h.font = Font(FONT, bold=True, size=10, italic=(g == tgt), color="1F3864")
        h.fill = TGT_FILL if g == tgt else GENE_FILL
        h.alignment = Alignment("center", "center", wrap_text=True)
        for k in (c, c + 1):
            ws.cell(first, k).border = BOX
            s = ws.cell(first + 1, k, "Position" if k == c else "aa")
            s.font = Font(FONT, bold=True, size=9, color="1F3864")
            s.fill = TGT_FILL if g == tgt else GENE_FILL
            s.alignment = Alignment("center", "center")
            s.border = BOX
        c += 2
    last_col = c - 1

    off_note = False
    r0 = first + 2
    for i, sp in enumerate(species):
        row = r0 + i
        got = {g: rows.get((cluster, sp, g)) for g in genes}
        found = {g: r for g, r in got.items() if r and r["chromosome"] != "NOT FOUND"}
        # the scaffold most of this cluster's genes sit on, named once for the whole row
        tally = {}
        for r in found.values():
            tally[r["scaffold"]] = tally.get(r["scaffold"], 0) + 1
        main = max(tally, key=lambda k: (tally[k], k)) if tally else None
        chrom = next((r["chromosome"] for r in found.values() if r["scaffold"] == main), "")

        a = ws.cell(row, 1, sp.replace("_", " "))
        a.font = Font(FONT, size=10, italic=True)
        b = ws.cell(row, 2, (next(iter(found.values()))["assembly accession"] if found else "-"))
        b.font = Font(FONT, size=9, color="595959")
        d = ws.cell(row, 3, "%s (%s)" % (chrom, main) if main else "—")
        d.font = Font(FONT, size=9)
        for k in (1, 2, 3):
            ws.cell(row, k).border = BOX
            ws.cell(row, k).alignment = Alignment("left", "center")

        for g in genes:
            r = got.get(g)
            pos, aa = ws.cell(row, col[g]), ws.cell(row, col[g] + 1)
            if not r or r["chromosome"] == "NOT FOUND":
                pos.value, aa.value = "—", "—"
                pos.fill = aa.fill = MISS_FILL
            else:
                elsewhere = main and r["scaffold"] != main
                pos.value = (OFF_MARK + " " + r["scaffold"] + ":" if elsewhere else "") + fmt_span(r)
                aa.value = int(r["predicted aa length"])
                if elsewhere:
                    pos.fill = aa.fill = OFF_FILL
                    off_note = True
                elif g == tgt:
                    pos.fill = aa.fill = TGT_CELL
            pos.font = Font(FONT, size=9)
            aa.font = Font(FONT, size=9, bold=(g == tgt))
            pos.alignment = Alignment("left", "center")
            aa.alignment = Alignment("center", "center")
            pos.border = aa.border = BOX

    # a counted footer, so the sheet states its own n rather than leaving it to be eyeballed
    foot = r0 + len(species) + 1
    f = ws.cell(foot, 3, "Assemblies with a model (of %d)" % len(species))
    f.font = Font(FONT, size=9, bold=True)
    f.alignment = Alignment("right", "center")
    for g in genes:
        rng = "%s%d:%s%d" % (get_column_letter(col[g] + 1), r0, get_column_letter(col[g] + 1),
                             r0 + len(species) - 1)
        cell = ws.cell(foot, col[g] + 1, "=COUNT(%s)" % rng)
        cell.font = Font(FONT, size=9, bold=True, color="1F3864")
        cell.alignment = Alignment("center", "center")
        cell.number_format = "0"

    n = foot + 2
    notes = ["— = no gene model whose best reciprocal match in the reference proteome is that "
             "gene; the hits that were found, and the gene each matched instead, are in "
             "<GENE>_gene_models.tsv."]
    if off_note:
        notes.insert(0, "%s = found on a different scaffold from the rest of the cluster; that "
                        "scaffold is named in the cell." % OFF_MARK)
    notes.append("Predicted aa is the sum of aligned residues over the chained model, so a model whose "
                 "pieces overlap in query coordinates can exceed the reference length.")
    notes.append("Chromosome is read from each assembly's own FASTA title; assemblies that are not "
                 "chromosome-level report the scaffold accession alone.")
    notes.append("Source: %s" % src)
    for j, t in enumerate(notes):
        cell = ws.cell(n + j, 1, t)
        cell.font = Font(FONT, size=8, color="595959")
        ws.merge_cells(start_row=n + j, start_column=1, end_row=n + j, end_column=last_col)
        cell.alignment = Alignment("left", "top", wrap_text=True)

    ws.column_dimensions["A"].width = 24
    ws.column_dimensions["B"].width = 16
    ws.column_dimensions["C"].width = 24
    for g in genes:
        ws.column_dimensions[get_column_letter(col[g])].width = 25
        ws.column_dimensions[get_column_letter(col[g] + 1)].width = 6
    ws.row_dimensions[first].height = 30
    ws.freeze_panes = ws.cell(r0, 4)
    ws.print_title_rows = "%d:%d" % (first, first + 1)
    ws.page_setup.orientation = "landscape"
    ws.page_setup.fitToWidth = 1
    ws.sheet_properties.pageSetUpPr.fitToPage = True
    return ws


def results_sheet(wb, clusters, order, species, rows, models, intact_pct, disr, lineage):
    """The headline table: one row per species, one block per gene, status in words with the
    measurement that produced it beside it."""
    ws = wb.create_sheet("Results", 0)
    ws.sheet_view.showGridLines = False
    ws["A1"] = "Recovery of %s in %d bat and outgroup genome assemblies" % (
        ", ".join(clusters), len(species))
    ws["A1"].font = Font(FONT, size=14, bold=True, color="1F3864")
    ws["A2"] = ("Each gene was searched for across the whole assembly with tblastn and every model "
                "identified by blastp against the complete reference proteome; a model counts as the "
                "gene only where its best reciprocal match is that gene itself. Status is assigned "
                "from the measurements in this table alone: Intact = at least %d%% of the reference "
                "protein recovered, with no stop codon shared with another species; Degraded = a "
                "model recovering less than that, or carrying a stop codon found at the same residue "
                "in another species; Absent = no model of the gene although its locus is identified "
                "by at least two anchor genes; Undetermined = no model and fewer than two anchors, "
                "so the locus is not identified. A stop codon seen in one species alone does not "
                "change the call and is reported as presumed an alignment artefact: a stop at the "
                "same residue in several species is evidence of one inactivation in their common "
                "ancestor, whereas an artefact does not recur at one position across independent "
                "assemblies. A stop within 10 residues of the end of its alignment is excluded "
                "before that test, because such a stop recurs between related species through the "
                "exon junction they share rather than through a mutation they inherit."
                % intact_pct)
    ws["A2"].font = Font(FONT, size=9, color="595959")
    ws.merge_cells("A2:K2")
    ws["A2"].alignment = Alignment("left", "top", wrap_text=True)
    ws.row_dimensions[2].height = 76

    head = 4
    ws.cell(head, 1, "Species").font = Font(FONT, bold=True, color="FFFFFF")
    ws.cell(head, 2, "Assembly").font = Font(FONT, bold=True, color="FFFFFF")
    for c in (1, 2):
        ws.cell(head, c).fill = HEAD_FILL
        ws.cell(head, c).border = BOX
        ws.cell(head, c).alignment = Alignment("left", "center")
        ws.merge_cells(start_row=head, start_column=c, end_row=head + 1, end_column=c)

    sub = ["Status", "Protein recovered", "Internal stops", "Anchors found", "Evidence"]
    col = {}
    c = 3
    for g in clusters:
        col[g] = c
        ws.merge_cells(start_row=head, start_column=c, end_row=head, end_column=c + len(sub) - 1)
        h = ws.cell(head, c, g)
        h.font = Font(FONT, bold=True, size=11, italic=True, color="1F3864")
        h.fill = TGT_FILL
        h.alignment = Alignment("center", "center")
        for k, s in enumerate(sub):
            ws.cell(head, c + k).border = BOX
            x = ws.cell(head + 1, c + k, s)
            x.font = Font(FONT, bold=True, size=9, color="1F3864")
            x.fill = GENE_FILL
            x.alignment = Alignment("center", "center", wrap_text=True)
            x.border = BOX
        c += len(sub)
    last = c - 1

    r0 = head + 2
    starred = []
    for i, sp in enumerate(species):
        row = r0 + i
        a = ws.cell(row, 1, sp.replace("_", " "))
        a.font = Font(FONT, size=10, italic=True)
        acc = next((rows[(cl, sp, g)]["assembly accession"] for cl in clusters
                    for g in [cl] if (cl, sp, g) in rows), "-")
        b = ws.cell(row, 2, acc)
        b.font = Font(FONT, size=9, color="595959")
        for k in (1, 2):
            ws.cell(row, k).border = BOX
            ws.cell(row, k).alignment = Alignment("left", "center")

        for g in clusters:
            anchors = [x for x in order[g] if x != g]
            n_found = sum(1 for x in anchors if (g, sp, x) in rows
                          and rows[(g, sp, x)]["chromosome"] != "NOT FOUND")
            src = rows.get((g, sp, g))
            got = src is not None and src["chromosome"] != "NOT FOUND"
            sd = (disr.get(g) or {}).get(sp) if disr.get(g) is not None else None
            st, why, mark = classify(src, n_found, intact_pct, sd, lineage)
            if mark:
                stops = "; ".join("residue %d (%s) at %s" % (p, cd or "codon not read", gp)
                                  for p, cd, gp in sd["single"])
                starred.append(
                    "* %s %s is called Intact on coverage: the model recovers %.0f%% of the "
                    "reference protein. It nevertheless carries %d in-frame stop codon%s inside "
                    "the alignment - %s - %s found in this species and no other. The "
                    "classification does not act on them, because a stop seen in one species "
                    "alone cannot be told from a sequencing or assembly error by recurrence, "
                    "which is the only test applied here. They are reported so the reader can "
                    "judge: the coordinates above are in the assembly named on the %s locus "
                    "sheet, and the alignments they come from are in %s_disruptions.tsv."
                    % (sp.replace("_", " "), g,
                       100.0 * int(src["predicted aa length"]) / int(src["query aa length"]),
                       len(sd["single"]), "s" if len(sd["single"]) > 1 else "", stops,
                       "each" if len(sd["single"]) > 1 else "it", g, g))
            c = col[g]
            s = ws.cell(row, c, st + (" *" if mark else ""))
            s.font = Font(FONT, size=10, bold=True,
                          color={"Intact": INTACT_C, "Degraded": DEGRADED_C,
                                 "Absent": ABSENT_C}.get(st, "595959"))
            s.fill = {"Intact": INTACT_F, "Degraded": DEGRADED_F,
                      "Absent": ABSENT_F}.get(st, UNDET_F)
            s.alignment = Alignment("center", "center")
            if got:
                pc = ws.cell(row, c + 1, int(src["predicted aa length"]) /
                             int(src["query aa length"]))
                pc.number_format = "0%"
                n_stop = int(src["internal stop codons"])
                if sd and sd["shared"]:
                    ws.cell(row, c + 2, "%d (%d shared)" % (n_stop, len(sd["shared"])))
                elif disr.get(g) is None and n_stop:
                    ws.cell(row, c + 2, "%d (unassessed)" % n_stop)
                else:
                    ws.cell(row, c + 2, n_stop)
            else:
                ws.cell(row, c + 1, "—")
                ws.cell(row, c + 2, "—")
            ws.cell(row, c + 3, "%d of %d" % (n_found, len(anchors)))
            ev = why
            if not got:
                m = models.get(g, {}).get(sp)
                if m and not m[3]:
                    ev = "best hit at this query is %s (%.0f bits, %.0f%% coverage)" % (
                        m[0], m[1], 100 * m[2])
                elif not m:
                    ev = "no hit above threshold"
            ws.cell(row, c + 4, ev)
            for k in range(5):
                cell = ws.cell(row, c + k)
                cell.border = BOX
                if k:
                    cell.font = Font(FONT, size=9)
                    cell.alignment = Alignment("center" if k < 4 else "left", "center",
                                               wrap_text=(k == 4))

    foot = r0 + len(species) + 1
    f = ws.cell(foot, 2, "Species (of %d)" % len(species))
    f.font = Font(FONT, size=9, bold=True)
    f.alignment = Alignment("right", "center")
    for j, st in enumerate(("Intact", "Degraded", "Absent")):
        lab = ws.cell(foot + j, 2, st if j else "Species (of %d):  Intact" % len(species))
        lab.font = Font(FONT, size=9, bold=True)
        lab.alignment = Alignment("right", "center")
        for g in clusters:
            rng = "%s%d:%s%d" % (get_column_letter(col[g]), r0, get_column_letter(col[g]),
                                 r0 + len(species) - 1)
            # "~*" is Excel's escape for a literal asterisk, so a starred Intact is counted once
            # as Intact and never matched as a wildcard
            f = ('=COUNTIF(%s,"Intact")+COUNTIF(%s,"Intact ~*")' % (rng, rng) if st == "Intact"
                 else '=COUNTIF(%s,"%s")' % (rng, st))
            cell = ws.cell(foot + j, col[g], f)
            cell.font = Font(FONT, size=9, bold=True,
                             color={"Intact": INTACT_C, "Degraded": DEGRADED_C,
                                    "Absent": ABSENT_C}[st])
            cell.alignment = Alignment("center", "center")
            cell.number_format = "0"

    n = foot + 4
    notes = list(starred)
    for g in clusters:
        vals = sorted(100.0 * int(r["predicted aa length"]) / int(r["query aa length"])
                      for (c2, sp, gg), r in rows.items()
                      if c2 == g and gg == g and r["chromosome"] != "NOT FOUND")
        lo, hi = sensitivity(vals, intact_pct)
        notes.append("%s, protein recovered in each assembly that has a model (%%): %s. The "
                     "Intact / Degraded cut-off is %d%%; any cut-off above %.0f%% and up to %.0f%% "
                     "produces identical calls, so the result does not depend on where in that gap "
                     "the number is placed." % (g, ", ".join("%.0f" % v for v in vals), intact_pct,
                                                lo, hi))
    if any(disr.get(g) is None for g in clusters):
        notes.append("Stop codons are counted but not assessed for %s: the run that produced this "
                     "table did not write <GENE>_disruptions.tsv, so no stop could be checked for "
                     "recurrence at the same residue in another species, and none has been allowed "
                     "to change a call."
                     % ", ".join(g for g in clusters if disr.get(g) is None))
    for j, t in enumerate(notes + [
            "Protein recovered is the number of residues the chained model recovers as a percentage "
            "of the reference protein; where the pieces of a model overlap in query coordinates it "
            "can exceed 100%.",
            "Anchors found counts the neighbouring genes of the same locus recovered as orthologues "
            "in that assembly. An Absent call is only made where at least two of them place the "
            "locus, so absence of the gene is distinguished from absence of assembly.",
            "Evidence names, for every Absent row, the gene the best hit at that query actually "
            "matches - so each one states what was found instead, not merely that nothing was.",
            "Per-gene coordinates for every species are on the locus sheets; every model found, "
            "including those rejected as paralogues, is in <GENE>_gene_models.tsv."]):
        cell = ws.cell(n + j, 1, t)
        cell.font = Font(FONT, size=8, color="595959")
        ws.merge_cells(start_row=n + j, start_column=1, end_row=n + j, end_column=last)
        cell.alignment = Alignment("left", "top", wrap_text=True)

    ws.column_dimensions["A"].width = 24
    ws.column_dimensions["B"].width = 16
    for g in clusters:
        for k, w in enumerate((13, 11, 9, 11, 40)):
            ws.column_dimensions[get_column_letter(col[g] + k)].width = w
    ws.row_dimensions[head].height = 20
    ws.row_dimensions[head + 1].height = 28
    ws.freeze_panes = ws.cell(r0, 3)
    ws.print_title_rows = "%d:%d" % (head, head + 1)
    ws.page_setup.orientation = "landscape"
    ws.page_setup.fitToWidth = 1
    ws.sheet_properties.pageSetUpPr.fitToPage = True


def controls_sheet(wb, rows, species):
    ctrl = sorted({g for (cl, sp, g) in rows if cl == "-"})
    if not ctrl:
        return
    ws = wb.create_sheet("Search controls")
    ws.sheet_view.showGridLines = False
    ws["A1"] = "Search controls"
    ws["A1"].font = Font(FONT, size=14, bold=True, color="1F3864")
    ws["A2"] = ("Genes elsewhere in the genome that every one of these assemblies contains. An "
                "assembly in which they cannot be found is one in which the screen is not working, "
                "and nothing reported for it on the other sheets can be relied on.")
    ws["A2"].font = Font(FONT, size=9, color="595959")
    ws.merge_cells("A2:F2")
    ws["A2"].alignment = Alignment("left", "top", wrap_text=True)
    hdr = ["Species", "Assembly"] + [x for g in ctrl for x in ("%s position" % g, "%s aa", )]
    hdr = ["Species", "Assembly"]
    for g in ctrl:
        hdr += ["%s position" % g, "%s aa" % g, "%s bits" % g]
    for j, h in enumerate(hdr, 1):
        c = ws.cell(4, j, h)
        c.font = Font(FONT, bold=True, color="FFFFFF")
        c.fill = HEAD_FILL
        c.border = BOX
        c.alignment = Alignment("left", "center", wrap_text=True)
    for i, sp in enumerate(species):
        row = 5 + i
        ws.cell(row, 1, sp.replace("_", " ")).font = Font(FONT, size=10, italic=True)
        acc = next((rows[("-", sp, g)]["assembly accession"] for g in ctrl if ("-", sp, g) in rows), "-")
        ws.cell(row, 2, acc).font = Font(FONT, size=9, color="595959")
        j = 3
        for g in ctrl:
            r = rows.get(("-", sp, g))
            if not r or r["chromosome"] == "NOT FOUND":
                for k in range(3):
                    cell = ws.cell(row, j + k, "—")
                    cell.fill = MISS_FILL
            else:
                ws.cell(row, j, "%s %s" % (r["scaffold"], fmt_span(r)))
                ws.cell(row, j + 1, int(r["predicted aa length"]))
                ws.cell(row, j + 2, int(float(r["summed bits"])))
            for k in range(3):
                ws.cell(row, j + k).font = Font(FONT, size=9)
                ws.cell(row, j + k).border = BOX
            j += 3
    ws.column_dimensions["A"].width = 24
    ws.column_dimensions["B"].width = 16
    for j in range(3, 3 + 3 * len(ctrl)):
        ws.column_dimensions[get_column_letter(j)].width = 26 if (j - 3) % 3 == 0 else 8
    ws.freeze_panes = "C5"


INTACT_C = "006100"      # text colours for the status column
DEGRADED_C = "9C5700"
ABSENT_C = "9C0006"
INTACT_F = PatternFill("solid", fgColor="C6EFCE")
DEGRADED_F = PatternFill("solid", fgColor="FFEB9C")
ABSENT_F = PatternFill("solid", fgColor="FFC7CE")
UNDET_F = PatternFill("solid", fgColor="E7E6E6")


def read_models(root, cluster):
    """{species: (gene it really matches, bits, coverage, is the target)} for the highest-scoring
    model the target's own query found in each assembly - the evidence behind an 'Absent' row."""
    p = os.path.join(root, cluster, "%s_gene_models.tsv" % cluster)
    out = {}
    if not os.path.exists(p):
        return out
    with open(p, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["query"] != cluster or r["model rank"] != "1":
                continue
            out[r["species"]] = (r["best match in reference proteome"], float(r["summed bits"]),
                                 float(r["query coverage"]), r["orthologous to query"] == "yes")
    return out


def read_alignment(root, cluster):
    """The query-indexed alignment for a cluster: (query_sequence, {species: sequence}).

    Every row is padded to the query's own length, so column i is query residue i+1 in every
    species. Returns (None, {}) where the run wrote no alignment.
    """
    p = os.path.join(root, cluster, "%s_alignment.fasta" % cluster)
    if not os.path.exists(p):
        return None, {}
    recs, name, buf = [], None, []
    for ln in open(p, encoding="utf-8"):
        ln = ln.rstrip("\n")
        if ln.startswith(">"):
            if name is not None:
                recs.append((name.split()[0], "".join(buf)))
            name, buf = ln[1:].strip(), []
        else:
            buf.append(ln.strip())
    if name is not None:
        recs.append((name.split()[0], "".join(buf)))
    if not recs:
        return None, {}
    return recs[0][1], dict(recs[1:])


def _side_identity(qseq, sseq, lo, hi):
    """Identity to the query over columns [lo, hi). Returns (percent, columns_compared)."""
    same = seen = 0
    for i in range(max(0, lo), min(len(qseq), hi)):
        q, s = qseq[i], sseq[i]
        if s in "-*Xx" or q in "-Xx":
            continue
        seen += 1
        if q == s:
            same += 1
    return (100.0 * same / seen if seen else None), seen


def context_identity(qseq, sseq, pos, window):
    """How well does the sequence around a stop match the query - measured on EACH SIDE.

    Returns (worse_side_percent, columns_on_the_thinner_side, before, after).

    The two sides are reported separately and the WORSE of them is what counts, because
    averaging them hides the failure this is meant to catch. A hit that runs past an exon
    boundary was reading real protein up to the boundary and intron after it, so one flank is
    near-perfect and the other is noise. Averaged, 100% and 10% become 55% and the stop looks
    merely mediocre; taken separately, the 10% is unmistakable.

    That is not hypothetical. PAX8 residue 188 scored 100% before and 10% after in Rousettus,
    and 100%/20% in Myotis - both survived an averaged 55% cut-off, and both are read-through
    into the intron that follows a conserved exon boundary. The same residue in Macroderma,
    Myotis and Rousettus - three different families, with fourteen clean species between them -
    cannot be one ancestral mutation.

    A real nonsense mutation sits inside an exon, so both of its flanks are good coding sequence.
    AGTR2 residue 346 in H. larvatus measures 100% on both sides, and survives.

    (None, 0, ...) means there was nothing to compare, which must never be read as a low score.
    """
    if not qseq or not sseq or not (0 < pos <= len(qseq)):
        return None, 0, None, None
    before, nb = _side_identity(qseq, sseq, pos - 1 - window, pos - 1)
    after, na = _side_identity(qseq, sseq, pos, pos + window)
    if before is None or after is None:
        return None, 0, before, after
    return min(before, after), min(nb, na), before, after


def read_disruptions(root, cluster, lineage, count_edge=False,
                     min_context=0.0, context_window=10, context_min_cols=8):
    """Stop codons per species from <GENE>_disruptions.tsv, split into the two kinds that mean
    different things.

    A stop at the SAME residue of the query protein in SEVERAL species is evidence of a single
    inactivation in their common ancestor: an alignment artefact does not recur at one position
    across independent assemblies. A stop seen in one species alone is presumed an artefact until
    something else supports it, because tblastn reports stops across exon junctions even in genes
    that are plainly intact.

    A stop lying in sequence that does not look like the gene is NOT counted either, when
    min_context is set. A stop is evidence that a protein is broken only if the residues around
    it are recognisably that protein. Where tblastn has run a hit past a splice boundary into the
    neighbouring intron it translates non-coding sequence in frame and reports the stops it finds
    there; the residues on either side then match nothing, because they are not protein. This
    measures the identity of the +/-context_window residues around each stop against the query and
    discards the stop below min_context percent. It is the same idea as the edge rule below - a
    hit running past a junction - caught by what the sequence looks like rather than by how close
    the stop sits to the end of a hit, which only works when the over-run is short.

    A stop with fewer than context_min_cols comparable columns is KEPT, not discarded: too little
    sequence to judge is not the same as sequence that fails the test, and a filter must never
    reject a stop merely because it could not be assessed.

    A stop lying within 10 residues of the end of its alignment is NOT counted, whatever it is
    shared with. The run flags those itself ("could be hit running past a junction"), and they
    recur between related species for a structural reason - the same exon boundary - not because
    of a mutation in a common ancestor, which would make recurrence prove the opposite of what it
    is meant to prove. Pass --count-edge-stops to include them and see the difference.

    Returns {species: {"shared": [(pos, codon, [species])], "single": [(pos, codon)],
                       "edge": [pos], "offgene": [(pos, identity_pct)]}}.
    """
    p = os.path.join(root, cluster, "%s_disruptions.tsv" % cluster)
    if not os.path.exists(p):
        return None
    qseq, aln = read_alignment(root, cluster) if min_context > 0 else (None, {})
    at, edge, offgene = {}, {}, {}
    with open(p, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r.get("event") != "STOP":
                continue
            pos = str(r.get("query %s position" % cluster, r.get("human %s position" % cluster, ""))).strip()
            if not pos.lstrip("-").isdigit():
                continue                       # an insertion, which has no query position
            at_end = "within 10 aa" in (r.get("note") or "")
            if at_end and not count_edge:
                edge.setdefault(r["species"], []).append(int(pos))
                continue
            if min_context > 0:
                worse, ncols, before, after = context_identity(
                    qseq, aln.get(r["species"]), int(pos), context_window)
                # None means nothing comparable, and too few columns means too little to judge.
                # Both keep the stop: only a measured failure discards one.
                if worse is not None and ncols >= context_min_cols and worse < min_context:
                    offgene.setdefault(r["species"], []).append((int(pos), worse, before, after))
                    continue
            at.setdefault(int(pos), {})[r["species"]] = ((r.get("codon", "") or "").upper(),
                                                         r.get("genome coordinate of codon", "-"))
    out = {}
    for sp, ps in edge.items():
        out.setdefault(sp, {"shared": [], "single": [], "edge": [], "offgene": []})["edge"] = sorted(ps)
    for sp, ps in offgene.items():
        out.setdefault(sp, {"shared": [], "single": [], "edge": [],
                            "offgene": []})["offgene"] = sorted(ps)
    for pos, by_sp in at.items():
        sps = sorted(by_sp)
        for sp in sps:
            d = out.setdefault(sp, {"shared": [], "single": [], "edge": [], "offgene": []})
            codon, gpos = by_sp[sp]
            if len(sps) > 1:
                d["shared"].append((pos, codon, sps))
            else:
                d["single"].append((pos, codon, gpos))
    for d in out.values():
        d["shared"].sort()
        d["single"].sort()
    return out


def stop_note(d, lineage):
    """One phrase describing a species' shared stops, naming where and in how many species."""
    bits = []
    for pos, codon, sps in d["shared"]:
        lines = sorted({lineage.get(s, "") for s in sps if lineage.get(s)})
        where = " (%s)" % ", ".join(lines) if len(lines) == 1 and lines[0] else ""
        bits.append("stop at residue %d (%s) shared with %d species%s"
                    % (pos, codon or "codon not read", len(sps) - 1, where))
    return "; ".join(bits)


def classify(src, n_anchors, intact_pct, stops_d, lineage):
    """Mechanical, from measured values only - no judgement enters here.
      Intact        a model recovering >= intact_pct of the reference protein, with no SHARED stop
      Degraded      a model recovering less than that, or carrying a stop codon found at the same
                    residue in another species
      Absent        no model whose best reciprocal match is the gene, with >= 2 anchors found, so
                    the locus itself is identified
      Undetermined  no model and fewer than 2 anchors, so there is no locus to speak of
    A stop seen in one species only does not change the call; it is reported in the Evidence column
    as presumed an artefact, because stops of that kind occur in genes that are not in question.
    """
    if src is None or src["chromosome"] == "NOT FOUND":
        return (("Absent", "", False) if n_anchors >= 2
                else ("Undetermined", "fewer than 2 anchors found", False))
    pct = 100.0 * int(src["predicted aa length"]) / int(src["query aa length"])
    shared = stops_d["shared"] if stops_d else []
    single = stops_d["single"] if stops_d else []
    why = []
    if pct < intact_pct:
        why.append("%.0f%% of the protein recovered" % pct)
        if int(src["exon hits"]) > 1:
            # tblastn reports one hit per exon, so several hits are normal for a multi-exon gene
            # and are stated as a count, never described as the gene being in pieces
            why.append("recovered in %s tblastn hits" % src["exon hits"])
    if shared:
        why.append(stop_note({"shared": shared}, lineage))
    if single and not shared:
        why.append("%d stop codon%s in this species only, presumed an alignment artefact"
                   % (len(single), "s" if len(single) > 1 else ""))
    edge = stops_d.get("edge", []) if stops_d else []
    if edge and not shared:
        why.append("%d stop codon%s within 10 residues of an alignment end, not counted"
                   % (len(edge), "s" if len(edge) > 1 else ""))
    off = stops_d.get("offgene", []) if stops_d else []
    if off and not shared:
        # Stated with its measurement, so a reader can see what was discarded and on what number
        # rather than being told that something was filtered.
        why.append("%d stop codon%s sitting in sequence that does not align to the protein "
                   "(%s), so in a hit that over-runs the gene; not counted"
                   % (len(off), "s" if len(off) > 1 else "",
                      "; ".join("residue %d, %.0f%% identity before and %.0f%% after"
                                % (p, b if b is not None else -1, af if af is not None else -1)
                                for p, _w, b, af in off)))
    if pct >= intact_pct and not shared:
        # An Intact call that is nonetheless sitting on in-frame stop codons is marked, not
        # overruled: the rule cannot tell a species-specific stop from an error by recurrence, so
        # the stops are put in front of the reader with their positions instead of being decided.
        return "Intact", "; ".join(why), bool(single)
    return "Degraded", "; ".join(why), False


def sensitivity(vals, cutoff):
    """The range of cut-offs that give exactly these calls: between the highest value below the
    cut-off and the lowest value at or above it. Computed, never asserted."""
    below = [v for v in vals if v < cutoff]
    above = [v for v in vals if v >= cutoff]
    lo = max(below) if below else 0.0
    hi = min(above) if above else 100.0
    return lo, hi


def build_time():
    """When this build happened - from SOURCE_DATE_EPOCH if it is set, otherwise now.

    Provenance wants a timestamp and reproducibility wants none, and that conflict is why the
    workbook could not be checksummed: two runs over the same data differed only in the moment
    they were made. SOURCE_DATE_EPOCH is the usual way out. Left unset, the workbook records the
    real build time as before. Set to the value a deposit was built with, every byte of the
    output is reproduced, so a reader can verify the file rather than take it on trust.

        SOURCE_DATE_EPOCH=$(date +%s) python3 MAKE_LOCUS_TABLE.py ...

    It is also what makes MATERIALS_AND_METHODS.md stable, since that records this file's md5.
    """
    sde = (os.environ.get("SOURCE_DATE_EPOCH") or "").strip()
    if sde.isdigit():
        return datetime.datetime.fromtimestamp(int(sde), datetime.timezone.utc).replace(tzinfo=None)
    return datetime.datetime.now()


def pin_xlsx_time(path, when):
    """Rewrite a saved .xlsx so its timestamps are `when`, leaving every cell untouched.

    openpyxl sets dcterms:modified to the moment of saving, from inside save(), so assigning it
    beforehand has no effect - it is overwritten. An .xlsx is a zip, and each member also
    carries its own modification time. Both make two builds of identical data differ, which is
    what stopped the workbook being checksummable.

    So the file is reopened and written out again with one date throughout: the member contents
    are copied byte for byte, only dcterms:modified in docProps/core.xml is replaced, and every
    member is stamped with the same time. Nothing about the data can change here - no sheet is
    parsed and no value is read.
    """
    import shutil
    import zipfile
    stamp = (when.year, when.month, when.day, when.hour, when.minute, when.second)
    iso = when.strftime("%Y-%m-%dT%H:%M:%SZ")
    tmp = path + ".pinned"
    with zipfile.ZipFile(path) as src, \
            zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as dst:
        for item in src.infolist():
            data = src.read(item.filename)
            if item.filename == "docProps/core.xml":
                data = re.sub(rb"(<dcterms:modified[^>]*>)[^<]*(</dcterms:modified>)",
                              rb"\g<1>" + iso.encode() + rb"\g<2>", data)
            info = zipfile.ZipInfo(item.filename, date_time=stamp)
            info.compress_type = item.compress_type
            info.external_attr = item.external_attr
            dst.writestr(info, data)
    shutil.move(tmp, path)


def md5(path):
    import hashlib
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def provenance_sheet(wb, paths, clusters, src, log):
    import platform
    import openpyxl
    ws = wb.create_sheet("Provenance")
    ws.sheet_view.showGridLines = False
    ws["A1"] = "Provenance"
    ws["A1"].font = Font(FONT, size=14, bold=True, color="1F3864")
    ws["A2"] = ("Every value in this workbook is copied by this script from the tab-separated files "
                "named below, which SYNTENY_SCAN.py wrote from tblastn and blastp searches of the "
                "public NCBI assemblies. No cell is typed by hand, computed by a person, or edited "
                "after the fact. VERIFY_LOCUS_TABLE.py re-reads those files and checks every cell "
                "against them, and will report any cell that does not match.")
    ws["A2"].font = Font(FONT, size=9, color="595959")
    ws.merge_cells("A2:B2")
    ws["A2"].alignment = Alignment("left", "top", wrap_text=True)
    ws.row_dimensions[2].height = 48
    here = os.path.dirname(os.path.abspath(__file__))
    built = build_time()
    # The document's own created/modified properties are a second clock, and openpyxl sets them
    # to the moment of writing. Pinning them to the same value keeps the whole file stable.
    wb.properties.created = built
    wb.properties.modified = built
    lines = [("Built", built.isoformat(timespec="seconds")),
             ("Command", " ".join([os.path.basename(sys.argv[0])] + sys.argv[1:])),
             ("Run on", "%s, Python %s, openpyxl %s" % (platform.platform(), platform.python_version(),
                                                        openpyxl.__version__))]
    for cl in clusters:
        lines.append(("%s cluster from" % cl, src.get(cl, "-")))
    for p in paths:
        lines.append(("Input file", "%s\n%d bytes, modified %s, md5 %s" % (
            os.path.abspath(p), os.path.getsize(p),
            datetime.datetime.fromtimestamp(os.path.getmtime(p)).isoformat(timespec="seconds"),
            md5(p))))
    for s in ("MAKE_LOCUS_TABLE.py", "SYNTENY_SCAN.py", "TABLE1.py"):
        f = os.path.join(here, s)
        if os.path.exists(f):
            lines.append(("Script", "%s  md5 %s" % (s, md5(f))))
    for i, (k, v) in enumerate(lines):
        a = ws.cell(3 + i, 1, k)
        a.font = Font(FONT, size=10, bold=True)
        b = ws.cell(3 + i, 2, v)
        b.font = Font(FONT, size=10)
        b.alignment = Alignment("left", "top", wrap_text=True)
    r = 4 + len(lines)
    if log and os.path.exists(log):
        ws.cell(r, 1, "Run log").font = Font(FONT, size=10, bold=True)
        for j, ln in enumerate(open(log, encoding="utf-8").read().splitlines()):
            if not ln.strip():
                continue
            c = ws.cell(r + 1 + j, 1, ln)
            c.font = Font("Consolas", size=8, color="404040")
    ws.column_dimensions["A"].width = 26
    ws.column_dimensions["B"].width = 110


def main():
    ap = argparse.ArgumentParser(description="Publication locus-map workbook from SYNTENY_SCAN output")
    ap.add_argument("inputs", nargs="+", help="SYNTENY_locations.tsv files; later ones override earlier")
    ap.add_argument("--out", default="Locus_maps.xlsx")
    ap.add_argument("--coords", default=None,
                    help="reference_gene_coords.tsv, to order each cluster's genes as the reference "
                         "places them (default: beside the first input)")
    ap.add_argument("--log", default=None, help="SYNTENY_run_log.txt to copy onto the Provenance sheet")
    ap.add_argument("--models", default=None,
                    help="folder holding <GENE>/<GENE>_gene_models.tsv, so an Absent row can name "
                         "the gene its best hit actually matched (default: beside the first input)")
    ap.add_argument("--intact-pct", type=float, default=60.0, metavar="PCT",
                    help="a model recovering at least this much of the reference protein, with no "
                         "stop codon shared with another species, is called Intact (default 60, "
                         "which falls in the empty band between the fragmentary and the complete "
                         "models). The figure used, the distribution it was applied to, and the "
                         "range of cut-offs giving identical calls are all printed on the sheet")
    ap.add_argument("--genomes", default=None,
                    help="genomes.tsv, to name the lineage a shared stop codon is shared within")
    ap.add_argument("--count-edge-stops", action="store_true",
                    help="also count stop codons lying within 10 residues of the end of their "
                         "alignment. They are excluded by default: the run flags them as possibly "
                         "an alignment running past an exon junction, and they recur between "
                         "related species because the junction is shared, not because a mutation "
                         "in a common ancestor is")
    ap.add_argument("--min-stop-context-identity", type=float, default=0.0,
                    help="discard a stop codon when the 20 residues around it align to the query "
                         "below this percent identity, i.e. when the stop sits in sequence that "
                         "is not recognisably the protein. Catches a tblastn hit over-running a "
                         "splice boundary into an intron, which --count-edge-stops only catches "
                         "when the over-run is shorter than 10 residues. 0 disables it.")
    a = ap.parse_args()
    for p in a.inputs:
        if not os.path.exists(p):
            sys.exit("ERROR: no such file: %s" % p)
    coords_path = a.coords or os.path.join(os.path.dirname(os.path.abspath(a.inputs[0])),
                                           "reference_gene_coords.tsv")
    rows, species, clusters, src = read_locations(a.inputs)
    coords = read_coords(coords_path)
    if not coords:
        print("note: %s not read - cluster genes keep the order they appear in" % coords_path)

    wb = Workbook()
    wb.remove(wb.active)
    order = {}
    for cl in clusters:
        genes = order[cl] = gene_order(cl, clusters[cl], coords)
        here = [sp for sp in species if any((cl, sp, g) in rows for g in genes)]
        build(wb, cl, genes, here, rows, coords, src.get(cl, "-"))
        print("  %-8s %d genes x %d species" % (cl, len(genes), len(here)))
    root = a.models or os.path.dirname(os.path.abspath(a.inputs[0]))
    models = {cl: read_models(root, cl) for cl in clusters}
    lineage = {}
    if a.genomes and os.path.exists(a.genomes):
        for ln in open(a.genomes, encoding="utf-8"):
            f = ln.rstrip("\n").split("\t")
            if len(f) >= 2 and not ln.startswith("#") and ln.strip():
                lineage[f[0]] = f[1]
    disr = {cl: read_disruptions(root, cl, lineage, a.count_edge_stops,
                                 min_context=a.min_stop_context_identity)
            for cl in clusters}
    for cl in clusters:
        if disr[cl] is None:
            print("  note: %s/%s_disruptions.tsv not found - stop codons are counted but cannot be "
                  "tested for recurrence, so none changes a call" % (os.path.join(root, cl), cl))
        else:
            print("  %-8s stop codons: %d shared between species, %d in one species only, %d "
                  "within 10 aa of an alignment end and %s"
                  % (cl, sum(len(d["shared"]) for d in disr[cl].values()),
                     sum(len(d["single"]) for d in disr[cl].values()),
                     sum(len(d["edge"]) for d in disr[cl].values()),
                     "counted (--count-edge-stops)" if a.count_edge_stops else "not counted"))
    for cl in clusters:
        if not models[cl]:
            print("  note: %s/%s_gene_models.tsv not read - Absent rows will not name the gene the "
                  "best hit matched instead" % (os.path.join(root, cl), cl))
    # The Intact/Degraded cut-off is the one number here that is chosen rather than measured, so the
    # distribution it is applied to is printed: a cut-off that lands inside a tight cluster of
    # values, or that calls a species whose gene is not in question Degraded, is the wrong cut-off.
    print("\nrecovery of each target, %% of the reference protein (the --intact-pct cut-off is %.0f%%):"
          % a.intact_pct)
    for cl in clusters:
        vals = sorted((100.0 * int(r["predicted aa length"]) / int(r["query aa length"]), sp)
                      for (c2, sp, g), r in rows.items()
                      if c2 == cl and g == cl and r["chromosome"] != "NOT FOUND")
        print("  %-8s %s" % (cl, "  ".join("%.0f" % v for v, _ in vals)))
        gap = max(((vals[i + 1][0] - vals[i][0], vals[i][0], vals[i + 1][0])
                   for i in range(len(vals) - 1)), default=None)
        if gap and gap[0] >= 20:
            print("           largest gap in the distribution: %.0f%% to %.0f%%" % (gap[1], gap[2]))
    results_sheet(wb, list(clusters), order, species, rows, models, a.intact_pct, disr, lineage)
    controls_sheet(wb, rows, species)
    provenance_sheet(wb, a.inputs, clusters, src, a.log)
    wb.save(a.out)
    pin_xlsx_time(a.out, build_time())
    print("\nWrote %s (%d sheets)" % (os.path.abspath(a.out), len(wb.sheetnames)))


if __name__ == "__main__":
    main()
