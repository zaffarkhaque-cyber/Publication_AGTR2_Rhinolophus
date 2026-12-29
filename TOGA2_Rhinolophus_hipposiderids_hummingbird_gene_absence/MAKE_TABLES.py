#!/usr/bin/env python3
"""
MAKE_TABLES.py - the gene-call table as an Excel workbook and as Word tables.

Reads the output of TOGA2_SCREEN.py and writes:

  TOGA2_gene_calls.xlsx        five sheets: the calls, the coordinates, every
                               assembly, the assembly selection, and a legend
  TOGA2_gene_calls.docx        the main table, portrait, journal style
  TOGA2_gene_coordinates.docx  landscape supplement: the position of all seven
                               genes in every species

No file here carries a table or figure number. Numbering belongs to the
manuscript, and a number baked into a filename has to be chased through every
script, log and path the first time the manuscript is rearranged. Pass
--label "Table 1B" to put a label on the caption of the Word tables only.

Nothing is typed by hand. Every cell is read from results/gene_calls.tsv,
which TOGA2_SCREEN.py wrote from TOGA2's own published files.

The Word tables are written as raw WordprocessingML inside a zip, in the same
way as ../TABLE1/MAKE_TABLE1_DOCX.py, so no python-docx is needed. The Excel
workbook needs openpyxl, which is the only third-party requirement.

    python3 MAKE_TABLES.py

The Word tables follow the convention of a typeset journal table: three
horizontal rules and nothing else - thick above the header, thin below it,
thick below the last row. No vertical rules, no shading, no grid. An intact
call is set in grey and anything that is not intact in bold black, so the page
reads as a field of grey with the departures standing out; the Excel workbook
keeps the colour fills, because that is the file used for working, not for
printing.
"""
import argparse
import csv
import os
import sys
import zipfile
from xml.sax.saxutils import escape

# Genes are listed, everywhere in this script, in the order they occur in the
# human GRCh38 reference: karyotype order, then ascending start coordinate.
# No gene is placed by hand, and in particular AGTR2 is not given the first or
# the last column, so the layout cannot be read as favouring it.
#
#   gene     chr         start      Ensembl
#   AGTR1    3     148,697,784      ENSG00000144891
#   FBP2     9      94,558,720      ENSG00000130957
#   FBP1     9      94,601,143      ENSG00000165140
#   ACE2     X      15,494,290      ENSG00000130234
#   PLS3     X     115,560,914      ENSG00000102024
#   AGTR2    X     116,170,743      ENSG00000180772
#   SLC6A14  X     116,436,606      ENSG00000268104
#
# Retrieved from the Ensembl REST API (rest.ensembl.org/lookup/symbol/
# homo_sapiens/<symbol>), GRCh38, 2026-12-28.  Note that FBP1 and FBP2 are
# both on the minus strand, so they are transcribed FBP1 then FBP2 but occur
# in the reference in the order given above; the coordinate is what is used,
# because it is the same rule applied to all seven.
GENES = ["AGTR1", "FBP2", "FBP1", "ACE2", "PLS3", "AGTR2", "SLC6A14"]
CONTEXT = [g for g in GENES if g != "AGTR2"]

CLADE_ORDER = ["Rhinolophidae", "Hipposideridae", "Other bats",
               "Trochilidae (hummingbird)", "Apodidae (swift)",
               "Hemiprocnidae (treeswift)"]
# TOGA2_SCREEN.py once labelled this group "Other bats (Table 1)". Accepted on
# read so an older results file still works; nothing is written with it.
CLADE_ALIAS = {"Other bats (Table 1)": "Other bats"}

INTACT = "YES"

# one letter for the six context genes, the word for AGTR2
SHORT = {"YES": "Y", "NO": "N", "PARTIAL": "P", "UNCERTAIN": "U",
         "MISSING": "gap", "NO_PROJECTION": "np", "PARALOG": "pg",
         "ABSENT_FROM_REFERENCE": "n/r"}
LONG = {"YES": "INTACT", "NO": "LOST", "PARTIAL": "PARTIAL",
        "UNCERTAIN": "UNCERTAIN", "MISSING": "gap",
        "NO_PROJECTION": "no proj.", "PARALOG": "paralog",
        "ABSENT_FROM_REFERENCE": "not in ref."}
FILL = {"YES": "C6EFCE", "NO": "F8CBAD", "PARTIAL": "FFE699",
        "UNCERTAIN": "FFE699", "MISSING": "D9D9D9",
        "NO_PROJECTION": "D9D9D9", "PARALOG": "BDD7EE",
        "ABSENT_FROM_REFERENCE": "D9D9D9"}

FONT = "Arial"
HEAD_XLSX = "1F3864"
GREY = "808080"          # an intact call: present, not competing for the eye
BLACK = "000000"

LEGEND = [
    ("TOGA2 status", "call in this table", "meaning"),
    ("FI", "YES", "fully intact"),
    ("I", "YES", "intact"),
    ("PI", "PARTIAL", "partially intact"),
    ("UL", "UNCERTAIN", "uncertain loss"),
    ("L", "NO", "lost: no functional copy"),
    ("PG", "PARALOG", "the projection is of a paralog"),
    ("PM", "MISSING", "partially missing - assembly gap, not biology"),
    ("M", "MISSING", "missing - assembly gap, not biology"),
    ("N", "NO_PROJECTION", "no projection obtained"),
]

NOTE = (
    "Gene-loss calls read from the TOGA2 release (Malovichko et al., bioRxiv "
    "2026.06.30.735536; https://genome.senckenberg.de/download/TOGA2/). Bats "
    "are projections from human hg38, birds from chicken galGal7; the two are "
    "separate projections and the reference is given for every row of the "
    "workbook. Every call shown is TOGA2's own gene-level verdict, taken "
    "from the GENE lines of loss_summary.tsv, not an aggregation of our "
    "own. A gene may carry several reference transcripts; each transcript's "
    "status is kept in gene_calls.tsv, together with the best of them in the "
    "order FI > I > PI > UL > L > PG > PM > M > N, which is recorded as an "
    "independent cross-check and agrees with the gene-level verdict for all "
    "%(nvalues)d gene-by-assembly values. MISSING and "
    "NO_PROJECTION describe the assembly, not the animal, and are not "
    "reported as loss. Generated from results/gene_calls.tsv by "
    "MAKE_TABLES.py; no value is typed by hand.")


def note_text(allrows, genes):
    """NOTE with its count filled in, and the claim it makes verified.

    The note tells the reader two things that must be true of the data: that
    every call is TOGA2's own gene-level verdict, and that the independent
    transcript-derived cross-check agrees with it everywhere.  Both are
    checked here against the rows actually being written, so the table
    cannot go out carrying the claim while it is false.  An earlier version
    of this note described the superseded method - the best transcript
    status - and would have told Hiller we had done the one thing we had
    specifically stopped doing.
    """
    n = 0
    bad = []
    for r in allrows:
        for g in genes:
            src = r.get("%s_status_source" % g, "")
            if not src:                      # absent from the reference
                continue
            n += 1
            st = r.get("%s_TOGA2_status" % g, "")
            tb = r.get("%s_transcript_best" % g, "")
            if src != "GENE" or (tb and st != tb):
                bad.append("%s %s %s: source=%s gene=%s transcripts=%s"
                           % (r.get("species"), r.get("assembly_tag"), g,
                              src, st, tb))
    if bad:
        raise SystemExit(
            "MAKE_TABLES.py: the note claims every call is TOGA2's "
            "gene-level verdict and that the transcript cross-check agrees, "
            "but %d value(s) break that claim. Fix the data or the note; do "
            "not publish the table.\n   %s"
            % (len(bad), "\n   ".join(bad[:10])))
    return NOTE % {"nvalues": n}


# Filled in by main() once the rows are known; the writers use this, never
# the raw template, which still carries its placeholder.
NOTE_FILLED = NOTE % {"nvalues": 0}

# Captions are segment lists, (text, italic), so a genus name is set in
# italic without the caption having to be assembled by hand in Word.
CAPTION = [("AGTR2", True),
           (" is lost in ", False),
           ("Rhinolophus", True),
           (" [TOGA2 Analysis]", False)]
CAPTION_COORD = [("Position of each gene in the query assembly, as TOGA2 "
                  "annotates it.", False)]


def cap_runs(segments, label, size):
    """The caption, with an optional run-time label in front of it."""
    out = []
    if label:
        out.append(run(label + ". ", bold=True, size=size))
    for text, ital in segments:
        out.append(run(text, bold=True, italic=ital, size=size))
    return out


def load(path):
    if not os.path.exists(path):
        sys.exit("ERROR: no such file: %s\n       Run TOGA2_SCREEN.py first."
                 % path)
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        sys.exit("ERROR: %s has no data rows" % path)
    for r in rows:
        r["clade"] = CLADE_ALIAS.get(r["clade"], r["clade"])
    return rows


def ordered(rows):
    out = []
    for c in CLADE_ORDER:
        out += sorted([r for r in rows if r["clade"] == c],
                      key=lambda x: x["species"])
    out += sorted([r for r in rows if r["clade"] not in CLADE_ORDER],
                  key=lambda x: (x["clade"], x["species"]))
    return out


def nice(sp):
    return sp.replace("_", " ")


def grouped(rows):
    """[(clade, rows)] covering EVERY row, CLADE_ORDER first.

    A clade the screen produced but this script was never told about is
    appended rather than skipped, and the count is checked before anything
    is written. A table that quietly drops a species because its clade was
    not on a hard-coded list is the worst kind of wrong: it looks complete.
    """
    out = []
    for c in CLADE_ORDER:
        out.append((c, [r for r in rows if r["clade"] == c]))
    extra = sorted(set(r["clade"] for r in rows) - set(CLADE_ORDER))
    for c in extra:
        out.append((c, sorted([r for r in rows if r["clade"] == c],
                              key=lambda x: x["species"])))
    placed = sum(len(rs) for _c, rs in out)
    if placed != len(rows):
        raise SystemExit("ERROR: %d of %d rows could not be placed in a "
                         "clade - refusing to write a table that is missing "
                         "species" % (len(rows) - placed, len(rows)))
    if extra:
        print("   note: clade(s) not in CLADE_ORDER, appended at the end: %s"
              % ", ".join(extra))
    return out


# ============================================================== footnotes
def footnotes(rows):
    """Work out which species need a footnote mark, and why.

    Three marks, each decided from the data, never from a list of names:

      a  some gene in this species is an assembly gap, so its call is a
         statement about the assembly and not about the animal;
      b  a context gene is called lost in this species alone while every
         other member of its clade keeps it - an isolated call, read as an
         artefact rather than as a real loss;
      c  AGTR2 is called lost but a projection survives at a defined
         position: a remnant still in place, not a deletion.

    Returns {species: "ab"} and the list of (letter, text) actually used.
    """
    mark = {}

    def add(sp, letter):
        if letter not in mark.get(sp, ""):
            mark[sp] = "".join(sorted(mark.get(sp, "") + letter))

    for r in rows:
        if any(r["%s_call" % g] == "MISSING" for g in GENES):
            add(r["species"], "a")
        if r["AGTR2_call"] == "NO" and r["AGTR2_location"]:
            add(r["species"], "c")

    for clade in set(r["clade"] for r in rows):
        peers = [r for r in rows if r["clade"] == clade]
        if len(peers) < 3:
            continue
        for g in CONTEXT:
            lost = [r for r in peers
                    if r["%s_call" % g] in ("NO", "NO_PROJECTION")]
            keep = [r for r in peers if r["%s_call" % g] == INTACT]
            # An assembly gap in a third species says nothing either way, so
            # it must not stop the comparison; any other call does, because
            # then the loss is not isolated.
            gap = [r for r in peers if r["%s_call" % g] == "MISSING"]
            if len(lost) == 1 and len(keep) >= 2 and \
                    len(lost) + len(keep) + len(gap) == len(peers):
                add(lost[0]["species"], "b")

    used = sorted(set("".join(mark.values())))
    text = {
        "a": "the call for at least one gene in this species rests on an "
             "assembly gap, and describes the assembly rather than the "
             "animal.",
        "b": "this gene is called lost in this species alone while every "
             "other member of the clade retains it; an isolated call of this "
             "kind is read here as an assembly or annotation artefact, not "
             "as a loss.",
        "c": "AGTR2 is called lost, but a projection survives at a defined "
             "position in the assembly: a remnant still in place rather than "
             "an absent locus. Positions are in the coordinate supplement "
             "and in gene_calls.tsv.",
    }
    return mark, [(k, text[k]) for k in used]


# ================================================================== Excel
def write_xlsx(rows, allrows, selrows, out):
    try:
        from openpyxl import Workbook
        from openpyxl.styles import (Alignment, Border, Font, PatternFill,
                                     Side)
        from openpyxl.utils import get_column_letter
    except ImportError:
        print("openpyxl not installed - skipping the workbook "
              "(the Word tables were still written)")
        return False

    thin = Side(style="thin", color="BFBFBF")

    def sheet(wb, title, header, body, fills=(), widths=None, freeze="B2"):
        ws = wb.create_sheet(title)
        for j, h in enumerate(header, 1):
            c = ws.cell(1, j, h)
            c.font = Font(name=FONT, bold=True, color="FFFFFF")
            c.fill = PatternFill("solid", fgColor=HEAD_XLSX)
            c.alignment = Alignment(wrap_text=True, vertical="center",
                                    horizontal="center")
        for i, r in enumerate(body, 2):
            for j, v in enumerate(r, 1):
                c = ws.cell(i, j, v)
                c.font = Font(name=FONT)
                c.border = Border(top=thin, bottom=thin, left=thin,
                                  right=thin)
                c.alignment = Alignment(vertical="top")
                if header[j - 1] in fills and str(v) in FILL:
                    c.fill = PatternFill("solid", fgColor=FILL[str(v)])
                    c.font = Font(name=FONT, bold=True)
                if j == 1:
                    c.font = Font(name=FONT, italic=True)
        ws.row_dimensions[1].height = 42
        ws.freeze_panes = freeze
        for j, h in enumerate(header, 1):
            w = (widths or {}).get(h)
            if w is None:
                longest = max([len(str(h))] +
                              [len(str(r[j - 1])) for r in body] or [8])
                w = min(max(longest + 2, 9), 44)
            ws.column_dimensions[get_column_letter(j)].width = w
        ws.auto_filter.ref = "A1:%s%d" % (get_column_letter(len(header)),
                                          len(body) + 1)
        return ws

    wb = Workbook()
    wb.remove(wb.active)

    hdr = (["Species", "Clade", "Reference", "Assembly", "Accession"]
           + list(GENES) + ["AGTR2 location", "AGTR2 distinct loci",
                            "AGTR2 fragments"])
    body = []
    for r in rows:
        body.append([nice(r["species"]), r["clade"], r["reference"],
                     r["assembly_tag"], r["accession"]]
                    + [r["%s_call" % g] for g in GENES]
                    + [r["AGTR2_location"] or "—",
                       int(r["AGTR2_loci"] or 0),
                       int(r["AGTR2_fragments"] or 0)])
    sheet(wb, "Gene calls", hdr, body, fills=set(GENES),
          widths={"Species": 26, "Clade": 24, "Reference": 15,
                  "Assembly": 14, "Accession": 17, "AGTR2 location": 34})

    hdr2 = ["Species", "Clade", "Assembly", "Accession"] + \
           ["%s location" % g for g in GENES]
    body2 = [[nice(r["species"]), r["clade"], r["assembly_tag"],
              r["accession"]] + [r["%s_location" % g] or "—" for g in GENES]
             for r in rows]
    sheet(wb, "Coordinates", hdr2, body2,
          widths=dict([("Species", 26), ("Clade", 24), ("Assembly", 14),
                       ("Accession", 17)]
                      + [("%s location" % g, 32) for g in GENES]))

    hdr3 = (["Species", "Clade", "Reference", "Assembly", "Accession",
             "Best assembly"] + GENES)
    body3 = [[nice(r["species"]), r["clade"], r["reference"],
              r["assembly_tag"], r["accession"], r["is_best_assembly"]]
             + [r["%s_call" % g] for g in GENES] for r in ordered(allrows)]
    sheet(wb, "All assemblies", hdr3, body3, fills=set(GENES),
          widths={"Species": 26, "Clade": 24, "Reference": 15})

    if selrows:
        hdr4 = list(selrows[0].keys())
        body4 = [[r[k] for k in hdr4] for r in selrows]
        sheet(wb, "Selection", hdr4, body4, widths={"reason": 60,
                                                    "species": 26})

    ws = wb.create_sheet("Legend")
    for i, row in enumerate(LEGEND, 1):
        for j, v in enumerate(row, 1):
            c = ws.cell(i, j, v)
            c.font = Font(name=FONT, bold=(i == 1),
                          color="FFFFFF" if i == 1 else "000000")
            if i == 1:
                c.fill = PatternFill("solid", fgColor=HEAD_XLSX)
            elif j == 2 and v in FILL:
                c.fill = PatternFill("solid", fgColor=FILL[v])
    for j, w in enumerate((16, 20, 52), 1):
        ws.column_dimensions[chr(64 + j)].width = w
    ws.cell(len(LEGEND) + 2, 1, "Note").font = Font(name=FONT, bold=True)
    c = ws.cell(len(LEGEND) + 3, 1, NOTE_FILLED)
    c.font = Font(name=FONT, size=9)
    c.alignment = Alignment(wrap_text=True, vertical="top")
    ws.merge_cells(start_row=len(LEGEND) + 3, start_column=1,
                   end_row=len(LEGEND) + 12, end_column=3)

    wb.save(out)
    return True


# =================================================================== Word
def run(text, bold=False, italic=False, size=18, color=BLACK, sup=False):
    rpr = "<w:rPr>"
    rpr += '<w:rFonts w:ascii="Arial" w:hAnsi="Arial" w:cs="Arial"/>'
    if bold:
        rpr += "<w:b/>"
    if italic:
        rpr += "<w:i/>"
    rpr += '<w:color w:val="%s"/>' % color
    rpr += '<w:sz w:val="%d"/><w:szCs w:val="%d"/>' % (size, size)
    if sup:
        rpr += '<w:vertAlign w:val="superscript"/>'
    rpr += "</w:rPr>"
    return ('<w:r>%s<w:t xml:space="preserve">%s</w:t></w:r>'
            % (rpr, escape(str(text))))


def p(text, bold=False, italic=False, align=None, size=18, color=BLACK,
      sup=None, before=20, after=20):
    ppr = ('<w:pPr><w:spacing w:before="%d" w:after="%d" w:line="240" '
           'w:lineRule="auto"/><w:keepNext/>' % (before, after))
    if align:
        ppr += '<w:jc w:val="%s"/>' % align
    ppr += "</w:pPr>"
    runs = run(text, bold=bold, italic=italic, size=size, color=color)
    if sup:
        runs += run(sup, bold=bold, size=size, color=color, sup=True)
    return "<w:p>%s%s</w:p>" % (ppr, runs)


def para(parts, align=None, before=20, after=20):
    """A paragraph from ready-made runs."""
    ppr = ('<w:pPr><w:spacing w:before="%d" w:after="%d" w:line="240" '
           'w:lineRule="auto"/>' % (before, after))
    if align:
        ppr += '<w:jc w:val="%s"/>' % align
    ppr += "</w:pPr>"
    return "<w:p>%s%s</w:p>" % (ppr, "".join(parts))


def tc(content, width, span=None, vmerge=None, bottom=None, top=None):
    """A cell. Schema order inside tcPr is fixed: tcW, gridSpan, vMerge,
       tcBorders, shd, tcMar, vAlign."""
    pr = '<w:tcPr><w:tcW w:w="%d" w:type="dxa"/>' % width
    if span:
        pr += '<w:gridSpan w:val="%d"/>' % span
    if vmerge == "restart":
        pr += '<w:vMerge w:val="restart"/>'
    elif vmerge == "cont":
        pr += "<w:vMerge/>"
    if bottom or top:
        pr += "<w:tcBorders>"
        if top:
            pr += ('<w:top w:val="single" w:sz="%d" w:space="0" '
                   'w:color="000000"/>' % top)
        if bottom:
            pr += ('<w:bottom w:val="single" w:sz="%d" w:space="0" '
                   'w:color="000000"/>' % bottom)
        pr += "</w:tcBorders>"
    pr += ('<w:tcMar><w:top w:w="30" w:type="dxa"/>'
           '<w:bottom w:w="30" w:type="dxa"/><w:left w:w="50" w:type="dxa"/>'
           '<w:right w:w="50" w:type="dxa"/></w:tcMar>')
    pr += '<w:vAlign w:val="bottom"/>'
    pr += "</w:tcPr>"
    return "<w:tc>%s%s</w:tc>" % (pr, content)


# Three rules and nothing else: thick top, thick bottom, no inside lines,
# no verticals. The thin rule under the header is set on the header cells.
BORDERS = ('<w:top w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
           '<w:left w:val="none" w:sz="0" w:space="0" w:color="auto"/>'
           '<w:bottom w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
           '<w:right w:val="none" w:sz="0" w:space="0" w:color="auto"/>'
           '<w:insideH w:val="none" w:sz="0" w:space="0" w:color="auto"/>'
           '<w:insideV w:val="none" w:sz="0" w:space="0" w:color="auto"/>')


def save_docx(path, body, landscape=False):
    if landscape:
        sect = ('<w:sectPr><w:pgSz w:w="15840" w:h="12240" '
                'w:orient="landscape"/><w:pgMar w:top="1080" w:right="1080" '
                'w:bottom="1080" w:left="1080"/></w:sectPr>')
    else:
        sect = ('<w:sectPr><w:pgSz w:w="12240" w:h="15840"/>'
                '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" '
                'w:left="1440"/></w:sectPr>')
    document = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<w:document xmlns:w="http://schemas.openxmlformats.org/'
        'wordprocessingml/2006/main"><w:body>%s%s</w:body></w:document>'
        % ("".join(body), sect))
    content_types = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/'
        'content-types"><Default Extension="rels" ContentType="application/'
        'vnd.openxmlformats-package.relationships+xml"/><Default '
        'Extension="xml" ContentType="application/xml"/><Override '
        'PartName="/word/document.xml" ContentType="application/vnd.'
        'openxmlformats-officedocument.wordprocessingml.document.main+xml"/>'
        '</Types>')
    rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/'
        '2006/relationships"><Relationship Id="rId1" Type="http://schemas.'
        'openxmlformats.org/officeDocument/2006/relationships/'
        'officeDocument" Target="word/document.xml"/></Relationships>')
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", content_types)
        z.writestr("_rels/.rels", rels)
        z.writestr("word/document.xml", document)


def spanned_table(widths, head1, head2, groups, size):
    """A journal table with a two-row header.

    head1: [(text, span, width)] for the top row, head2: [(text, width)] for
    the gene row beneath the spanning cell. groups: [(clade, [row, ...])],
    a row being [(runs, align)] already rendered.
    """
    t = ['<w:tbl><w:tblPr><w:tblW w:w="5000" w:type="pct"/>'
         '<w:tblBorders>%s</w:tblBorders>'
         '<w:tblLayout w:type="fixed"/>'
         '<w:tblCellMar><w:left w:w="50" w:type="dxa"/>'
         '<w:right w:w="50" w:type="dxa"/></w:tblCellMar>'
         '</w:tblPr>' % BORDERS]
    t.append("<w:tblGrid>%s</w:tblGrid>"
             % "".join('<w:gridCol w:w="%d"/>' % w for w in widths))

    # header row 1: the stub columns start a vertical merge, the gene block
    # is one spanning cell
    cells = ""
    for text, span, w in head1:
        if span == 1 and text is not None and not str(text).startswith("\x00"):
            cells += tc(p(text, bold=True, size=size, before=10, after=10),
                        w, vmerge="restart")
        else:
            cells += tc(p(text, bold=True, size=size, align="center",
                          before=10, after=10), w, span=span, bottom=4)
    t.append('<w:tr><w:trPr><w:tblHeader/></w:trPr>%s</w:tr>' % cells)

    # header row 2
    cells = ""
    for _text, span, w in head1:
        if span == 1:
            cells += tc("<w:p/>", w, vmerge="cont", bottom=4)
        else:
            for text2, w2 in head2:
                cells += tc(p(text2, bold=True, size=size, align="center",
                              before=10, after=10), w2, bottom=4)
    t.append('<w:tr><w:trPr><w:tblHeader/></w:trPr>%s</w:tr>' % cells)

    total = sum(widths)
    n = 0
    for clade, rows in groups:
        if not rows:
            continue
        t.append('<w:tr>%s</w:tr>'
                 % tc(p(clade, bold=True, size=size, before=140, after=40),
                      total, span=len(widths)))
        for r in rows:
            n += 1
            cells = ""
            for (parts, align), w in zip(r, widths):
                cells += tc(para(parts, align=align), w)
            t.append("<w:tr>%s</w:tr>" % cells)
    t.append("</w:tbl>")
    return "".join(t), n


def call_runs(value, size, word=False):
    """An intact call in grey, anything else in bold black."""
    txt = (LONG if word else SHORT).get(value, value)
    if value == INTACT:
        return [run(txt, size=size, color=GREY)]
    return [run(txt, bold=True, size=size, color=BLACK)]


def write_docx_main(rows, out, label=""):
    size = 14                                   # half-points: 7 pt
    # Column widths are driven by the widest HEADER, not by the cell values,
    # because the values are one or two characters and the headers are gene
    # symbols.  At 7 pt bold Arial the widest symbol, SLC6A14, measures about
    # 31 pt (620 twips); with 50 twips of cell margin each side a 700-twip
    # column leaves 600 twips of text and the header wraps to "SLC6A1 / 4",
    # which a reader skimming the table misreads as a different gene.
    # 780 leaves 680 twips (34 pt) and holds every symbol on one line.
    sp_w, asm_w = 2400, 1150
    gene_w = 780
    stub = [("Species", sp_w), ("Assembly", asm_w)]
    # AGTR2 carries the spelled-out call (INTACT / LOST / UNCERTAIN) and so
    # needs a wider column than the one-letter genes.  It takes whatever is
    # left over, but it stays in its GRCh38 position in GENES: the width is
    # set by what the cell has to hold, never by which gene the paper is
    # about.
    agtr2_w = 9360 - sp_w - asm_w - gene_w * len(CONTEXT)
    colw = [agtr2_w if g == "AGTR2" else gene_w for g in GENES]
    head1 = [(t, 1, w) for t, w in stub] + \
            [("Gene status (TOGA2 call)", len(GENES), sum(colw))]
    head2 = list(zip(GENES, colw))
    widths = [w for _t, w in stub] + colw

    mark, notes = footnotes(rows)
    groups = []
    for c, members in grouped(rows):
        cells = []
        for r in members:
            sp = [run(nice(r["species"]), italic=True, size=size)]
            if mark.get(r["species"]):
                sp.append(run(mark[r["species"]], size=size, sup=True))
            row = [(sp, None),
                   ([run(r["assembly_tag"], size=size)], None)]
            for g in GENES:
                row.append((call_runs(r["%s_call" % g], size,
                                      word=(g == "AGTR2")), "center"))
            cells.append(row)
        groups.append((c, cells))

    tbl, n = spanned_table(widths, head1, head2, groups, size)
    body = [para(cap_runs(CAPTION, label, 20), after=160),
            tbl, p("", size=12)]
    body.append(p("Y intact; N lost; P partially intact; U uncertain loss; "
                  "gap assembly gap; np no projection; pg paralogous "
                  "projection. An intact call is set in grey so that the "
                  "departures stand out.", size=13, color="404040"))
    for letter, text in notes:
        body.append(para([run(letter, size=13, sup=True, color="404040"),
                          run(" " + text, size=13, color="404040")]))
    body.append(p(NOTE_FILLED, size=13, color="404040"))
    save_docx(out, body)
    return n, len(widths), [k for k, _ in notes]


def write_docx_coords(rows, out, label=""):
    size = 12
    stub = [("Species", 1850), ("Assembly", 1000)]
    gene_w = (12960 - 1850 - 1000) // len(GENES)
    widths = [w for _t, w in stub] + [gene_w] * len(GENES)
    head1 = [(t, 1, w) for t, w in stub] + \
            [("Position in the query assembly", len(GENES),
              gene_w * len(GENES))]
    head2 = [(g, gene_w) for g in GENES]

    groups = []
    for c, members in grouped(rows):
        cells = []
        for r in members:
            row = [([run(nice(r["species"]), italic=True, size=size)], None),
                   ([run(r["assembly_tag"], size=size)], None)]
            for g in GENES:
                loc = r["%s_location" % g] or "—"
                row.append(([run(loc, size=size,
                                 color=BLACK if loc != "—" else GREY)], None))
            cells.append(row)
        groups.append((c, cells))

    tbl, n = spanned_table(widths, head1, head2, groups, size)
    body = [para(cap_runs(CAPTION_COORD, label, 20), after=160),
            tbl, p("", size=12),
            p("Scaffold or chromosome, start-end, strand, taken from TOGA2's "
              "query_annotation.bed; starts are 0-based BED starts. A place "
              "is a set of coordinates, so a gene annotated through several "
              "reference transcripts at one position counts once; where more "
              "than one place exists the one with the greatest aligned span "
              "is shown, and where a place is split across a scaffold break "
              "its longest piece is shown, with the number of pieces given "
              "in gene_calls.tsv. An em dash "
              "means no projection was obtained anywhere in the assembly. "
              + NOTE_FILLED, size=12, color="404040")]
    save_docx(out, body, landscape=True)
    return n, len(widths)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(here, "results"))
    ap.add_argument("--out", default=here)
    ap.add_argument("--label", default="",
                    help='caption label for the Word tables only, e.g. '
                         '"Table 1B"; filenames never carry a number')
    a = ap.parse_args()

    rows = ordered(load(os.path.join(a.results, "gene_calls.tsv")))
    allp = os.path.join(a.results, "gene_calls_all_assemblies.tsv")
    allrows = load(allp) if os.path.exists(allp) else rows
    # Fill the note's count from the data and check the claims it makes
    # before any file is written.
    global NOTE_FILLED
    NOTE_FILLED = note_text(allrows, GENES)

    selp = os.path.join(a.results, "assembly_selection.tsv")
    selrows = []
    if os.path.exists(selp):
        with open(selp, newline="", encoding="utf-8") as fh:
            selrows = list(csv.DictReader(fh, delimiter="\t"))

    x = os.path.join(a.out, "TOGA2_gene_calls.xlsx")
    if write_xlsx(rows, allrows, selrows, x):
        print("wrote %s" % x)
        print("   sheets: Gene calls (%d species), Coordinates, "
              "All assemblies (%d), Selection (%d), Legend"
              % (len(rows), len(allrows), len(selrows)))

    d1 = os.path.join(a.out, "TOGA2_gene_calls.docx")
    n, c, used = write_docx_main(rows, d1, a.label)
    print("wrote %s" % d1)
    print("   %d species, %d columns, US Letter portrait, footnotes %s"
          % (n, c, "".join(used) or "none"))

    d2 = os.path.join(a.out, "TOGA2_gene_coordinates.docx")
    n2, c2 = write_docx_coords(rows, d2, a.label)
    print("wrote %s" % d2)
    print("   %d species, %d columns, US Letter landscape" % (n2, c2))

    mark, notes = footnotes(rows)
    print()
    for letter, _t in notes:
        who = sorted(nice(s) for s, m in mark.items() if letter in m)
        print("   footnote %s: %s" % (letter, ", ".join(who)))

    print()
    total = 0
    for c, rs in grouped(rows):
        if not rs:
            continue
        total += len(rs)
        lost = sum(1 for r in rs if r["AGTR2_call"] == "NO")
        withloc = sum(1 for r in rs if r["AGTR2_call"] == "NO"
                      and r["AGTR2_location"])
        print("   %-28s n=%-3d AGTR2 lost %-3d of which %d still have a "
              "locatable copy" % (c, len(rs), lost, withloc))
    print("   %-28s n=%-3d" % ("all clades", total))
    if total != len(rows):
        raise SystemExit("ERROR: summary covers %d of %d species"
                         % (total, len(rows)))


if __name__ == "__main__":
    main()
