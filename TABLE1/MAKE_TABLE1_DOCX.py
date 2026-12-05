#!/usr/bin/env python3
"""
MAKE_TABLE1_DOCX.py - Table 1 as a real Word table, with real borders.

Table 1 is currently a picture pasted into an empty table frame, so it carries no rules, cannot be
searched, cannot be edited by a copy editor and will be rasterised by the typesetter. This writes a
.docx holding one native Word table built from TABLE1.tsv, which you open and paste into the
manuscript. Every cell is read from the run's own output; nothing is retyped.

Run it from this directory; with no arguments it reads results/TABLE1.tsv beside it.

    python3 MAKE_TABLE1_DOCX.py --out TABLE1.docx

No third-party package is needed: a .docx is a zip of three XML files and they are written here
directly, which is why this does not depend on python-docx being installed.
"""
import argparse
import csv
import os
import sys
import zipfile
from xml.sax.saxutils import escape

# The columns to show, as (heading, source column, width in twentieths of a point).
# Everything else in TABLE1.tsv stays in the deposited file: a table a reader cannot take in is
# no better than no table.
COLUMNS = [
    ("Species",                 "species",                            2500),
    ("Assembly",                "assembly accession",                 1700),
    ("AGTR2",                   "AGTR2 call",                         1500),
    ("Coverage",                "AGTR2 coverage",                     1000),
    ("Internal\nstops",         "AGTR2 internal stop codons",         1000),
    ("PLS3–SLC6A14\ninterval (bp)", "interval bp",               1300),
    ("N in\ninterval",          "N in interval",                      1000),
]

# How a call is written in the table, rather than the pipeline's own token.
CALL = {"FOUND": "Intact", "FOUND_DISRUPTED": "Disrupted", "NOT_FOUND": "Absent"}

GROUP_ORDER = ["Rhinolophus", "Hipposideridae", "Other bats", "Mammals",
               "Hummingbirds", "Other birds"]


def p(text, bold=False, italic=False, align=None, size=18, color="000000"):
    """One paragraph. size is half-points, so 18 = 9 pt."""
    rpr = "<w:rPr>"
    if bold:
        rpr += "<w:b/>"
    if italic:
        rpr += "<w:i/>"
    rpr += '<w:sz w:val="%d"/><w:szCs w:val="%d"/>' % (size, size)
    rpr += '<w:color w:val="%s"/>' % color
    rpr += '<w:rFonts w:ascii="Arial" w:hAnsi="Arial" w:cs="Arial"/>'
    rpr += "</w:rPr>"
    ppr = "<w:pPr><w:spacing w:before=\"20\" w:after=\"20\" w:line=\"240\" " \
          "w:lineRule=\"auto\"/>"
    if align:
        ppr += '<w:jc w:val="%s"/>' % align
    ppr += "</w:pPr>"
    runs = ""
    for i, line in enumerate(str(text).split("\n")):
        runs += "<w:r>%s%s<w:t xml:space=\"preserve\">%s</w:t></w:r>" % (
            rpr, "<w:br/>" if i else "", escape(line))
    return "<w:p>%s%s</w:p>" % (ppr, runs)


def tc(content, width, shade=None, span=None):
    pr = '<w:tcPr><w:tcW w:w="%d" w:type="dxa"/>' % width
    if span:
        pr += '<w:gridSpan w:val="%d"/>' % span
    if shade:
        pr += '<w:shd w:val="clear" w:color="auto" w:fill="%s"/>' % shade
    pr += '<w:vAlign w:val="center"/>'
    pr += '<w:tcMar><w:top w:w="40" w:type="dxa"/><w:bottom w:w="40" w:type="dxa"/>' \
          '<w:left w:w="80" w:type="dxa"/><w:right w:w="80" w:type="dxa"/></w:tcMar>'
    pr += "</w:tcPr>"
    return "<w:tc>%s%s</w:tc>" % (pr, content)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="Table 1 as a native Word table")
    ap.add_argument("--tsv", default=os.path.join(here, "results", "TABLE1.tsv"))
    ap.add_argument("--out", default="TABLE1.docx")
    ap.add_argument("--caption", default="Table 1. AGTR2 is absent in Rhinolophus and in the "
                                         "hummingbirds, and disrupted in the hipposiderids.")
    ap.add_argument("--grid", action="store_true",
                    help="rule every cell. Without it the table is set in journal style: rules "
                         "above and below the head and at the foot, and none between columns")
    a = ap.parse_args()

    if not os.path.exists(a.tsv):
        sys.exit("ERROR: no such file: %s" % a.tsv)
    rows = list(csv.DictReader(open(a.tsv, newline="", encoding="utf-8"), delimiter="\t"))
    if not rows:
        sys.exit("ERROR: %s has no data rows" % a.tsv)
    missing = [c for _h, c, _w in COLUMNS if c not in rows[0]]
    if missing:
        sys.exit("ERROR: %s has no column(s): %s\n       It has: %s"
                 % (a.tsv, ", ".join(missing), ", ".join(rows[0])))

    widths = [w for _h, _c, w in COLUMNS]
    total = sum(widths)

    # ---------------------------------------------------------------- borders
    if a.grid:
        borders = ('<w:top w:val="single" w:sz="8" w:space="0" w:color="000000"/>'
                   '<w:left w:val="single" w:sz="4" w:space="0" w:color="595959"/>'
                   '<w:bottom w:val="single" w:sz="8" w:space="0" w:color="000000"/>'
                   '<w:right w:val="single" w:sz="4" w:space="0" w:color="595959"/>'
                   '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="A6A6A6"/>'
                   '<w:insideV w:val="single" w:sz="4" w:space="0" w:color="A6A6A6"/>')
    else:
        borders = ('<w:top w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
                   '<w:left w:val="none" w:sz="0" w:space="0" w:color="auto"/>'
                   '<w:bottom w:val="single" w:sz="12" w:space="0" w:color="000000"/>'
                   '<w:right w:val="none" w:sz="0" w:space="0" w:color="auto"/>'
                   '<w:insideH w:val="single" w:sz="2" w:space="0" w:color="BFBFBF"/>'
                   '<w:insideV w:val="none" w:sz="0" w:space="0" w:color="auto"/>')

    body = []
    body.append(p(a.caption, bold=True, size=20))
    body.append(p("", size=12))

    tbl = ['<w:tbl><w:tblPr><w:tblW w:w="%d" w:type="dxa"/>'
           '<w:tblBorders>%s</w:tblBorders>'
           '<w:tblLayout w:type="fixed"/></w:tblPr>' % (total, borders)]
    tbl.append("<w:tblGrid>%s</w:tblGrid>"
               % "".join('<w:gridCol w:w="%d"/>' % w for w in widths))

    # header row, repeated at the top of each page the table runs onto
    cells = ""
    for (h, _c, w) in COLUMNS:
        cells += tc(p(h, bold=True, size=18,
                      align="center" if h != "Species" else None), w, shade="D9E2F3")
    tbl.append('<w:tr><w:trPr><w:tblHeader/></w:trPr>%s</w:tr>' % cells)

    groups = [g for g in GROUP_ORDER if any(r.get("group") == g for r in rows)]
    groups += [g for g in dict.fromkeys(r.get("group", "") for r in rows) if g not in groups]

    n_rows = 0
    for g in groups:
        here_rows = [r for r in rows if r.get("group") == g]
        if not here_rows:
            continue
        tbl.append('<w:tr>%s</w:tr>'
                   % tc(p(g, bold=True, size=17, color="1F3864"), total,
                        shade="F2F2F2", span=len(COLUMNS)))
        for r in here_rows:
            n_rows += 1
            cells = ""
            for (h, c, w) in COLUMNS:
                v = (r.get(c) or "").strip()
                if c == "species":
                    v = v.replace("_", " ")      # the pipeline's key, not a binomial
                if c == "AGTR2 call":
                    v = CALL.get(v, v)
                if c == "interval bp" and v.isdigit():
                    v = format(int(v), ",")
                if c == "N in interval" and v.isdigit():
                    v = format(int(v), ",")
                if v in ("", "-") and c != "species":
                    v = "—"
                cells += tc(p(v, italic=(c == "species"),
                              align=None if c in ("species", "assembly accession") else "center",
                              size=17), w)
            tbl.append("<w:tr>%s</w:tr>" % cells)
    tbl.append("</w:tbl>")
    body.append("".join(tbl))

    body.append(p("", size=12))
    body.append(p("Intact: an AGTR2 model recovering at least 60% of the query with no internal "
                  "stop codon. Disrupted: a model carrying internal stop codons or recovered in "
                  "several pieces; the stop codons counted are those of the whole locus, "
                  "deduplicated by genome position, which is the number the lesion figure shows. "
                  "Absent: no AGTR2 model anywhere in the assembly. The "
                  "PLS3–SLC6A14 interval is the distance between those two orthologues on a "
                  "single scaffold, with its ambiguous-base count; an absence is reported only "
                  "where that interval is present and readable. Generated from "
                  "TABLE1/results/TABLE1.tsv by MAKE_TABLE1_DOCX.py; no value is typed by hand.",
                  size=15, color="595959"))

    document = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
        '<w:body>%s<w:sectPr><w:pgSz w:w="15840" w:h="12240" w:orient="landscape"/>'
        '<w:pgMar w:top="720" w:right="720" w:bottom="720" w:left="720"/></w:sectPr>'
        '</w:body></w:document>' % "".join(body))

    content_types = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.'
        'relationships+xml"/><Default Extension="xml" ContentType="application/xml"/>'
        '<Override PartName="/word/document.xml" ContentType="application/vnd.'
        'openxmlformats-officedocument.wordprocessingml.document.main+xml"/></Types>')

    rels = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
        '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/'
        'relationships/officeDocument" Target="word/document.xml"/></Relationships>')

    with zipfile.ZipFile(a.out, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", content_types)
        z.writestr("_rels/.rels", rels)
        z.writestr("word/document.xml", document)

    print("wrote %s" % os.path.abspath(a.out))
    print("  %d species in %d groups, %d columns"
          % (n_rows, len(groups), len(COLUMNS)))
    print("  style: %s" % ("every cell ruled (--grid)" if a.grid else
                           "journal rules: head and foot only"))
    for g in groups:
        print("    %-16s %d" % (g, sum(1 for r in rows if r.get("group") == g)))


if __name__ == "__main__":
    main()
