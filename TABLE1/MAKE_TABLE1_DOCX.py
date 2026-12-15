#!/usr/bin/env python3
"""
MAKE_TABLE1_DOCX.py - Table 1 as a real Word table, with real borders.

A picture of the Excel sheet cannot be searched or edited by a copy editor and will be rasterised
by the typesetter. This writes a .docx holding one native Word table built from TABLE1.tsv, with
the seven columns of the author's Excel layout (species, assembly, call, location, coverage,
identity, internal stops), sized to the text width of a portrait page. Open it, copy the table and
paste it into the manuscript. Every cell is read from the run's own output; nothing is retyped.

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
# These are the seven columns of the author's own Excel layout of Table 1. The widths add up to
# 9360 (6.5 in, the text width of a US Letter portrait page with 1 in margins). The table is also
# set to 100% of the text width, so Word rescales it to whatever page it is pasted into.
COLUMNS = [
    ("Species",                 "species",                            2050),
    ("Assembly\naccession",     "assembly accession",                 1480),
    ("AGTR2\ncall",             "AGTR2 call",                         1000),
    ("AGTR2 location",          "AGTR2 location",                     2580),
    ("AGTR2\ncoverage",         "AGTR2 coverage",                      780),
    ("AGTR2\nidentity\n(%)",    "AGTR2 identity %",                    730),
    ("AGTR2\ninternal\nstops",  "AGTR2 internal stop codons",          740),
]
BODY_PT2 = 15        # body text, in half-points (7.5 pt)
LOC_PT2 = 14         # location column (7 pt)
LOC_MAX = 30         # a location line longer than this is broken after the ':'

# How a call is written in the table (the pipeline's token without the underscore), and the fill of
# its cell, using the same three colours as the Excel sheet.
CALL = {"FOUND": "FOUND", "FOUND_DISRUPTED": "DISRUPTED", "NOT_FOUND": "NOT FOUND"}
CALL_FILL = {"FOUND": "C6EFCE", "FOUND_DISRUPTED": "FFE699", "NOT_FOUND": "F8CBAD"}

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
    pr += '<w:tcMar><w:top w:w="20" w:type="dxa"/><w:bottom w:w="20" w:type="dxa"/>' \
          '<w:left w:w="50" w:type="dxa"/><w:right w:w="50" w:type="dxa"/></w:tcMar>'
    pr += "</w:tcPr>"
    return "<w:tc>%s%s</w:tc>" % (pr, content)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="Table 1 as a native Word table")
    ap.add_argument("--tsv", default=os.path.join(here, "results", "TABLE1.tsv"))
    ap.add_argument("--out", default="TABLE1.docx")
    ap.add_argument("--caption", default="Table 1. AGTR2 is absent in Rhinolophus and in the "
                                         "hummingbirds, and disrupted in the hipposiderids.")
    ap.add_argument("--no-caption", action="store_true",
                    help="leave the caption out (when the manuscript already carries it)")
    ap.add_argument("--groups", action="store_true",
                    help="add a shaded heading row above each group (Rhinolophus, Hipposideridae, "
                         "...). Off by default, as in the Excel layout")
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
    if not a.no_caption:
        body.append(p(a.caption, bold=True, size=20))
        body.append(p("", size=12))

    # width 5000 fiftieths of a percent = 100% of the text width of the page it is pasted into
    tbl = ['<w:tbl><w:tblPr><w:tblW w:w="5000" w:type="pct"/>'
           '<w:tblBorders>%s</w:tblBorders>'
           '<w:tblLayout w:type="fixed"/></w:tblPr>' % borders]
    tbl.append("<w:tblGrid>%s</w:tblGrid>"
               % "".join('<w:gridCol w:w="%d"/>' % w for w in widths))

    # header row, repeated at the top of each page the table runs onto
    cells = ""
    for (h, _c, w) in COLUMNS:
        cells += tc(p(h, bold=True, size=BODY_PT2,
                      align="center" if h != "Species" else None), w, shade="D9E2F3")
    tbl.append('<w:tr><w:trPr><w:tblHeader/></w:trPr>%s</w:tr>' % cells)

    groups = [g for g in GROUP_ORDER if any(r.get("group") == g for r in rows)]
    groups += [g for g in dict.fromkeys(r.get("group", "") for r in rows) if g not in groups]

    n_rows = 0
    for g in groups:
        here_rows = [r for r in rows if r.get("group") == g]
        if not here_rows:
            continue
        if a.groups:
            tbl.append('<w:tr>%s</w:tr>'
                       % tc(p(g, bold=True, size=16, color="1F3864"), total,
                            shade="F2F2F2", span=len(COLUMNS)))
        for r in here_rows:
            n_rows += 1
            cells = ""
            for (h, c, w) in COLUMNS:
                v = (r.get(c) or "").strip()
                shade, size, bold = None, BODY_PT2, False
                if c == "species":
                    v = v.replace("_", " ")      # the pipeline's key, not a binomial
                if c == "AGTR2 call":
                    shade, bold = CALL_FILL.get(v), True
                    v = CALL.get(v, v)
                if c == "AGTR2 location" and ") " in v:
                    # "chr X (-) CM093061:45926909-45927955" -> two lines, so the column stays narrow
                    v = v.replace(") ", ")\n", 1)
                    head, coords = v.split("\n", 1)
                    if len(coords) > LOC_MAX and ":" in coords:
                        coords = coords.replace(":", ":\n", 1)   # e.g. JBQVVY010000006:15012169-...
                    v = head + "\n" + coords
                    size = LOC_PT2
                if v in ("", "-") and c != "species":
                    v = "—"
                cells += tc(p(v, italic=(c == "species"), bold=bold,
                              align=None if c in ("species", "assembly accession") else "center",
                              size=size), w, shade=shade)
            tbl.append("<w:tr>%s</w:tr>" % cells)
    tbl.append("</w:tbl>")
    body.append("".join(tbl))

    body.append(p("", size=12))
    body.append(p("FOUND: an AGTR2 model whose reciprocal best hit is human AGTR2, recovering at "
                  "least 60% of the query, with no in-frame stop codon. DISRUPTED: the same, but "
                  "with at least one in-frame stop codon; the stop codons counted are those of the "
                  "whole locus, deduplicated by genome position, which is the number Figure 2 shows. "
                  "NOT FOUND: no model in the assembly whose reciprocal best hit is human AGTR2. "
                  "Location: chromosome or scaffold, strand, sequence accession and coordinates of "
                  "the AGTR2 model. Coverage: share of human AGTR2 (NP_000677.2, 363 aa) recovered. "
                  "Identity: tblastn amino-acid identity to human AGTR2, averaged over the model's "
                  "alignments weighted by their length. Generated from TABLE1/results/TABLE1.tsv "
                  "by MAKE_TABLE1_DOCX.py; no value is typed by hand.",
                  size=15, color="595959"))

    document = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
        '<w:body>%s<w:sectPr><w:pgSz w:w="12240" w:h="15840"/>'
        '<w:pgMar w:top="1440" w:right="1440" w:bottom="1440" w:left="1440"/></w:sectPr>'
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
    print("  page: US Letter portrait, 1 in margins; table = 100%% of text width (%d twips of "
          "column hints)" % total)
    print("  calls: " + ", ".join("%s %d" % (CALL[k], sum(1 for r in rows if r["AGTR2 call"] == k))
                                  for k in CALL))
    for g in groups:
        print("    %-16s %d" % (g, sum(1 for r in rows if r.get("group") == g)))


if __name__ == "__main__":
    main()
