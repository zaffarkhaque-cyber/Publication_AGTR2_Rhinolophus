#!/usr/bin/env python3
"""
MAKE_CODING_TABLE.py - the tblastn coding-screen table, typeset like the TOGA2 table.

Reads TABLE1/results/TABLE1.tsv and writes

  AGTR2_coding_calls.docx   the table, portrait, journal style
  AGTR2_coding_calls.xlsx   the same data as a working workbook

in the same style as TOGA2_gene_calls.docx and TOGA2_gene_calls.xlsx. The Word
table is three horizontal rules and nothing else, no shading, no grid, no
vertical lines; a present call set in grey and every departure in bold black,
so the page reads as a field of grey with the findings standing out. The
workbook keeps the colour fills, because that is the file used for working,
not for printing - the same division the TOGA2 script makes.

This does NOT touch TABLE1_results.xlsx. That workbook is the deposit: it is
tracked in git, MAKE_CSV.py turns its sheets into the deposited CSVs, and
VERIFY_RESULTS.py checks those. Restyling it would change eight deposited
files for an appearance. AGTR2_coding_calls.xlsx is a second, presentational
workbook that sits beside it, exactly as TOGA2_gene_calls.xlsx sits beside
the TOGA2 results folder.

The style is not re-implemented here. The cell geometry, the rules, the
paragraph and run builders and the zip writer are IMPORTED from
../TOGA2_.../MAKE_TABLES.py, so the two tables cannot drift apart: change the
look in one place and both tables follow. Only the column set, the call
vocabulary and the footnote rules are this script's own, because they belong
to a different assay.

No file written here carries a table or figure number. Pass --label "Table 1"
to put a label on the caption; the filename never carries one.

Nothing is typed by hand. Every cell is read from the run's own TABLE1.tsv.

    python3 MAKE_CODING_TABLE.py --label "Table 1"
"""
import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# --------------------------------------------------------------- shared style
# The TOGA2 table's renderer is the single source of the look. Importing it
# rather than copying it is deliberate: two copies of a table style diverge
# silently, and the reader of the paper sees two tables that are nearly but
# not quite the same.
TOGA2_DIRNAME = "TOGA2_Rhinolophus_hipposiderids_hummingbird_gene_absence"


def import_style(explicit=None):
    candidates = []
    if explicit:
        candidates.append(explicit)
    candidates += [
        os.path.join(os.path.dirname(HERE), TOGA2_DIRNAME),
        os.path.join(HERE, "..", TOGA2_DIRNAME),
    ]
    for c in candidates:
        if os.path.exists(os.path.join(c, "MAKE_TABLES.py")):
            sys.path.insert(0, os.path.abspath(c))
            try:
                import MAKE_TABLES as S
            except Exception as exc:                       # pragma: no cover
                sys.exit("ERROR: found MAKE_TABLES.py at %s but could not "
                         "import it: %s" % (c, exc))
            missing = [n for n in ("run", "p", "para", "tc", "save_docx",
                                   "cap_runs", "nice", "BORDERS", "GREY",
                                   "BLACK")
                       if not hasattr(S, n)]
            if missing:
                sys.exit("ERROR: MAKE_TABLES.py at %s is missing %s. It has "
                         "been changed; this script needs updating to match."
                         % (c, ", ".join(missing)))
            return S
    sys.exit("ERROR: could not find MAKE_TABLES.py (the TOGA2 table script).\n"
             "       Looked in:\n         %s\n"
             "       Pass --style-dir <path to the TOGA2 folder>."
             % "\n         ".join(os.path.abspath(c) for c in candidates))


# ------------------------------------------------------------------- columns
# (header, column in TABLE1.tsv, width in twips, alignment)
# Widths sum to PAGE_WIDTH, the text width of a US Letter portrait page at
# 1 inch margins. The author's seven-column Excel layout, unchanged.
#
# Each width is set by the widest thing the column must hold on ONE line, not
# by eye. At 7 pt Arial a character averages about 78 twips, and a cell loses
# 100 twips to its margins. An accession is 15 characters (GCF_000001405.40),
# so 1450 holds it whole; at 1250 it broke as "GCF_000001405." / "40", which
# reads as a truncated accession. "Coverage" is 8 characters and needs 820;
# at 700 the header itself wrapped to "Coverag" / "e". The location column
# takes what is left: its longest value is 55 characters and wraps to two
# lines whatever it is given, so it is the one column allowed to wrap.
COLUMNS = [
    ("Species",            "species",                      2000, None),
    ("Assembly",           "assembly accession",           1450, None),
    ("AGTR2 call",         "AGTR2 call",                   1000, "center"),
    ("AGTR2 location",     "AGTR2 location",               2510, None),
    ("Coverage",           "AGTR2 coverage",                820, "center"),
    ("Identity (%)",       "AGTR2 identity %",              780, "center"),
    ("Internal stops",     "AGTR2 internal stop codons",    800, "center"),
]
PAGE_WIDTH = 9360

# The call as it is printed. PRESENT is the one set in grey; everything else
# is a departure and is set in bold black.
CALL = {"FOUND": "FOUND", "FOUND_DISRUPTED": "DISRUPTED",
        "NOT_FOUND": "NOT FOUND"}
PRESENT = "FOUND"

# Workbook fills. These are the TOGA2 workbook's own colours, used for the
# matching meaning, so a reader who has both files open sees one scheme:
# green where the gene is there and working, amber where something survives
# but is broken, salmon where nothing was found.
#   TOGA2 YES -> C6EFCE   here FOUND
#   TOGA2 PARTIAL/UNCERTAIN -> FFE699   here DISRUPTED
#   TOGA2 NO -> F8CBAD   here NOT FOUND
CALL_FILL = {"FOUND": "C6EFCE", "FOUND_DISRUPTED": "FFE699",
             "NOT_FOUND": "F8CBAD"}

# Sheet layouts: (sheet title, [(header, column in TABLE1.tsv)]).
# Every column comes from TABLE1.tsv; none is computed here.
SHEETS = [
    ("AGTR2 calls", [
        ("Species", "species"),
        ("Group", "group"),
        ("Accession", "assembly accession"),
        ("AGTR2 call", "AGTR2 call"),
        ("AGTR2 location", "AGTR2 location"),
        ("Coverage", "AGTR2 coverage"),
        ("Identity (%)", "AGTR2 identity %"),
        ("Internal stops", "AGTR2 internal stop codons"),
        ("Separate tblastn hits",
         "AGTR2 separate tblastn hits (1 = continuous reading frame)"),
    ]),
    ("Locus", [
        ("Species", "species"),
        ("Group", "group"),
        ("Accession", "assembly accession"),
        ("AGTR2 location", "AGTR2 location"),
        ("PLS3 location", "PLS3 location"),
        ("SLC6A14 location", "SLC6A14 location"),
        ("Flanks on one scaffold", "PLS3 and SLC6A14 on same scaffold"),
        ("Interval bp", "interval bp"),
        ("N in interval", "N in interval"),
        ("Longest N run", "longest N run"),
        ("AGTR2 inside interval", "AGTR2 inside interval"),
    ]),
    ("Absence checks", [
        ("Species", "species"),
        ("Group", "group"),
        ("AGTR2 call", "AGTR2 call"),
        ("Best AGTR2-query hit where none was called",
         "if AGTR2 not found: best AGTR2-query hit (gene, identity, location)"),
        ("Best hit is the AGTR1 locus", "best hit is the AGTR1 ortholog locus"),
        ("Other PLS3 copies", "other orthologous PLS3 copies"),
        ("Other SLC6A14 copies", "other orthologous SLC6A14 copies"),
    ]),
]

XLSX_WIDTHS = {
    "Species": 26, "Group": 16, "Accession": 18,
    "AGTR2 call": 16, "AGTR2 location": 34,
    "PLS3 location": 34, "SLC6A14 location": 34,
    "Coverage": 10, "Identity (%)": 11, "Internal stops": 12,
    "Separate tblastn hits": 13,
    "Flanks on one scaffold": 13, "Interval bp": 12,
    "N in interval": 12, "Longest N run": 12,
    "AGTR2 inside interval": 13,
    "Best AGTR2-query hit where none was called": 44,
    "Best hit is the AGTR1 locus": 13,
    "Other PLS3 copies": 38, "Other SLC6A14 copies": 38,
}

LEGEND = [
    ("AGTR2 call", "meaning"),
    ("FOUND", "a model whose reciprocal best hit is human AGTR2, recovering "
              "at least 60% of the query, with no in-frame stop codon"),
    ("FOUND_DISRUPTED", "the same, but with at least one in-frame stop "
                        "codon"),
    ("NOT_FOUND", "no model in the assembly whose reciprocal best hit is "
                  "human AGTR2"),
]

# Group order. Every row must land in one of these; a row that does not stops
# the script rather than vanishing from the table.
GROUP_ORDER = ["Rhinolophus", "Hipposideridae", "Other bats", "Mammals",
               "Hummingbirds", "Other birds"]
ITALIC_GROUPS = {"Rhinolophus"}      # a genus is italic, a family is not

def caption(nspecies):
    """The caption. The species count is counted, never typed."""
    return [("AGTR2", True),
            (" in the genomes of %d species [tblastn screen]" % nspecies,
             False)]

NOTE = (
    "FOUND: an AGTR2 model whose reciprocal best hit is human AGTR2, "
    "recovering at least 60% of the query, with no in-frame stop codon. "
    "DISRUPTED: the same, but with at least one in-frame stop codon; the stop "
    "codons counted are those of the whole locus, deduplicated by genome "
    "position. NOT FOUND: no model in the assembly whose reciprocal best hit "
    "is human AGTR2. Location: chromosome or scaffold, strand, sequence "
    "accession and coordinates of the AGTR2 model. Coverage: share of human "
    "AGTR2 (NP_000677.2, 363 aa) recovered. Identity: tblastn amino-acid "
    "identity to human AGTR2, averaged over the model's alignments weighted "
    "by their length. An em dash means the quantity does not apply because no "
    "model was found. A FOUND call is set in grey so that the departures "
    "stand out. Generated from TABLE1/results/TABLE1.tsv by "
    "MAKE_CODING_TABLE.py; no value is typed by hand.")

DASH = "\u2014"


def load(path):
    if not os.path.exists(path):
        sys.exit("ERROR: no such file: %s\n       Run TABLE1.py first." % path)
    with open(path, newline="", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        sys.exit("ERROR: %s has no data rows" % path)
    need = set(c for _h, c, _w, _a in COLUMNS)
    for _title, cols in SHEETS:
        need |= {c for _h, c in cols}
    need |= {"group", "PLS3 and SLC6A14 on same scaffold",
             "N in interval", "AGTR2 inside interval"}
    absent = sorted(need - set(rows[0]))
    if absent:
        sys.exit("ERROR: %s is missing column(s): %s\n"
                 "       The table cannot be built from it."
                 % (path, ", ".join(absent)))
    unknown = sorted({r["AGTR2 call"] for r in rows} - set(CALL))
    if unknown:
        sys.exit("ERROR: unrecognised AGTR2 call(s) in %s: %s\n"
                 "       Refusing to write a table that would print a call it "
                 "does not understand." % (path, ", ".join(unknown)))
    return rows


def grouped(rows):
    """[(group, rows)] covering EVERY row, GROUP_ORDER first.

    A group the screen produced but this script was never told about is
    appended rather than skipped, and the total is checked before anything is
    written. A table that quietly drops a species because its group was not on
    a hard-coded list is the worst kind of wrong: it looks complete.
    """
    out = [(g, sorted([r for r in rows if r["group"] == g],
                      key=lambda x: x["species"])) for g in GROUP_ORDER]
    extra = sorted({r["group"] for r in rows} - set(GROUP_ORDER))
    for g in extra:
        out.append((g, sorted([r for r in rows if r["group"] == g],
                              key=lambda x: x["species"])))
    placed = sum(len(rs) for _g, rs in out)
    if placed != len(rows):
        sys.exit("ERROR: %d of %d rows could not be placed in a group - "
                 "refusing to write a table that is missing species"
                 % (len(rows) - placed, len(rows)))
    if extra:
        print("   note: group(s) not in GROUP_ORDER, appended at the end: %s"
              % ", ".join(extra))
    return [(g, rs) for g, rs in out if rs]


def footnotes(rows):
    """Which species need a mark, and why - each decided from the data.

      a  the two flanking genes are not on one scaffold, so the locus cannot
         be examined as an interval in this assembly;
      b  an AGTR2 model was found, but outside the PLS3-SLC6A14 interval;
      c  AGTR2 was not found and the interval carries unsequenced bases, so
         absence there is not established over the whole interval.

    No species is named in the code. Returns {species: "ab"} and the
    (letter, text) pairs actually used.
    """
    mark = {}

    def add(sp, letter):
        mark[sp] = "".join(sorted(set(mark.get(sp, "") + letter)))

    for r in rows:
        call = r["AGTR2 call"]
        if (r["PLS3 and SLC6A14 on same scaffold"] or "").strip().lower() == "no":
            add(r["species"], "a")
        if call != "NOT_FOUND" and \
                (r["AGTR2 inside interval"] or "").strip().lower() == "no":
            add(r["species"], "b")
        if call == "NOT_FOUND":
            n = (r["N in interval"] or "").strip()
            if n.isdigit() and int(n) > 0:
                add(r["species"], "c")

    text = {
        "a": "PLS3 and SLC6A14 do not lie on one scaffold in this assembly, "
             "so the locus could not be examined as an interval; the call is "
             "from the genome-wide search alone.",
        "b": "an AGTR2 model was recovered, but it lies outside the "
             "PLS3-SLC6A14 interval; the distance is given in the Methods. "
             "Absence of a model within the interval is therefore expected "
             "here and is not evidence of loss.",
        "c": "the PLS3-SLC6A14 interval in this assembly contains "
             "unsequenced bases; absence of an AGTR2 model is established "
             "over the sequenced portion of the interval. The number of such "
             "bases and the longest run are in TABLE1.tsv.",
    }
    used = sorted(set("".join(mark.values())))
    return mark, [(k, text[k]) for k in used]


def plain_table(S, rows_rendered, groups_rendered, size):
    """A journal table with a single header row.

    The rules, the cell geometry and the margins come from MAKE_TABLES.py;
    only the header shape is different, because this table has no spanning
    gene block above its columns.
    """
    widths = [w for _h, _c, w, _a in COLUMNS]
    t = ['<w:tbl><w:tblPr><w:tblW w:w="5000" w:type="pct"/>'
         '<w:tblBorders>%s</w:tblBorders>'
         '<w:tblLayout w:type="fixed"/>'
         '<w:tblCellMar><w:left w:w="50" w:type="dxa"/>'
         '<w:right w:w="50" w:type="dxa"/></w:tblCellMar>'
         '</w:tblPr>' % S.BORDERS]
    t.append("<w:tblGrid>%s</w:tblGrid>"
             % "".join('<w:gridCol w:w="%d"/>' % w for w in widths))

    cells = ""
    for (head, _col, w, align) in COLUMNS:
        cells += S.tc(S.p(head, bold=True, size=size, align=align,
                          before=10, after=10), w, bottom=4)
    t.append('<w:tr><w:trPr><w:tblHeader/></w:trPr>%s</w:tr>' % cells)

    n = 0
    for group, body_rows in groups_rendered:
        t.append('<w:tr>%s</w:tr>'
                 % S.tc(S.p(group, bold=True, size=size,
                            italic=group in ITALIC_GROUPS,
                            before=140, after=40),
                        sum(widths), span=len(widths)))
        for r in body_rows:
            n += 1
            cells = ""
            for (parts, align), w in zip(r, widths):
                cells += S.tc(S.para(parts, align=align), w)
            t.append("<w:tr>%s</w:tr>" % cells)
    t.append("</w:tbl>")
    return "".join(t), n


def value_runs(S, row, col, size):
    """One cell's runs. A FOUND call is grey; every departure is bold black."""
    raw = (row[col] or "").strip()
    if col == "AGTR2 call":
        txt = CALL[raw]
        if raw == PRESENT:
            return [S.run(txt, size=size, color=S.GREY)]
        return [S.run(txt, bold=True, size=size, color=S.BLACK)]
    if raw in ("", "-"):
        return [S.run(DASH, size=size, color=S.GREY)]
    grey = row["AGTR2 call"] == PRESENT
    return [S.run(raw, size=size, color=S.GREY if grey else S.BLACK)]


def build(S, rows, label):
    size = 14                                       # half-points: 7 pt
    mark, notes = footnotes(rows)
    groups = []
    for group, members in grouped(rows):
        rendered = []
        for r in members:
            row = []
            for (_h, col, _w, align) in COLUMNS:
                if col == "species":
                    parts = [S.run(S.nice(r["species"]), italic=True,
                                   size=size,
                                   color=S.GREY
                                   if r["AGTR2 call"] == PRESENT
                                   else S.BLACK)]
                    if mark.get(r["species"]):
                        parts.append(S.run(mark[r["species"]], size=size,
                                           sup=True))
                else:
                    parts = value_runs(S, r, col, size)
                row.append((parts, align))
            rendered.append(row)
        groups.append((group, rendered))

    tbl, n = plain_table(S, rows, groups, size)
    body = [S.para(S.cap_runs(caption(len(rows)), label, 20), after=160),
            tbl, S.p("", size=12)]
    for letter, text in notes:
        body.append(S.para([S.run(letter, size=13, sup=True, color="404040"),
                            S.run(" " + text, size=13, color="404040")]))
    body.append(S.p(NOTE, size=13, color="404040"))
    return body, n, [k for k, _t in notes]


# ================================================================== Excel
def numeric(value):
    """An integer stays an integer, so the sheet sorts and filters properly.

    A cell that holds "352408" as text sorts before "99" and cannot be summed,
    which is the usual reason a deposited workbook is awkward to work with.
    Anything that is not a plain integer is left exactly as it was read.
    """
    v = (value or "").strip()
    if v and (v.isdigit() or (v[0] == "-" and v[1:].isdigit())):
        return int(v)
    return v


def write_xlsx(S, rows, out):
    """The same data as a working workbook, in the TOGA2 workbook's style.

    Header colour, font, border weight, row height, freeze pane and filter
    are all the TOGA2 conventions, and the header colour and font are read
    from that script rather than restated, so they cannot drift apart.
    """
    try:
        from openpyxl import Workbook
        from openpyxl.styles import (Alignment, Border, Font, PatternFill,
                                     Side)
        from openpyxl.utils import get_column_letter
    except ImportError:
        print("openpyxl not installed - skipping the workbook "
              "(the Word table was still written)")
        return False

    thin = Side(style="thin", color="BFBFBF")
    font, head_fill = S.FONT, S.HEAD_XLSX

    def sheet(wb, title, header, body, fill_cols=()):
        ws = wb.create_sheet(title)
        for j, h in enumerate(header, 1):
            c = ws.cell(1, j, h)
            c.font = Font(name=font, bold=True, color="FFFFFF")
            c.fill = PatternFill("solid", fgColor=head_fill)
            c.alignment = Alignment(wrap_text=True, vertical="center",
                                    horizontal="center")
        for i, r in enumerate(body, 2):
            for j, v in enumerate(r, 1):
                c = ws.cell(i, j, v)
                c.font = Font(name=font)
                c.border = Border(top=thin, bottom=thin, left=thin,
                                  right=thin)
                c.alignment = Alignment(vertical="top")
                if header[j - 1] in fill_cols and str(v) in CALL_FILL:
                    c.fill = PatternFill("solid", fgColor=CALL_FILL[str(v)])
                    c.font = Font(name=font, bold=True)
                if j == 1:
                    c.font = Font(name=font, italic=True)
        ws.row_dimensions[1].height = 42
        ws.freeze_panes = "B2"
        for j, h in enumerate(header, 1):
            w = XLSX_WIDTHS.get(h)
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

    ordered_rows = [r for _g, members in grouped(rows) for r in members]
    for title, cols in SHEETS:
        header = [h for h, _c in cols]
        body = [[S.nice(r[c]) if c == "species" else numeric(r[c])
                 for _h, c in cols] for r in ordered_rows]
        sheet(wb, title, header, body, fill_cols={"AGTR2 call"})

    ws = wb.create_sheet("Legend")
    for i, row in enumerate(LEGEND, 1):
        for j, v in enumerate(row, 1):
            c = ws.cell(i, j, v)
            c.font = Font(name=font, bold=(i == 1),
                          color="FFFFFF" if i == 1 else "000000")
            c.alignment = Alignment(wrap_text=True, vertical="top")
            if i == 1:
                c.fill = PatternFill("solid", fgColor=head_fill)
            elif j == 1 and v in CALL_FILL:
                c.fill = PatternFill("solid", fgColor=CALL_FILL[v])
    ws.column_dimensions["A"].width = 20
    ws.column_dimensions["B"].width = 72
    ws.cell(len(LEGEND) + 2, 1, "Note").font = Font(name=font, bold=True)
    c = ws.cell(len(LEGEND) + 3, 1, NOTE)
    c.font = Font(name=font, size=9)
    c.alignment = Alignment(wrap_text=True, vertical="top")
    ws.merge_cells(start_row=len(LEGEND) + 3, start_column=1,
                   end_row=len(LEGEND) + 14, end_column=2)

    wb.save(out)
    return True


def cross_check(rows, toga2_dir):
    """Agreement with the TOGA2 table, printed - never written into the table.

    Both assays ask whether a functional AGTR2 is present. The vocabularies
    differ: this screen says FOUND / DISRUPTED / NOT FOUND, TOGA2 says
    YES / NO. DISRUPTED and NO are the same answer to that question, which is
    why the comparison is made on presence of a FUNCTIONAL gene and not on the
    words. Printed so the number in the manuscript comes from a script.
    """
    path = os.path.join(toga2_dir, "results", "gene_calls_all_assemblies.tsv")
    if not os.path.exists(path):
        return
    with open(path, newline="", encoding="utf-8") as fh:
        tg = [r for r in csv.DictReader(
            (l for l in fh if not l.startswith("#")), delimiter="\t")]
    best = {r["species"].replace(" ", "_"): r for r in tg
            if r["is_best_assembly"].strip().upper() in ("TRUE", "YES", "1")}

    shared = sorted({r["species"] for r in rows} & set(best))
    agree = same_asm = 0
    for sp in shared:
        here_present = next(r["AGTR2 call"] for r in rows
                            if r["species"] == sp) == PRESENT
        there_present = best[sp]["AGTR2_call"].strip().upper() == "YES"
        agree += (here_present == there_present)
        acc_here = next(r["assembly accession"] for r in rows
                        if r["species"] == sp).strip()
        same_asm += acc_here == best[sp]["accession"].strip()

    print()
    print("   cross-check against the TOGA2 table")
    print("      species in both analyses          : %d" % len(shared))
    print("      agree on a functional AGTR2       : %d of %d"
          % (agree, len(shared)))
    print("      identical assembly accession      : %d of %d"
          % (same_asm, len(shared)))
    if agree != len(shared):
        print("      WARNING: the two assays disagree somewhere. Do not "
              "describe them as concordant until this is explained.")


def main():
    ap = argparse.ArgumentParser(
        description="Typeset the tblastn coding screen like the TOGA2 table.")
    ap.add_argument("--results", default=os.path.join(HERE, "results"),
                    help="folder holding TABLE1.tsv")
    ap.add_argument("--out", default=HERE)
    ap.add_argument("--label", default="",
                    help='caption label, e.g. "Table 1"; the filename never '
                         'carries a number')
    ap.add_argument("--style-dir", default=None,
                    help="the TOGA2 folder, if it is not beside this one")
    ap.add_argument("--no-xlsx", action="store_true",
                    help="write only the Word table")
    a = ap.parse_args()

    S = import_style(a.style_dir)
    rows = load(os.path.join(a.results, "TABLE1.tsv"))

    body, n, used = build(S, rows, a.label)
    out = os.path.join(a.out, "AGTR2_coding_calls.docx")
    S.save_docx(out, body)

    tally = {}
    for r in rows:
        tally[r["AGTR2 call"]] = tally.get(r["AGTR2 call"], 0) + 1
    if n != len(rows):
        sys.exit("ERROR: wrote %d rows from %d species - the table is "
                 "incomplete" % (n, len(rows)))

    print("wrote %s" % out)
    print("   %d species, %d columns, US Letter portrait, footnotes %s"
          % (n, len(COLUMNS), ", ".join(used) if used else "none"))
    print("   calls: %s"
          % ", ".join("%s %d" % (CALL[k], tally[k])
                      for k in ("FOUND", "FOUND_DISRUPTED", "NOT_FOUND")
                      if k in tally))
    print("   style imported from %s" % os.path.join(
        os.path.dirname(os.path.abspath(S.__file__)), "MAKE_TABLES.py"))

    if not a.no_xlsx:
        x = os.path.join(a.out, "AGTR2_coding_calls.xlsx")
        if write_xlsx(S, rows, x):
            print("wrote %s" % x)
            print("   sheets: %s, Legend"
                  % ", ".join("%s (%d species)" % (t, len(rows))
                              for t, _c in SHEETS))
            print("   TABLE1_results.xlsx is untouched; it is the deposit "
                  "that MAKE_CSV.py reads.")

    cross_check(rows, os.path.dirname(os.path.abspath(S.__file__)))


if __name__ == "__main__":
    main()
