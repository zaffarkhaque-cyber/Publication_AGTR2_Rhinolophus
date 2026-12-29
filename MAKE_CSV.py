#!/usr/bin/env python3
"""
MAKE_CSV.py

Proceedings B requires deposited data as comma-separated values, and each
worksheet of a workbook as its own file:

    "Data files should be saved as comma-separated variable (.csv) files.
     For data in EXCEL spreadsheets, each worksheet of data should also be
     saved as a separate .csv file."

This writes a .csv beside every tracked .tsv, and one .csv per worksheet
beside every tracked .xlsx.  The .tsv and .xlsx files stay exactly as they
are: they remain the source, the .csv is a derived view, and nothing is ever
edited by hand.  Re-running regenerates the .csv from the source, so there is
only ever one place a number comes from.

What it refuses to do
  - overwrite a .tsv or .xlsx
  - write anywhere outside this repository
  - write a .csv it cannot read back and match against the source
  - write a workbook cell that holds a formula with no cached value
    (Excel stores the last computed value; a workbook written by a script and
     never opened can carry a formula with nothing cached, and that silently
     becomes an empty cell.  It stops instead.)

Usage
    python3 MAKE_CSV.py                 # dry run: say what would be written
    python3 MAKE_CSV.py --write         # write them, and write CSV_MD5.tsv
    python3 MAKE_CSV.py --check         # verify the deposited .csv, write nothing
    python3 MAKE_CSV.py --write --skip 'Promoter*'    # repeatable

VERIFY_RESULTS.py does not cover these files.  It walks a hard-coded list of
result files and knows nothing about .csv, so running it with --write will not
pick them up.  Instead --write records every .csv in CSV_MD5.tsv beside this
script, and --check re-derives each one from its source and compares both the
rows and the recorded md5, so a .csv that has been edited by hand is caught.
"""

import argparse
import csv
import fnmatch
import hashlib
import os
import re
import subprocess
import sys

# Neither manifest is converted to .csv.  A manifest records the md5 of every
# .csv in the deposit, so converting it would create a file derived from a
# source that records that file: --write would leave the .csv one line behind
# its own source every time, and --check could never pass.  RESULTS_MD5.tsv
# was excluded from the start; CSV_MD5.tsv was not, because it was untracked
# when this list was written and only came into the sweep once it was
# committed.  Neither is research data - they are bookkeeping, and the files
# they describe are deposited in full.
ALWAYS_SKIP = ["RESULTS_MD5.tsv", "CSV_MD5.tsv", "CSV_MD5.csv"]


def repo_root():
    here = os.path.dirname(os.path.abspath(__file__))
    try:
        out = subprocess.run(["git", "-C", here, "rev-parse", "--show-toplevel"],
                             capture_output=True, text=True, check=True)
    except (OSError, subprocess.CalledProcessError):
        sys.exit("not a git repository: %s" % here)
    return out.stdout.strip()


def tracked(root, pattern):
    out = subprocess.run(["git", "-C", root, "ls-files", pattern],
                         capture_output=True, text=True, check=True)
    return [p for p in out.stdout.splitlines() if p]


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def safe_sheet(name):
    """A worksheet name has to survive being part of a filename."""
    s = re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("_")
    return s or "sheet"


def read_tsv(path):
    """Rows exactly as the file holds them.  No padding, no re-typing."""
    with open(path, encoding="utf-8", newline="") as fh:
        text = fh.read()
    lines = text.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    return [ln.rstrip("\r").split("\t") for ln in lines]


def read_xlsx(path):
    """[(sheet title, rows)].  Stops on a formula with no cached value."""
    try:
        import openpyxl
    except ImportError:
        sys.exit("openpyxl is needed to read %s.\n"
                 "Run this in the shell where you ran the analyses, or:\n"
                 "    python3 -m pip install openpyxl" % path)

    vals = openpyxl.load_workbook(path, read_only=True, data_only=True)
    raws = openpyxl.load_workbook(path, read_only=True, data_only=False)
    out = []
    for title in vals.sheetnames:
        wsv, wsr = vals[title], raws[title]
        rows = []
        for rv, rr in zip(wsv.iter_rows(values_only=True),
                          wsr.iter_rows(values_only=True)):
            cells = []
            for v, r in zip(rv, rr):
                if v is None and isinstance(r, str) and r.startswith("="):
                    sys.exit(
                        "%s, sheet %r: a formula (%s) has no cached value.\n"
                        "Open the workbook in Excel once, save it, and run "
                        "this again.  Writing it now would deposit an empty "
                        "cell where a number belongs." % (path, title, r))
                cells.append("" if v is None else str(v))
            while cells and cells[-1] == "":      # drop trailing blank cells
                cells.pop()
            rows.append(cells)
        while rows and not rows[-1]:              # drop trailing blank rows
            rows.pop()
        out.append((title, rows))
    vals.close()
    raws.close()
    return out


def write_csv(path, rows):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        csv.writer(fh, lineterminator="\n").writerows(rows)


def read_back(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return [r for r in csv.reader(fh)]


def same(a, b):
    """Compare field by field, ignoring only trailing empty fields."""
    def trim(row):
        row = list(row)
        while row and row[-1] == "":
            row.pop()
        return row
    if len(a) != len(b):
        return False
    return all(trim(x) == trim(y) for x, y in zip(a, b))


MANIFEST = "CSV_MD5.tsv"


def write_manifest(root, records):
    path = os.path.join(root, MANIFEST)
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("# Written by MAKE_CSV.py --write. Every .csv in this "
                 "deposit, the file it was derived\n")
        fh.write("# from, and its md5. The source is authoritative; the .csv "
                 "is regenerated from it.\n")
        fh.write("# Re-check with: python3 MAKE_CSV.py --check\n")
        fh.write("csv\tsource\trows\tcols\tmd5\tbytes\n")
        for orel, srel, rows, cols, digest, size in records:
            fh.write("%s\t%s\t%d\t%d\t%s\t%d\n"
                     % (orel, srel, rows, cols, digest, size))
    return path


def read_manifest(root):
    path = os.path.join(root, MANIFEST)
    if not os.path.exists(path):
        return None
    out = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("csv\t"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 6:
                out[p[0]] = (p[1], p[4], int(p[5]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true",
                    help="actually write the .csv files and CSV_MD5.tsv")
    ap.add_argument("--check", action="store_true",
                    help="verify the deposited .csv against their sources "
                         "and against CSV_MD5.tsv; write nothing")
    ap.add_argument("--skip", action="append", default=[],
                    help="glob of repo-relative paths to leave alone")
    a = ap.parse_args()
    if a.write and a.check:
        sys.exit("--write and --check do different things; pick one")

    root = repo_root()
    skips = ALWAYS_SKIP + a.skip

    jobs = []     # (source rel, output rel, rows, note)
    ragged = []

    for rel in tracked(root, "*.tsv"):
        if any(fnmatch.fnmatch(rel, s) for s in skips):
            continue
        src = os.path.join(root, rel)
        rows = read_tsv(src)
        widths = {len(r) for r in rows}
        if len(widths) > 1:
            ragged.append((rel, sorted(widths)))
        jobs.append((rel, rel[:-4] + ".csv", rows, ""))

    for rel in tracked(root, "*.xlsx"):
        if any(fnmatch.fnmatch(rel, s) for s in skips):
            continue
        src = os.path.join(root, rel)
        sheets = read_xlsx(src)
        stem = rel[:-5]
        for title, rows in sheets:
            if not rows:
                print("  note: %s sheet %r is empty, skipped" % (rel, title))
                continue
            suffix = "" if len(sheets) == 1 else "." + safe_sheet(title)
            jobs.append((rel, stem + suffix + ".csv", rows,
                         "sheet %r" % title))

    # nothing may land on a source file, or outside the repository
    sources = set(tracked(root, "*.tsv")) | set(tracked(root, "*.xlsx"))
    for srel, orel, _rows, _n in jobs:
        if orel in sources:
            sys.exit("refusing: %s would overwrite the source file %s"
                     % (srel, orel))
        full = os.path.abspath(os.path.join(root, orel))
        if not full.startswith(os.path.abspath(root) + os.sep):
            sys.exit("refusing to write outside the repository: %s" % full)

    print("%-62s %6s %5s  %s" % ("output", "rows", "cols", "from"))
    print("-" * 104)
    for srel, orel, rows, note in jobs:
        cols = max((len(r) for r in rows), default=0)
        print("%-62s %6d %5d  %s %s" % (orel, len(rows), cols, srel, note))
    print("-" * 104)
    print("%d file(s)" % len(jobs))

    if ragged:
        print()
        print("rows of unequal width (left exactly as the source has them):")
        for rel, widths in ragged:
            print("   %-60s widths %s" % (rel, widths))

    if a.check:
        print()
        recorded = read_manifest(root)
        if recorded is None:
            sys.exit("no %s beside this script; run --write first" % MANIFEST)
        bad = 0
        seen = set()
        for srel, orel, rows, _n in jobs:
            seen.add(orel)
            full = os.path.join(root, orel)
            if not os.path.exists(full):
                print("MISSING   %s" % orel)
                bad += 1
                continue
            if not same(rows, read_back(full)):
                print("DIFFERS   %s  <-- does not match %s" % (orel, srel))
                bad += 1
                continue
            if orel not in recorded:
                print("UNLISTED  %s  <-- not in %s" % (orel, MANIFEST))
                bad += 1
                continue
            if md5(full) != recorded[orel][1]:
                print("MD5       %s  <-- differs from %s" % (orel, MANIFEST))
                bad += 1
                continue
            print("MATCH     %s" % orel)
        for orel in sorted(set(recorded) - seen):
            print("ORPHAN    %s  <-- in %s but nothing generates it now"
                  % (orel, MANIFEST))
            bad += 1
        print()
        print("%d of %d file(s) match their source and their recorded md5"
              % (len(jobs) - bad, len(jobs)))
        if bad:
            print("RESULT: FAILED")
            return 1
        print("RESULT: REPRODUCED")
        return 0

    if not a.write:
        print()
        print("dry run.  Re-run with --write to create these files.")
        return 0

    print()
    written = 0
    records = []
    for srel, orel, rows, _n in jobs:
        full = os.path.join(root, orel)
        os.makedirs(os.path.dirname(full), exist_ok=True)
        write_csv(full, rows)
        if not same(rows, read_back(full)):
            sys.exit("wrote %s but reading it back did not reproduce the "
                     "source rows; nothing further written" % orel)
        digest = md5(full)
        records.append((orel, srel, len(rows),
                        max((len(r) for r in rows), default=0),
                        digest, os.path.getsize(full)))
        written += 1
        print("  %s  %s" % (digest, orel))

    mpath = write_manifest(root, records)
    print()
    print("%d file(s) written, every one read back and matched field by field."
          % written)
    print("recorded in %s" % os.path.relpath(mpath, root))
    print()
    print("Re-check at any time with: python3 MAKE_CSV.py --check")
    print("VERIFY_RESULTS.py does not cover .csv files and is unaffected.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
