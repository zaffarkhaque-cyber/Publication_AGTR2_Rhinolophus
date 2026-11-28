#!/usr/bin/env python3
"""
make_figure_dossier.py - gather everything about one figure into one folder.

WHY A GENERATED DOSSIER RATHER THAN A FOLDER OF COPIES

A reader who wants a figure wants five things: the image, the numbers behind it, the caption, how
it was made, and how to redraw it. Those live in different places. Copying them into one folder by
hand makes a second set that drifts from the first the next time the analysis runs.

So the figure files are MOVED into the folder, the drawing command is pointed at it, and everything
else on the page is derived on each run from the deposited sources. Nothing is typed twice, and a
checksum mismatch is visible rather than silent.

    python make_figure_dossier.py --out ../Gene_Loss_By_Depth_Rhinolophoid_Tree \\
        --title "Gene loss by depth in the rhinolophoid tree" \\
        --command run_STATUS_HEATMAP.sh \\
        --values status_heatmap_source_data.csv \\
        --inputs synteny_final.zip,genomes.tsv,LOCUS_N.tsv,MAKE_STATUS_HEATMAP.py \\
        --caption /path/to/CAPTION_SOURCE.md --redraw "bash run_STATUS_HEATMAP.sh"

--values is optional: without it the page carries no tally, because there would be nothing to count
it from. --command is optional: without it the page says plainly that no command is recorded,
rather than inventing one.
"""
import argparse
import hashlib
import os
import re
import sys
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read(path):
    try:
        with open(path, encoding="utf-8-sig") as fh:
            return fh.read()
    except (OSError, TypeError):
        return ""


def section(text, heading):
    m = re.search(r"(?ms)^##\s+%s\s*$(.*?)(?=^##\s|\Z)" % re.escape(heading), text)
    return m.group(1).strip() if m else ""


def table(paths, base):
    lines = ["| file | bytes | md5 |", "|---|---|---|"]
    for f in paths:
        p = os.path.join(base, f)
        if os.path.exists(p):
            lines.append("| `%s` | %s | `%s` |"
                         % (f, format(os.path.getsize(p), ","), md5(p)[:12]))
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--out", required=True)
    ap.add_argument("--title", required=True)
    ap.add_argument("--pkg", default=HERE, help="where the code and inputs live")
    ap.add_argument("--command", default=None, help="the recorded command script, inside --pkg")
    ap.add_argument("--values", default=None, help="source-data table, inside --out")
    ap.add_argument("--inputs", default="", help="comma-separated, inside --pkg")
    ap.add_argument("--caption", default=None, help="file with the caption under '## The caption'")
    ap.add_argument("--note", default=None, help="markdown file appended verbatim to the README")
    ap.add_argument("--redraw", default=None, help="the command a reader should run")
    a = ap.parse_args()

    out, pkg = os.path.abspath(a.out), os.path.abspath(a.pkg)
    os.makedirs(out, exist_ok=True)
    rel = os.path.relpath(pkg, out).replace("\\", "/")

    # ---------------------------------------------------------------- the tally, if there is one
    tally, genes, nsp, nrows, bands, per_band = Counter(), [], 0, 0, [], {}
    if a.values:
        vp = os.path.join(out, a.values)
        if not os.path.exists(vp):
            sys.exit("ERROR: no source-data table at %s" % vp)
        rows, hdr = [], None
        for ln in open(vp, encoding="utf-8-sig"):
            f = ln.rstrip("\n").split(",")
            if hdr is None:
                hdr = f
                continue
            if len(f) >= len(hdr):
                rows.append(dict(zip(hdr, f)))
        rows = [r for r in rows if r.get("status")]
        tally = Counter(r["status"] for r in rows)
        genes = sorted({r["gene"] for r in rows})
        nsp = len({r["species"] for r in rows})
        nrows = len(rows)
        seen = set()
        for r in rows:
            b = r.get("lineage", "")
            if b and b not in seen:
                seen.add(b)
                bands.append(b)
        per_band = {b: len({r["species"] for r in rows if r.get("lineage") == b}) for b in bands}

    # ---------------------------------------------------------------- provenance
    cmd_sh = read(os.path.join(pkg, a.command)) if a.command else ""
    cmd = "\n".join(l for l in cmd_sh.splitlines()
                    if l.strip() and not l.lstrip().startswith("#"))
    log = read(os.path.join(pkg, "RUN_LOG_REANALYSIS.txt"))
    versions = [l.strip() for l in log.splitlines()
                if re.match(r"^(interpreter|matplotlib|openpyxl|numpy|blastdbcmd)\s*:", l.strip())]
    params = [l.strip() for l in log.splitlines() if re.match(r"^\s*--", l)]
    answers = read(os.path.join(pkg, "METHODS_ANSWERS.md"))
    rules, panel = section(answers, "cutoff"), section(answers, "panel")

    cap = section(read(a.caption), "The caption") if a.caption else ""
    if cap:
        with open(os.path.join(out, "CAPTION.md"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write("# Caption\n\n%s\n" % cap)

    inputs = [f for f in a.inputs.split(",") if f and os.path.exists(os.path.join(pkg, f))]
    # README.md is left out of its own table. A file cannot state its own size and checksum: this
    # script writes the table and then overwrites README.md, so any figure it printed for itself
    # describes the version it has just replaced. On a first run the file does not exist and the
    # problem is invisible; on every regeneration it silently reports stale numbers, which is
    # exactly what it did here - 3,130 bytes for a README that had become 5,917. MANIFEST.md5 at
    # the repository root checksums it, after this script has finished, and that figure is right.
    outputs = sorted(f for f in os.listdir(out)
                     if not f.startswith(".") and f != "README.md")

    # ---------------------------------------------------------------- METHODS.md
    m = ["# Materials and methods — %s" % a.title, "",
         "Generated by `make_figure_dossier.py` from this run's own records. Nothing here is",
         "transcribed by hand. The methods for the whole screen are in",
         "`%s/MATERIALS_AND_METHODS.md`; this page is the part that bears on this figure." % rel,
         ""]
    if panel:
        m += ["## The panel", "", panel, ""]
    if rules:
        m += ["## How a call is made", "", rules, ""]
    if params:
        m += ["## Parameters recorded for this run", "", "```", "\n".join(params), "```", ""]
    if versions:
        m += ["## Software", ""] + ["- %s" % v for v in versions] + [""]
    if cmd:
        m += ["## The exact command", "",
              "Run from `%s/`, after `unzip -o synteny_final.zip`:" % rel, "",
              "```bash", cmd, "```", ""]
    else:
        m += ["## The command", "",
              "No command for this figure is recorded in the repository. See README.md.", ""]
    with open(os.path.join(out, "MATERIALS_AND_METHODS.md"), "w",
              encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(m))

    # ---------------------------------------------------------------- README.md
    r = ["# %s" % a.title, "",
         "Everything for this one figure, in one place: the image, the numbers behind it, the",
         "caption where there is one, the methods, and how it was drawn.", ""]
    if nrows:
        r += ["| | |", "|---|---|",
              "| genes | %d |" % len(genes),
              "| assemblies | %d |" % nsp,
              "| calls | %d |" % nrows]
        for k in ("Intact", "Degraded", "Absent", "Undetermined"):
            if tally.get(k):
                r.append("| %s | %d |" % (k, tally[k]))
        if bands:
            r += ["", "Lineage bands, in the order the figure draws them: "
                  + ", ".join("%s (%d)" % (b, per_band[b]) for b in bands) + "."]
        r.append("")
    r += ["## What is here", "", table(outputs, out), ""]
    if inputs:
        r += ["## What it is drawn from", "",
              "These live in `%s/`, beside the scripts that read them; they are not copied here,"
              % rel, "so there is no second set to drift.", "", table(inputs, pkg), ""]
    if a.redraw:
        r += ["## Redrawing it", "", "```bash", "cd %s" % rel, a.redraw, "```", ""]
    note = read(a.note) if a.note else ""
    if note:
        r += [note.strip(), ""]
    with open(os.path.join(out, "README.md"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(r))

    print("wrote the dossier in %s" % out)
    for f in sorted(os.listdir(out)):
        print("  %-38s %9s bytes" % (f, format(os.path.getsize(os.path.join(out, f)), ",")))
    if nrows:
        print("\n  %d genes x %d assemblies = %d calls   %s"
              % (len(genes), nsp, nrows,
                 "  ".join("%s %d" % (k, v) for k, v in sorted(tally.items()))))
    return 0


if __name__ == "__main__":
    sys.exit(main())
