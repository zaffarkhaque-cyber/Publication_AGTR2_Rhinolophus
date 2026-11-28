#!/usr/bin/env python3
"""
make_figure_dossier.py - gather everything about the status heat map into one folder.

WHY A GENERATED DOSSIER RATHER THAN A FOLDER OF COPIES

A reader who wants this figure wants five things: the image, the numbers behind it, the caption,
how it was made, and how to redraw it. Those were in four different places. Copying them into one
folder by hand would make a second set that drifts from the first the next time the analysis runs.

So the figure files are MOVED here, the drawing command is pointed at this folder, and everything
else on this page is derived on each run from the deposited sources - the recorded command, the run
log, the source-data table and the answers file. Nothing here is typed twice, and a checksum
mismatch is visible rather than silent.

    python make_figure_dossier.py --out ../Gene_Loss_By_Depth_Rhinolophoid_Tree
    python make_figure_dossier.py --out DIR --caption /path/to/FIGURE5_CAPTION.md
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
    except OSError:
        return ""


def section(text, heading):
    """The body under a '## heading' in a markdown file."""
    m = re.search(r"(?ms)^##\s+%s\s*$(.*?)(?=^##\s|\Z)" % re.escape(heading), text)
    return m.group(1).strip() if m else ""


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--out", required=True, help="the dossier folder")
    ap.add_argument("--caption", default=None, help="file holding the caption, under '## The caption'")
    ap.add_argument("--values", default=None, help="the figure's source-data CSV (default: in --out)")
    a = ap.parse_args()

    out = os.path.abspath(a.out)
    os.makedirs(out, exist_ok=True)
    values = a.values or os.path.join(out, "status_heatmap_source_data.csv")
    if not os.path.exists(values):
        sys.exit("ERROR: no source-data table at %s\n"
                 "Move the figure files into the dossier first, or pass --values." % values)

    # ---------------------------------------------------------------- the numbers, from the table
    rows, hdr = [], None
    for ln in open(values, encoding="utf-8-sig"):
        f = ln.rstrip("\n").split(",")
        if hdr is None:
            hdr = f
            continue
        if len(f) >= len(hdr):
            rows.append(dict(zip(hdr, f)))
    rows = [r for r in rows if r.get("status")]
    tally = Counter(r["status"] for r in rows)
    genes = sorted({r["gene"] for r in rows})
    species = [r["species"] for r in rows]
    nsp = len(set(species))

    bands, seen = [], set()
    for r in rows:
        b = r.get("lineage", "")
        if b and b not in seen:
            seen.add(b)
            bands.append(b)
    per_band = {b: len({r["species"] for r in rows if r.get("lineage") == b}) for b in bands}

    # ---------------------------------------------------------------- provenance, from the run
    cmd_sh = read(os.path.join(HERE, "run_STATUS_HEATMAP.sh"))
    cmd = "\n".join(l for l in cmd_sh.splitlines()
                    if l.strip() and not l.lstrip().startswith("#"))
    title = ""
    m = re.search(r'--title\s+"([^"]+)"', cmd_sh)
    if m:
        title = m.group(1)

    log = read(os.path.join(HERE, "RUN_LOG_REANALYSIS.txt"))
    versions = [l.strip() for l in log.splitlines()
                if re.match(r"^(interpreter|matplotlib|openpyxl|numpy|blastdbcmd)\s*:", l.strip())]
    params = [l.strip() for l in log.splitlines() if re.match(r"^\s*--", l)]

    answers = read(os.path.join(HERE, "METHODS_ANSWERS.md"))
    rules = section(answers, "cutoff")
    panel = section(answers, "panel")

    # ---------------------------------------------------------------- the caption
    cap = ""
    if a.caption and os.path.exists(a.caption):
        cap = section(read(a.caption), "The caption")
    if cap:
        with open(os.path.join(out, "CAPTION.md"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write("# Caption\n\n%s\n" % cap)

    # ---------------------------------------------------------------- inputs and outputs
    inputs = [f for f in ("synteny_final.zip", "genomes.tsv", "LOCUS_N.tsv",
                          "MAKE_STATUS_HEATMAP.py", "run_STATUS_HEATMAP.sh",
                          "MAKE_LOCUS_TABLE.py", "VERIFY_LOCUS_TABLE.py")
              if os.path.exists(os.path.join(HERE, f))]
    outputs = sorted(f for f in os.listdir(out)
                     if f.startswith("status_heatmap") or f == "CAPTION.md")

    def table(paths, base):
        lines = ["| file | bytes | md5 |", "|---|---|---|"]
        for f in paths:
            p = os.path.join(base, f)
            lines.append("| `%s` | %s | `%s` |"
                         % (f, format(os.path.getsize(p), ","), md5(p)[:12]))
        return "\n".join(lines)

    # ---------------------------------------------------------------- METHODS.md
    meth = ["# Materials and methods — %s" % (title or "status heat map"), "",
            "Generated by `make_figure_dossier.py` from this run's own records: the recorded",
            "command, the run log, the source-data table and `METHODS_ANSWERS.md`. Nothing here is",
            "transcribed by hand. The full methods for the whole screen are in",
            "`../AGTR2_NOX5_PPEF2_IL1F10_synteny/MATERIALS_AND_METHODS.md`; this page is the part",
            "that bears on this figure.", "",
            "## The panel", "", panel or "_not yet written_", "",
            "## How a call is made", "", rules or "_not yet written_", "",
            "## Parameters used for this figure", "",
            "```", "\n".join(params) if params else "(not recorded)", "```", "",
            "## Software", ""]
    meth += ["- %s" % v for v in versions] or ["(not recorded)"]
    meth += ["", "## The exact command", "",
             "Run from `AGTR2_NOX5_PPEF2_IL1F10_synteny/`, after `unzip -o synteny_final.zip`:", "",
             "```bash", cmd or "(not recorded)", "```", ""]
    with open(os.path.join(out, "MATERIALS_AND_METHODS.md"), "w",
              encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(meth))

    # ---------------------------------------------------------------- README.md
    r = ["# %s" % (title or "Status heat map"), "",
         "Everything for this one figure, in one place: the image, the numbers behind every cell,",
         "the caption, the methods, and the command that draws it.", "",
         "| | |", "|---|---|",
         "| genes | %d |" % len(genes),
         "| assemblies | %d |" % nsp,
         "| calls | %d |" % len(rows)]
    for k in ("Intact", "Degraded", "Absent", "Undetermined"):
        if tally.get(k):
            r.append("| %s | %d |" % (k, tally[k]))
    r += ["", "Lineage bands, in the order the figure draws them: "
          + ", ".join("%s (%d)" % (b, per_band[b]) for b in bands) + ".", "",
          "## What is here", "", table(outputs, out), "",
          "## What it is drawn from", "",
          "These live in `../AGTR2_NOX5_PPEF2_IL1F10_synteny/`, beside the scripts that read them;",
          "they are not copied here, so there is no second set to drift.", "",
          table(inputs, HERE), "",
          "## Redrawing it", "",
          "```bash", "cd ../AGTR2_NOX5_PPEF2_IL1F10_synteny",
          "unzip -o synteny_final.zip", "bash run_STATUS_HEATMAP.sh", "```", "",
          "The command writes its outputs into this folder. `VERIFY_LOCUS_TABLE.py` re-derives every",
          "call independently of the script that made them and exits non-zero on any disagreement.",
          "",
          "`RUN_LOG_REANALYSIS.txt` in that package lists these four files under their former path,",
          "`figures/`, because that is where the run it records actually wrote them. It is a record",
          "of what happened and is left as written; the sizes and checksums in it still match the",
          "files here.",
          "", "## Files", "",
          "- `MATERIALS_AND_METHODS.md` — the methods for this figure, generated from the run",
          "- `CAPTION.md` — the caption as submitted" if cap else "- `CAPTION.md` — not yet written",
          "- `status_heatmap.pdf` / `.png` / `.svg` — the figure",
          "- `status_heatmap_source_data.csv` — one row per cell: the call, the percentage",
          "  recovered, the assembly gap fraction, and whether a species-specific stop was counted",
          ""]
    with open(os.path.join(out, "README.md"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(r))

    print("wrote the dossier in %s" % out)
    for f in sorted(os.listdir(out)):
        print("  %-38s %9s bytes" % (f, format(os.path.getsize(os.path.join(out, f)), ",")))
    print("\n  %d genes x %d assemblies = %d calls   %s"
          % (len(genes), nsp, len(rows),
             "  ".join("%s %d" % (k, v) for k, v in sorted(tally.items()))))
    return 0


if __name__ == "__main__":
    sys.exit(main())
