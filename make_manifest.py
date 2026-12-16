#!/usr/bin/env python3
"""
make_manifest.py - write MANIFEST.md5 for the top-level package.

WHAT IT COVERS AND WHY THAT IS STATED RATHER THAN ASSUMED

The repository root holds one analysis package; the named analysis directories beside it are
separate packages with their own provenance. A manifest that silently covered some of the root and
none of the rest is how a checksum file comes to be believed and wrong - the previous MANIFEST.md5
listed 79 files while the package held 134, having been written before results/raw/ and the
promoter tables existed, and nothing in the file said so.

So: every file at the top level is listed, recursively, except the named analysis directories, the
repository's own metadata, bytecode, and MANIFEST.md5 itself. The exclusions are printed on every
run and written into the file's header, so what is NOT covered is as visible as what is.

Deterministic: paths sorted, forward slashes, LF endings. The same tree gives the same file, so a
difference in the manifest means a difference in the data.

    python make_manifest.py              write MANIFEST.md5 beside this script
    python make_manifest.py --check      verify every entry; write nothing
"""
import argparse
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "MANIFEST.md5")

# Separate packages, each with its own README and its own provenance. Not covered here.
OTHER_PACKAGES = (
    "AGTR2_NOX5_PPEF2_IL1F10_synteny",
    "NOX5_Fragmentation_IL1F10_PPEF2",
    # Renamed to drop the figure number. Under the old names these two were not matched, so this
    # script walked and hashed both folders instead of skipping them as separate packages.
    "AGTR2_Genomic_Orthology",
    "Promoter_FBP2_AGTR2_Screen",
    "FIGURE3_Intergenic_Pseudogene_Screen",
    "TABLE1",
)
SKIP_DIRS = OTHER_PACKAGES + (".git", "__pycache__", ".ipynb_checkpoints")
SKIP_FILES = ("MANIFEST.md5",)
SKIP_SUFFIX = (".pyc",)


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def walk():
    """Every covered file, as a path relative to HERE, sorted."""
    out = []
    for root, dirs, files in os.walk(HERE):
        rel_root = os.path.relpath(root, HERE)
        if rel_root == ".":
            dirs[:] = [d for d in dirs if d not in SKIP_DIRS]
        else:
            dirs[:] = [d for d in dirs if d not in ("__pycache__", ".ipynb_checkpoints")]
        for f in files:
            if f in SKIP_FILES or f.endswith(SKIP_SUFFIX):
                continue
            p = os.path.join(root, f)
            out.append(os.path.relpath(p, HERE).replace("\\", "/"))
    return sorted(out)


def header():
    return [
        "# MANIFEST.md5 - md5 for every file in the top-level package.",
        "#",
        "# Covers this directory recursively. NOT covered, each being a separate package with its",
        "# own provenance:",
    ] + ["#   %s/" % d for d in OTHER_PACKAGES] + [
        "#",
        "# Also excluded: .git/, __pycache__/, *.pyc, and this file.",
        "# Written by make_manifest.py. Verify with:  python make_manifest.py --check",
        "#",
    ]


def main():
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("--check", action="store_true", help="verify against the existing file")
    a = ap.parse_args()

    files = walk()

    if a.check:
        if not os.path.exists(OUT):
            sys.exit("ERROR: no MANIFEST.md5 to check.")
        recorded = {}
        with open(OUT, encoding="utf-8") as fh:
            for ln in fh:
                ln = ln.strip()
                if not ln or ln.startswith("#"):
                    continue
                s, _, p = ln.partition("  ")
                recorded[p.strip()] = s.strip()

        missing = [f for f in files if f not in recorded]
        extra = [p for p in recorded if p not in files]
        bad = [f for f in files if f in recorded and md5(os.path.join(HERE, f)) != recorded[f]]

        print("  files on disk      : %d" % len(files))
        print("  entries in manifest: %d" % len(recorded))
        for label, items in (("not listed", missing), ("listed but absent", extra),
                             ("CHECKSUM MISMATCH", bad)):
            print("  %-19s: %d" % (label, len(items)))
            for i in items[:20]:
                print("      " + i)
        ok = not (missing or extra or bad)
        print("\n%s" % ("every file is listed and every checksum matches."
                        if ok else "MANIFEST.md5 does not describe this directory."))
        return 0 if ok else 1

    lines = header() + ["%s  %s" % (md5(os.path.join(HERE, f)), f) for f in files]
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print("wrote %s" % OUT)
    print("  %d files covered" % len(files))
    print("  %d directories excluded as separate packages" % len(OTHER_PACKAGES))
    return 0


if __name__ == "__main__":
    sys.exit(main())
