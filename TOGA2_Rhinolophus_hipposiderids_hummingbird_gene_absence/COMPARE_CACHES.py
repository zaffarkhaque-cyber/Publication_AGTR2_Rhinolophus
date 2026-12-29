#!/usr/bin/env python3
"""
COMPARE_CACHES.py - did the fresh download reproduce the original one?

The screen caches the TOGA2 files it downloads.  A cached file could in
principle be stale, truncated by an interrupted download, or left over from
an earlier version of the screen, and nothing in the screen itself would
notice.  The only way to know is to download everything again into a
separate directory and compare.

This compares two cache directories file by file, by md5, and reports:

  identical      same path, same md5 - the download reproduced
  DIFFERENT      same path, different md5 - the published file changed, or
                 one of the two copies is damaged
  only in old    a file the fresh download did not produce
  only in new    a file the old cache did not have

A clean result means the screen's inputs are exactly the bytes the server
publishes, and that a reader who downloads them tomorrow gets what you read.

    python3 COMPARE_CACHES.py --old ~/toga2_screen --new ~/toga2_fresh
"""
import argparse
import hashlib
import os
import sys


def md5(path, chunk=1 << 20):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while True:
            b = fh.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def walk(root):
    """relative path -> absolute path, for every file under root."""
    out = {}
    for base, _dirs, files in os.walk(root):
        for f in files:
            p = os.path.join(base, f)
            out[os.path.relpath(p, root)] = p
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old", default="~/toga2_screen")
    ap.add_argument("--new", default="~/toga2_fresh")
    ap.add_argument("--quiet", action="store_true",
                    help="do not list every identical file")
    a = ap.parse_args()

    old_root = os.path.expanduser(a.old)
    new_root = os.path.expanduser(a.new)
    for r in (old_root, new_root):
        if not os.path.isdir(r):
            sys.exit("not a directory: %s" % r)

    old = walk(old_root)
    new = walk(new_root)

    only_old = sorted(set(old) - set(new))
    only_new = sorted(set(new) - set(old))
    shared = sorted(set(old) & set(new))

    print("old  %s   %d file(s)" % (a.old, len(old)))
    print("new  %s   %d file(s)" % (a.new, len(new)))
    print("")

    same, diff = 0, []
    for rel in shared:
        # listing_*.html is a directory index and is expected to change
        # whenever the server adds an assembly, so it is compared but never
        # counted as a failure.
        h1, h2 = md5(old[rel]), md5(new[rel])
        if h1 == h2:
            same += 1
            if not a.quiet:
                print("  identical  %s" % rel)
        else:
            diff.append((rel, h1, h2, os.path.getsize(old[rel]),
                         os.path.getsize(new[rel])))

    print("")
    print("compared %d shared file(s): %d identical, %d different"
          % (len(shared), same, len(diff)))

    data_diff = [d for d in diff if not os.path.basename(d[0]).startswith(
        "listing_")]
    index_diff = [d for d in diff if os.path.basename(d[0]).startswith(
        "listing_")]

    if index_diff:
        print("")
        print("%d directory-index file(s) differ. These are the server's "
              "listing pages, not data; a difference means the release has "
              "gained or lost an assembly since the first download:"
              % len(index_diff))
        for rel, _h1, _h2, s1, s2 in index_diff:
            print("   %s  %d -> %d bytes" % (rel, s1, s2))

    if data_diff:
        print("")
        print("DATA FILES DIFFER - %d:" % len(data_diff))
        for rel, h1, h2, s1, s2 in data_diff:
            print("   %s" % rel)
            print("      old  %s  %d bytes" % (h1, s1))
            print("      new  %s  %d bytes" % (h2, s2))

    if only_old:
        print("")
        print("only in the old cache (%d):" % len(only_old))
        for rel in only_old[:40]:
            print("   %s" % rel)
        if len(only_old) > 40:
            print("   ... and %d more" % (len(only_old) - 40))

    if only_new:
        print("")
        print("only in the fresh download (%d):" % len(only_new))
        for rel in only_new[:40]:
            print("   %s" % rel)
        if len(only_new) > 40:
            print("   ... and %d more" % (len(only_new) - 40))

    print("")
    if data_diff or only_old:
        print("RESULT: the fresh download did NOT reproduce the old cache.")
        return 1
    print("RESULT: every data file in the old cache was reproduced byte for "
          "byte by a fresh download from the server.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
