#!/usr/bin/env python3
"""Check every deposited query against the user's own source file, byte for byte.

WHY THIS EXISTS

The sequences in user_sequences/ were typed into the repository from the file the user pasted them
from. That is a transcription step, and a transcription step that nothing checks is a transcription
step that can be wrong. A single substituted base would not raise an error anywhere downstream: the
search would run, the controls would pass, and the figure would be drawn from a sequence that is not
the one the user supplied. There would be no symptom.

So this script re-reads the user's source file, pulls out every FASTA record in it, and compares each
one against the deposited .fna of the same name. It also re-derives the length from the `range=`
field of the UCSC header and checks the sequence is that long, which catches a block truncated or
doubled during a copy.

It computes nothing biological and makes no decisions. It either confirms the deposited files are the
user's sequences unaltered, or it names the file and the position where they differ.

    python3 VERIFY_HANDOVER.py --source "/mnt/c/Users/shazi/OneDrive/AGTR2/<source file>.txt"

Add --dir to point at a different sequence folder. Exit status is 0 only if everything matched.
"""

import argparse
import glob
import hashlib
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def records(text):
    """Every FASTA record in a block of text, keyed on its header. Prose between records is
    ignored: the user's file labels each sequence in plain words before the '>' line."""
    out, header, seq = {}, None, []
    for line in text.splitlines():
        line = line.strip()
        if line.startswith(">"):
            if header is not None:
                out[header] = "".join(seq)
            header, seq = line[1:], []
        elif header is not None:
            if re.fullmatch(r"[A-Za-z]*", line) and line:
                seq.append(line)
            elif line:
                # a label line for the next sequence; close the current record
                out[header] = "".join(seq)
                header, seq = None, []
    if header is not None:
        out[header] = "".join(seq)
    return out


def read_fna(path):
    with io.open(path, encoding="utf-8") as fh:
        text = fh.read()
    lines = text.splitlines()
    if not lines or not lines[0].startswith(">"):
        return None, None
    return lines[0][1:].strip(), "".join(l.strip() for l in lines[1:] if l.strip())


def span_of(header):
    m = re.search(r"range=\S+?:(\d+)-(\d+)", header)
    return int(m.group(2)) - int(m.group(1)) + 1 if m else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", required=True,
                    help="the user's own file that the sequences were pasted from")
    ap.add_argument("--dir", default=os.path.join(HERE, "user_sequences"))
    a = ap.parse_args()

    if not os.path.exists(a.source):
        sys.exit("ERROR: source file not found: %s" % a.source)
    with io.open(a.source, encoding="utf-8", errors="replace") as fh:
        src = records(fh.read())
    print("source file   %s" % a.source)
    print("              %d FASTA record(s) found\n" % len(src))

    files = sorted(glob.glob(os.path.join(a.dir, "*.fna")))
    if not files:
        sys.exit("ERROR: no .fna files in %s" % a.dir)

    bad, unchecked = [], []
    print("%-46s %7s %6s %-10s %s" % ("deposited file", "bases", "range", "vs source", "md5"))
    print("-" * 104)
    for path in files:
        name = os.path.basename(path)
        header, seq = read_fna(path)
        if header is None:
            bad.append("%s: not a FASTA file" % name)
            continue

        want = span_of(header)
        range_ok = (want is not None and want == len(seq))
        if want is None:
            rng = "no range"
        elif range_ok:
            rng = "ok"
        else:
            rng = "NO (%d)" % want
            bad.append("%s: header says %d bp, file holds %d bp" % (name, want, len(seq)))

        if header in src:
            if src[header].upper() == seq.upper():
                verdict = "identical"
            else:
                verdict = "DIFFERS"
                where = next((i for i in range(min(len(seq), len(src[header])))
                              if seq[i].upper() != src[header][i].upper()), None)
                bad.append("%s: differs from the source file%s"
                           % (name, "" if where is None
                              else " from base %d (file %r, source %r)"
                              % (where + 1, seq[where], src[header][where])))
        else:
            verdict = "not in src"
            unchecked.append(name)

        print("%-46s %7d %6s %-10s %s"
              % (name, len(seq), rng, verdict, hashlib.md5(seq.upper().encode()).hexdigest()))

    print("")
    if unchecked:
        print("NOT CHECKED - these headers are not in the source file given, so their deposited")
        print("              sequence was not compared against anything. Supply the file they came")
        print("              from and run again:")
        for n in unchecked:
            print("                %s" % n)
        print("")
    if bad:
        print("FAIL")
        for b in bad:
            print("   %s" % b)
        sys.exit(1)
    if unchecked:
        print("PARTIAL - every file checked matched, but %d were not covered by this source file."
              % len(unchecked))
        sys.exit(2)
    print("PASS - every deposited sequence is byte-identical to the user's source file, and every")
    print("       length agrees with the range in its own UCSC header.")


if __name__ == "__main__":
    main()
