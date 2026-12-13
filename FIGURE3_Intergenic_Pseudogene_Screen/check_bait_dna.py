#!/usr/bin/env python3
"""check_bait_dna.py - validate AGTR2 bait coding DNA and compare its translation with a protein FASTA.
Usage: python check_bait_dna.py BAIT_DNA.fna [my_baits.faa]
Reads only; writes nothing."""
import hashlib
import sys

CODE = dict(zip(
    [a + b + c for a in "TCAG" for b in "TCAG" for c in "TCAG"],
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))


def read_fasta(path):
    recs, name = {}, None
    for ln in open(path, encoding="utf-8"):
        ln = ln.strip()
        if ln.startswith(">"):
            name = ln[1:].split()[0]
            if name in recs:
                sys.exit("ERROR: duplicate record %s in %s" % (name, path))
            recs[name] = [ln[1:], ""]
        elif name and ln:
            recs[name][1] += ln.upper().replace(" ", "")
    if not recs:
        sys.exit("ERROR: no FASTA records in %s" % path)
    return recs


def md5(s):
    return hashlib.md5(s.encode()).hexdigest()


def main():
    if len(sys.argv) not in (2, 3):
        sys.exit(__doc__)
    dna = read_fasta(sys.argv[1])
    prot = read_fasta(sys.argv[2]) if len(sys.argv) == 3 else {}
    bad_any = False
    for name, (header, s) in dna.items():
        print("=" * 70)
        print("record   :", header)
        print("length   : %d nt" % len(s))
        print("DNA md5  :", md5(s))
        problems = []
        odd = sorted(set(s) - set("ACGT"))
        if odd:
            problems.append("non-ACGT characters: %s" % "".join(odd))
        if len(s) % 3:
            problems.append("length %d is not a multiple of 3" % len(s))
        if not s.startswith("ATG"):
            problems.append("does not start with ATG (starts %s)" % s[:3])
        codons = [s[i:i + 3] for i in range(0, len(s) - len(s) % 3, 3)]
        aa = "".join(CODE.get(c, "X") for c in codons)
        if not aa.endswith("*"):
            problems.append("does not end with a stop codon (last codon %s)" % (codons[-1] if codons else "-"))
        internal = [i + 1 for i, a in enumerate(aa[:-1]) if a == "*"]
        if internal:
            problems.append("internal stop codon(s) at residue %s" % ", ".join(map(str, internal)))
        protein = aa[:-1] if aa.endswith("*") else aa
        print("protein  : %d aa, md5 %s" % (len(protein), md5(protein)))
        if name in prot:
            ref = prot[name][1]
            diffs = [(i + 1, r, p) for i, (r, p) in enumerate(zip(ref, protein)) if r != p]
            print("vs %s : %d aa in my_baits.faa" % (name, len(ref)))
            if len(ref) != len(protein):
                problems.append("length differs from my_baits.faa (%d vs %d aa)" % (len(protein), len(ref)))
            for pos, r, p in diffs:
                print("   residue %4d  my_baits.faa %s  ->  translated %s" % (pos, r, p))
            if not diffs and len(ref) == len(protein):
                print("   IDENTICAL to my_baits.faa")
        elif prot:
            problems.append("no record named %s in the protein FASTA" % name)
        print("RESULT   :", "PASS" if not problems else "FAIL")
        for p in problems:
            print("   -", p)
        bad_any |= bool(problems)
    sys.exit(1 if bad_any else 0)


if __name__ == "__main__":
    main()
