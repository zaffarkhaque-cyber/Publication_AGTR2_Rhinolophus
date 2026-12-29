#!/usr/bin/env python3
"""
VERIFY_INTERVAL_SEQUENCES.py - re-cut every deposited PLS3-SLC6A14 interval from
the assembly it was taken from and compare it with the deposited FASTA, base by base.

Why this exists, when two checks already run over these files:

  EXTRACT_INTERVALS.py re-derives each interval's length, total N and longest N run
  from the written FASTA and compares them with the values INTERGENIC.py recorded at
  scan time. That proves the deposited file is self-consistent with the scan.

  VERIFY_INTERVALS.py re-runs the dual-bait search against the deposited sequences
  with an independent parser. That proves the scores follow from the sequences.

  Neither one goes back to the genome. If a wrong coordinate had been written, or a
  file had been assembled from the wrong assembly of a species that has more than
  one, both checks would still pass. This script closes that gap: it reads the
  coordinates out of the deposited INTERGENIC.tsv, opens the NCBI zip named in
  genomes_local.tsv, confirms the zip really holds the accession the deposit names,
  cuts the interval straight out of the scaffold, and compares.

Nothing here imports from the analysis code. Sequence is read directly from inside
the zips, so no assembly is unpacked and nothing large is written.

Usage:
  python3 VERIFY_INTERVAL_SEQUENCES.py --repo /mnt/c/Users/shazi/repos/Publication_AGTR2_Rhinolophus

  --only Hipposideros_larvatus     check one species
  --fna  SPECIES=/path/file.fna    read this species from a plain FASTA instead of
                                   its zip (useful where a genome is already unpacked)
  --out  DIR                       where the report is written
                                   (default ~/interval_verification)

Exit status is 0 only if every interval checked matched exactly.
"""
import argparse
import hashlib
import io
import os
import re
import sys
import zipfile

F3 = "FIGURE3_Intergenic_Pseudogene_Screen"


def die(msg):
    sys.exit("ERROR: %s" % msg)


def read_intervals(repo):
    """The ten rows of INTERGENIC.tsv: the deposit is the only source of coordinates."""
    path = os.path.join(repo, F3, "results", "INTERGENIC.tsv")
    if not os.path.exists(path):
        die("not found: %s" % path)
    rows = []
    with open(path) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(head):
                continue
            r = dict(zip(head, f))
            rows.append({
                "species": r["species"],
                "accession": r["assembly accession"],
                "scaffold": r["scaffold"],
                "start": int(r["interval start"]),
                "end": int(r["interval end"]),
                "bp": int(r["interval bp"]),
                "n": int(r["N in interval"]),
                "run": int(r["longest N run"]),
            })
    return rows


def read_genome_paths(repo):
    """species -> path of the NCBI zip, from the run's own genome list."""
    path = os.path.join(repo, F3, "genomes_local.tsv")
    if not os.path.exists(path):
        die("not found: %s" % path)
    out = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            f = [x for x in f if x != ""]
            if len(f) >= 5:
                out[f[0]] = (f[3], f[4])
            elif len(f) >= 2:
                out[f[0]] = (f[-2], f[-1])
    return out


def open_assembly_stream(zip_path, accession):
    """
    Return (text stream, member name) for the genomic FASTA inside an NCBI zip.
    The member is required to carry the accession the deposit names, so a zip
    holding a different assembly of the same species cannot be read by mistake.
    """
    zf = zipfile.ZipFile(zip_path)
    names = [n for n in zf.namelist() if n.endswith("_genomic.fna")]
    if not names:
        die("no *_genomic.fna inside %s" % zip_path)
    exact = [n for n in names if accession in os.path.basename(n)]
    if not exact:
        die("zip %s holds %s, but the deposit names %s. Refusing to read it."
            % (zip_path, ", ".join(os.path.basename(n) for n in names), accession))
    member = exact[0]
    return io.TextIOWrapper(zf.open(member), encoding="ascii"), member


def read_scaffold(stream, want):
    """Pull one scaffold out of a FASTA stream. The deposit writes CM063105 where
    the assembly writes CM063105.1, so the version suffix is ignored."""
    parts, grabbing, seen = [], False, 0
    for line in stream:
        if line.startswith(">"):
            name = line[1:].split()[0]
            seen += 1
            if grabbing:
                break          # the wanted scaffold has ended; stop reading
            grabbing = (name == want or name.split(".")[0] == want)
            continue
        if grabbing:
            parts.append(line.strip())
    return "".join(parts).upper(), seen


def deposited_sequence(repo, species):
    path = os.path.join(repo, F3, "results", "intervals", "%s.fna" % species)
    if not os.path.exists(path):
        return None, None, path
    with open(path) as fh:
        header = fh.readline().strip()
        seq = "".join(l.strip() for l in fh).upper()
    return header, seq, path


def longest_n_run(s):
    runs = re.findall(r"N+", s)
    return max((len(r) for r in runs), default=0)


def md5(s):
    return hashlib.md5(s.encode()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True)
    ap.add_argument("--out", default="~/interval_verification")
    ap.add_argument("--only", default=None)
    ap.add_argument("--fna", action="append", default=[],
                    help="SPECIES=/path/to/assembly.fna")
    a = ap.parse_args()

    out_dir = os.path.expanduser(a.out)
    os.makedirs(out_dir, exist_ok=True)

    override = {}
    for item in a.fna:
        if "=" not in item:
            die("--fna wants SPECIES=/path, got %r" % item)
        k, v = item.split("=", 1)
        override[k] = v

    rows = read_intervals(a.repo)
    paths = read_genome_paths(a.repo)
    if a.only:
        rows = [r for r in rows if r["species"] == a.only]
        if not rows:
            die("no interval row for %r" % a.only)

    print("=" * 78)
    print("RE-CUTTING %d DEPOSITED INTERVAL(S) FROM THEIR ASSEMBLIES" % len(rows))
    print("=" * 78)
    print("Coordinates come from INTERGENIC.tsv. Assemblies come from genomes_local.tsv.")
    print("Each zip must carry the accession the deposit names or it is not read.\n")

    report = []
    failures = 0
    checked = 0

    for r in rows:
        sp = r["species"]
        print("-" * 78)
        print("%s   %s   %s:%s-%s   %s bp"
              % (sp, r["accession"], r["scaffold"], format(r["start"], ","),
                 format(r["end"], ","), format(r["bp"], ",")))

        header, dep, dep_path = deposited_sequence(a.repo, sp)
        if dep is None:
            print("  SKIP  no deposited FASTA at %s" % dep_path)
            report.append((sp, r["accession"], "NO DEPOSIT", "", "", ""))
            failures += 1
            continue

        try:
            if sp in override:
                src = override[sp]
                if r["accession"] not in os.path.basename(src):
                    print("  NOTE  %s does not carry %s in its name"
                          % (os.path.basename(src), r["accession"]))
                stream, member = open(src), os.path.basename(src)
            else:
                acc, zip_path = paths.get(sp, (None, None))
                if zip_path is None:
                    print("  SKIP  %s is not in genomes_local.tsv" % sp)
                    report.append((sp, r["accession"], "NO GENOME PATH", "", "", ""))
                    failures += 1
                    continue
                if acc != r["accession"]:
                    print("  NOTE  genome list says %s, deposit says %s" % (acc, r["accession"]))
                if not os.path.exists(zip_path):
                    print("  SKIP  missing assembly: %s" % zip_path)
                    report.append((sp, r["accession"], "ASSEMBLY MISSING", "", "", ""))
                    failures += 1
                    continue
                stream, member = open_assembly_stream(zip_path, r["accession"])
            print("  source  %s" % member)
        except SystemExit:
            raise
        except Exception as e:
            print("  SKIP  could not open the assembly: %s" % e)
            report.append((sp, r["accession"], "OPEN FAILED", "", "", ""))
            failures += 1
            continue

        with stream:
            chrom, nseen = read_scaffold(stream, r["scaffold"].split(".")[0])
        if not chrom:
            print("  FAIL  scaffold %s not found (%d records read)" % (r["scaffold"], nseen))
            report.append((sp, r["accession"], "SCAFFOLD NOT FOUND", "", "", ""))
            failures += 1
            continue
        print("  scaffold %s   %s bp" % (r["scaffold"], format(len(chrom), ",")))

        if r["end"] > len(chrom):
            print("  FAIL  interval end %s is past the end of the scaffold"
                  % format(r["end"], ","))
            report.append((sp, r["accession"], "COORDINATE PAST END", "", "", ""))
            failures += 1
            continue

        cut = chrom[r["start"] - 1:r["end"]]          # 1-based inclusive, as deposited
        checked += 1

        m_dep, m_cut = md5(dep), md5(cut)
        same = (cut == dep)
        got_bp, got_n, got_run = len(cut), cut.count("N"), longest_n_run(cut)

        print("  deposited %s bp   md5 %s" % (format(len(dep), ","), m_dep))
        print("  re-cut    %s bp   md5 %s" % (format(got_bp, ","), m_cut))
        agree = same and got_bp == r["bp"] and got_n == r["n"] and got_run == r["run"]
        if not same and got_bp == len(dep):
            bad = sum(1 for i in range(got_bp) if cut[i] != dep[i])
            print("  mismatching bases %s" % format(bad, ","))
        for label, said, got in (("bp", r["bp"], got_bp),
                                 ("N", r["n"], got_n),
                                 ("longest N run", r["run"], got_run)):
            if said != got:
                print("  MISMATCH %s: deposit %s, assembly %s" % (label, said, got))
        print("  RESULT  %s" % ("MATCH" if agree else "*** MISMATCH ***"))
        if not agree:
            failures += 1
        report.append((sp, r["accession"], "MATCH" if agree else "MISMATCH",
                       str(got_bp), str(got_n), m_cut))

        del chrom, cut

    # the combined file must be exactly the ten individual files, in the deposited order
    print("-" * 78)
    comb = os.path.join(a.repo, F3, "results", "intervals", "PLS3_SLC6A14_intervals.fna")
    if os.path.exists(comb) and not a.only:
        with open(comb) as fh:
            comb_txt = fh.read()
        rebuilt = []
        for r in rows:
            p = os.path.join(a.repo, F3, "results", "intervals", "%s.fna" % r["species"])
            if os.path.exists(p):
                rebuilt.append(open(p).read())
        joined = "".join(rebuilt)
        ok = (comb_txt == joined)
        print("combined file  %s" % os.path.basename(comb))
        print("  md5 deposited  %s" % md5(comb_txt))
        print("  md5 rebuilt    %s" % md5(joined))
        print("  RESULT  %s" % ("MATCH - it is exactly the ten files concatenated"
                                if ok else "*** DIFFERENT from the ten files concatenated ***"))
        if not ok:
            failures += 1
    else:
        print("combined file not checked")

    rep_path = os.path.join(out_dir, "INTERVAL_SEQUENCE_VERIFICATION.tsv")
    with open(rep_path, "w") as fh:
        fh.write("species\taccession\tresult\tbp\tN\tmd5 of re-cut sequence\n")
        for row in report:
            fh.write("\t".join(row) + "\n")

    print()
    print("=" * 78)
    print("intervals re-cut and compared: %d of %d" % (checked, len(rows)))
    print("OVERALL: %s" % ("PASS - every interval checked is the sequence at its "
                           "deposited coordinates" if failures == 0
                           else "*** %d PROBLEM(S) - see above ***" % failures))
    print("=" * 78)
    print("report written to %s" % rep_path)
    sys.exit(0 if failures == 0 else 1)


if __name__ == "__main__":
    main()
