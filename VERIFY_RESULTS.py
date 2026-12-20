#!/usr/bin/env python3
"""
VERIFY_RESULTS.py - does a re-run reproduce the deposited results of Table 1, Figure 2,
Figure 3, Figure 4 and Figure 5, byte for byte?

RESULTS_MD5.tsv, deposited beside this script, lists the md5 of every result file those
analyses write that is fully determined by their inputs (tables, controls, generated Methods
text, the sequences searched) and of the figures. Re-run the analyses on a fresh clone
(see REPRODUCE.md), then:

    python3 VERIFY_RESULTS.py                                # compare results/ with RESULTS_MD5.tsv
    python3 VERIFY_RESULTS.py --reference REF.zip            # also check the human reference

Every DATA file must match; any difference is reported and the exit status is 1. A result this
script knows about that the manifest does not list is reported as UNLISTED and also exits 1, as
RESULT: INCOMPLETE - otherwise a whole analysis could be added here and the check would keep
reporting REPRODUCED without ever having looked at it. FIGURE files
are reported but do not fail the check unless --strict-figures is given, because a PNG also
depends on the matplotlib build and the fonts installed (the deposited figures were drawn with
matplotlib 3.11.2; see environment.yml). Run logs and console transcripts are not compared:
they record dates, run times and the machine.

Text files are compared after converting Windows line endings (CRLF) to LF, so a clone made on
Windows with git's line-ending conversion switched on still verifies.

The human reference: NCBI may update the RefSeq annotation of GCF_000001405.40 under the same
accession. With --reference, the protein FASTA inside the zip is checked against the one the
deposited results were computed from (md5, number of proteins and annotation release). If it
differs, a difference in the results is expected and is not a failure of the analysis.

    python3 VERIFY_RESULTS.py --write [--reference REF.zip]  # author only: (re)write RESULTS_MD5.tsv

Requires Python 3.8+ only.
"""
import argparse
import hashlib
import io
import json
import os
import sys
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
MANIFEST = os.path.join(HERE, "RESULTS_MD5.tsv")

FILES = [
    # (path relative to the repository, kind)
    ("TABLE1/results/TABLE1.tsv", "data"),
    ("TABLE1/results/TABLE1_disruptions.tsv", "data"),
    ("TABLE1/results/TABLE1_shared_disruptions.txt", "data"),
    ("TABLE1/results/TABLE1_gene_models.tsv", "data"),
    ("TABLE1/results/TABLE1_alignment.fasta", "data"),
    ("TABLE1/results/TABLE1_controls.txt", "data"),
    ("TABLE1/results/TABLE1_methods.txt", "data"),
    ("TABLE1/results/TABLE1_queries.faa", "data"),
    ("TABLE1/results/TABLE1_stop_codon_map.tsv", "data"),
    ("TABLE1/results/FIGURE2.png", "figure"),
    ("TABLE1/results/TABLE1_stop_codon_map.png", "figure"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/INTERGENIC.tsv", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/INTERGENIC_detection_limit.tsv", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/INTERGENIC_controls.txt", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/INTERGENIC_methods.txt", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/INTERGENIC_queries.faa", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/INTERGENIC_scan.png", "figure"),
    # The ten scanned intervals written out as FASTA by EXTRACT_INTERVALS.py, and the same ten in
    # one file. They are subject sequence rather than computed output, but they are deterministic -
    # the same assembly read over the same coordinates gives the same bytes - so they are verified
    # here like any other deposited file. EXTRACT_INTERVALS_console.txt is deliberately absent: it
    # is a run log, the same class of file as SCREEN_run_log.txt below.
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/intervals/Apus_apus.fna", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/intervals/Aselliscus_stoliczkanus.fna", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/intervals/Calypte_anna.fna", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/intervals/Hipposideros_caffer.fna", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/intervals/Hipposideros_larvatus.fna", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/intervals/Myotis_myotis.fna", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/intervals/Rhinolophus_affinis.fna", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/intervals/Rhinolophus_ferrumequinum.fna", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/intervals/Rhinolophus_hipposideros.fna", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/intervals/Rhinolophus_sinicus.fna", "data"),
    ("FIGURE3_Intergenic_Pseudogene_Screen/results/intervals/PLS3_SLC6A14_intervals.fna", "data"),
    ("AGTR2_Genomic_Orthology/results/ORTHOLOGY.tsv", "data"),
    ("AGTR2_Genomic_Orthology/results/ORTHOLOGY_all_models.tsv", "data"),
    ("AGTR2_Genomic_Orthology/results/ORTHOLOGY_stop_codon_crosscheck.tsv", "data"),
    ("AGTR2_Genomic_Orthology/results/ORTHOLOGY_controls.txt", "data"),
    ("AGTR2_Genomic_Orthology/results/ORTHOLOGY_methods.txt", "data"),
    ("AGTR2_Genomic_Orthology/results/ORTHOLOGY_bait.faa", "data"),
    ("AGTR2_Genomic_Orthology/results/ORTHOLOGY_scan.png", "figure"),
    # Figure 5, the promoter screen. SCREEN_run_log.txt and SCREEN_repeats_log.txt are deliberately
    # absent: the first records the run date and BLAST build, the second the UCSC download times, so
    # neither can reproduce byte for byte and neither carries a result. Everything else this screen
    # writes is fixed by its inputs, the shuffle seed being pinned at 20261215.
    ("Promoter_FBP2_AGTR2_Screen/results/SCREEN.tsv", "data"),
    ("Promoter_FBP2_AGTR2_Screen/results/SCREEN_queries.tsv", "data"),
    ("Promoter_FBP2_AGTR2_Screen/results/SCREEN_hsps.tsv", "data"),
    ("Promoter_FBP2_AGTR2_Screen/results/SCREEN_repeats.tsv", "data"),
    ("Promoter_FBP2_AGTR2_Screen/results/SCREEN_annotated.tsv", "data"),
    ("Promoter_FBP2_AGTR2_Screen/results/SCREEN_controls.txt", "data"),
    ("Promoter_FBP2_AGTR2_Screen/results/SCREEN_methods.txt", "data"),
    ("Promoter_FBP2_AGTR2_Screen/results/PROMOTER_figure.png", "figure"),
]
TEXT_EXT = (".tsv", ".txt", ".faa", ".fasta", ".fna")


def file_md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        data = fh.read()
    if path.endswith(TEXT_EXT):
        data = data.replace(b"\r\n", b"\n")
    h.update(data)
    return h.hexdigest(), len(data)


def reference_facts(zip_path):
    """md5 and protein count of protein.faa inside the reference zip, and its annotation release."""
    facts = {}
    with zipfile.ZipFile(zip_path) as z:
        for n in z.namelist():
            if n.endswith("protein.faa"):
                h, count = hashlib.md5(), 0
                with z.open(n) as fh:
                    for b in iter(lambda: fh.read(1 << 24), b""):
                        h.update(b)
                        count += b.count(b">")
                facts["reference protein.faa md5"] = h.hexdigest()
                facts["reference proteins"] = str(count)
            if n.endswith("assembly_data_report.jsonl"):
                for ln in z.read(n).decode("utf-8").splitlines():
                    d = json.loads(ln)
                    name = (d.get("annotationInfo") or {}).get("name")
                    if name:
                        facts["reference annotation"] = name
    if "reference protein.faa md5" not in facts:
        sys.exit("ERROR: %s holds no protein.faa" % zip_path)
    return facts


def write(a):
    rows = []
    for rel, kind in FILES:
        p = os.path.join(HERE, rel)
        if not os.path.exists(p):
            sys.exit("ERROR: missing %s" % rel)
        m, n = file_md5(p)
        rows.append((rel, kind, m, str(n)))
    if a.reference:
        for k, v in sorted(reference_facts(a.reference).items()):
            rows.append((k, "input", v, "-"))
    else:
        # Carry forward any 'input' rows already recorded. Without this, re-writing the manifest to
        # pick up a new result file would silently delete the human reference's annotation release
        # and md5, which is the one piece of provenance here that cannot be recomputed from the
        # repository: it describes an external download that NCBI may have replaced since.
        kept = []
        if os.path.exists(MANIFEST):
            with io.open(MANIFEST, encoding="utf-8") as fh:
                for line in fh:
                    if line.startswith("#") or line.startswith("path\t") or not line.strip():
                        continue
                    f = line.rstrip("\n").split("\t")
                    if len(f) == 4 and f[1] == "input":
                        kept.append(tuple(f))
        if kept:
            rows.extend(kept)
            print("kept %d 'input' row(s) from the existing manifest; pass --reference to refresh "
                  "them" % len(kept))
    with io.open(MANIFEST, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("# Written by VERIFY_RESULTS.py --write. md5 of each deposited result file (text files with\n"
                 "# CRLF converted to LF). kind: data = must reproduce exactly; figure = depends also on\n"
                 "# matplotlib and fonts; input = the human reference the results were computed from.\n")
        fh.write("path\tkind\tmd5\tbytes\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    print("wrote %s: %d entries" % (os.path.relpath(MANIFEST, HERE), len(rows)))


def check(a):
    if not os.path.exists(MANIFEST):
        sys.exit("ERROR: no RESULTS_MD5.tsv beside this script")
    want = []
    with io.open(MANIFEST, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("path\t") or not line.strip():
                continue
            want.append(line.rstrip("\n").split("\t"))
    # A result this script knows about but the manifest does not list would otherwise be skipped in
    # silence, and the run would report REPRODUCED having never looked at it. That is worse than a
    # mismatch: a mismatch is visible. Treat an unlisted result as a failure and name it, so the
    # manifest cannot fall behind FILES without somebody being told.
    listed = set(w[0] for w in want)
    unlisted = [(rel, kind) for rel, kind in FILES if rel not in listed]
    for rel, kind in unlisted:
        print("UNLISTED %-6s %s  <-- in FILES but not in the manifest; re-run with --write"
              % (kind, rel))
    bad_data, bad_fig, ref_differs = 0, 0, False
    ref = reference_facts(a.reference) if a.reference else None
    for rel, kind, m, _n in want:
        if kind == "input":
            if ref is None:
                continue
            got = ref.get(rel, "-")
            ok = got == m
            ref_differs |= not ok
            print("%-8s %-6s %s: %s%s" % ("MATCH" if ok else "DIFFERS", kind, rel, got,
                                         "" if ok else " (deposited: %s)" % m))
            continue
        p = os.path.join(HERE, rel)
        if not os.path.exists(p):
            print("MISSING  %-6s %s" % (kind, rel))
            bad_data += kind == "data"
            bad_fig += kind == "figure"
            continue
        got, _ = file_md5(p)
        ok = got == m
        print("%-8s %-6s %s" % ("MATCH" if ok else "DIFFERS", kind, rel))
        if not ok:
            bad_data += kind == "data"
            bad_fig += kind == "figure"
    n_data = sum(1 for w in want if w[1] == "data")
    n_fig = sum(1 for w in want if w[1] == "figure")
    print("\ndata files reproduced:   %d of %d" % (n_data - bad_data, n_data))
    print("figure files reproduced: %d of %d%s" % (n_fig - bad_fig, n_fig,
                                                   "" if not bad_fig else
                                                   " (a figure can differ with another matplotlib build or fonts)"))
    if unlisted:
        print("results not covered by the manifest: %d (listed above as UNLISTED)" % len(unlisted))
    if ref_differs:
        print("NOTE: the human reference differs from the one used for the deposited results; "
              "differences in the results can follow from that.")
    if unlisted:
        print("RESULT: INCOMPLETE - the manifest does not cover every deposited result")
        sys.exit(1)
    if bad_data or (a.strict_figures and bad_fig):
        print("RESULT: NOT REPRODUCED")
        sys.exit(1)
    print("RESULT: REPRODUCED")


def main():
    ap = argparse.ArgumentParser(description="Compare re-run results with the deposited checksums.")
    ap.add_argument("--write", action="store_true", help="author only: write RESULTS_MD5.tsv")
    ap.add_argument("--reference", help="the human reference zip (GCF_000001405.40) used for the run")
    ap.add_argument("--strict-figures", action="store_true", help="fail on a figure difference too")
    a = ap.parse_args()
    write(a) if a.write else check(a)


if __name__ == "__main__":
    main()
