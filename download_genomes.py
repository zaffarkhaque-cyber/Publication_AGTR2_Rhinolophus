#!/usr/bin/env python3
"""
download_genomes.py - fetch every assembly the AGTR2 analyses read, by its versioned NCBI accession.

The analyses behind Table 1, Figure 2, Figure 3 and Figure 4 read one genome list,
TABLE1/genomes.tsv (27 assemblies), plus the human reference annotation GCF_000001405.40.
No sequence is redistributed in this repository, so a reader downloads them here:

    python3 download_genomes.py --dest /data/agtr2_genomes

For each accession in the list this writes <dest>/<accession>.zip ('Genome sequences (FASTA)'),
and it writes <dest>/GCF_000001405.40_reference.zip (human RefSeq proteins + GFF annotation).
It then writes genomes_local.tsv beside each folder's genomes.tsv, identical to it except that
the last column points at the downloaded zips, and checks that the list's content checksum
(species, group, expected call, accession) is unchanged - the value every run log records.

Downloads use the NCBI Datasets command-line tool ('datasets') when it is installed, and the
NCBI Datasets v2 REST API otherwise. An existing zip that already holds the right sequence file is
kept, so the command can be re-run after an interruption.

Options:
    --dest DIR          where to put the zips (needs ~50 GB; not a cloud-synced folder)
    --dry-run           print what would be downloaded and written, download nothing
    --force-lists       overwrite an existing genomes_local.tsv
    --only ACC[,ACC]    download only these accessions (testing)

Requires Python 3.8+ and nothing else; 'datasets' is optional.
"""
import argparse
import hashlib
import io
import os
import shutil
import subprocess
import sys
import time
import urllib.request
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
LISTS = [os.path.join(HERE, "TABLE1", "genomes.tsv"),
         os.path.join(HERE, "FIGURE3_Intergenic_Pseudogene_Screen", "genomes.tsv")]
REFERENCE_ACC = "GCF_000001405.40"
API = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/%s/download?%s"


def content_md5(path):
    """Same rule as TABLE1.genome_list_md5: first four columns, comments and blanks dropped."""
    h = hashlib.md5()
    with io.open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if line and not line.startswith("#"):
                h.update(("\t".join(line.split("\t")[:4]) + "\n").encode("utf-8"))
    return h.hexdigest()


def read_accessions(path):
    accs = []
    with io.open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                accs.append(line.rstrip("\n").split("\t")[3])
    return accs


def zip_ok(path, reference):
    """True if the zip opens and holds the file the analyses need."""
    try:
        with zipfile.ZipFile(path) as z:
            names = z.namelist()
    except (OSError, zipfile.BadZipFile):
        return False
    if reference:
        return any(n.endswith("protein.faa") for n in names) and any(n.endswith(".gff") for n in names)
    return any(n.endswith("_genomic.fna") and "cds_from" not in n and "rna_from" not in n for n in names)


def fetch(acc, out, reference):
    tmp = out + ".part"
    if shutil.which("datasets"):
        include = "protein,gff3" if reference else "genome"
        cmd = ["datasets", "download", "genome", "accession", acc, "--include", include,
               "--filename", tmp, "--no-progressbar"]
        r = subprocess.run(cmd)
        if r.returncode != 0:
            raise RuntimeError("datasets failed for %s" % acc)
    else:
        q = ("include_annotation_type=PROT_FASTA&include_annotation_type=GENOME_GFF" if reference
             else "include_annotation_type=GENOME_FASTA")
        req = urllib.request.Request(API % (acc, q), headers={"Accept": "application/zip",
                                                               "User-Agent": "download_genomes.py"})
        with urllib.request.urlopen(req, timeout=600) as resp, open(tmp, "wb") as fh:
            shutil.copyfileobj(resp, fh, 1 << 24)
    os.replace(tmp, out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--dest", required=True)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--force-lists", action="store_true")
    ap.add_argument("--only", default="")
    a = ap.parse_args()

    dest = os.path.abspath(os.path.expanduser(a.dest))
    if any(s in dest for s in ("OneDrive", "Dropbox", "iCloud")):
        sys.exit("ERROR: %s is a cloud-synced folder; BLAST cannot memory-map databases built there." % dest)

    accs = read_accessions(LISTS[0])
    for other in LISTS[1:]:
        if content_md5(other) != content_md5(LISTS[0]):
            sys.exit("ERROR: %s does not list the same assemblies as %s" % (other, LISTS[0]))
    only = set(x for x in a.only.split(",") if x)
    jobs = [(REFERENCE_ACC, os.path.join(dest, REFERENCE_ACC + "_reference.zip"), True)]
    jobs += [(acc, os.path.join(dest, acc + ".zip"), False) for acc in accs]
    if only:
        jobs = [j for j in jobs if j[0] in only]

    print("genome list %s: %d assemblies, content md5 %s" % (os.path.relpath(LISTS[0], HERE), len(accs),
                                                            content_md5(LISTS[0])))
    print("downloader: %s" % ("datasets (%s)" % shutil.which("datasets") if shutil.which("datasets")
                              else "NCBI Datasets v2 REST API"))
    if not a.dry_run:
        os.makedirs(dest, exist_ok=True)

    failed = []
    for i, (acc, out, ref) in enumerate(jobs, 1):
        label = "%s%s" % (acc, " (human reference: proteins + GFF)" if ref else "")
        if os.path.exists(out) and zip_ok(out, ref):
            print("[%d/%d] %s: already present, kept" % (i, len(jobs), label))
            continue
        if a.dry_run:
            print("[%d/%d] %s: would download -> %s" % (i, len(jobs), label, out))
            continue
        print("[%d/%d] %s: downloading" % (i, len(jobs), label), flush=True)
        for attempt in (1, 2, 3):
            try:
                fetch(acc, out, ref)
                if zip_ok(out, ref):
                    break
                raise RuntimeError("downloaded zip lacks the expected sequence file")
            except Exception as e:                                   # noqa: BLE001
                print("    attempt %d failed: %s" % (attempt, e))
                time.sleep(20 * attempt)
        else:
            failed.append(acc)
            continue
        print("    %s, %d bytes" % (out, os.path.getsize(out)))

    with open(os.path.join(dest, "DOWNLOAD_LOG.tsv") if not a.dry_run else os.devnull, "w") as log:
        log.write("accession\tfile\tbytes\n")
        for acc, out, ref in jobs:
            if os.path.exists(out):
                log.write("%s\t%s\t%d\n" % (acc, os.path.basename(out), os.path.getsize(out)))

    for src in LISTS:
        dst = os.path.join(os.path.dirname(src), "genomes_local.tsv")
        if os.path.exists(dst) and not a.force_lists:
            print("kept existing %s (use --force-lists to replace)" % os.path.relpath(dst, HERE))
            continue
        lines = []
        with io.open(src, encoding="utf-8") as fh:
            for line in fh:
                if line.strip() and not line.startswith("#"):
                    f = line.rstrip("\n").split("\t")
                    f = f[:4] + [os.path.join(dest, f[3] + ".zip")]
                    line = "\t".join(f) + "\n"
                lines.append(line)
        if a.dry_run:
            print("would write %s" % os.path.relpath(dst, HERE))
            continue
        with io.open(dst, "w", encoding="utf-8", newline="\n") as fh:
            fh.writelines(lines)
        same = content_md5(dst) == content_md5(src)
        print("wrote %s, content md5 %s %s" % (os.path.relpath(dst, HERE), content_md5(dst),
                                              "(equals genomes.tsv)" if same else "MISMATCH"))
        if not same:
            sys.exit("ERROR: the written list differs from %s in its first four columns" % src)

    print("human reference for --reference: %s" % jobs[0][1] if jobs and jobs[0][2] else "")
    if failed:
        sys.exit("FAILED: %s - re-run the same command to retry" % ", ".join(failed))
    print("Done." if not a.dry_run else "Dry run: nothing downloaded.")


if __name__ == "__main__":
    main()
