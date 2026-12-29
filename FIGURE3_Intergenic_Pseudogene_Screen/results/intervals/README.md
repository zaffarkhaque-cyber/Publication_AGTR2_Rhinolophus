# PLS3–SLC6A14 interval sequences

The ten intergenic intervals scanned in the dual-bait search, written out as FASTA so that the
search can be repeated with other tools, or by hand at NCBI or UCSC, without first downloading ten
genome assemblies.

| file | contents |
|---|---|
| `<species>.fna` | one interval per file, ten files |
| `PLS3_SLC6A14_intervals.fna` | the same ten sequences in one file, for a single search |

Each sequence is the interval exactly as the scan read it: plus strand, no whitespace, upper case,
over the coordinates in `../INTERGENIC.tsv`. Ten intervals, 5,634,515 bp in all.

## Three independent checks

**Checksums.** All eleven FASTA files are listed in `../../../RESULTS_MD5.tsv` and are compared by
`VERIFY_RESULTS.py` like every other deposited file. They are subject sequence rather than computed
output, but they are deterministic — the same assembly read over the same coordinates gives the
same bytes — so there is no reason to hold them to a weaker standard. Line endings are normalised
before hashing, so a Windows clone verifies too.

**The self-check, which is the stronger of the two and runs on every extraction.**

`EXTRACT_INTERVALS.py` takes no coordinates of its own. Every scaffold and every start and end is
read from `INTERGENIC.tsv`, and the extraction call is the same one `INTERGENIC.py` makes. Having
written each sequence, the script recomputes its length, its total count of unresolved bases (N)
and its longest run of N directly from the extracted FASTA, and compares all three against the
values `INTERGENIC.py` recorded in `INTERGENIC.tsv` at scan time. Any disagreement is a FAIL and
the script exits non-zero.

A checksum establishes that a file has not changed since it was deposited. The self-check
establishes something a checksum cannot: that the file is the interval the scan actually searched.
The two numbers in `INTERGENIC.tsv` that the Rhinolophus result rests on — interval length and N
content, the latter being what rules out a gene hidden in an assembly gap — are recomputed from the
sequence and must agree, or the script fails.

**The assembly comparison, which is the only one that leaves this directory.**

Both checks above start from the deposited file. Neither returns to the genome, so neither would
catch a wrong coordinate, or a sequence cut from the wrong assembly of a species that has more than
one. `../../VERIFY_INTERVAL_SEQUENCES.py` closes that gap. It reads every scaffold, start and end from
`INTERGENIC.tsv`, opens the NCBI zip named for that species in `../../genomes_local.tsv`, refuses to
read it unless it contains a `*_genomic.fna` carrying the accession the deposit names, cuts the
interval straight out of the scaffold, and compares it with the file here base by base. It also
recomputes length, total N and longest N run from the assembly, and checks that
`PLS3_SLC6A14_intervals.fna` is exactly the ten individual files concatenated. Every interval
matched by md5 (10 of 10), the combined file included.

Sequence is read from inside the zips, so no assembly is unpacked and nothing large is written. The
run takes some time: it streams roughly 11.5 GB of compressed genome. Use `--only <species>` to
check one at a time.

```
python3 VERIFY_INTERVAL_SEQUENCES.py --repo <path to this repository>
```

Running the script prints the md5 of every file, the per-species length, total N and longest N run,
the combined md5 and the self-check result, so the whole table above can be regenerated and
compared against `../../../RESULTS_MD5.tsv` at any time.

## Reproducing them

```
python3 EXTRACT_INTERVALS.py --db-dir <directory holding the BLAST databases>
```

The databases are the ones built by the main pipeline; see `../../README.md`. The script rewrites
this directory and prints the table above. A run that prints `SELF-CHECK PASSED (10 of 10)` has
reproduced the deposit.

## Verifying the search, not just the sequence

`../../VERIFY_INTERVALS.py` re-runs the dual-bait search against these sequences with plain `tblastn`
and its own parser, importing nothing from `INTERGENIC.py`, and compares every score and noise floor
with the deposited `INTERGENIC.tsv`. It is an independent check on the search, where this directory
is an independent check on the sequence.

So the three scripts answer three different questions. `EXTRACT_INTERVALS.py`: is this file the
interval the scan searched? `VERIFY_INTERVAL_SEQUENCES.py`: is it the sequence the assembly actually
holds at those coordinates? `VERIFY_INTERVALS.py`: do the reported scores follow from it?
