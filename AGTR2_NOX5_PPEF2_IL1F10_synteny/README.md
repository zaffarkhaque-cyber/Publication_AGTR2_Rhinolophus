# Locus-level synteny screen — AGTR2, NOX5, PPEF2, IL1F10 and their neighbours

**Question:** for each gene, is it *where it should be* — between its two neighbours — and where
it is not, is the locus itself intact enough for that absence to mean anything?

`TABLE1.py` asks this of one gene with two hard-coded anchors (AGTR2 between PLS3 and SLC6A14).
`SYNTENY_SCAN.py` asks it of any number of genes, each with its own anchors, reusing the same
gene-finding library, so nothing about the method changes between the AGTR2 analysis and this one.

| Cluster | Anchors and target |
|---|---|
| 1 | `IL1RN` — **IL1F10** — `[IL36RN]` — `IL37` |
| 2 | `SPESP1` — **NOX5** — `GLCE` |
| 3 | `NAAA` — **PPEF2** — `USO1` |
| — | `ACE`, `SELE` on other chromosomes — search controls |

`IL36RN` has no sequence in several of these assemblies, so the right anchor is written
`IL36RN|IL37`: the nearer anchor is used where it is found, and the screen reaches out to `IL37`
where it is not. The pair actually used is reported for every species, so no interval is ever
measured against an anchor that was not found. `IL1RN|PSD4|PAX8` does the same on the other side.

Every number in the figure, the workbook and the tables is written by a script from the search
output. Nothing is typed in. `VERIFY_LOCUS_TABLE.py` re-derives every call independently, without
importing any of the builder's code, and the last run reported **3084 checks, all passed**.

---

## Rebuild everything in one command

```bash
bash run_ALL.sh
```

The genome search is **not** part of that. `SYNTENY_SCAN.py` runs tblastn for 15 proteins against
17 assemblies and takes hours; its complete output is deposited here as `synteny_final.zip`, and
`run_ALL.sh` rebuilds everything downstream of it:

| step | script | output |
|---|---|---|
| 1 | `make_locus_n.py` | `LOCUS_N.tsv` — assembly gap (N) across each of 255 loci |
| 2 | `paralogue_floor.py` | `PARALOGUE_MARGIN.tsv` — each gene against its own paralogues |
| 3 | `run_STATUS_HEATMAP.sh` | `../Gene_Loss_By_Depth_Rhinolophoid_Tree/status_heatmap.{png,pdf,svg}` + its source data |
| 4 | `MAKE_LOCUS_TABLE.py` | `Locus_maps.xlsx` |
| 5 | `VERIFY_LOCUS_TABLE.py` | an independent re-derivation of every cell |
| 6 | `make_evidence_table.py` | `EVIDENCE_TABLE.tsv` — 221 cells, every concern named |
| 7 | `MAKE_METHODS.py` | `MATERIALS_AND_METHODS.md` |
| 8 | — | `RUN_LOG_REANALYSIS.txt` with the exact versions used |

Only step 1 needs the BLAST databases. Without them, `bash run_ALL.sh --skip-gaps` uses the
deposited `LOCUS_N.tsv` and everything else runs from the files in this folder.

To re-run the genome search itself, edit the paths at the top of `run_SYNTENY.sh` and run it.
That is the true end-to-end test, and it is a long job.

### What you need

`python3` with **matplotlib** (the figure) and **openpyxl** (the workbook); `unzip`;
`blastdbcmd` for step 1 only. `run_ALL.sh` prints what it found before doing anything, and
`PYTHON=/path/to/python3 bash run_ALL.sh` picks an interpreter.

> **A BLAST version number does not identify a compatible build.** The databases used here are
> readable by the bioconda build of BLAST 2.17.0 and **not** by NCBI's own 2.17.0 binaries: the
> `.ndb` index is an LMDB file, and the two are linked against LMDB libraries that disagree on
> the page-header layout. If `blastdbcmd` reports `MDB_INVALID` or a memory-map error on a
> database that is demonstrably intact, this is why. Building your own databases from the
> accessions in `genomes.tsv` sidesteps the question, and is the better route.

---

## How a call is made

Each cell is one gene in one genome. Four things decide it, each can fail in its own way, and
each is recorded separately in `EVIDENCE_TABLE.tsv`.

**Is it the gene, or a relative?** A model counts only if its best reciprocal match in the
reference proteome comes back to the query. `PARALOGUE_MARGIN.tsv` adds the quantitative
version: by how much does the gene outscore the best paralogue *at that same locus*. Three of
238 calls have a negative margin and are marked equivocal — most importantly **NOX5 in
*R. ferrumequinum***, where the surviving fragment scores 66 bits against NOX1's 122.

**How much of the protein came back?** At or above `--intact-pct` (60%) the gene is Intact.

**Does a stop codon disable it?** A stop counts only if the sequence around it is recognisably
the protein. Each flank is measured separately against the query and the **worse** of the two
must reach `--min-stop-context-identity` (40%).

> Measuring each flank matters; averaging them does not work. A hit that runs past a splice
> boundary was reading protein up to the boundary and intron after it, so one flank is perfect
> and the other is noise — averaged, 100% and 10% becomes 55% and the stop looks merely
> mediocre. PAX8 residue 188 scored exactly that in *Rousettus*, and the same residue is hit in
> *Macroderma*, *Myotis* and *Rousettus*: three families with fourteen clean species between
> them, which cannot be one ancestral mutation. A genuine mid-exon nonsense mutation has two
> good flanks and survives — AGTR2 residue 346 in *H. larvatus* measures 100% on both sides and
> is still counted.
>
> The threshold is not a round number chosen by eye. Across every surviving stop the worse flank
> is ≤ 30% for nineteen of them and ≥ 43% for the rest; 40 sits in that gap, and the calls are
> identical for every threshold from 40% to 60%.

**Could the assembly read the locus at all?** A low recovery figure over a gappy locus says the
protein is missing from the *table*, not from the *genome*. A coverage-driven Degraded call over
a locus that is ≥ `--max-locus-pct-n` (10%) N is withdrawn and shown as **Undetermined, "gap"**.

> Deliberately narrow. A gap cannot explain away a stop codon, and it cannot undermine a gene
> that was recovered anyway: PPEF2 in *H. armiger* sits on a locus that is **48.9% N** and still
> recovers 70% of the protein, so it stays Intact. Exactly one cell is affected — NAAA in
> *H. armiger*, 36% recovered across a locus that is **34.8% N in a single 3,720 bp run**, where
> every other genome in the panel reads 0.00%.

---

## Reading the result

`../Gene_Loss_By_Depth_Rhinolophoid_Tree/status_heatmap.pdf` is the figure. `EVIDENCE_TABLE.tsv` is what to read beside it: one
row per cell, carrying the call, the gap fraction, the paralogue margin, and a `concerns` column
naming every reason the call should not be taken at face value.

**A blank `concerns` column is a claim** — made explicitly for all 221 cells, not only for the
ones someone thought to question. 12 carry a concern; the other 209 do not, and those include
every AGTR2 and IL1F10 cell.

### On wording

`FINAL_verdicts.tsv` calls NOX5 `PARTIAL_RECOVERY`. It was once called `PSEUDOGENE_REMNANT`, and
that was wrong: the verdict is decided by coverage alone, and coverage cannot show that a gene
has been inactivated. Across the seven rhinolophoid genomes in which NOX5 is fragmentary, **not
one counted stop codon survives scrutiny**. The loss of coding sequence is real and well
evidenced — 1–6 exons and 6–25% recovered, against 12–15 exons and 87–102% in every other bat,
on sequence that is 0.00% N throughout. The inactivating lesion has not been found. Say
*fragmented remnant*, not *pseudogene*.

---

## Reproducibility

**Every output reproduces byte for byte.** Run the pipeline twice over the same inputs with
`SOURCE_DATE_EPOCH` set and all nine outputs — the three image formats, the source-data CSV, the
three evidence tables, the workbook and the Methods — are identical:

```bash
SOURCE_DATE_EPOCH=$(date +%s) bash run_ALL.sh      # the value is recorded in the run log
```

A checksum can therefore show that a result was *reproduced*, not merely that something similar
was produced. Four things had to be fixed to get there, all of them timestamps rather than
content, and all of them silent:

- matplotlib embeds a creation time in PDF and SVG — suppressed.
- matplotlib gives SVG elements randomly generated ids — fixed with `svg.hashsalt`.
- the workbook records its build time in its Provenance sheet and in its document properties —
  both now take `SOURCE_DATE_EPOCH` when it is set, and the real time when it is not.
- openpyxl overwrites `dcterms:modified` from inside `save()`, and each member of the `.xlsx`
  zip carries its own date. `pin_xlsx_time()` rewrites the saved file with one date throughout,
  copying every member byte for byte. Nothing is parsed and no value is read, and the result
  still opens, still holds 18 sheets, and still passes all 3084 verifier checks.

Leave `SOURCE_DATE_EPOCH` unset while working and the workbook and Methods carry the real build
time, as provenance should. Set it to the value in a deposited run log to reproduce that build
exactly. `RUN_LOG_REANALYSIS.txt` records the interpreter, library versions, the BLAST build,
the three parameters, whether the epoch was pinned, and an MD5 for every output.

---

## Files

| | |
|---|---|
| `synteny_final.zip` | the complete genome-search output; the input to everything here |
| `genomes.tsv` | the 17 assemblies, their accessions, and the lineage brackets on the figure |
| `SYNTENY_SCAN.py`, `run_SYNTENY.sh` | the genome search (long; not run by `run_ALL.sh`) |
| `MAKE_LOCUS_TABLE.py` | the call logic, shared by the workbook and the figure |
| `VERIFY_LOCUS_TABLE.py` | re-derives every call **without importing any of the above** |
| `MAKE_STATUS_HEATMAP.py`, `run_STATUS_HEATMAP.sh` | the figure, and the exact command that drew it |
| `make_locus_n.py`, `paralogue_floor.py`, `make_evidence_table.py` | the three evidence tables |
| `MAKE_METHODS.py` | assembles `MATERIALS_AND_METHODS.md` from the run's own records |
| `MAKE_LOCUS_FIGURE.py`, `FIGURE5.py`, `TABLE1.py` | the per-locus maps and the AGTR2 analysis |
| `test_SYNTENY.py`, `test_FIGURE5.py` | self-tests on synthetic data |

`MAKE_METHODS.py` will not invent the parts a person has to write. Where the Methods needs a
judgement it emits `<<WRITE: ...>>` and lists every one at the end of the run, so an unfinished
section cannot be submitted by accident. Three passages are of that kind: why this panel of
assemblies, what the screen can and cannot detect, and where the code lives.

Those three are written in `METHODS_ANSWERS.md`, one per `## key` heading, and read in on every
run. They live in their own file because `MATERIALS_AND_METHODS.md` is overwritten each time the
run is repeated, so a passage typed directly into it would be lost without warning — which is what
the placeholders were there to prevent. Emptying a section, or deleting the file, brings the
placeholder and the end-of-run to-do back rather than dropping the passage silently.
