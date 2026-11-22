# Locus-level synteny screen — NOX5, IL1F10, PPEF2

**Question:** for each gene, is it *where it should be* — between its two neighbours — and where it is
not, is the locus itself intact enough for that absence to mean anything?

`TABLE1.py` asks this of one gene with two hard-coded anchors (AGTR2 between PLS3 and SLC6A14).
`SYNTENY_SCAN.py` asks it of any number of genes, each with its own anchors, reusing the same
gene-finding library, so nothing about the method changes between the AGTR2 analysis and this one.

| Cluster | Anchors and target | Reported in your notes |
|---|---|---|
| 1 | `IL1RN` — **IL1F10** — `[IL36RN]` — `IL37` | absent in 8 rhinolophoids |
| 2 | `SPESP1` — **NOX5** — `GLCE` | fragment in 6 |
| 3 | `NAAA` — **PPEF2** — `USO1` | absent in 4 *Rhinolophus* |
| — | `ACE`, `SELE` on other chromosomes | search controls |

`IL36RN` has no sequence in several of these assemblies, so the right anchor is written
`IL36RN|IL37`: the nearer anchor is used where it is found, and the screen reaches out to `IL37` where
it is not. The pair actually used is reported for every species, so no interval is ever measured
against an anchor that was not found. `IL1RN|PSD4|PAX8` does the same on the other side.

## Running it

```bash
bash run_SYNTENY.sh
```

or directly:

```bash
python SYNTENY_SCAN.py \
  --reference "/path/to/human_or_Rousettus.zip" \
  --genomes   genomes.tsv \
  --out       synteny_results \
  --flanks    "NOX5:SPESP1,GLCE;IL1F10:IL1RN|PSD4|PAX8,IL36RN|IL37;PPEF2:NAAA,USO1" \
  --controls  ACE,SELE \
  --db-dir    /path/to/blast_databases \
  --proteome-db-dir ~/blastdb \
  --threads   8
```

The `--reference` zip must have been downloaded with **Protein (FASTA)** *and* **Annotation features
(GFF)**: it supplies both the query proteins (by gene symbol) and the proteome that identifies every
gene model. Human `GCF_000001405.40` keeps the identification step identical to Table 1 and Figure 5;
point it at *Rousettus aegyptiacus* `GCF_014176215.1` instead to query with bat proteins. Either way
the run log records which protein each query came from. `--baits` supplies any query by hand (a FASTA
whose record names are gene symbols) and overrides the annotation for those genes.

Leave `--flanks` out for a gene and its two immediate annotated protein-coding neighbours are read out
of the GFF instead. Re-running is fast: the tblastn output is cached per query set in
`<out>/raw_tblastn/`.

## `--locations-only`

`run_SYNTENY.sh` ships with `MODE="--locations-only"`: the run writes **what was found and where**,
and calls nothing. No verdicts, no controls summary, no figure.

| File | Contents |
|---|---|
| `SYNTENY_locations.tsv` | one row per gene per assembly — target, every anchor, every control: chromosome, scaffold, start, end, strand, genomic span bp, **predicted aa length**, query aa length, predicted/query %, internal stop codons, exon hits, bits, identity, coverage. Genes not found get a `NOT FOUND` row that still states the query length they were looked for with |
| `SYNTENY_predicted_proteins.faa` | the predicted protein of every target model, header carrying coordinates, aa length, stops, identity and coverage |
| `<GENE>/<GENE>_gene_models.tsv` | *every* model of every query, not just the best one, with its predicted aa length |
| `SYNTENY_run_log.txt` | versions, checksums, the query each gene was searched with, assembly provenance |

Three lengths are reported because they answer different questions: **predicted aa length** is the
residues tblastn actually recovered (stop codons not counted as residues), **query aa length** is the
reference protein the search used, and **genomic span bp** is first to last base of the chained model,
introns included. A short predicted length against a full genomic span means an interrupted gene; a
short span as well means only a piece of it is there.

Blank `MODE` in `run_SYNTENY.sh` to get the verdicts, controls and figure described below as well.
Nothing in the locations table changes when you do — the same models are reported either way.

## Table and figure, from the data files only

Both are generated from `SYNTENY_locations.tsv` by script. No value is typed in, computed by hand, or
edited afterwards, and `VERIFY_LOCUS_TABLE.py` re-derives every cell of the workbook from the TSVs
independently of the script that built it, so a mistake in the builder cannot pass by agreeing with
itself. Run the three in order and the whole chain — assembly → BLAST → TSV → table/figure — is
reproducible on any machine with BLAST+, Python and the public accessions.

```bash
python3 MAKE_LOCUS_TABLE.py --out Locus_maps.xlsx --log synteny_results/SYNTENY_run_log.txt \
    synteny_results/SYNTENY_locations_maxintron1Mb.tsv synteny_results/SYNTENY_locations.tsv

python3 VERIFY_LOCUS_TABLE.py Locus_maps.xlsx \
    synteny_results/SYNTENY_locations_maxintron1Mb.tsv synteny_results/SYNTENY_locations.tsv

python3 MAKE_LOCUS_FIGURE.py --out figures --dpi 600 \
    synteny_results/SYNTENY_locations_maxintron1Mb.tsv synteny_results/SYNTENY_locations.tsv
```

Later input files override earlier ones for the same species and gene, which is how a cluster re-run
with different parameters is folded in; the Provenance sheet records which file each cluster came
from, the exact command, the Python and openpyxl versions, and the md5 of every input and script.

`MAKE_LOCUS_FIGURE.py` draws each locus to scale in kilobases, one panel per cluster, PNG + PDF + SVG
with editable text. Genes are coloured in a fixed categorical order and named in the legend; the
target carries a heavy outline and its predicted protein length. Where the target has no model, the
gap between the two anchors that *were* found is marked `✕` — nothing is ever drawn at a coordinate
that was not measured. A copy further than `--max-gap` kb (default 300) from the rest of the locus is
noted in words at the end of its row rather than drawn, so one distant copy cannot set the scale.

## Verdicts

| Verdict | Meaning |
|---|---|
| `SYNTENIC_PRESENT` | the gene is found between its anchors |
| `PRESENT_OFF_LOCUS` | found, but not inside the anchor interval |
| `FRAGMENT_AT_LOCUS` | only a partial orthologue (< `--min-coverage`), at the locus |
| `FRAGMENT_OFF_LOCUS` | only a partial orthologue, elsewhere |
| `ABSENT_FROM_INTACT_LOCUS` | no orthologue, and the anchor interval is present and readable — the evidence for a real loss |
| `LOCUS_INCOMPLETE` | no orthologue, but the locus cannot be read (anchor missing, anchors on different scaffolds, or an N run longer than `--max-n-run`) — absence of sequence, not evidence of absence of the gene |

A gene model counts as its gene only if its best match in the whole reference proteome is that gene
itself and nothing ties or beats it, so a paralogue cannot be reported as a faint target.

## Output

| File | Contents |
|---|---|
| `SYNTENY_summary.tsv` | one row per species: verdict, call, identity, coverage, stops, anchors used, **chromosome** and coordinates for each gene, plus the controls |
| `SYNTENY_locations.tsv` | **chromosomal locations** — every gene looked for (target, each anchor, each control) in every assembly: chromosome, scaffold, start, end, strand, span, bits, identity, coverage |
| `SYNTENY_controls.txt` | the search controls per assembly, then every verdict and a tally per gene |
| `SYNTENY_summary.png` / `.pdf` | the figure: species × gene, coloured by verdict |
| `SYNTENY_run_log.txt` | versions, checksums, the query each gene was searched with, assembly provenance |
| `<GENE>/<GENE>_locus.tsv` | the locus in detail: anchors found, anchor locations, interval bp, N content, longest N run, whether the gene lies inside |
| `<GENE>/<GENE>_gene_models.tsv` | every chained model of every query, with the gene it really matches — any call can be audited |
| `<GENE>/<GENE>_disruptions.tsv` | every internal stop codon (with the codon read back from the genome) and every reading-frame change |
| `<GENE>/<GENE>_shared_disruptions.txt` | disruptions at the same position in several species — one inactivation in a common ancestor |
| `<GENE>/<GENE>_alignment.fasta` | each species' copy projected onto query coordinates |
| `<GENE>/<GENE>_methods.txt` | Methods text generated from this run's own parameters |

`chromosome` is read from the assembly's own FASTA title; scaffold-level assemblies report
`unplaced scaffold` with the scaffold accession, which is why the scaffold and coordinates are always
given alongside it.

## Self-test

```bash
python test_SYNTENY.py
```

Needs only BLAST+ — no genomes, no internet. Seven synthetic assemblies are planted so the right
answer is known: the gene present between its anchors, absent from an intact locus (with a paralogue
planted that the target query *does* hit and that must be refused), absent behind a 20 kb N run (which
must come out `LOCUS_INCOMPLETE`, not a loss), present on another contig, present with the near anchor
missing (the `|` fall-back), a 40% fragment, and one assembly missing the search control. All of them
passed on this machine.

## A note on `synteny_final.zip`

The per-gene result tables (locus tables, every gene model including those rejected as paralogues, disruption tables, alignments and the run log) are in `synteny_final.zip` rather than as loose files, so the repository could be uploaded in one go. Unzip it beside the scripts and every command in this README works unchanged: they read `synteny_final/SYNTENY_locations.tsv` and the per-gene folders inside it.

