# Loss of *AGTR2* in rhinolophoid bats and hummingbirds

Code and data for the whole-genome searches behind the figures and tables in this work. No assembly
sequence is redistributed: every genome is identified by its NCBI accession and downloaded by the
reader.

## Summary of the study

*AGTR2* encodes the angiotensin II type 2 receptor. This repository holds five independent genomic
searches asking whether that gene is present, disrupted or absent in bat and bird genomes, with
particular attention to the horseshoe bats (*Rhinolophus*), the leaf-nosed bats (Hipposideridae)
and the hummingbirds (Trochilidae). Four searches are sequence searches run here from the assembly
sequence; the fifth reads published whole-genome-alignment annotations and is independent of the
other four in both method and evidence.

The searches agree that *AGTR2* is absent in *Rhinolophus* and in hummingbirds, and that in
hipposiderids a recognisable but disrupted remnant survives at the ancestral locus. The flanking
genes *PLS3* and *SLC6A14*, the paralogue *AGTR1*, and *ACE2*, *FBP1* and *FBP2* are carried through
the same searches as positive controls and as context.

These are genomic analyses. They measure gene loss. They contain no expression data, no challenge
experiment and no measured phenotype, so any physiological consequence of these losses is a
hypothesis the results make worth testing, not a finding reported here.

## What the searches found

| search | assemblies | directory |
|---|---|---|
| the *AGTR2* locus, read for stop codons and frameshifts | 27 | `TABLE1/` |
| the PLS3–SLC6A14 intergenic interval, for remnants | 10 | `FIGURE3_Intergenic_Pseudogene_Screen/` |
| the whole genome, for an *AGTR2* orthologue anywhere | 16 | `AGTR2_Genomic_Orthology/` |
| the proximal upstream regions of *AGTR2*, *FBP2* and *ACE2* | 16 | `Promoter_FBP2_AGTR2_Screen/` |
| published TOGA2 gene-loss calls for seven genes | 73 | `TOGA2_Rhinolophus_hipposiderids_hummingbird_gene_absence/` |

The *AGTR2* call for every species in the main table is the one in `TABLE1/`, which is the only
sequence search that reads stop codons. It calls *AGTR2* absent in all four *Rhinolophus*
assemblies and in the hummingbirds, disrupted in all four hipposiderids, and intact in the
remaining sixteen.

Those are not analyses agreeing by coincidence. The genome-wide screen asks whether an *AGTR2*
orthologue survives anywhere in the assembly rather than only at its ancestral locus, and the
intergenic scan asks whether the interval between the flanking genes is real sequence rather than a
run of ambiguous bases. An absence reported here has had both of those asked of it. The TOGA2
screen then asks the same question by a different route entirely, described below.

The hipposiderid disruption rests on **shared** inactivating mutations.
`TABLE1/results/TABLE1_stop_codon_map.tsv` records three stop codons carried at the same residue by
three hipposiderid species, together with further events shared by two. A mutation shared across
species was present in their common ancestor, which is what distinguishes a pseudogene from an
assembly artefact or a recent private lesion.

## The TOGA2 screen, and what it is not

`TOGA2_Rhinolophus_hipposiderids_hummingbird_gene_absence/` reads the published TOGA2 release
(Malovichko *et al.*, bioRxiv 2026.06.30.735536;
<https://genome.senckenberg.de/download/TOGA2/TOGA2/>). TOGA2 projects reference transcripts onto a query
genome through whole-genome alignment chains, so its calls do not depend on the tblastn and
reciprocal-best-hit reasoning the other four searches use. That is why it is here: it is a
cross-check by an independent method, on a far larger set of assemblies.

**TOGA2 was not run in this work.** The scripts in that directory read files downloaded from the
release and nothing else. No alignment chain was computed here.

Every call in that directory is TOGA2's own gene-level verdict, taken from the `GENE` lines of each
assembly's `loss_summary.tsv`. Per-transcript statuses are also kept, and the best of them in the
precedence order FI > I > PI > UL > L > PG > PM > M > N is recorded as an independent cross-check;
it agrees with the gene-level verdict for all 511 gene-by-assembly values. Bats are projections
from human hg38 and birds from chicken galGal7; the reference is named on every row.

TOGA2's `L` means a functional copy was not found. It does not by itself distinguish a pseudogene
from a deletion. That distinction is made here by whether a **projection** exists at all: a
projection record means TOGA2 located a copy, so the locus holds something; no projection record
means it located nothing. `L` is the only status TOGA2 defines as evidence of loss: `M` carries,
in TOGA2's words, "no evidence for gene loss", and `UL` is explicitly insufficient to conclude
loss. Neither is reported here as a loss.

## Where each figure's source lives

Every figure and table in the manuscript has its script and its input in this repository.

Directories and files are named for their content, not for a figure number, so that a change in the
manuscript's figure order never makes a name wrong. This table is the one place that maps them.

| manuscript | file | drawn or written by | reads |
|---|---|---|---|
| Table 1 | `TABLE1/results/TABLE1.tsv` | `TABLE1.py` | the 27-assembly AGTR2 screen (query: human AGTR2) |
| Figure 2 | `TABLE1/results/FIGURE2.*` | `MAKE_FIGURE2.py` | `TABLE1_disruptions.tsv`, checked against `TABLE1.tsv` |
| Figure 3 | `FIGURE3_Intergenic_Pseudogene_Screen/results/INTERGENIC_scan.*` | `INTERGENIC.py` | the PLS3–SLC6A14 intervals (baits: *M. lucifugus*, *A. apus* AGTR2) |
| Figure 4 | `AGTR2_Genomic_Orthology/results/ORTHOLOGY_scan.*` | `ORTHOLOGY.py` | the whole-genome orthology screen (bait: *M. lucifugus* AGTR2) |
| Figure 5 | `Promoter_FBP2_AGTR2_Screen/results/PROMOTER_figure.*` | `make_screen_figure.py` | `results/SCREEN_annotated.tsv` |
| TOGA2 table | `TOGA2_.../TOGA2_gene_calls.xlsx` | `MAKE_TABLES.py` | `results/gene_calls.tsv` |
| not numbered | `Chiroptera_Tree/results/SPECIES_TREE.*` | `SPECIES_TREE.py` | `TAXONOMY.tsv`, checked against `TABLE1.tsv` |

`TABLE1/results/TABLE1_stop_codon_map.*` is a diagnostic view of the same records as Figure 2, not a
manuscript figure. Table 1, the intergenic screen and the orthology screen all import the one
`TABLE1/TABLE1.py` and read the one genome list, `TABLE1/genomes.tsv`; each run log records that
list's md5, and the three are identical.

Figure 1 is an expression plot taken from the GTEx portal and is not produced here. The manuscript's
Discussion carries an unnumbered schematic that is not a figure of this work and is deposited
nowhere in this repository.

## The classification tree

`Chiroptera_Tree/` is a deposit of its own. It belongs to no figure's package, reads nothing from
one, and nothing in the searches reads it back. It holds the classification of the 20 bat species
examined here, supplied with this deposit as `TAXONOMY.tsv`, and the script that draws it.

It is not a phylogeny. No tree was inferred, no branch length is drawn, no node is dated and no
character matrix was used. Nothing in that directory is evidence about how these bats are related.
It is an index to the study's species, set out in the familiar nesting.

Its tips are checked against `TABLE1/results/TABLE1.tsv` in both directions before anything is
drawn, and any disagreement stops the script: a bat examined in this study cannot be left off the
tree, a species never examined cannot appear on it, and a `group` value that `TABLE1.tsv` grows
later cannot be classed as a non-bat by silence.

## What is in this repository

```
TABLE1/                                 the 27-assembly AGTR2 screen (Table 1, Figure 2)
FIGURE3_Intergenic_Pseudogene_Screen/   the PLS3-SLC6A14 intergenic remnant scan (Figure 3)
AGTR2_Genomic_Orthology/                the whole-genome AGTR2 orthology screen (Figure 4)
Promoter_FBP2_AGTR2_Screen/             the AGTR2/FBP2/ACE2 upstream screen (Figure 5)
TOGA2_Rhinolophus_hipposiderids_hummingbird_gene_absence/
                                        the TOGA2 cross-check across 73 assemblies
Chiroptera_Tree/                        the classification of the bat genomes examined

reproduce_AGTR2.sh      re-runs every sequence analysis from the accessions alone
download_genomes.py     fetches each assembly by accession
VERIFY_RESULTS.py       compares every deposited result file with RESULTS_MD5.tsv
CONSISTENCY_AUDIT.py    checks that the analyses say the same thing about the same locus
MAKE_CSV.py             regenerates the .csv views of every .tsv and .xlsx, and checks them
RESULTS_MD5.tsv         md5 of every deposited result file
CSV_MD5.tsv             md5 of every deposited .csv, with the file it was derived from
environment.yml         the pinned environment
REPRODUCE.md            how to run it
```

Every top-level file is part of the reproduction kit, and every directory is one analysis. Each
analysis directory carries its own README describing its inputs, its outputs and its single run
command, so any one figure can be rebuilt without running the others.

## File formats

Every data table is deposited three ways where applicable, and they carry the same values:

- **`.tsv`** — the file the analysis script wrote. This is the source.
- **`.csv`** — a comma-separated view of the same table, written by `MAKE_CSV.py`.
- **`.xlsx`** — a formatted workbook, where one exists. Each worksheet is also deposited as its own
  `.csv`, named `<workbook>.<sheet>.csv`.

The `.csv` files are derived, never edited by hand. `MAKE_CSV.py --check` re-derives all 41 of them
from their sources and compares both the rows and the md5 recorded in `CSV_MD5.tsv`; a `.csv` that
has been altered is reported. Where a source row is ragged — comment lines beginning `#`, or BLAST
hit-table headers — the row is written out as the source has it and reported rather than padded.

Text encoding is UTF-8 throughout. Coordinates in TOGA2-derived files follow BED convention
(0-based, half-open); coordinates in the tblastn-derived files are 1-based inclusive, as BLAST
reports them. Missing values are empty fields, not `NA` or `0`.

## What the columns mean

Units: `bp` = base pairs; `bits` = BLAST bit score; `E` = BLAST expect value; `%` = percent;
counts are integers. Genomic locations are written `scaffold:start-end(strand)`.

### Vocabulary

**`AGTR2 call`** (`TABLE1/`, `AGTR2_Genomic_Orthology/`) — `FOUND` an intact open reading frame was
recovered; `DISRUPTED` a recognisable copy carrying internal stop codons or frameshifts;
`NOT FOUND` no copy recovered anywhere in the assembly at the search thresholds.

**TOGA2 status** (`TOGA2_.../`) — no call is derived from it. The tables and the workbook print
TOGA2's own status code unchanged, so there is no vocabulary of ours between the reader and the
source. Six codes occur in this data set; each is defined in
`TOGA2_gene_calls.Legend.csv` by quoting Malovichko *et al.* verbatim:

| code | TOGA2's name |
|---|---|
| FI | Fully Intact |
| I | Intact |
| PI | Partially Intact |
| UL | Uncertain Loss |
| L | Lost |
| M | Missing |

`PG` (ParaloGous), `PP` (Processed Pseudogene) and `N` (Undefined) are TOGA2 categories that never
occur here, so the deposited legend does not define them; the legend is generated from the codes
actually present, and `MAKE_TABLES.py` stops rather than print a code it cannot define from the
source paper. `PM` is not a TOGA2 category at all — it was retired after TOGA1 — and survives only
inside the transcript-precedence list above, where it can never match.

### `TABLE1/results/TABLE1.tsv` — one row per assembly, 21 columns

`species`, `assembly accession` (NCBI), `group` (the taxonomic set the species was screened in),
`AGTR2 call`. Then the recovered model: `AGTR2 location`, `AGTR2 coverage` (fraction of the query
recovered), `AGTR2 identity %`, `AGTR2 internal stop codons` (count), `AGTR2 separate tblastn hits
(1 = continuous reading frame)`. Then the locus context: `PLS3 location`, `SLC6A14 location`, `PLS3
and SLC6A14 on same scaffold`, `interval bp`, `N in interval` (ambiguous bases), `longest N run`,
`AGTR2 inside interval`. Then the checks that an absence has to survive: `if AGTR2 not found: best
AGTR2-query hit (gene, identity, location)`, `best hit is the AGTR1 ortholog locus` (the paralogue
the query is expected to find once *AGTR2* is gone), `other orthologous PLS3 copies`, `other
orthologous SLC6A14 copies`. Finally `assembly file`.

### `TABLE1/results/TABLE1_disruptions.tsv` — one row per inactivating event, 7 columns

`species`, `AGTR2 call`, `event` (the kind of lesion), `human AGTR2 position (NP_000677.2)` (the
residue in the human reference protein, which is what makes events comparable between species),
`genome coordinate of codon`, `codon`, `note`.

### `TABLE1/results/TABLE1_stop_codon_map.tsv` — one row per event, 8 columns

`event`, `human position`, `human residue`, then one column per hipposiderid species
(*Aselliscus_stoliczkanus*, *Hipposideros_armiger*, *Hipposideros_larvatus*, *Hipposideros_caffer*)
recording whether that species carries the event, then `shared by` (how many species do). This is
the table the shared-ancestry argument rests on.

### `FIGURE3_Intergenic_Pseudogene_Screen/results/INTERGENIC.tsv` — one row per assembly, 43 columns

Columns 1–12 locate and describe the interval: `species`, `assembly accession`, `scaffold`,
`interval start`, `interval end`, `interval bp`, `N in interval`, `longest N run`, `AGTR2 in this
interval`, `AGTR2 genome-wide call`, `genome-wide AGTR2 model`, `distance from interval (bp)`.

Columns 13–27 and 28–42 are the same fifteen measurements for each of the two baits, prefixed
`Myotis_lucifugus:` and `Apus_apus:` — `identical residues`, `bit score`, `E-value`, `E-value
(common search space)` (recomputed on a shared search space so the value is comparable between
genomes of different size), `% identity`, `aligned aa`, `noise floor` (the bit score the shuffled
controls reach), `shuffled mean`, `shuffled SD`, `shuffled max`, `shuffled replicates with a hit`,
`reversed-sequence score`, `significant HSPs`, `bait residues covered by significant HSPs`, `above
floor` (whether the real hit beats its own noise floor).

Column 43, `PLS3 and SLC6A14 orientation vs human`, records whether the two flanking genes sit in
the human order and orientation.

### `AGTR2_Genomic_Orthology/results/ORTHOLOGY.tsv` — one row per assembly, 19 columns

`species`, `assembly accession`, `call`. Then seven columns for the `best AGTR2 model:` — `bits vs
bait`, `identity % to bait`, `% of bait recovered`, `E-value`, `tblastn pieces`, `gene`, `location`
— and the same seven for the `best non-AGTR2 model:`, which is what the bait finds when no *AGTR2*
is there. Then `models examined` and `lowest model examined (bits vs bait)`, which record how deep
the search went.

### `Promoter_FBP2_AGTR2_Screen/results/SCREEN.tsv` — one row per assembly-query pair, 22 columns

`species`, `group`, `assembly`, `query`, `gene`, `query source assembly`, `query length bp`,
`detected`, then the located window: `scaffold`, `locus start`, `locus end`, `strand`, `aligned
bases`, `% of query aligned`, `identity %`, `best E`, `summed bits`, `noise floor bits`,
`alignments in locus`, `query bases aligned`, `noise floor detail`, `note`. A window is called
`detected` only where it beats the noise floor as well as the E-value and length thresholds.

### `TOGA2_.../results/gene_calls.tsv` — one row per assembly, 63 columns

Seven identifying columns: `species`, `clade`, `reference` (hg38 or galGal7), `assembly_tag`,
`accession`, `common_name`, `is_best_assembly`.

Then eight columns for each of seven genes, in human genomic coordinate order — AGTR1, FBP2, FBP1,
ACE2, PLS3, AGTR2, SLC6A14 — named `<GENE>_<field>`:

| field | meaning |
|---|---|
| `_call` | the call in this table, from the status (see the vocabulary above) |
| `_TOGA2_status` | TOGA2's own code |
| `_status_source` | which TOGA2 record the status was read from |
| `_transcript_best` | the best per-transcript status, kept as a cross-check |
| `_location` | where the projection sits, `scaffold:start-end(strand)` |
| `_loci` | how many distinct places a projection was found |
| `_fragments` | how many pieces the projection is split into (scaffold breaks) |
| `_transcripts` | how many reference transcripts were projected |

`gene_calls_all_assemblies.tsv` has the same 63 columns for all 73 assemblies, not only the one
chosen per species.

### `TOGA2_.../results/assembly_selection.tsv` — one row per assembly, 8 columns

`reference`, `clade`, `species`, `assembly_tag`, `accession`, `common_name`, `chosen` (whether this
assembly was the one used for the species), `reason` (why it was chosen or rejected, in words).
Every assembly considered is listed, including those rejected, so the selection is auditable.

## Code and package versions

The pinned environment is `environment.yml`:

```
python 3.14.7        blast 2.17.0 (bioconda build)   matplotlib 3.11.2
numpy 2.5.3          pandas 3.0.6                    openpyxl 3.1.5
ncbi-datasets-cli 18.41.0
```

Each analysis writes a run log beside its results recording the interpreter, the package versions,
the search parameters and the md5 of its inputs, so the environment of the deposited run is
recoverable from the deposit itself rather than from this file. The deposited runs report
`Python 3.14.7` on `Linux-6.18.33.2-microsoft-standard-WSL2-x86_64-with-glibc2.43`, `blastn 2.17.0+`
and `tblastn 2.17.0+`.

A note on BLAST, because a version number does not identify a compatible build: these databases are
readable by the bioconda build of 2.17.0 and not by NCBI's own binaries of the same version. The
`.ndb` index is an LMDB file and the two disagree on its page-header layout. Each run builds its own
databases, so this matters only if databases are shared between machines.

The TOGA2 directory needs only `python` and `openpyxl`; it runs no aligner.

Code version: every commit in this repository is its own fingerprint, and `git rev-parse HEAD`
prints the one a given checkout is at. A hash is deliberately not written into this file, since
committing the file would immediately make it wrong; the archived snapshot's DOI is the stable
identifier for the version a reader should cite.

## Reproducing

**See [`REPRODUCE.md`](REPRODUCE.md).** One command downloads every assembly by its NCBI accession,
re-runs the sequence analyses in the pinned environment and compares every result file with the
deposited checksums:

```
conda env create -f environment.yml && conda activate agtr2
export AGTR2_GENOME_DIR=/data/agtr2_genomes     # about 50 GB, local disk
export AGTR2_DB_DIR=/data/agtr2_blastdb
bash reproduce_AGTR2.sh
```

The TOGA2 screen is run separately, because its input is the published release rather than assembly
sequence. Its README gives the download and the single command; the cached release occupies about
1.2 GB.

Three checks can be run on the deposited files alone, with nothing downloaded:

```
python3 VERIFY_RESULTS.py      # every result file against RESULTS_MD5.tsv
python3 MAKE_CSV.py --check    # every .csv against its source and CSV_MD5.tsv
python3 CONSISTENCY_AUDIT.py   # the analyses against one another
```

`CONSISTENCY_AUDIT.py` reads every deposited call, maps the vocabularies onto one another, reports
any locus that two analyses describe differently, and checks that every species carrying a shared
stop codon is called disrupted. All three exit non-zero on any disagreement.

## Controls

Every query was required to be recovered from its own source genome, complete and at full identity.
The upstream screen carries *ACE2* as a locus under no claim, required to be recovered from every
assembly, and measures a noise floor for every species and query by shuffling the query ten times in
a way that preserves its dinucleotide composition. A window is called detected only where it beats
that floor as well as the E-value and length thresholds.

`Promoter_FBP2_AGTR2_Screen/results/SCREEN_controls.txt` reports each control and its verdict. Read
it before any number from that figure.

In the TOGA2 screen the controls are the other six genes: *PLS3*, *SLC6A14*, *AGTR1*, *ACE2*, *FBP1*
and *FBP2* are called in every assembly by the same procedure, so a method that reported loss too
readily would show it there.

## A screen that is not part of this work

A preliminary screen of *NOX5*, *PPEF2* and *IL1F10* across the same bat lineages was carried out
alongside this analysis and was deposited here while the two shared a repository. It has been moved
out, to **`NOX5_PPEF2_IL1F10`**, and is not part of this manuscript.

It was separated because it has not been taken to the same standard. No enrichment test was run
against a matched background set of genes, so it cannot say whether these lineages lose more genes
than any other, which is the only question the observation raises. A preliminary screen sitting
beside finished work is read as finished work, and it is not. Nothing in this repository depends on
it, and nothing in it is cited here.

## Protocols

No step of this work uses a wet-lab or field protocol, so no protocols.io entry applies. Every
procedure is the deposited code, and the parameters of each run are in that run's log.

## Licence

See `LICENSE`.
