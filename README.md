# Loss of *AGTR2*, *PPEF2* and *IL1F10*, and fragmentation of *NOX5*, in rhinolophoid bats

Code and data for the whole-genome searches behind the figures in this work. No assembly sequence is
redistributed: every genome is identified by its NCBI accession and downloaded by the reader.

Two searches are deposited here. They were run separately, on overlapping but different sets of
assemblies, and each has its own directory and its own README. Everything below says which search a
number comes from, because the two have different denominators and a figure quoted from the wrong
one is wrong.

## What the searches found

**The synteny screen** — 17 assemblies, 13 genes, 221 calls, in
`AGTR2_NOX5_PPEF2_IL1F10_synteny/`. Each gene sits in a locus bracketed by anchor genes that are not
themselves under test, and an absence is reported only where that anchor interval is present and
readable.

| call | cells |
|---|---|
| Intact | 195 |
| Absent | 17 |
| Degraded | 8 |
| Undetermined (assembly gap) | 1 |

*AGTR2* is absent in all four *Rhinolophus* assemblies, and the anchor genes on both sides are
recovered in the genomes where the gene is not — which is what makes this a deletion rather than a
gap in the assembly. This screen measures how much of each protein is recovered; it does not read
stop codons. **The AGTR2 call for every species is the one in `TABLE1/`**, which reads them and calls
AGTR2 disrupted in all four hipposiderids. Where the two differ, Table 1 is the call.

**The three-gene search** — 23 assemblies, of which 15 mammals carry calls, in the root of this
repository and in `NOX5_Fragmentation_IL1F10_PPEF2/`. From `results/PAPER_TABLE.tsv`:

| gene | Rhinolophidae | Hipposideridae | Megadermatidae | other bats + human |
|---|---|---|---|---|
| *IL1F10* | absent 4/4 | absent 2/2 | absent 2/2 | intact 7/7 |
| *NOX5* | fragmentary 4/4 | fragmentary 2/2 | intact 2/2 | intact 7/7 |
| *PPEF2* | absent 4/4 | intact 2/2 | 1 fragmentary, 1 intact | intact 7/7 |

Three genes, three different phylogenetic depths. One event cannot produce three distributions,
which is what makes these losses independent rather than merely co-occurring.

*NOX5* is reported as fragmentary, not as a pseudogene. The loss of coding sequence is real and well
evidenced, but it is measured by recovery, and recovery cannot show that a gene has been
inactivated. Across the rhinolophoid genomes in which *NOX5* is fragmentary, no counted stop codon
survives scrutiny. The inactivating lesion has not been found and the wording does not imply one.

## Where each figure's source lives

Every figure in the manuscript has its script and its input in this repository.

Directories and files are named for their content, not for a figure number, so that a change in
the manuscript's figure order never makes a name wrong. This table is the one place that maps them.

| manuscript | figure file | drawn by | reads |
|---|---|---|---|
| Table 1 | `TABLE1/results/TABLE1.tsv` | `TABLE1.py` | the 27-assembly AGTR2 screen (query: human AGTR2) |
| Figure 2 | `TABLE1/results/FIGURE2.*` | `MAKE_FIGURE2.py` | `TABLE1_disruptions.tsv`, checked against `TABLE1.tsv` |
| Figure 3 | `FIGURE3_Intergenic_Pseudogene_Screen/results/INTERGENIC_scan.*` | `INTERGENIC.py` | the PLS3–SLC6A14 intervals (baits: *M. lucifugus*, *A. apus* AGTR2) |
| Figure 4 | `AGTR2_Genomic_Orthology/results/ORTHOLOGY_scan.*` | `ORTHOLOGY.py` | the whole-genome orthology screen (bait: *M. lucifugus* AGTR2) |
| Figure 5 | `Promoter_FBP2_AGTR2_Screen/results/PROMOTER_figure.*` | `make_screen_figure.py` | `results/SCREEN_annotated.tsv` |
| Figure 6a | `figures/FIGURE_recovery.*` | `make_figures.py` | `results/PROTEINS.tsv`, `results/LOCUS_GAPS.tsv` |
| Figure 6b | `Gene_Loss_By_Depth_Rhinolophoid_Tree/status_heatmap.*` | `MAKE_STATUS_HEATMAP.py` | the synteny result tables, plus `LOCUS_N.tsv` |
| not in the paper | `Locus_Maps_IL1F10_NOX5_PPEF2/{IL1F10,NOX5,PPEF2}_locus.*` | `MAKE_LOCUS_FIGURE.py` | the same tables |
| not in the paper | `Gene_Neighbourhoods_Drawn_To_Scale/FIGURE_synteny.*` | `make_synteny_figure.py` | `results/PROTEINS.tsv` |
| not in the paper | `figures/FIGURE_gene_status.*` | `make_figures.py` | `results/PROTEINS.tsv`, `results/LOCUS_GAPS.tsv` |
| not numbered | `Chiroptera_Tree/results/SPECIES_TREE.*` | `SPECIES_TREE.py` | `TAXONOMY.tsv`, checked against `TABLE1.tsv` |

`TABLE1/results/TABLE1_stop_codon_map.*` is a diagnostic view of the same records as Figure 2, not
a manuscript figure. Table 1, the intergenic screen and the orthology screen all import the one
`TABLE1/TABLE1.py` and read the one genome list, `TABLE1/genomes.tsv`; each run log records that
list's md5, and the three are identical.

Figure 1 is an expression plot taken from the GTEx portal and is not produced here. The manuscript's
Discussion carries an unnumbered schematic that is not a figure of this work and is deposited
nowhere in this repository.

The manuscript renders Figures 6a and 6b at narrower proportions than the deposited defaults, so
that they stay legible once fitted to a journal column; `run_MANUSCRIPT_FIGURES.sh` records those
settings. The deposited figures are the defaults, and both scripts reproduce them byte for byte
when run with no options.

Each heat-map figure is accompanied by `status_heatmap_source_data.csv`, which is the figure as a
table: one row per cell, with the call, the percentage recovered, the assembly gap fraction and
whether a species-specific stop was counted. A reader who distrusts a colour can read the number.

Every script of the three-gene search sits at the top level, beside the data it reads. Each resolves
its inputs relative to its own location, so a tidy-looking `code/` subdirectory put all of them one
level too deep and the package could not be run at all. `make_synteny_figure.py` prints the md5 of
`results/PROTEINS.tsv` into its own footer, and the file deposited here is the one the published
figure was drawn from.

## The classification tree

`Chiroptera_Tree/` is a deposit of its own. It belongs to no figure's package, reads nothing from
one, and nothing in the searches reads it back. It holds the classification of the 20 bat species
examined here, supplied by the author as `TAXONOMY.tsv`, and the script that draws it.

It is not a phylogeny. No tree was inferred, no branch length is drawn, no node is dated and no
character matrix was used. Nothing in that directory is evidence about how these bats are related.
It is an index to the study's species, set out in the familiar nesting.

Its tips are checked against `TABLE1/results/TABLE1.tsv` in both directions before anything is
drawn, and any disagreement stops the script: a bat examined in this study cannot be left off the
tree, a species never examined cannot appear on it, and a `group` value that `TABLE1.tsv` grows
later cannot be classed as a non-bat by silence. The check exists because *Hipposideros caffer*
had already gone missing from one tree in this project.

## What is in this repository

```
AGTR2_NOX5_PPEF2_IL1F10_synteny/     the synteny screen: 17 assemblies, 13 genes
NOX5_Fragmentation_IL1F10_PPEF2/     the three-gene search, as its own package
TABLE1/                              the 27-assembly AGTR2 screen (Table 1, Figure 2)
FIGURE3_Intergenic_Pseudogene_Screen/   the PLS3–SLC6A14 intergenic remnant scan
AGTR2_Genomic_Orthology/             the whole-genome AGTR2 orthology screen
Promoter_FBP2_AGTR2_Screen/          the FBP2/AGTR2 promoter screen
Chiroptera_Tree/                     the classification of the bat genomes examined
```

The remaining top-level files and directories are the three-gene search package itself: its scripts
and manifests (`*.py`, `*.sh`, `genomes.tsv`, `proteins.tsv`, `DESIGN_PPEF2_NOX5.txt`) beside
`queries/`, `results/`, `results/raw/`, `figures/`, `MATERIALS_AND_METHODS.md` and `MANIFEST.md5`.
They duplicate `NOX5_Fragmentation_IL1F10_PPEF2/` in part; where the two differ, the top-level copy
is the fuller and more recent one, `results/raw/` exists only here, and only the top-level copy has
the layout the scripts actually require.

## Reproducing

**Table 1 and Figures 2–4: see [`REPRODUCE.md`](REPRODUCE.md).** One command downloads every
assembly by its NCBI accession, re-runs the three analyses in the pinned environment
(`environment.yml`) and compares every result file with the deposited checksums
(`RESULTS_MD5.tsv`, checked by `VERIFY_RESULTS.py`).

Each analysis directory has its own README with its own commands. The synteny screen rebuilds
everything downstream of the genome search with one command:

```
cd AGTR2_NOX5_PPEF2_IL1F10_synteny
bash run_ALL.sh
```

That ends by re-deriving every call independently of the script that made them.
`VERIFY_LOCUS_TABLE.py` imports nothing from `MAKE_LOCUS_TABLE.py`: it reads the written workbook
and the result tables, re-implements both call rules from scratch, and exits non-zero on any
disagreement. The run then writes `RUN_LOG_REANALYSIS.txt`, recording the interpreter and library
versions and a size and checksum for every output. The search itself needs BLAST+ and the
assemblies named in `genomes.tsv`, which are not redistributed.

A note on BLAST, because a version number does not identify a compatible build: these databases are
readable by the bioconda build of 2.17.0 and not by NCBI's own binaries of the same version. The
`.ndb` index is an LMDB file and the two disagree on its page-header layout.

For the three-gene search, run the scripts from the repository root:

```
python make_figures.py        # the figures, from results/PROTEINS.tsv and results/LOCUS_GAPS.tsv
python make_paper_table.py    # the per-gene table
python make_controls.py       # the control report
python test_interrogate.py    # the control tests; needs nothing but Python
```

All four run from the deposited data alone. `make_figures.py` and `make_paper_table.py` reproduce
`FIGURE_gene_status.png`, `FIGURE_recovery.png`, `FIGURE_LEGENDS.txt`, `PAPER_TABLE.tsv` and
`PAPER_TABLE.txt` byte for byte. PDFs will differ from the deposited ones in their embedded
creation time and nowhere else.

`make_controls.py` exits non-zero by design: its verdict on this dataset is six failures, all of
them self-hit identities below the 90% threshold, and they are listed in the deposited
`results/CONTROLS.txt` as well. The non-zero exit is the control working, not the package breaking.

The two scripts that need data from outside the package take their paths as arguments:

```
python locus_gap_check.py --db-dir DIR --results-dir DIR [GENE ...]
bash   run_interrogate.sh [--dry-run] [further arguments]      # GENOME_DIR, DB_DIR
```

Both also read environment variables (`GAPCHECK_DB_DIR`, `GAPCHECK_RESULTS_DIR`; `GENOME_DIR`,
`DB_DIR`), and `run_interrogate.sh` will source a `run_config.local.sh` beside itself if one exists,
which is how the paths stay out of this repository. Run with nothing supplied, each one names what
is missing and exits 2 rather than failing later with an unhelpful path error.
`run_interrogate.sh --dry-run` prints the command it would run, with every path resolved, and
executes nothing.

Neither held a usable path when first deposited: both wrote absolute paths into the file, and the
packaging step rewrote each one to the literal text `<PATH>`, which removed the identifying
information and left the script unable to execute. Taking the paths as arguments satisfies both
requirements at once.

`run_interrogate.sh` performs the genome search and needs BLAST+ and the assemblies, which are not
redistributed; each is identified by its NCBI accession in `genomes.tsv`. `locus_gap_check.py` needs
the BLAST databases built from them. Their output, `results/LOCUS_GAPS.tsv`, is deposited, so the
figures and tables can be rebuilt without either.

## How to read the results

Read `results/CONTROLS.txt` before any table. It reports whether each query was recovered from its
own genome, whether the control genes were recovered from every genome, and whether each clade
carrying a claim has a control of its own clade. If those fail, the tables are not interpretable.

`results/PAPER_TABLE.txt` states, for each gene, what the numbers support and what they do not.

For the synteny screen, `EVIDENCE_TABLE.tsv` carries one row per cell with the call, the assembly
gap fraction, the paralogue margin, and a column naming every reason the call should not be taken at
face value. A blank in that column is a claim, made for every cell rather than only for the ones
someone thought to question.

## Controls

*ACE* and *SELE* carry no claim and were required to be recovered from every assembly in both
analyses. Every query was additionally required to be recovered from its own source genome.

Two assemblies are excluded from the three-gene figures because they carry ambiguous sequence across
these loci and so cannot say whether a gene is present: *Hipposideros armiger* and *Pteropus
alecto*. Both are reported in the tables. This costs evidence that would have supported the
argument — *H. armiger* returns *PPEF2* intact and *P. alecto* returns *IL1F10* intact, and neither
is used. A genome whose gaps make a negative untrustworthy cannot be cited for a positive.

## Scope

These are genomic analyses. They measure gene loss. They contain no expression data, no challenge
experiment and no measured phenotype, so any physiological consequence of these losses is a
hypothesis the results make worth testing, not a finding reported here.

## Checksums

`MANIFEST.md5` lists an md5 for every file in the top-level package.

## Licence

See `LICENSE`.
