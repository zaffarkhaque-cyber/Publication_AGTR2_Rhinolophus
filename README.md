# Loss of *AGTR2* in rhinolophoid bats and hummingbirds

Code and data for the whole-genome searches behind the figures in this work. No assembly sequence is
redistributed: every genome is identified by its NCBI accession and downloaded by the reader.

Four searches are deposited, each in its own directory with its own README. Everything below says
which search a number comes from.

## What the searches found

| search | assemblies | directory |
|---|---|---|
| the *AGTR2* locus, read for stop codons and frameshifts | 27 | `TABLE1/` |
| the PLS3–SLC6A14 intergenic interval, for remnants | 10 | `FIGURE3_Intergenic_Pseudogene_Screen/` |
| the whole genome, for an *AGTR2* orthologue anywhere | 16 | `AGTR2_Genomic_Orthology/` |
| the proximal upstream regions of *AGTR2*, *FBP2* and *ACE2* | 16 | `Promoter_FBP2_AGTR2_Screen/` |

The *AGTR2* call for every species is the one in `TABLE1/`, which is the only search that reads stop
codons. It calls *AGTR2* absent in all four *Rhinolophus* assemblies and in the hummingbirds,
disrupted in all four hipposiderids, and intact in the remaining sixteen.

Those are not three analyses agreeing by coincidence. The genome-wide screen asks whether an
*AGTR2* orthologue survives anywhere in the assembly rather than only at its ancestral locus, and
the intergenic scan asks whether the interval between the flanking genes is real sequence rather
than a run of ambiguous bases. An absence reported here has had both of those asked of it.

The hipposiderid disruption rests on **shared** inactivating mutations.
`TABLE1/results/TABLE1_stop_codon_map.tsv` records three stop codons carried at the same residue by
three hipposiderid species, together with further events shared by two. A mutation shared across
species was present in their common ancestor, which is what distinguishes a pseudogene from an
assembly artefact or a recent private lesion.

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
| not numbered | `Chiroptera_Tree/results/SPECIES_TREE.*` | `SPECIES_TREE.py` | `TAXONOMY.tsv`, checked against `TABLE1.tsv` |

`TABLE1/results/TABLE1_stop_codon_map.*` is a diagnostic view of the same records as Figure 2, not
a manuscript figure. Table 1, the intergenic screen and the orthology screen all import the one
`TABLE1/TABLE1.py` and read the one genome list, `TABLE1/genomes.tsv`; each run log records that
list's md5, and the three are identical.

Figure 1 is an expression plot taken from the GTEx portal and is not produced here. The manuscript's
Discussion carries an unnumbered schematic that is not a figure of this work and is deposited
nowhere in this repository.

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
TABLE1/                                 the 27-assembly AGTR2 screen (Table 1, Figure 2)
FIGURE3_Intergenic_Pseudogene_Screen/   the PLS3–SLC6A14 intergenic remnant scan (Figure 3)
AGTR2_Genomic_Orthology/                the whole-genome AGTR2 orthology screen (Figure 4)
Promoter_FBP2_AGTR2_Screen/             the AGTR2/FBP2/ACE2 upstream screen (Figure 5)
Chiroptera_Tree/                        the classification of the bat genomes examined

reproduce_AGTR2.sh      re-runs every analysis from the accessions alone
download_genomes.py     fetches each assembly by accession
VERIFY_RESULTS.py       compares every result file with RESULTS_MD5.tsv
CONSISTENCY_AUDIT.py    checks that the analyses say the same thing about the same locus
environment.yml         the pinned environment
REPRODUCE.md            how to run it
```

That is the whole repository. Every top-level file is part of the reproduction kit, and every
directory is one analysis.

## A screen that is not part of this work

A preliminary screen of *NOX5*, *PPEF2* and *IL1F10* across the same bat lineages was carried out
alongside this analysis and was deposited here while the two shared a repository. It has been moved
out, to **`NOX5_PPEF2_IL1F10`**, and is not part of this manuscript.

It was separated because it has not been taken to the same standard. No enrichment test was run
against a matched background set of genes, so it cannot say whether these lineages lose more genes
than any other, which is the only question the observation raises. A preliminary screen sitting
beside finished work is read as finished work, and it is not. Nothing in this repository depends on
it, and nothing in it is cited here.

## Reproducing

**See [`REPRODUCE.md`](REPRODUCE.md).** One command downloads every assembly by its NCBI accession,
re-runs the analyses in the pinned environment (`environment.yml`) and compares every result file
with the deposited checksums (`RESULTS_MD5.tsv`, checked by `VERIFY_RESULTS.py`):

```
conda env create -f environment.yml && conda activate agtr2
export AGTR2_GENOME_DIR=/data/agtr2_genomes     # about 50 GB, local disk
export AGTR2_DB_DIR=/data/agtr2_blastdb
bash reproduce_AGTR2.sh
```

Each analysis directory also has its own README and its own single command, so any one figure can be
rebuilt without running the others.

Consistency between the analyses is checked separately, and can be run on the deposited data alone
with nothing downloaded:

```
python3 CONSISTENCY_AUDIT.py
```

It reads every deposited call, maps the vocabularies onto one another, reports any locus that two
analyses describe differently, and checks that every species carrying a shared stop codon is called
disrupted. It exits non-zero on any disagreement.

A note on BLAST, because a version number does not identify a compatible build: these databases are
readable by the bioconda build of 2.17.0 and not by NCBI's own binaries of the same version. The
`.ndb` index is an LMDB file and the two disagree on its page-header layout.

## Controls

Every query was required to be recovered from its own source genome, complete and at full identity.
The upstream screen carries *ACE2* as a locus under no claim, required to be recovered from every
assembly, and measures a noise floor for every species and query by shuffling the query ten times in
a way that preserves its dinucleotide composition. A window is called detected only where it beats
that floor as well as the E-value and length thresholds.

`Promoter_FBP2_AGTR2_Screen/results/SCREEN_controls.txt` reports each control and its verdict. Read
it before any number from that figure.

## Scope

These are genomic analyses. They measure gene loss. They contain no expression data, no challenge
experiment and no measured phenotype, so any physiological consequence of these losses is a
hypothesis the results make worth testing, not a finding reported here.

## Checksums

`RESULTS_MD5.tsv` holds an md5 for every deposited result file. `VERIFY_RESULTS.py` checks them.

## Licence

See `LICENSE`.
