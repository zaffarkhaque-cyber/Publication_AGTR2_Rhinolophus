# Reproducing Table 1 and Figures 2, 3, 4 and 5

Everything below starts from public NCBI accessions and ends with a byte-for-byte comparison
against the deposited results. No step needs the authors' machine, and no value in those
results was typed by hand.

## What is reproduced

| Manuscript | Analysis | Query | Folder |
|---|---|---|---|
| Table 1, Figure 2 | AGTR2, PLS3, SLC6A14, AGTR1 located in 27 assemblies; disruption of AGTR2 | human AGTR2, NP_000677.2 | `TABLE1/` |
| Figure 3 | PLS3–SLC6A14 interval scanned for AGTR2 remnants (10 assemblies) | *Myotis lucifugus* and *Apus apus* AGTR2 | `FIGURE3_Intergenic_Pseudogene_Screen/` |
| Figure 4 | whole-genome AGTR2 orthology screen (16 assemblies) | *Myotis lucifugus* AGTR2 | `AGTR2_Genomic_Orthology/` |
| Figure 5, Table 2 | nine upstream windows searched genome-wide (16 assemblies) | the authors' deposited sequences, read from the UCSC Genome Browser | `Promoter_FBP2_AGTR2_Screen/` |

All four read the same genome list, `TABLE1/genomes.tsv`, and import the same code,
`TABLE1/TABLE1.py`, for running BLAST, building databases and checksumming. Each run log
records the list's content checksum (`bb1fdf19d66e899c485a544b8b8f2dbc`) and the module's md5;
the four are identical.

The Figure 5 screen differs from the other three in one way only, and it is not a difference in
infrastructure: its queries are sequences supplied by the authors rather than genes located in
an assembly. Nothing in it locates a gene, reads annotation, or derives a coordinate. It
selects sixteen of the listed species, and it is the only analysis `reproduce_AGTR2.sh` does
not run, because it depends on no earlier step but the download.

## Requirements

- Linux or macOS (Windows: use WSL2). Python, BLAST+ and the NCBI Datasets tool are installed
  by conda from `environment.yml`, at the exact versions used.
- About 40 GB for the downloaded assemblies and as much again for the BLAST databases, on a
  local disk. Not in OneDrive, Dropbox or iCloud: BLAST memory-maps its databases and cannot
  do so from a cloud placeholder.
- Under WSL2, keep both folders on the Linux filesystem (`~/…`), not under `/mnt/c`.
- Internet access to NCBI for the download step only.

## Steps

```bash
git clone https://github.com/zaffarkhaque-cyber/Publication_AGTR2_Rhinolophus.git
cd Publication_AGTR2_Rhinolophus
conda env create -f environment.yml
conda activate agtr2

export AGTR2_GENOME_DIR=$HOME/agtr2_genomes
export AGTR2_DB_DIR=$HOME/agtr2_blastdb
bash reproduce_AGTR2.sh
```

`reproduce_AGTR2.sh` does five things, each of which can also be run on its own:

1. `python3 download_genomes.py --dest $AGTR2_GENOME_DIR` downloads each of the 27
   assemblies by its versioned accession, and the human RefSeq proteins and annotation
   (GCF_000001405.40). It writes `genomes_local.tsv` beside each `genomes.tsv`, pointing at the
   downloads, and checks that the list's content checksum is unchanged. Re-running resumes.
2. `bash TABLE1/run_TABLE1.sh`: Table 1 and Figure 2.
3. `bash FIGURE3_Intergenic_Pseudogene_Screen/run_INTERGENIC.sh`: Figure 3.
4. `bash AGTR2_Genomic_Orthology/run_ORTHOLOGY.sh`: Figure 4. It must follow step 2,
   because it checks that every species receives the same call as in Table 1.
5. `python3 VERIFY_RESULTS.py --reference $AGTR2_GENOME_DIR/GCF_000001405.40_reference.zip`
   compares every result file with `RESULTS_MD5.tsv`.

### Figure 5 and Table 2

The upstream-sequence screen is a sixth step, run separately once step 1 has downloaded the
assemblies:

```bash
export AGTR2_GENOME_DIR=$HOME/agtr2_genomes      # as above
export AGTR2_DB_DIR=$HOME/agtr2_blastdb
export AGTR2_THREADS=8
bash Promoter_FBP2_AGTR2_Screen/run_screen.sh
python3 VERIFY_RESULTS.py
```

It needs step 1 and nothing else. Three scripts run in turn, and each can be run on its own:

1. `PROMOTER_SCREEN.py` searches the nine sequences in `user_sequences/` against sixteen
   assemblies with blastn and measures a noise floor for each species and query by shuffling
   the query 100 times with dinucleotide composition preserved. The seed is fixed, so the
   floors reproduce exactly.
2. `REPEATS.py` annotates each query with its interspersed repeats from the UCSC Genome Browser
   and flags any reported locus that lies inside one. **This step needs the network the first
   time.** The API responses are cached under `results/raw_repeats/`, so later runs are offline,
   and `results/SCREEN_repeats_log.txt` records every URL and the time it was fetched.
3. `make_screen_figure.py` draws Figure 5 from `SCREEN_annotated.tsv` and nothing else.

It reads `TABLE1/genomes_local.tsv`, falling back to `TABLE1/genomes.tsv` if step 1 has not
written it. The BLAST databases are nucleotide databases built on first use; set
`AGTR2_DB_DIR` to put them beside the others, or they default to
`$HOME/bat_promoter_blast_databases`.

The queries are the one part of this repository that is not computed from a public accession:
they were read from the UCSC Genome Browser by the authors and are searched exactly as
supplied. `VERIFY_HANDOVER.py` re-reads the authors' own source file and compares every
deposited sequence against it base by base, and `results/SCREEN_queries.tsv` records each
sequence's verbatim UCSC header, its track and its md5. Every query recovers itself in the
genome it was taken from, complete and at 100.0% identity; that self-hit is the first control
and `results/SCREEN_controls.txt` reports it.

The run scripts read their paths from `AGTR2_REFERENCE`, `AGTR2_DB_DIR`,
`AGTR2_PROTEOME_DB_DIR` and `AGTR2_THREADS`; `reproduce_AGTR2.sh` sets them for you.
A run on a fresh machine builds 27 BLAST databases and searches each genome. The run times in
the deposited logs are much shorter because those searches were cached.

## Reading the verdict

`VERIFY_RESULTS.py` prints one line per file, then:

```
data files reproduced:   27 of 27
figure files reproduced: 5 of 5
RESULT: REPRODUCED
```

Those counts include the Figure 5 screen: 27 data files and 5 figures across all four analyses.
A fresh clone that has run nothing yet also verifies, because the deposited results are the ones
checksummed.

Two files the Figure 5 screen writes are deliberately not checksummed, because they record when
the run happened rather than what it found: `SCREEN_run_log.txt` and `SCREEN_repeats_log.txt`.
`PROMOTER_figure.pdf` is not checksummed either, as PDF embeds a creation date; the PNG is, and
it is the figure.

- **Data files** are the tables, the controls, the generated Methods text and the exact
  sequences searched. Each must match exactly. Text files are compared after converting Windows
  line endings, so a Windows clone also verifies.
- **Figure files** (PNG) also depend on the matplotlib build and the fonts installed. A
  difference there is reported but is not a failure unless `--strict-figures` is given.
- **The human reference.** NCBI may update the RefSeq annotation of GCF_000001405.40 under the
  same accession. The deposited results were computed from annotation release
  `GCF_000001405.40-RS_2025_08`. `--reference` checks the downloaded proteins against it
  (md5 of `protein.faa`, number of proteins, release name). If NCBI has since replaced
  that release, the verifier says so, and a difference in the results may follow from it.
- `git diff --stat` after the run shows the same comparison line by line. Run logs and console
  transcripts always differ: they record dates and the machine.

## The baits

The *M. lucifugus* AGTR2 bait (Figures 3 and 4) is Ensembl ENSMLUG00000004283.1 (assembly
GCA_000147115.1), identical to RefSeq XP_006082262.1, 362 aa. The *A. apus* bait (Figure 3) is
RefSeq XM_051630604.1, 372 aa. Both scripts check each bait's checksum before searching and stop
if it differs. The NCBI blastn and blastp hit tables documenting the *M. lucifugus* bait are in
`FIGURE3_Intergenic_Pseudogene_Screen/` (`bait_provenance_*.csv`).

## Each analysis in detail

Every folder has a `README.md` (what the analysis does and every file it writes) and a
`MATERIALS_AND_METHODS` file (the complete method, with checksums and parameters).
`AGTR2_Genomic_Orthology/MATERIALS_AND_METHODS.txt` gathers the Methods text the three
analyses generated about their own runs.
