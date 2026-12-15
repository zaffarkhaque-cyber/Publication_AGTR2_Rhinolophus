# Reproducing Table 1 and Figures 2, 3 and 4

Everything below starts from public NCBI accessions and ends with a byte-for-byte comparison
against the deposited results. No step needs the authors' machine, and no value in those
results was typed by hand.

## What is reproduced

| Manuscript | Analysis | Query | Folder |
|---|---|---|---|
| Table 1, Figure 2 | AGTR2, PLS3, SLC6A14, AGTR1 located in 27 assemblies; disruption of AGTR2 | human AGTR2, NP_000677.2 | `TABLE1/` |
| Figure 3 | PLS3–SLC6A14 interval scanned for AGTR2 remnants (10 assemblies) | *Myotis lucifugus* and *Apus apus* AGTR2 | `FIGURE3_Intergenic_Pseudogene_Screen/` |
| Figure 4 | whole-genome AGTR2 orthology screen (16 assemblies) | *Myotis lucifugus* AGTR2 | `AGTR2_Genomic_Orthology/` |

All three read the same genome list, `TABLE1/genomes.tsv`, and import the same code,
`TABLE1/TABLE1.py`. Each run log records the list's content checksum
(`bb1fdf19d66e899c485a544b8b8f2dbc`); the three are identical.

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

The run scripts read their paths from `AGTR2_REFERENCE`, `AGTR2_DB_DIR`,
`AGTR2_PROTEOME_DB_DIR` and `AGTR2_THREADS`; `reproduce_AGTR2.sh` sets them for you.
A run on a fresh machine builds 27 BLAST databases and searches each genome. The run times in
the deposited logs are much shorter because those searches were cached.

## Reading the verdict

`VERIFY_RESULTS.py` prints one line per file, then:

```
data files reproduced:   20 of 20
figure files reproduced: 4 of 4
RESULT: REPRODUCED
```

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
