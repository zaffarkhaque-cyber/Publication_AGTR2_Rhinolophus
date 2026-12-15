# Intergenic AGTR2 pseudogene screen

**Question:** in a genome where AGTR2 is not found, is there a decayed remnant (pseudogene) left
between the flanking genes PLS3 and SLC6A14, or is the locus deleted outright?

Everything needed to reproduce the figure is in this directory — the analysis, the genome list, the
bait sequences, the run script and the output of the published run — except the gene-finding library,
`../TABLE1/TABLE1.py`. That is the same file that makes Table 1, and it is imported from there, never
copied, so the two analyses cannot drift apart. (An older copy kept here until 2026-12-15 was removed;
rerunning without it changed no result.)

The companion directory `TABLE1` answers the separate question of whether AGTR2 is present anywhere
in each genome.

The baits are the two records of `AGTR2_bait_DNA.fna` — *Myotis lucifugus* (Ensembl
ENSMLUG00000004283.1, identical to RefSeq XP_006082262.1) and *Apus apus* (RefSeq XM_051630604.1). The
script accepts only that file (md5 6151df9f23c007754b14283a385fced4); it never takes a bait from an
assembly. `bait_provenance_blastn.csv` and `bait_provenance_blastp.csv` are the NCBI searches showing
the *M. lucifugus* bait's origin (see MATERIALS_AND_METHODS.md).

## What the analysis does

1. **Locates the interval.** The human PLS3 and SLC6A14 proteins are searched against each assembly
   with `tblastn`, hits are chained into collinear gene models, and orthology is assigned by
   reciprocal best hit against the complete human proteome. Where both orthologues lie on one
   scaffold, the DNA between them is read directly from the assembly — no browser downloads, so
   every interval carries an accession and coordinates.
2. **Takes the baits as DNA.** The AGTR2 coding sequences in `AGTR2_bait_DNA.fna` are validated
   (ATG start, terminal stop, length a multiple of 3, no internal stop, A/C/G/T only) and translated
   by the script. The run log records the md5 of each DNA and protein sequence.
3. **Searches the interval.** Each bait protein is searched against each interval with `tblastn`
   (protein against translated DNA), which stays sensitive to diverged remnants long after
   nucleotide comparison fails. The bar is the identical residues in the best alignment; every
   significant HSP and the bait residues they cover together are also reported, so a remnant split
   by frameshifts is not undercounted.
4. **Puts E-values on one footing.** Every sequence (interval, shuffled replicate, simulated
   remnant) is searched in its own `tblastn` call: BLAST+ pools several sequences given together
   into one search space, which would make E-values, and which weak hits are reported, depend on
   what else was searched. Each E-value is then rescaled to a fixed search space (`--search-space`,
   2.5 Mb, longer than any interval), so every sequence meets the same threshold.
5. **Measures the noise floor.** Each interval is shuffled 100 times preserving its dinucleotide
   composition (Altschul & Erickson 1985), and is also scanned reversed (not complemented). The
   floor is the greatest of the highest shuffled score, the shuffled mean plus three standard
   deviations, and the reversed-sequence score.
6. **Measures the detection limit.** The bait coding DNA is mutated at 10–60 % of sites (finer
   steps between 20 and 30 % and between 40 and 50 %), under a substitution-only model and a model in which 10 % of events
   are 1-nt insertions or deletions, embedded in shuffled interval sequence and scanned, 50
   replicates per level. The limit is the highest divergence detected in ≥ 95 % of replicates.

Each interval's shuffles draw from their own random stream, derived from the master seed and the
interval's name, so an interval's noise floor does not change when other species are added to or
removed from a run, and neither do its alignment scores or E-values. The highest floor (the dashed
line) and the detection limit do depend on which intervals are analysed.

A hit counts as a remnant only if it exceeds the floor **and** has a rescaled E < 0.001. Either
test alone admits chance alignments in a long interval.

## Controls, printed before the results

| Control | Requirement |
|---|---|
| **INTACT** | species whose AGTR2 lies in the interval intact must be found |
| **REMNANT** | species whose AGTR2 in the interval is a **pseudogene** must still be found — without this a negative result is uninterpretable |
| **Noise floor** | measured from dinucleotide-shuffled and reversed sequence, per species, per bait |
| **Detection limit** | measured, not assumed, with replicates and a frameshift model |
| **Assembly gaps** | N content and longest N run per interval, so an absence inside a gap is not read as a deletion |

## Scope

This analysis reports **only** what lies between PLS3 and SLC6A14. A species may carry AGTR2
sequence elsewhere in its genome; `INTERGENIC.tsv` gives the location of the genome-wide AGTR2
model and its distance from the interval, and `../TABLE1/` analyses it.

## Running it

1. Download the human reference from NCBI Datasets, assembly **GCF_000001405.40**, choosing
   **Protein (FASTA)** and **Annotation features (GFF)**.
2. Download each assembly in `genomes.tsv` (accession column) as **Genome sequences (FASTA)** and
   put the path to each zip in the last column.
3. Optional: confirm the bait file with `python check_bait_dna.py AGTR2_bait_DNA.fna my_baits.faa`
   (each translation must be identical to the protein used before the switch to DNA baits).
4. Edit the paths at the top of `run_INTERGENIC.sh`, then:

```bash
bash run_INTERGENIC.sh
```

`--species` sets both which species are scanned and the order they appear in the figure.

## Files

| File | Contents |
|---|---|
| `INTERGENIC.py` | the analysis |
| `../TABLE1/TABLE1.py` | the gene-finding library it uses (tblastn, chaining, reciprocal-best-hit orthology); not in this folder |
| `bait_provenance_blastn.csv` / `bait_provenance_blastp.csv` | NCBI web BLAST hit tables (2026-12-15) for the *M. lucifugus* bait's DNA and protein; no header row |
| `genomes.tsv` | the genomes scanned, with NCBI assembly accessions |
| `run_INTERGENIC.sh` | the published run, paths at the top |
| `AGTR2_bait_DNA.fna` | the AGTR2 bait coding sequences; each header gives its source (database, accession, coordinates) |
| `check_bait_dna.py` | validates the bait DNA and compares its translation with `my_baits.faa` |
| `my_baits.faa` | the bait proteins used before the switch to DNA baits (kept for that comparison) |
| `results/INTERGENIC.tsv` | per species: interval coordinates, length, N content, genome-wide AGTR2 model and distance; per bait the identical residues, bit score, raw and rescaled E-value, noise floor and its components, significant HSPs and residues covered; last column, the strand and order of PLS3 and SLC6A14 compared with human (recorded for every species, never used to select one) |
| `results/INTERGENIC_detection_limit.tsv` | detection rate per bait, model and divergence level |
| `results/INTERGENIC_controls.txt` | every control, with the species that pass or fail it |
| `results/INTERGENIC_methods.txt` | Methods text generated from this run's own parameters |
| `results/INTERGENIC_run_log.txt` | software versions, parameters, input checksums, interval coordinates |
| `results/INTERGENIC_scan.png` / `.pdf` | the figure |
| `results/INTERGENIC_console.txt` | everything the run printed, including each interval's floor components |
| `results/INTERGENIC_queries.faa` | the human PLS3 and SLC6A14 proteins used to locate the interval |
| `results/subset_check/` | the same analysis run on *A. apus* and *C. anna* alone: their floors, scores and E-values are identical to the full run, which shows a species' result does not depend on the others scanned (only the highest floor and the detection limit change) |
| `make_github_package.py` | the tool that produced the earlier deposit (paths replaced by `<PATH>`) |
| `LICENSE` | licence for this folder |

Home-directory paths in the run logs and console output are written as `<PATH>`.

## Notes

- BLAST databases must not sit in a cloud-synced folder (OneDrive, Dropbox) — BLAST memory-maps
  them and placeholder files cannot be mapped (`Database memory map file error`).
- Under WSL, keep `--proteome-db-dir` on the native Linux filesystem (`~/blastdb`); the LMDB
  component is unreliable on `/mnt/c` (`MDB_INVALID: File is not an LMDB file`).
