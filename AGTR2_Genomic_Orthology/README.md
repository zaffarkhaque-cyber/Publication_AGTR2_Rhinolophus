# Whole-genome AGTR2 orthology screen

The root `README.md` maps every manuscript figure to its directory. Folder and file names carry no
figure numbers, so a change in the paper's figure order never makes them wrong.

**Question:** searching the **entire assembly**, not just the AGTR2 locus, is there an AGTR2 orthologue
anywhere — intact, pseudogenised or translocated — or is the best hit in that genome merely a paralogue
such as AGTR1?

This is the complement to the other two analyses. `../TABLE1/` asks whether AGTR2 sits where it should,
between PLS3 and SLC6A14. `../FIGURE3_Intergenic_Pseudogene_Screen/` asks whether a decayed remnant is left
in that interval. This directory asks whether the gene is anywhere in the genome at all, so a negative
result cannot be explained by a translocation or by a mis-scaffolded locus.

## Which query each analysis uses

| Analysis | AGTR2 query | What it reports |
|---|---|---|
| Table 1 (`../TABLE1/`) | human AGTR2, NP_000677.2 | calls, coverage, identity, stop codons, frameshifts |
| Intergenic screen (`../FIGURE3_Intergenic_Pseudogene_Screen/`) | *Myotis lucifugus* and *Apus apus* AGTR2 | remnants between PLS3 and SLC6A14 |
| **This screen** | ***Myotis lucifugus* AGTR2** | calls, and the bit score of each species' best model against the measured paralogue floor |

Coverage, identity and stop codons are reported **only** in Table 1. Measured against a different query
they would differ slightly (an alignment can end a few codons earlier or later), and the paper never prints
two numbers for one gene. This screen must give **every species the same call as Table 1**; a different
call is printed as FAIL.

## The bait

`my_baits.faa`, first record: *Myotis lucifugus* AGTR2, Ensembl ENSMLUG00000004283.1 (assembly
GCA_000147115.1, Myoluc2.0), identical to RefSeq XP_006082262.1; 362 aa, sequence md5
`83ff31ed96d25df1c455e884e8666f70`. It is the same file as `../FIGURE3_Intergenic_Pseudogene_Screen/my_baits.faa`
(file md5 `27306876fe8e67b9d22d52c3f49f4b27`). The script checks the name and the sequence md5 and stops
if either differs; it never takes a bait from an assembly. The bait's provenance (NCBI blastn and blastp,
saved hit tables) is documented in `../FIGURE3_Intergenic_Pseudogene_Screen/MATERIALS_AND_METHODS.md`.

## What the analysis does

1. **Searches the whole assembly.** The bait is searched against each complete genome with `tblastn`
   (protein against translated DNA; E < 1e-5, the value set in `TABLE1.py`).
2. **Chains the hits into gene models.** High-scoring segment pairs on one scaffold and strand are chained
   collinearly, allowing introns of up to 1,000,000 bp. **Chaining is the point of this script.** A
   pseudogene broken by stop codons and frameshifts is recovered in several pieces, and no single piece need
   outscore one contiguous alignment to a paralogue. A method that takes the single best HSP therefore
   reports the paralogue and calls the pseudogene absent. The summed score of the chain is what finds it.
3. **Identifies what each model really is.** The conceptual translation of every model is searched with
   `blastp` against the **complete human RefSeq proteome**, and a model counts as AGTR2 only if its best
   human match is AGTR2 itself and no other gene ties or beats it. Models that match something else are
   reported under the gene they actually match. An AGTR2 query cross-hits a long list of unrelated GPCRs at
   27–38% identity — AGTR1, BDKRB1/2, CXCR3, CCR1/2/3/5/8, LPAR6, CMKLR2, APLNR — and without this step any
   of them can be mistaken for a faint AGTR2.
4. **Calls each species**, by the same rule as Table 1:

   | Call | Meaning | Table 1 equivalent |
   |---|---|---|
   | `INTACT` | an AGTR2 orthologue recovering ≥ 60% of the bait, with no in-frame stop codon at the locus | `FOUND` |
   | `PSEUDOGENE` | the same, with ≥ 1 in-frame stop codon at the locus | `FOUND_DISRUPTED` |
   | `PARTIAL` | an AGTR2 orthologue recovering < 60% of the bait | `PARTIAL` |
   | `NO_AGTR2` | no AGTR2 orthologue anywhere in the assembly; the best hit is reported under its own gene | `NOT_FOUND` |

   Stop codons are read over every AGTR2 model at the locus (same scaffold and strand, within 2,000 bp of
   the best one) by `TABLE1.disruption_report`, deduplicated by genome position — exactly as in Table 1.
   They decide the call; their number is not reported here (see above).
5. **Measures the paralogue floor.** For every assembly the highest-scoring **non**-AGTR2 model is reported
   with its gene and bit score. The dashed line in the figure is the highest of those across the run, so
   the threshold separating "AGTR2" from "a paralogue that resembles AGTR2" is **measured from the data**.

## Controls, printed before the results

| Control | Requirement |
|---|---|
| **PRESENT** | every species whose AGTR2 is reported in the literature must be called `INTACT` |
| **ABSENT** | every species with a published loss must be called `NO_AGTR2` |
| **AGTR1 FOUND** | AGTR1 exists in every vertebrate, so it must be found in **every** assembly. A genome where the scan cannot find AGTR1 is a genome where the scan is not working. |
| **Paralogue floor** | measured, not assumed — the highest non-AGTR2 bit score in the run |
| **Search depth** | the model list ran out before the `--max-models` cap, or the lowest model examined scores **below** the paralogue floor |
| **Same call as Table 1** | every species also in `../TABLE1/results/TABLE1.tsv` receives the same call |

The `expected_AGTR2` column of `../TABLE1/genomes.tsv` defines PRESENT and ABSENT. Species marked `test`
are not used as controls.

**Stop-codon cross-check (deposited, not in the paper).** `results/ORTHOLOGY_stop_codon_crosscheck.tsv`
compares, codon by codon and by genome coordinate, the stop codons this bait reads with those Table 1
reports (`../TABLE1/results/TABLE1_disruptions.tsv`). For any codon read by only one of the two it gives the
reason the script found: a stop at the end of one alignment, or a stop inside a bait hit that overlaps the
chained model and was not chained.

## Running it

1. Download the human reference from NCBI Datasets, assembly **GCF_000001405.40**, choosing
   **Protein (FASTA)** and **Annotation features (GFF)**.
2. Download each assembly in `../TABLE1/genomes.tsv` (accession column) as **Genome sequences (FASTA)** and
   put the path to each zip in the last column. This screen reads the **same genome list as Table 1**; its
   run log records the list's content md5, which must equal Table 1's. `TABLE1.py` reads the accession out
   of each genomic `.fna` and stops if it does not match the list.
3. Run Table 1 first (`../TABLE1/`): this screen compares its calls with `../TABLE1/results/TABLE1.tsv`.
4. Edit the paths at the top of `run_ORTHOLOGY.sh`, then:

```bash
bash run_ORTHOLOGY.sh
```

`--species` sets both which species are scanned and the order they appear in the figure. Re-running is
fast: the tblastn output is cached per bait checksum in `results/raw_tblastn/`. `--no-figure` writes the
tables and controls only. `--divergent-below PCT` shades intact orthologues below PCT% identity paler
(presentation only; no call or number changes). `--allow-other-bait` exists for testing only.

Requires Python 3.8+, NCBI BLAST+ (the published run used 2.17.0+), matplotlib for the figure, and
`../TABLE1/TABLE1.py` — imported from there, never copied, so the two analyses cannot drift apart.

## Files

| File | Contents |
|---|---|
| `ORTHOLOGY.py` | the analysis |
| `my_baits.faa` | the bait; the first record (*M. lucifugus*) is the one used |
| `run_ORTHOLOGY.sh` | the published run, paths at the top |
| `test_ORTHOLOGY.py` | self-test: three synthetic assemblies with a known right answer (below) |
| `MATERIALS_AND_METHODS.py` | assembles `MATERIALS_AND_METHODS.txt` from the Methods text each analysis generated |
| `MATERIALS_AND_METHODS.txt` | that assembled text |
| `results/ORTHOLOGY.tsv` | per species: the call, and for the best AGTR2 model and the best non-AGTR2 model — bit score, identity to the bait, % of the bait recovered, E-value, tblastn pieces, gene and location (all measured against the bait) |
| `results/ORTHOLOGY_all_models.tsv` | **every** chained model in every genome with the human gene it matches, so any call can be audited |
| `results/ORTHOLOGY_stop_codon_crosscheck.tsv` | the codon-by-codon comparison with Table 1 described above |
| `results/ORTHOLOGY_controls.txt` | every control, with the species that pass or fail it |
| `results/ORTHOLOGY_methods.txt` | Methods text generated from this run's own parameters |
| `results/ORTHOLOGY_run_log.txt` | script and `TABLE1.py` checksums, genome-list md5, Table 1 file checked, command, assembly provenance |
| `results/ORTHOLOGY_console.txt` | everything the run printed |
| `results/ORTHOLOGY_bait.faa` | the bait exactly as searched |
| `results/ORTHOLOGY_scan.png` / `.pdf` | the figure |

Home-directory paths in the run log and console output are written as `<PATH>`.

## Materials and Methods

```bash
python MATERIALS_AND_METHODS.py
```

Writes `MATERIALS_AND_METHODS.txt` from the Methods text each analysis generated about its own run — Table 1,
the intergenic screen and this screen — so no sentence in it is typed by hand. Each section names the
generated file it was copied from, with its md5. `--only-this-analysis` writes the orthology section alone.

## Self-test

```bash
python test_ORTHOLOGY.py
```

Needs only BLAST+ and `my_baits.faa`; no genomes and no internet. It plants three synthetic assemblies
whose right answer is known and requires the program to produce it:

| Assembly | What is planted | Required call |
|---|---|---|
| `mockA` | a paralogue, plus an intact AGTR2 coding sequence, contiguous, no stops | `INTACT` |
| `mockB` | the same paralogue, plus an AGTR2 coding sequence 35% diverged, in four pieces on the minus strand 5 kb apart, each carrying an in-frame stop codon | `PSEUDOGENE` |
| `mockC` | the paralogue only | `NO_AGTR2` |

`mockC` tests the orthology step: the planted paralogue is close enough that the AGTR2 bait hits it, and the
program must identify it as the paralogue. `mockB` tests chaining: each recovered piece scores about 103 bits
on its own, **less** than the 202-bit contiguous paralogue alignment in the same genome, so a
best-single-HSP method would call AGTR2 absent; chaining recovers the pseudogene at 308 bits. The test also
checks that no stop codon is counted twice, that `ORTHOLOGY.tsv` carries no stop-codon column, that the
printed paralogue floor is the highest non-AGTR2 model, that the Methods names the bait and its checksum,
that no output file name carries a figure number, and that no control fails.

This is a test of the program's logic, not of the biology — the sequences are synthetic.

## Notes

- BLAST databases must not sit in a cloud-synced folder (OneDrive, Dropbox) — BLAST memory-maps them and
  placeholder files cannot be mapped (`Database memory map file error`).
- Under WSL, keep `--proteome-db-dir` on the native Linux filesystem (`~/blastdb`); the LMDB component is
  unreliable on `/mnt/c` (`MDB_INVALID: File is not an LMDB file`).
- Databases built by Windows BLAST+ and by Linux BLAST+ are not interchangeable. Run the whole analysis on
  one platform.

## Licence

MIT — see [LICENSE](LICENSE). The code is free to use, modify and redistribute, with attribution and
without warranty.

The genome assemblies analysed here are not redistributed in this repository. Every one is public and is
identified by its NCBI accession in `../TABLE1/genomes.tsv`; download them from NCBI under their own terms.

## Citation

If you use this code, please cite the paper:

> \<AUTHORS\>. \<TITLE\>. \<JOURNAL\> (\<YEAR\>). \<DOI\>

and, if you cite the code itself rather than the paper, the archived release:

> \<ZENODO DOI\>
