# Table 1 — is AGTR2 present in the genome?

`TABLE1.py` locates AGTR2 and its X-chromosome neighbours PLS3 and SLC6A14 (plus the paralogue
AGTR1) in each assembly, measures the PLS3–SLC6A14 interval and its N content, and where AGTR2 is
present but disrupted reports every stop codon and reading-frame change on human AGTR2 coordinates,
including those shared between species. `MAKE_FIGURE2.py` then draws those lesions as Figure 2.

No genome annotation is used; the assemblies are searched directly, so unannotated and newly
released genomes can be used.

The companion scan — *is there any AGTR2 sequence left between PLS3 and SLC6A14?* — is a separate
analysis in its own folder, [`FIGURE3_Intergenic_Pseudogene_Screen/`](../FIGURE3_Intergenic_Pseudogene_Screen).
This folder answers only whether AGTR2 is anywhere in the assembly.

## Why the results can be trusted

The analysis reports its controls before its results, and fails visibly rather than quietly.

| Control | What it requires |
|---|---|
| **Gene presence** | species with AGTR2 reported in the literature must return an intact gene; species with published loss must return none |
| **Disruption calling** | every species with an intact AGTR2 must show *no* stop codon and *no* frame change — if intact genes carry lesions, lesion calls cannot be trusted |
| **Assembly gaps** | N content and longest N run reported per interval, so an absence inside a gap is not mistaken for a deletion |
| **Table against figure** | `MAKE_FIGURE2.py` refuses to draw if its lesion counts disagree with the stop-codon column of `TABLE1.tsv` |

The orthology step is what separates AGTR2 from AGTR1 and real PLS3 from PLS1, LCP1 and retrocopies:
every gene model, and every exon hit within it, must have the query gene itself as its best match in
the complete human proteome.

**The stop-codon count is a property of the locus, not of one gene model.** Every orthologous model
at the locus is read, not only the highest-scoring one, and stop codons are deduplicated by genome
position. Where a lower-ranked model sits inside a higher-ranked one it contributes its own lesions,
which is why *Hipposideros armiger* reports 4 and *Hipposideros larvatus* 7 rather than the 2 and 5
a top-model count gives.

## Requirements

- Python 3.8+ (standard library only for `TABLE1.py`)
- [NCBI BLAST+](https://blast.ncbi.nlm.nih.gov/) 2.13+ (`tblastn`, `blastp`, `makeblastdb`, `blastdbcmd`) on the `PATH`
- For the figure, the table document and the workbook: `matplotlib`, `python-docx`, `pandas`, `openpyxl`

## Quick start

1. Download the human reference from NCBI Datasets, assembly **GCF_000001405.40**, selecting
   **Protein (FASTA)** and **Annotation features (GFF)**.
2. Download each assembly listed in `genomes.tsv` (accession column) as **Genome sequences (FASTA)**
   and put the path to each zip in the last column.
3. Edit the paths at the top of `run_TABLE1.sh`, then:

```bash
bash run_TABLE1.sh   # Table 1, the lesion table, Figure 2, the stop-codon figure,
                     # the Word table and the workbook
```

Or call the scripts directly:

```bash
python TABLE1.py --reference human.zip --genomes genomes.tsv --out results \
                 --db-dir /path/to/blast_databases

python MAKE_FIGURE2.py results results/FIGURE2
```

BLAST databases are built once in `--db-dir` and reused, and only if built from the same file, so a
swapped assembly cannot be used silently.

## Inputs

**`genomes.tsv`** — tab-separated, `#` comments ignored:

```
species <TAB> group <TAB> expected_AGTR2 <TAB> assembly accession <TAB> path to the NCBI zip
```

`expected_AGTR2` is `present` (control: must be found), `absent` (published loss; control: must not
be found) or `test`. The accession is permanent; the path is machine-specific and must be edited.

The last column of the deposited `genomes.tsv` reads `genomes/<accession>.zip` rather than the paths
of the machine that ran the analysis, so the list records what was analysed without publishing
anyone's directory layout. It follows that the deposited list cannot have the same md5 as the list
that was read, and `TABLE1_run_log.txt` therefore records two checksums: the md5 of the file as
read, which is specific to that machine, and a **content md5** taken over the first four columns
alone — species, group, `expected_AGTR2` and accession. The deposited `genomes.tsv` yields the same
content md5 as the list that produced `results/`, `feace146c9a6a001103e99b3fa11087c`, so the input to
the published run can be verified from this repository. The run log names that list
`genomes_local.tsv`: it is this file with the path column pointed at one machine's copies of the
assemblies, and it is not deposited.

## Outputs

`TABLE1.py` → `results/`

| File | Contents |
|---|---|
| `TABLE1.tsv` | one row per genome: AGTR2 call, locations, interval length, N content, best remaining hit |
| `TABLE1_disruptions.tsv` | every stop codon and frame change, with codon and genome coordinate |
| `TABLE1_shared_disruptions.txt` | which lesions are shared between species; disruption negative control |
| `TABLE1_gene_models.tsv` | every gene model for every query and genome, with its orthology assignment |
| `TABLE1_alignment.fasta` | each species' AGTR2 projected onto human coordinates |
| `TABLE1_controls.txt`, `TABLE1_methods.txt`, `TABLE1_run_log.txt` | controls, generated Methods, versions and checksums |

The other scripts read those files and write nothing of their own:

| Script | Writes |
|---|---|
| `MAKE_FIGURE2.py` | `results/FIGURE2.png` / `.pdf` — the manuscript's Figure 2 |
| `MAKE_TABLE1_DOCX.py` | `TABLE1.docx` — Table 1 and its caption as a Word table, written locally and not deposited |
| `TABLE1_stop_codon_map.py` | `results/TABLE1_stop_codon_map.*` — a diagnostic view of the same lesions |
| `TABLE1_to_excel.py` | `TABLE1_results.xlsx` — every output sheet in one workbook |

Nothing in `TABLE1_methods.txt` or in the figure is typed by hand: every value is read from the run
that produced it, so the text cannot drift from what was executed.

Large intermediates — the human proteome FASTA, its symbol table and the raw tblastn output — are
rebuilt by any run and are not deposited; see `.gitignore`.

## Reproducing the published run

`results/` holds the output of the published run. With the same assemblies and the same commands,
every file should be reproduced apart from timestamps and paths. `TABLE1_run_log.txt` records the
script checksum, the BLAST version and all parameters; absolute paths in it are replaced by `<PATH>`.

PNG output is byte-reproducible. PDF is not: matplotlib embeds a creation date, so compare the PNG.

## Notes

- **BLAST databases must not live on a cloud-synced folder** (OneDrive, Dropbox). BLAST memory-maps
  its databases and placeholder files cannot be mapped; the symptom is `Database memory map file error`.
- **Under WSL**, use `--proteome-db-dir` to build the human proteome database on the native Linux
  filesystem (for example `~/blastdb`). Its LMDB component is unreliable on a `/mnt/c` mount; the
  symptom is `MDB_INVALID: File is not an LMDB file`.
- Chromosome names come from each assembly's own FASTA titles, so numbering is not comparable between
  species. Only the X is meaningful across mammals; in birds the orthologous genes are autosomal.
- An absence is only as strong as the interval evidence. An interval containing a long run of N cannot
  exclude a hidden gene, which is why the N columns are reported per species.
- An absence is also conditional on the search: it states that no orthologous AGTR2 model was
  recovered anywhere in the assembly, to the depth the screen reached.

## Terminology

The same three words are used here, in the table, in the figure and in the paper:

- **Intact** — an AGTR2 model recovering at least 60% of the query with no internal stop codon.
- **Disrupted** — a model carrying internal stop codons or recovered in several pieces. This is the
  observation. *Pseudogene* is the interpretation of it and is not used as a call.
- **Absent** — no AGTR2 model anywhere in the assembly.

The individual lesions are **inactivating mutations**: internal stop codons and frameshifts.

## Licence

MIT. See [`LICENSE`](LICENSE).

## Citation

Haque ZK. *Loss of AGTR2 orthology in* Rhinolophus. Manuscript in preparation.

Code and the output of the published run:
<https://github.com/zaffarkhaque-cyber/Publication_AGTR2_Rhinolophus>

Replace this section with the journal reference on acceptance.
