# Gene loss by depth in the rhinolophoid tree

Everything for this one figure, in one place: the image, the numbers behind it, the
caption where there is one, the methods, and how it was drawn.

| | |
|---|---|
| genes | 13 |
| assemblies | 17 |
| calls | 221 |
| Intact | 195 |
| Degraded | 8 |
| Absent | 17 |
| Undetermined | 1 |

Lineage bands, in the order the figure draws them: Rhinolophus (4), Hipposideridae (3), Megadermatidae (2), Other bats (7), Mammals (1).

## What is here

| file | bytes | md5 |
|---|---|---|
| `CAPTION.md` | 2,417 | `2f2dc359ebf7` |
| `MATERIALS_AND_METHODS.md` | 3,438 | `5b2d9b9f6813` |
| `README.md` | 2,299 | `8871c29a4a31` |
| `status_heatmap.pdf` | 101,572 | `a63e22061501` |
| `status_heatmap.png` | 2,223,447 | `4265100ea3cc` |
| `status_heatmap.svg` | 330,738 | `c378ae82d5a8` |
| `status_heatmap_source_data.csv` | 20,683 | `d322850a74c0` |

## What it is drawn from

These live in `../AGTR2_NOX5_PPEF2_IL1F10_synteny/`, beside the scripts that read them; they are not copied here,
so there is no second set to drift.

| file | bytes | md5 |
|---|---|---|
| `synteny_final.zip` | 680,271 | `3d811f238d33` |
| `genomes.tsv` | 3,611 | `67c945e6861b` |
| `LOCUS_N.tsv` | 18,772 | `f76dab934e50` |
| `MAKE_STATUS_HEATMAP.py` | 24,986 | `bc1cdfcdda17` |
| `run_STATUS_HEATMAP.sh` | 3,954 | `b0f158564b6c` |
| `VERIFY_LOCUS_TABLE.py` | 13,750 | `f55275d29f62` |

## Redrawing it

```bash
cd ../AGTR2_NOX5_PPEF2_IL1F10_synteny
bash run_STATUS_HEATMAP.sh
```

## What each file is

- `status_heatmap.pdf` / `.png` / `.svg` — the figure. The PDF is the one to submit; the SVG is
  editable if a journal asks for changes to type or size.
- `status_heatmap_source_data.csv` — the figure as a table, one row per cell: the call, the
  percentage of the reference protein recovered, the assembly gap fraction at that locus, the
  paralogue margin, and whether a species-specific stop codon was counted. A reader who distrusts
  a colour can read the number.
- `CAPTION.md` — the caption as it will be submitted.
- `MATERIALS_AND_METHODS.md` — the methods for this figure, generated from the run.

## How to read a cell

Each cell gives the percentage of the reference protein recovered by the chained `tblastn` model.
An asterisk marks a gene called Intact on coverage that nonetheless carries an in-frame stop seen
in that species alone; such a stop does not change the call, because a mutation inherited from a
common ancestor recurs at one residue across species whereas an alignment artefact does not.

`Undetermined` is not a weaker `Absent`. It means the locus could not be assessed at all — fewer
than two anchor genes found, or a low recovery figure over a locus that is at least 10% ambiguous
bases. It reports what the assembly could not read, not what the genome does not contain.

## The run log and these paths

`RUN_LOG_REANALYSIS.txt` in the synteny package lists these four files under their former path,
`figures/`, because that is where the run it records actually wrote them. It is a record of what
happened and is left as written; the sizes and checksums in it still match the files here.
