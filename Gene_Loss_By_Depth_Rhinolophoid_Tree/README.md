# Gene loss by depth in the rhinolophoid tree

Everything for this one figure, in one place: the image, the numbers behind every cell,
the caption, the methods, and the command that draws it.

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
| `status_heatmap.pdf` | 101,572 | `a63e22061501` |
| `status_heatmap.png` | 2,223,447 | `4265100ea3cc` |
| `status_heatmap.svg` | 330,738 | `c378ae82d5a8` |
| `status_heatmap_source_data.csv` | 20,683 | `d322850a74c0` |

## What it is drawn from

These live in `../AGTR2_NOX5_PPEF2_IL1F10_synteny/`, beside the scripts that read them;
they are not copied here, so there is no second set to drift.

| file | bytes | md5 |
|---|---|---|
| `synteny_final.zip` | 680,271 | `3d811f238d33` |
| `genomes.tsv` | 3,611 | `67c945e6861b` |
| `LOCUS_N.tsv` | 18,772 | `f76dab934e50` |
| `MAKE_STATUS_HEATMAP.py` | 24,986 | `bc1cdfcdda17` |
| `run_STATUS_HEATMAP.sh` | 3,954 | `b0f158564b6c` |
| `MAKE_LOCUS_TABLE.py` | 50,436 | `b8f49a7bbfa6` |
| `VERIFY_LOCUS_TABLE.py` | 13,750 | `f55275d29f62` |

## Redrawing it

```bash
cd ../AGTR2_NOX5_PPEF2_IL1F10_synteny
unzip -o synteny_final.zip
bash run_STATUS_HEATMAP.sh
```

The command writes its outputs into this folder. `VERIFY_LOCUS_TABLE.py` re-derives every
call independently of the script that made them and exits non-zero on any disagreement.

`RUN_LOG_REANALYSIS.txt` in that package lists these four files under their former path,
`figures/`, because that is where the run it records actually wrote them. It is a record
of what happened and is left as written; the sizes and checksums in it still match the
files here.

## Files

- `MATERIALS_AND_METHODS.md` — the methods for this figure, generated from the run
- `CAPTION.md` — the caption as submitted
- `status_heatmap.pdf` / `.png` / `.svg` — the figure
- `status_heatmap_source_data.csv` — one row per cell: the call, the percentage
  recovered, the assembly gap fraction, and whether a species-specific stop was counted
