# Gene neighbourhoods drawn to scale

Everything for this one figure, in one place: the image, the numbers behind it, the
caption where there is one, the methods, and how it was drawn.

## What is here

| file | bytes | md5 |
|---|---|---|
| `FIGURE_synteny.pdf` | 60,128 | `9b1de512b485` |
| `FIGURE_synteny.png` | 883,629 | `5777c6d9cd61` |
| `MATERIALS_AND_METHODS.md` | 514 | `9361e2335945` |
| `SYNTENY_COORDINATES.tsv` | 14,065 | `f9252c1a34ac` |
| `run_FIGURE_SYNTENY.sh` | 459 | `92fad50d0ffa` |

## What it is drawn from

These live in `../`, beside the scripts that read them; they are not copied here,
so there is no second set to drift.

| file | bytes | md5 |
|---|---|---|
| `results/PROTEINS.tsv` | 39,085 | `0c6a06c990be` |
| `make_synteny_figure.py` | 14,877 | `ca5672b3d81d` |
| `genomes.tsv` | 3,683 | `a88aaafdad69` |

## Redrawing it

```bash
cd ..
bash Gene_Neighbourhoods_Drawn_To_Scale/run_FIGURE_SYNTENY.sh
```

## Reproducibility

Checked rather than claimed. Running the command above against the deposited
`results/PROTEINS.tsv` returns `FIGURE_synteny.png` and `SYNTENY_COORDINATES.tsv`
**byte-identical** to the copies in this folder. The PDF differs only in its embedded creation
time, which is the one thing in it that is not the drawing.

The figure prints the md5 of its input into its own footer, so a reader can confirm from the image
alone that it was drawn from the table deposited beside it.

## What it shows

Each row is one scaffold region in one genome. Boxes sit at the coordinates `tblastn` reported, on
a common base-pair axis, so the spacing on the page is the spacing in the assembly. The number at
the right of each row is the span from the first to the last gene recovered on that scaffold.

The point of the figure is that an absence is only as good as the evidence that the region was
looked at: where *NOX5* is fragmentary the interval collapses, while the neighbour has not moved
and the scaffold has not broken.

*PPEF2* has no panel here because its neighbours *NAAA* and *USO1* were not queried in the search
this figure draws on. That is stated in the figure's own caption rather than left as a gap a reader
has to notice.
