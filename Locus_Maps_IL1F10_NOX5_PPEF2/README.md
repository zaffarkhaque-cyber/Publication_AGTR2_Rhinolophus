# Locus maps: IL1F10, NOX5 and PPEF2

Everything for this one figure, in one place: the image, the numbers behind it, the
caption where there is one, the methods, and how it was drawn.

## What is here

| file | bytes | md5 |
|---|---|---|
| `IL1F10_locus.pdf` | 51,995 | `8925ca1d8ec5` |
| `IL1F10_locus.png` | 895,151 | `961f8dbe19a3` |
| `IL1F10_locus.svg` | 51,619 | `58996cd1e146` |
| `NOX5_locus.pdf` | 45,209 | `a377e6024bd6` |
| `NOX5_locus.png` | 825,524 | `8fe7818fa6b7` |
| `NOX5_locus.svg` | 40,965 | `8f3970347ddd` |
| `PPEF2_locus.pdf` | 48,496 | `463ff238b1d2` |
| `PPEF2_locus.png` | 820,379 | `14181f5b9883` |
| `PPEF2_locus.svg` | 38,997 | `126e3d0f087d` |

## What it is drawn from

These live in `../AGTR2_NOX5_PPEF2_IL1F10_synteny/`, beside the scripts that read them; they are not copied here,
so there is no second set to drift.

| file | bytes | md5 |
|---|---|---|
| `synteny_final.zip` | 680,271 | `3d811f238d33` |
| `MAKE_LOCUS_FIGURE.py` | 14,579 | `bbe8fb91bf71` |
| `Locus_maps.xlsx` | 91,475 | `3ec2d7c046f1` |
| `EVIDENCE_TABLE.tsv` | 19,398 | `e31b52c9c4f8` |

## These three cannot currently be redrawn from this repository

Said here rather than discovered by whoever tries.

No command that produces these three panels is recorded anywhere in the repository. `run_ALL.sh`
has no locus-figure step, and there is no `run_LOCUS_FIGURES.sh`. Running the script that draws
them, `MAKE_LOCUS_FIGURE.py`, against the deposited `synteny_final/SYNTENY_locations.tsv` does not
return these files:

| | deposited here | drawn today by the deposited script |
|---|---|---|
| `IL1F10_locus.png` | 895,151 bytes, md5 `961f8dbe19a3` | 898,242 bytes, md5 `1369eb79f9cd` |
| panels produced | 3 (*IL1F10*, *NOX5*, *PPEF2*) | 15, one per cluster |

The sizes are within 0.3% of each other and the dpi is the same, so this is not a wrong parameter;
the script has moved on since these were drawn, by a small amount, and three panels were kept out
of the fifteen it emits.

So these are deposited as the figures that were published, and the script beside them is the
current one. They are not a matched pair, and nobody should assume they are.

**Two ways to close it, both the author's call.** Redraw the three with the current script and
replace these, which changes the published figures; or recover the version of
`MAKE_LOCUS_FIGURE.py` that drew them and deposit that alongside. Until one of those happens, the
figures stand on the coordinate tables in `Locus_maps.xlsx` and `EVIDENCE_TABLE.tsv`, which are
deposited, current, and independently re-derived by `VERIFY_LOCUS_TABLE.py`.

## What they show

One panel per gene cluster. Each species is a track drawn to scale in kilobases, every gene at the
coordinates `tblastn` reported for it. Where the target gene has no model, the gap between the two
neighbours that *were* found is marked and no box is drawn — nothing appears at a coordinate that
was not measured. Tracks are mirrored where the locus runs on the opposite strand so that every
track reads in the same gene order; the coordinates in `Locus_maps.xlsx` are the unmirrored ones,
as measured.
