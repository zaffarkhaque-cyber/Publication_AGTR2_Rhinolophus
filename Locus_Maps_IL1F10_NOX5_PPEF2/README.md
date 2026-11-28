# Locus maps: IL1F10, NOX5 and PPEF2

Everything for this one figure, in one place: the image, the numbers behind it, the
caption where there is one, the methods, and how it was drawn.

## What is here

| file | bytes | md5 |
|---|---|---|
| `IL1F10_locus.pdf` | 53,397 | `b5324cfe2c8c` |
| `IL1F10_locus.png` | 967,389 | `9bf98a9b1853` |
| `IL1F10_locus.svg` | 54,937 | `f0d7a3991db5` |
| `MATERIALS_AND_METHODS.md` | 2,486 | `fc97aee229bd` |
| `NOX5_locus.pdf` | 47,441 | `689a03faf00f` |
| `NOX5_locus.png` | 916,257 | `3f778ae324bc` |
| `NOX5_locus.svg` | 50,692 | `cc341141b18a` |
| `PPEF2_locus.pdf` | 50,010 | `ad4d986f7165` |
| `PPEF2_locus.png` | 887,825 | `ac37c1240684` |
| `PPEF2_locus.svg` | 44,230 | `830e575d66ca` |
| `README.md` | 3,130 | `832c2e5eb1d7` |

## What it is drawn from

These live in `../AGTR2_NOX5_PPEF2_IL1F10_synteny/`, beside the scripts that read them; they are not copied here,
so there is no second set to drift.

| file | bytes | md5 |
|---|---|---|
| `synteny_final.zip` | 680,271 | `3d811f238d33` |
| `MAKE_LOCUS_FIGURE.py` | 22,376 | `2c2b5e89bf74` |
| `run_LOCUS_FIGURES.sh` | 6,952 | `d188ea1ed9fb` |
| `Locus_maps.xlsx` | 91,475 | `3ec2d7c046f1` |
| `EVIDENCE_TABLE.tsv` | 19,398 | `e31b52c9c4f8` |

## Redrawing it

```bash
cd ../AGTR2_NOX5_PPEF2_IL1F10_synteny
cd ../AGTR2_NOX5_PPEF2_IL1F10_synteny && unzip -o synteny_final.zip && bash run_LOCUS_FIGURES.sh
```

## How these were drawn

`run_LOCUS_FIGURES.sh`, in `../AGTR2_NOX5_PPEF2_IL1F10_synteny/`, is the command. Unpack the
deposited inputs and run it:

    cd ../AGTR2_NOX5_PPEF2_IL1F10_synteny
    unzip -o synteny_final.zip
    bash run_LOCUS_FIGURES.sh

It writes the nine files in this folder and nothing else. Two consecutive runs produce every one
of them byte for byte identical, which is what lets `MANIFEST.md5` checksum them: the script pins
`SOURCE_DATE_EPOCH` and matplotlib's `svg.hashsalt`, because otherwise a PDF carries the moment it
was written and an SVG carries element ids salted per process, and two runs over identical data
would differ in those alone.

An earlier deposit of these panels said they could not be redrawn from this repository. That was
wrong, and the reason is worth recording. Two different tables are named `SYNTENY_locations.tsv` -
one in a `synteny_results/` directory holding a single cluster, one inside `synteny_final.zip`
holding fifteen - and the deposited script had been run against the wrong one, producing fifteen
panels instead of three. The script had not drifted from the figures. What was missing was the
command and the inputs, and both are here now.

## Why IL36RN appears on the IL1F10 panel

The reference places the genes of that locus in this order:

    PAX8 - PSD4 - IL1RN - [IL1F10] - IL36RN - IL37 - IL1B - IL1A

IL1RN and IL36RN are the genes immediately flanking *IL1F10*, 28 kb and 9 kb from it. The screen
nevertheless defines the cluster's outer flanks as IL1B and IL1A, and those two sit **3.1 Mb** from
IL1RN in all four *Rhinolophus*, both *Hipposideros* and *Aselliscus* - a rearrangement specific to
that lineage, since the reference places them only 100-140 kb away. At that distance they cannot
bracket anything, and seven of the nine absences would be marked on one side only: the figure would
show the gene as unbracketed where its neighbour is 34 kb away.

IL36RN is within 68 kb of IL1RN on a single scaffold in all 17 assemblies, and 34-41 kb in every
one of the nine that lack *IL1F10*, so all nine absences are bracketed on both sides. It is drawn
with `--add-anchors`, using the measurement made under its own cluster search - it was searched as
a target in its own right as well as an anchor - and the figure's footnote says so. The coordinates
are the same chained `tblastn` model and the same reciprocal-best-`blastp` test either way.

## What they show

One panel per gene cluster. Each species is a track drawn to scale in kilobases, every gene at the
coordinates `tblastn` reported for it. Where the target gene has no model, the gap between the two
neighbours that *were* found is marked with a ✕ and no box is drawn — nothing appears at a
coordinate that was not measured. Tracks are mirrored where the locus runs on the opposite strand
so that every track reads in the same gene order; the coordinates in `Locus_maps.xlsx` are the
unmirrored ones, as measured.

Absences bracketed on both sides: nine of nine for *IL1F10*, four of four for *PPEF2*. *NOX5* is
recovered in all 17 assemblies, so that panel has no gap to mark.

A gene more than 300 kb from the rest of its locus is noted in words at the end of its row rather
than drawn, so that one distant copy cannot set the scale for the whole panel. The IL1A and IL1B
notes on the *IL1F10* rows are that rule working: they report the 3.1 Mb separation rather than
hiding it.

## One gene is missing from the PPEF2 panel, and it should not be

*G3BP2* is defined as a *PPEF2* flanker and is recovered in 0 of 17 assemblies in
`synteny_final/SYNTENY_locations.tsv`, so it is left out of the panel and the run says so on
stdout. That figure is wrong. `synteny_final/PPEF2/PPEF2_gene_models.tsv`, deposited beside it,
records *G3BP2* as a rank-1 model with `orthologous to query = yes` in all 17 assemblies at 370-508
summed bits, and the gene is plainly annotated in human, mouse and *Rhinolophus hipposideros*. The
two deposited files contradict each other and the locations table is the one that is wrong.

It changes no result. An absence call requires at least two anchors placing the locus, and every
absence in this work rests on three or four: *AGTR2* and *PPEF2* on three each in the four
*Rhinolophus*, *IL1F10* on four in all nine rhinolophoids. The panels are unaffected for the same
reason. It is recorded here because a reader who opens both files will see the conflict, and
because it is being investigated separately rather than patched out of sight.
