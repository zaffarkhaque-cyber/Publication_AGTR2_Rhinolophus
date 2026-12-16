# Classification of the bat genomes examined

**What this is:** the classification of the 20 bat species whose genomes are searched in this
study, drawn as an indented tree, with the script that draws it and the data it reads.

**What this is not:** a phylogeny. No tree was inferred here, no branch length is drawn, no node is
dated, and no character matrix was used. Nothing in this directory is evidence about how these bats
are related to one another. It is an index to the study's species, set out in the familiar nesting
so that a reader can see at a glance which of the four *Rhinolophus* sit beside which hipposiderids,
and how far away *Myotis* is.

This is a deposit of its own. It belongs to no figure's package and reads nothing from one, apart
from the species list it checks itself against.

## Where the classification comes from

`TAXONOMY.tsv` is supplied by the author. It is not derived, computed or inferred by anything in
this repository, and no script writes it. It is kept as a data file rather than built into
`SPECIES_TREE.py` so that the tree can be corrected by editing one row of a table, and so that what
the figure asserts is visible without reading any code.

`level` is nesting depth and nothing else. It reproduces the indentation of the source tree, in
which the families of Yangochiroptera sit at the same depth as the superfamilies of
Yinpterochiroptera, because no superfamily was interposed for them. **Depth is structural, not a
rank, and must not be read as one.**

## The check that runs before anything is drawn

The tips are compared against `../TABLE1/results/TABLE1.tsv` in both directions. Any disagreement
stops the script, and nothing is written:

| what it catches | how it is reported |
|---|---|
| a bat in the study that is not on the tree | `MISSING` |
| a species on the tree that the study never examined | `UNKNOWN` |
| a species that appears on the tree twice | `REPEATED` |
| a `group` value in `TABLE1.tsv` the script has not been told about | refuses to run |

The last of these matters most. The bats are identified by the `group` column — `Rhinolophus`,
`Hipposideridae` and `Other bats`. The non-bat groups are listed explicitly rather than treated as
whatever is left over, so a group added to `TABLE1.tsv` later cannot be classed as a non-bat by
silence; it stops this script until somebody says which it is.

This check exists because *Hipposideros caffer* had already gone missing from one tree in this
project. It is one of the three hipposiderids carrying the AGTR2 promoter gradient, and it is in
every analysis here. A species can be dropped from a hand-drawn tree without anything looking
wrong, which is exactly why the tree is not hand-drawn.

## Running it

    python3 SPECIES_TREE.py
    python3 SPECIES_TREE.py --out results/SPECIES_TREE_notitle --no-title

Needs Python 3 and matplotlib, and nothing else. No BLAST, no network, no genome.

Options: `--taxonomy` for a different tree, `--table1` if `TABLE1.tsv` is not where it is expected,
`--out` for the output stem, `--no-title` for a manuscript whose caption carries the title.

## Output

    results/SPECIES_TREE.png            400 dpi
    results/SPECIES_TREE.pdf            vector
    results/SPECIES_TREE_notitle.*      the same, without the title

The connectors are drawn as line segments rather than as the box-drawing characters of the source
tree, because no font this script can rely on is guaranteed to carry those glyphs, and a missing
glyph is published as a blank. Binomials are set in italic through matplotlib's mathtext, and a
name containing any character mathtext would reinterpret is left upright rather than silently
reworded on the page.

## Licence

See `LICENSE` in this directory.
