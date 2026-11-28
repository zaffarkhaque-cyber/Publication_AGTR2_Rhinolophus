#!/bin/bash
# Draw the three locus maps: IL1F10, NOX5 and PPEF2.
#
# Until now no script recorded this invocation. The deposit carried three drawn panels and a
# program that no longer produced them, and the reason was not a changed script but a changed
# INPUT: the panels were drawn in November 2026 from synteny_results/, an earlier scan that held
# one cluster in SYNTENY_locations.tsv and three in SYNTENY_locations_maxintron1Mb.tsv, while
# every other figure and table in this package is built from synteny_final/, the later whole-run
# scan that holds fifteen. Two different tables share the basename SYNTENY_locations.tsv, which is
# what made the old figures look unreproducible.
#
# This script draws them from synteny_final/ instead - the same table Locus_maps.xlsx, TABLE1 and
# the status heat map are built from - so the figure now agrees with the numbers printed beside it.
# Nothing is lost by the change and something is gained:
#
#   * every NOX5 target model is identical between the two scans (17 of 17 assemblies), and every
#     PPEF2 one (13 of 13). The --max-intron 1Mb setting that the old NOX5 and PPEF2 panels were
#     drawn with made no difference to a single model, so it is not a parameter being discarded.
#   * IL1F10 in Rousettus aegyptiacus recovers 185 residues here against 101 before.
#   * each locus gains two flanking genes the older tables do not contain at all: IL1B and IL1A
#     for IL1F10, CORO2B and PAQR5 for NOX5, SDAD1 for PPEF2 (0 of 17 assemblies in the old
#     tables, 16-17 of 17 here). Each panel therefore brackets its locus with five genes instead
#     of three, which is the whole point of the figure.
#
# --genes pins the three panels explicitly. Without it the script draws every cluster in the
# input, so this same table would silently produce fifteen panels; the published set must be a
# stated choice, not a consequence of which file was passed.
#
# Inputs come from synteny_final.zip, deposited alongside this script, so the figures can be
# redrawn without re-running the genome screen. Unpack it first:
#
#     unzip -o synteny_final.zip
#     bash run_LOCUS_FIGURES.sh
#
# Requires: python3 with matplotlib.
set -e
cd "$(dirname "$0")"

IN="synteny_final/SYNTENY_locations.tsv"
if [ ! -f "$IN" ]; then
    echo "ERROR: $IN not found. Unpack the results first:  unzip -o synteny_final.zip" >&2
    exit 1
fi

# Set PYTHON to pick a particular interpreter, e.g. the environment that has matplotlib:
#   PYTHON=~/miniconda3/bin/python3 bash run_LOCUS_FIGURES.sh
PY="${PYTHON:-python}"
command -v "$PY" >/dev/null 2>&1 || PY=python3

# matplotlib stamps a PDF with the moment it was written, so two runs over identical data differ
# in that one field and the figure cannot be checksummed. Pinning the clock makes every output
# byte-reproducible - verified: with this set, two consecutive runs give identical PNG and
# identical PDF; without it the PDFs differ. 1795824000 is 2026-11-28 00:00:00 UTC, the date this
# figure set was drawn. Override it only to show that the pin is what makes the bytes stable.
export SOURCE_DATE_EPOCH="${SOURCE_DATE_EPOCH:-1795824000}"

# The typeface is PINNED, not auto-selected. Left to pick the first installed of Arial,
# Helvetica, Liberation Sans, Nimbus Sans, Arimo, DejaVu Sans, this figure would change the day
# someone ran `apt install fonts-liberation` on the machine - the data identical, the bytes
# different, and nothing in the command to say why. Pinning makes the figure a function of this
# script alone.
#
# DejaVu Sans is the pin because it is what every other figure in this paper is set in: the status
# heat map, the synteny figure, the gene-status and recovery figures, the orthology and intergenic
# scans, the promoter figure and the TABLE1 stop-codon map are all DejaVuSans, verified by reading
# the embedded fonts out of each deposited PDF. Three panels in Liberation Sans would make the
# figure set inconsistent, which is worse than the whole set being in a face journals did not ask
# for. It also always works: DejaVu Sans ships with matplotlib, so this never falls back silently.
#
# Journals ask for Arial, and Liberation Sans is metrically identical to it. Moving to it is the
# right end state - but it is a change to EVERY figure in the paper, made deliberately and
# reviewed as a set, not a side effect of redrawing three of them:
#
#     sudo apt install fonts-liberation
#     FONT="Liberation Sans" bash run_LOCUS_FIGURES.sh      # and the same for every other figure
#
# Naming a font that is not installed is a hard error rather than a quiet substitution, and
# whichever face is used is printed on the figure itself.
FONT="${FONT:-DejaVu Sans}"

"$PY" MAKE_LOCUS_FIGURE.py "$IN" \
  --genes  IL1F10,NOX5,PPEF2 \
  --add-anchors "IL1F10:IL36RN" \
  --out    ../Locus_Maps_IL1F10_NOX5_PPEF2 \
  --coords synteny_final/reference_gene_coords.tsv \
  --dpi    600 \
  --format png,pdf,svg \
  --max-gap 300 \
  ${FONT:+--font "$FONT"}

# --add-anchors "IL1F10:IL36RN" is the one line here that changes what the IL1F10 panel argues,
# so it is worth stating why. The reference places these genes in this order:
#
#     PAX8 - PSD4 - IL1RN - [IL1F10] - IL36RN - IL37 - IL1B - IL1A
#
# IL1RN and IL36RN are the genes immediately flanking IL1F10, 28 kb and 9 kb from it. The scan
# nevertheless defines the cluster's outer flanks as IL1B|IL1A, and those two sit 3.1 Mb from
# IL1RN in all four Rhinolophus, both Hipposideros and Aselliscus - a rearrangement specific to
# that lineage, since they are only ~100-140 kb away in the reference. They therefore fall outside
# the 300 kb core and cannot bracket anything, which left seven of the nine absences marked on one
# side only: the figure showed the locus as unbracketed where it is in fact bracketed within 34 kb.
#
# IL36RN fixes that. It is within 68 kb of IL1RN on a single scaffold in 17 of 17 assemblies, and
# 34-41 kb in every one of the nine species that lack IL1F10, so all nine absences are bracketed
# on both sides. It is measured in this same table under its own cluster heading, because it was
# also searched as a target in its own right - the same chained tblastn model and the same
# reciprocal-best-blastp test. The figure's footnote says so rather than leaving a reader to
# wonder why a gene appears here that the IL1F10 cluster definition does not list.

# --max-gap 300 keeps the scale honest: a copy of a cluster gene sitting more than 300 kb from the
# rest of the locus is noted in words at the end of its row rather than drawn, because one distant
# copy would otherwise set the axis for the whole panel and squash every real locus into the
# margin. It is reported, never dropped.
#
# G3BP2 is defined as a PPEF2 flanker but is recovered in 0 of 17 assemblies, so it is left out of
# that panel and the run says so on stdout. A gene that appears nowhere must not take a colour in
# the legend that a reader will then hunt for.
