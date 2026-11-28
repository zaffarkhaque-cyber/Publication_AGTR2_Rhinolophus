#!/bin/bash
# Redraw the status heat map, and write the figure's source data beside it.
#
# The figure was drawn with a custom title and custom column bands, and until now no script
# recorded that invocation: the deposit carried the drawn figure and the program that drew it,
# but not the arguments joining the two. This file is that missing link. The arguments below
# were recovered from the text inside the deposited status_heatmap.svg and verified by redrawing
# from synteny_final.zip: all 247 labels, percentages, band headings and the title matched the
# deposited figure exactly.
#
# Inputs come from synteny_final.zip, which is deposited alongside this script, so the figure can
# be regenerated without re-running the genome screen. Unpack it first:
#
#     unzip -o synteny_final.zip
#     bash run_STATUS_HEATMAP.sh
#
# Requires: python3 with matplotlib, and MAKE_LOCUS_TABLE.py beside MAKE_STATUS_HEATMAP.py.
set -e
cd "$(dirname "$0")"

IN="synteny_final/SYNTENY_locations.tsv"
if [ ! -f "$IN" ]; then
    echo "ERROR: $IN not found. Unpack the results first:  unzip -o synteny_final.zip" >&2
    exit 1
fi

# Set PYTHON to pick a particular interpreter, e.g. the environment that has matplotlib:
#   PYTHON=~/miniconda3/bin/python3 bash run_STATUS_HEATMAP.sh
PY="${PYTHON:-python}"
command -v "$PY" >/dev/null 2>&1 || PY=python3

# --column-groups orders the columns AND bands them by how deep in the tree each loss goes, so the
# figure states the ordering rather than leaving a reader to infer it. Each band carries the lost
# gene plus the neighbours that bracket it, which is what makes an absence legible as a pattern.
"$PY" MAKE_STATUS_HEATMAP.py "$IN" \
  --out        ../Gene_Loss_By_Depth_Rhinolophoid_Tree \
  --genomes    genomes.tsv \
  --intact-pct 60 \
  --dpi        600 \
  --format     png,pdf,svg \
  --values     ../Gene_Loss_By_Depth_Rhinolophoid_Tree/status_heatmap_source_data.csv \
  --min-stop-context-identity 40 \
  --locus-n    LOCUS_N.tsv \
  --max-locus-pct-n 10 \
  --title      "Gene loss by depth in the rhinolophoid tree" \
  --column-groups "Lost in Rhinolophus (AGTR2, PPEF2):PLS3,AGTR2,SLC6A14,NAAA,PPEF2,USO1;Lost in Rhinolophidae + Hipposideridae (NOX5):SPESP1,NOX5,GLCE;Lost across Rhinolophoidea (IL1F10):PAX8,PSD4,IL1RN,IL1F10"

# Row order and the lineage brackets on the right come from genomes.tsv, not from this script:
# species are drawn in the order that file lists them, and bracketed by its second column.
#
# --min-stop-context-identity 40 discards a stop codon when the WORSE of its two flanks aligns to
# the query below 40% identity - a stop sitting in sequence that is not recognisably the protein.
# Such stops come from a tblastn hit running past a splice boundary into the neighbouring intron
# and translating it in frame. The older within-10-residues rule catches that only when the
# over-run is short; these over-runs run to 18 and 27 residues and walked straight through it.
#
# The two flanks are measured SEPARATELY and the worse one used. An earlier version averaged them
# and was wrong: a read-through has one near-perfect flank and one of noise, and 100% averaged
# with 10% is 55%, which looks merely mediocre. PAX8 residue 188 survived an averaged 55% cut-off
# at 100%-before / 10%-after in Rousettus and 100%/20% in Myotis - and the same residue is hit in
# Macroderma, Myotis and Rousettus, three different families with fourteen clean species between
# them, which cannot be one ancestral mutation.
#
# 40 is not a round number picked by eye. Measured across every surviving stop in the screen, the
# worse flank is <= 30% for nineteen of them and >= 43% for the rest - 40 sits in that gap. The
# calls are also IDENTICAL for every threshold from 40% to 60%, so nothing here balances on the
# exact value. A genuine mid-exon nonsense mutation has two good flanks and survives: AGTR2
# residue 346 in H. larvatus measures 100% on both sides and is still counted.
