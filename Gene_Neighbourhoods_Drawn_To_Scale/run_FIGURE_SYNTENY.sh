#!/usr/bin/env bash
# The command that draws the gene-neighbourhood figure. Run from the repository root.
#
# The script reads results/PROTEINS.tsv from beside itself and writes the figure and its
# coordinate table into this folder. Verified: the PNG and the TSV come back byte-identical to
# the copies deposited here.
set -euo pipefail
cd "$(dirname "$0")/.."
PY="${PYTHON:-python3}"
"$PY" make_synteny_figure.py --out "Gene_Neighbourhoods_Drawn_To_Scale"
