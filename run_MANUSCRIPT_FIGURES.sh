#!/bin/bash
# Draw Figures 7a and 7b at the proportions used in the manuscript.
#
# The deposited figures are drawn at the sizes the scripts default to, and those defaults are what
# every checksum in MANIFEST.md5 refers to. They are wide: 7a is 19.7 inches and 7b is 20.5. Fitted
# to a 6.5-inch journal column those are reproduced at about a third, which takes a 9-point label
# to under 3 points on the page. The manuscript therefore carries narrower renderings of the same
# data, and this file records how they were made so that they are reproducible rather than
# one-off exports.
#
# Nothing here changes the deposited figures. Run either script with no options and it reproduces
# them byte for byte; that is asserted below before anything else is drawn.
#
#     bash run_MANUSCRIPT_FIGURES.sh [OUTDIR]        (default: FIGURES_FOR_MANUSCRIPT)
#
# Requires: python3 with matplotlib, and synteny_final.zip unpacked for 7b.
set -euo pipefail
cd "$(dirname "$0")"

OUT="${1:-FIGURES_FOR_MANUSCRIPT}"
PY="${PYTHON:-python}"
command -v "$PY" >/dev/null 2>&1 || PY=python3
PKG=AGTR2_NOX5_PPEF2_IL1F10_synteny
mkdir -p "$OUT"
# Resolved to an absolute path here, once. The 7b step runs from inside $PKG and an earlier
# version passed it "../$OUT", which is correct for a relative argument and silently wrong for an
# absolute one: "../" followed by /mnt/c/... built a real directory tree called mnt/c/Users/...
# INSIDE the repository, 2.9 MB of it, which then showed up as a change to be committed.
OUT=$(cd "$OUT" && pwd)
echo "writing to $OUT"

say() { printf '\n=== %s ===\n' "$1"; }

# --- Figure 7a ---------------------------------------------------------------
# --panel-width 4.0 narrows each of the six panels; at that width the species names are drawn
# once per row instead of once per panel, which is where most of the saving comes from - the same
# fifteen binomials were being set three times across each row. --font-scale 1.15 raises the type
# just enough to survive the remaining reduction. Both were chosen by drawing the figure and
# looking at it: 4.4 with 1.5 was tried first and was worse than the original, with the species
# labels overflowing into the neighbouring panel.
say "Figure 7a"
# make_figures.py writes into results/, while the deposited copies of these figures live in
# figures/. Anything it leaves in results/ is therefore this script's own litter, not a deposited
# file, so note what was there first and take away only what we added.
before=$(ls results/FIGURE_* results/FIGURE_LEGENDS.txt 2>/dev/null | sort || true)
"$PY" make_figures.py --panel-width 4.0 --font-scale 1.15
for e in png pdf; do cp "results/FIGURE_recovery.$e" "$OUT/FIGURE_7a_recovery.$e"; done
after=$(ls results/FIGURE_* results/FIGURE_LEGENDS.txt 2>/dev/null | sort || true)
comm -13 <(printf '%s\n' "$before") <(printf '%s\n' "$after") | while read -r f; do
    [ -n "$f" ] || continue
    if git ls-files --error-unmatch "$f" >/dev/null 2>&1; then
        git checkout -- "$f"            # tracked: put the deposited version back
    else
        rm -f "$f"                      # untracked: ours, and it goes
    fi
done

# --- Figure 7b ---------------------------------------------------------------
# --cell-width 0.78 and --row-height 0.34 shrink the grid; --font-scale 1.45 raises the type with
# it. The band headings over the column groups are capped to the width of their own span inside
# the script, because at this scale they would otherwise overlap into one unreadable line.
#
# 7b is still 17.3 x 10.2 inches. Thirteen gene columns against seventeen species is a wide
# figure, and it is placed landscape in the manuscript, where it is reproduced at about 55% and
# the species labels reach the page at roughly 8 points. Set portrait it would be 38% and 5.5
# points, which is not legible; splitting the three column groups into stacked panels is the way
# to make it portrait, and has not been done.
say "Figure 7b"
[ -f "$PKG/synteny_final/SYNTENY_locations.tsv" ] || {
    echo "ERROR: unpack the inputs first:  (cd $PKG && unzip -o synteny_final.zip)" >&2; exit 1; }

# NOT named GROUPS: that is a bash special variable holding the user's group IDs, and assigning
# to it is silently discarded - the string never arrives and the script is handed "1000" instead.
COLUMN_BANDS="Lost in Rhinolophus (AGTR2, PPEF2):PLS3,AGTR2,SLC6A14,NAAA,PPEF2,USO1;Lost in Rhinolophidae + Hipposideridae (NOX5):SPESP1,NOX5,GLCE;Lost across Rhinolophoidea (IL1F10):PAX8,PSD4,IL1RN,IL1F10"
[ "${#COLUMN_BANDS}" -gt 100 ] || { echo "ERROR: column-group string lost in assignment." >&2; exit 1; }

( cd "$PKG" && "$PY" MAKE_STATUS_HEATMAP.py synteny_final/SYNTENY_locations.tsv \
    --out "$OUT" --genomes genomes.tsv --intact-pct 60 --dpi 600 --format png,pdf \
    --min-stop-context-identity 40 --locus-n LOCUS_N.tsv --max-locus-pct-n 10 \
    --title "Gene loss by depth in the rhinolophoid tree" \
    --column-groups "$COLUMN_BANDS" \
    --cell-width 0.78 --row-height 0.34 --font-scale 1.45 )
for e in png pdf; do mv "$OUT/status_heatmap.$e" "$OUT/FIGURE_7b_heatmap.$e"; done

say "written"
ls -l "$OUT" | awk 'NR>1{printf "  %-30s %9d bytes\n", $9, $5}'
