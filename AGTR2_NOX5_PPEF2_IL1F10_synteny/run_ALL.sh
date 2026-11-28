#!/bin/bash
# Rebuild everything downstream of the genome search, from the deposited search output.
#
# WHAT THIS DOES AND DOES NOT RE-RUN
# ----------------------------------
# It does NOT re-run the genome search. SYNTENY_SCAN.py tblastn's 15 proteins against 17
# assemblies and takes hours; its output is deposited as synteny_final.zip and nothing in this
# session changed the search code, so re-running it would reproduce the same locations. To do it
# anyway as a true end-to-end test, see run_SYNTENY.sh - that is a separate, long job.
#
# What it DOES re-run is everything that interprets that output, which is where every change of
# the last day was made:
#
#   1  assembly gap per locus          make_locus_n.py      -> LOCUS_N.tsv          (needs BLAST DBs)
#   2  gene vs its own paralogues      paralogue_floor.py   -> PARALOGUE_MARGIN.tsv
#   3  the figure and its source data  run_STATUS_HEATMAP.sh-> figures/
#   4  the workbook                    MAKE_LOCUS_TABLE.py  -> Locus_maps.xlsx
#   5  an INDEPENDENT re-derivation    VERIFY_LOCUS_TABLE.py
#   6  the per-cell evidence table     make_evidence_table.py -> EVIDENCE_TABLE.tsv
#   7  Materials and Methods           MAKE_METHODS.py      -> MATERIALS_AND_METHODS.md
#
# Step 5 is the point of the whole thing: it re-derives every call from the data files without
# importing any of the builder's code, so the two agree only if both are right. It is given the
# same parameters as step 4 deliberately - a verifier run with different settings would report
# differences that mean nothing.
#
# Every step writes to this folder. A run log with the exact versions is written at the end,
# because "BLAST 2.17.0+" turned out not to identify a compatible build and the log should say
# which one was used.
#
#   bash run_ALL.sh
#   PYTHON=~/miniconda3/bin/python3 bash run_ALL.sh      # to choose the interpreter
#   bash run_ALL.sh --skip-gaps                          # no BLAST databases to hand
set -euo pipefail
cd "$(dirname "$0")"

PY="${PYTHON:-python3}"
DB_DIR="${GAPCHECK_DB_DIR:-$HOME/bat_promoter_blast_databases}"
INTACT_PCT=60
STOP_FLANK=40
MAX_N=10
LOG="RUN_LOG_REANALYSIS.txt"
SKIP_GAPS=0
[ "${1:-}" = "--skip-gaps" ] && SKIP_GAPS=1

say () { echo; echo "=============================================================="; echo "$*"; echo "=============================================================="; }

# Every output except the workbook and the Methods is byte-identical between runs. Those two
# embed the moment they were made - the workbook in its document properties and its Provenance
# sheet, the Methods in its header and in the workbook md5 it records. Both honour
# SOURCE_DATE_EPOCH, so setting it makes the entire set reproducible:
#
#     SOURCE_DATE_EPOCH=1764259200 bash run_ALL.sh
#
# Unset, they record the real build time, which is what you want while working. Set it to the
# value printed in the run log of a deposited build and every byte comes back identical.
if [ -n "${SOURCE_DATE_EPOCH:-}" ]; then
    export SOURCE_DATE_EPOCH
fi

say "0. what we are running with"
if [ -n "${SOURCE_DATE_EPOCH:-}" ]; then
    echo "  SOURCE_DATE_EPOCH=$SOURCE_DATE_EPOCH - timestamps pinned, output is byte-reproducible"
else
    echo "  SOURCE_DATE_EPOCH not set - the workbook and Methods will carry the real build time"
fi
command -v "$PY" >/dev/null || { echo "no python at $PY" >&2; exit 1; }
"$PY" --version
"$PY" - <<'PY'
import importlib, sys
missing = []
for m in ("matplotlib", "openpyxl"):
    try:
        mod = importlib.import_module(m)
        print("  %-12s %s" % (m, getattr(mod, "__version__", "?")))
    except ImportError:
        missing.append(m)
        print("  %-12s MISSING" % m)
if missing:
    print("\n  matplotlib is needed for the figure, openpyxl for the workbook.")
    print("  install them, or expect those steps to fail.")
PY
if command -v blastdbcmd >/dev/null 2>&1; then
    echo "  blastdbcmd   $(blastdbcmd -version | head -1 | sed 's/blastdbcmd: //')  at $(command -v blastdbcmd)"
else
    echo "  blastdbcmd   MISSING"
fi

say "1. unpack the deposited search output"
if [ ! -f synteny_final/SYNTENY_locations.tsv ]; then
    test -f synteny_final.zip || { echo "no synteny_final.zip here" >&2; exit 1; }
    unzip -oq synteny_final.zip
fi
echo "  synteny_final/SYNTENY_locations.tsv  $(wc -l < synteny_final/SYNTENY_locations.tsv) lines"

say "2. assembly gap across every locus"
if [ "$SKIP_GAPS" = "1" ]; then
    echo "  skipped (--skip-gaps); the existing LOCUS_N.tsv will be used"
    test -f LOCUS_N.tsv || { echo "  ...but there isn't one. Run without --skip-gaps." >&2; exit 1; }
elif [ -d "$DB_DIR" ] && command -v blastdbcmd >/dev/null 2>&1; then
    "$PY" make_locus_n.py --synteny-dir synteny_final --db-dir "$DB_DIR" --out LOCUS_N.tsv | tail -15
else
    echo "  no BLAST databases at $DB_DIR - skipping, keeping the deposited LOCUS_N.tsv"
    test -f LOCUS_N.tsv || { echo "  ...and there isn't one." >&2; exit 1; }
fi

say "3. each gene against its own paralogues"
"$PY" paralogue_floor.py --synteny-dir synteny_final --out PARALOGUE_MARGIN.tsv | tail -8

say "4. the figure and its source data"
PYTHON="$PY" bash run_STATUS_HEATMAP.sh

say "5. the workbook"
"$PY" MAKE_LOCUS_TABLE.py synteny_final/SYNTENY_locations.tsv \
    --out Locus_maps.xlsx \
    --coords synteny_final/reference_gene_coords.tsv \
    --log synteny_final/SYNTENY_run_log.txt \
    --genomes genomes.tsv \
    --intact-pct "$INTACT_PCT" \
    --min-stop-context-identity "$STOP_FLANK" | tail -8

say "6. independent re-derivation of every call"
# Same parameters as step 5 on purpose: this checks the arithmetic, not the settings.
"$PY" VERIFY_LOCUS_TABLE.py Locus_maps.xlsx synteny_final/SYNTENY_locations.tsv \
    "--intact-pct=$INTACT_PCT" "--min-stop-context-identity=$STOP_FLANK" | tail -20

say "7. the per-cell evidence table"
"$PY" make_evidence_table.py \
    --values ../Gene_Loss_By_Depth_Rhinolophoid_Tree/status_heatmap_source_data.csv \
    --locus-n LOCUS_N.tsv \
    --margins PARALOGUE_MARGIN.tsv \
    --max-locus-pct-n "$MAX_N" \
    --out EVIDENCE_TABLE.tsv | tail -20

say "8. Materials and Methods"
"$PY" MAKE_METHODS.py --run synteny_final --out MATERIALS_AND_METHODS.md \
    --table Locus_maps.xlsx --figures figures --genomes genomes.tsv | tail -20

say "9. run log"
{
    echo "Re-analysis run log"
    echo "written          : $(date -u +%Y-%m-%dT%H:%M:%SZ)"
    echo
    echo "This records the interpretation steps only. The genome search was not re-run;"
    echo "its output came from synteny_final.zip as deposited."
    echo
    # Paths are written with $HOME collapsed to ~. The run log is deposited publicly and the
    # absolute path of an interpreter names the account it runs under; the version is the part
    # that matters for reproducing anything.
    echo "interpreter      : $("$PY" --version 2>&1)  at $(command -v "$PY" | sed "s|^$HOME|~|")"
    "$PY" - <<'PY'
import importlib
for m in ("matplotlib", "openpyxl", "numpy"):
    try:
        print("%-17s: %s" % (m, getattr(importlib.import_module(m), "__version__", "?")))
    except ImportError:
        print("%-17s: not installed" % m)
PY
    if command -v blastdbcmd >/dev/null 2>&1; then
        echo "blastdbcmd       : $(blastdbcmd -version | head -1 | sed 's/blastdbcmd: //')  at $(command -v blastdbcmd | sed "s|^$HOME|~|")"
        echo "                   NB a version string does not identify a compatible build: the"
        echo "                   databases here are readable only by the bioconda build, because"
        echo "                   the .ndb index is LMDB and builds differ in its on-disk layout."
    fi
    echo
    echo "SOURCE_DATE_EPOCH: ${SOURCE_DATE_EPOCH:-not set (workbook and Methods carry the real build time)}"
    echo
    echo "parameters       : --intact-pct $INTACT_PCT"
    echo "                   --min-stop-context-identity $STOP_FLANK"
    echo "                   --max-locus-pct-n $MAX_N"
    echo
    echo "outputs"
    for f in LOCUS_N.tsv PARALOGUE_MARGIN.tsv EVIDENCE_TABLE.tsv Locus_maps.xlsx \
             MATERIALS_AND_METHODS.md ../Gene_Loss_By_Depth_Rhinolophoid_Tree/status_heatmap.pdf ../Gene_Loss_By_Depth_Rhinolophoid_Tree/status_heatmap.png \
             ../Gene_Loss_By_Depth_Rhinolophoid_Tree/status_heatmap.svg ../Gene_Loss_By_Depth_Rhinolophoid_Tree/status_heatmap_source_data.csv; do
        [ -e "$f" ] && printf '  %-44s %10d bytes  %s\n' "$f" "$(stat -c%s "$f")" \
            "$(md5sum "$f" | cut -c1-12)"
    done
} | tee "$LOG"

say "done"
echo "  log: $(pwd)/$LOG"
