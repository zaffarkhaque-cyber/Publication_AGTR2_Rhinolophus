#!/bin/bash
# Reproduce TABLE1: AGTR2 locus evaluation across the genomes listed in genomes.tsv.
# Edit the two paths below for your machine, then: bash run_TABLE1.sh
# PROTEOME_DB_DIR only needs changing if $HOME/blastdb is not on a native Linux filesystem.
set -e
cd "$(dirname "$0")"

# Each path can also be given as an environment variable (see ../REPRODUCE.md).
REFERENCE="${AGTR2_REFERENCE:-/path/to/human_GCF_000001405.40.zip}"   # NCBI Datasets: Protein (FASTA) + Annotation features (GFF)
DB_DIR="${AGTR2_DB_DIR:-/path/to/blast_databases}"                    # NOT inside OneDrive/Dropbox
# The human proteome database is built here. Under WSL keep it on the native Linux filesystem:
# BLAST memory-maps its databases and the LMDB (.pdb) component is unreliable on a /mnt/c mount.
PROTEOME_DB_DIR="${AGTR2_PROTEOME_DB_DIR:-$HOME/blastdb}"
THREADS="${AGTR2_THREADS:-8}"
# genomes_local.tsv (written by ../download_genomes.py) points at the downloaded zips.
GENOMES="genomes.tsv"; [ -f genomes_local.tsv ] && GENOMES="genomes_local.tsv"
case "$REFERENCE$DB_DIR" in */path/to/*) echo "Set AGTR2_REFERENCE and AGTR2_DB_DIR first (see ../REPRODUCE.md)"; exit 2;; esac

PY=python
command -v "$PY" >/dev/null 2>&1 || PY=python3

"$PY" TABLE1.py \
  --reference       "$REFERENCE" \
  --genomes         "$GENOMES" \
  --out             results \
  --db-dir          "$DB_DIR" \
  --proteome-db-dir "$PROTEOME_DB_DIR" \
  --threads         "$THREADS"

"$PY" TABLE1_stop_codon_map.py results          # diagnostic view: same data, no interpretation
"$PY" MAKE_FIGURE2.py results results/FIGURE2   # the manuscript's Figure 2; refuses if it would
                                                # disagree with TABLE1.tsv's stop-codon column
"$PY" MAKE_TABLE1_DOCX.py --tsv results/TABLE1.tsv --out TABLE1.docx   # Table 1 and its caption as a Word table
"$PY" TABLE1_to_excel.py results TABLE1_results.xlsx
