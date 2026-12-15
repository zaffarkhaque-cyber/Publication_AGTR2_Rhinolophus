#!/bin/bash
# Scan of the PLS3-SLC6A14 intergenic region for residual AGTR2 sequence (INTERGENIC.py).
# Needs ../TABLE1/TABLE1.py (the file that makes Table 1) and AGTR2_bait_DNA.fna (md5 6151df9f...) in this folder.
# Edit the paths below for your machine, then: bash run_INTERGENIC.sh
set -e
cd "$(dirname "$0")"

# Each path can also be given as an environment variable (see ../REPRODUCE.md).
REFERENCE="${AGTR2_REFERENCE:-/path/to/human_GCF_000001405.40.zip}"   # NCBI Datasets: Protein (FASTA) + Annotation features (GFF)
DB_DIR="${AGTR2_DB_DIR:-/path/to/blast_databases}"                    # NOT inside OneDrive/Dropbox
PROTEOME_DB_DIR="${AGTR2_PROTEOME_DB_DIR:-$HOME/blastdb}"             # under WSL keep this on the Linux filesystem
THREADS="${AGTR2_THREADS:-8}"
# genomes_local.tsv (written by ../download_genomes.py) points at the downloaded zips.
GENOMES="genomes.tsv"; [ -f genomes_local.tsv ] && GENOMES="genomes_local.tsv"
case "$REFERENCE$DB_DIR" in */path/to/*) echo "Set AGTR2_REFERENCE and AGTR2_DB_DIR first (see ../REPRODUCE.md)"; exit 2;; esac

# Species to scan, in the order they should appear in the figure.
SPECIES="Myotis_myotis,Hipposideros_larvatus,Hipposideros_caffer,Aselliscus_stoliczkanus,Rhinolophus_ferrumequinum,Rhinolophus_sinicus,Rhinolophus_hipposideros,Rhinolophus_affinis,Apus_apus,Calypte_anna"

PY=python
command -v "$PY" >/dev/null 2>&1 || PY=python3

"$PY" INTERGENIC.py \
  --reference       "$REFERENCE" \
  --genomes         "$GENOMES" \
  --out             results \
  --db-dir          "$DB_DIR" \
  --proteome-db-dir "$PROTEOME_DB_DIR" \
  --bait-dna        AGTR2_bait_DNA.fna \
  --species         "$SPECIES" \
  --threads         "$THREADS"
