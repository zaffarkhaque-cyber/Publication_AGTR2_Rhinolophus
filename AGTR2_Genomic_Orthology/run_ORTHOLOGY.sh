#!/bin/bash
# Whole-genome AGTR2 orthology screen (ORTHOLOGY.py).
# Edit the paths below for your machine, then: bash run_ORTHOLOGY.sh
set -e
cd "$(dirname "$0")"

# Each path can also be given as an environment variable (see ../REPRODUCE.md).
REFERENCE="${AGTR2_REFERENCE:-/path/to/human_GCF_000001405.40.zip}"   # NCBI Datasets: Protein (FASTA) + Annotation features (GFF)
DB_DIR="${AGTR2_DB_DIR:-/path/to/blast_databases}"                    # NOT inside OneDrive/Dropbox
PROTEOME_DB_DIR="${AGTR2_PROTEOME_DB_DIR:-$HOME/blastdb}"             # under WSL keep this on the Linux filesystem
THREADS="${AGTR2_THREADS:-8}"
# The same genome list as Table 1, so both analyses read the same assemblies; genomes_local.tsv
# (written by ../download_genomes.py) points at the downloaded zips. The run log records a checksum
# of its first four columns, which must equal Table 1's.
GENOMES="../TABLE1/genomes.tsv"; [ -f ../TABLE1/genomes_local.tsv ] && GENOMES="../TABLE1/genomes_local.tsv"
case "$REFERENCE$DB_DIR" in */path/to/*) echo "Set AGTR2_REFERENCE and AGTR2_DB_DIR first (see ../REPRODUCE.md)"; exit 2;; esac

# Species to scan, in the order they should appear in the figure.
# Homo sapiens / Myotis / Pteropus / Megaderma are AGTR2-present controls (Megaderma is the rhinolophoid
# outgroup); the four hipposiderids are those of Table 1; Apus is the bird control; the three hummingbirds
# are the published-loss control.
SPECIES="Homo_sapiens,Myotis_myotis,Pteropus_alecto,Megaderma_spasma,Hipposideros_armiger,Hipposideros_larvatus,Hipposideros_caffer,Aselliscus_stoliczkanus,Rhinolophus_ferrumequinum,Rhinolophus_sinicus,Rhinolophus_hipposideros,Rhinolophus_affinis,Apus_apus,Archilochus_colubris,Calypte_anna,Heliangelus_exortis"

# Put --no-figure here to write the tables only.
NO_FIGURE=""

# Optional: shade intact orthologues below this % identity paler, with the cutoff named in the legend.
# Presentation only - no call and no number changes.
# DIVERGENT="--divergent-below 70"
DIVERGENT=""

PY=python
command -v "$PY" >/dev/null 2>&1 || PY=python3

# ORTHOLOGY.py imports ../TABLE1/TABLE1.py and checks every call and stop count against
# ../TABLE1/results/TABLE1.tsv ("AGREEMENT WITH TABLE 1" in results/ORTHOLOGY_controls.txt).
"$PY" ORTHOLOGY.py $NO_FIGURE $DIVERGENT \
  --reference       "$REFERENCE" \
  --genomes         "$GENOMES" \
  --out             results \
  --db-dir          "$DB_DIR" \
  --proteome-db-dir "$PROTEOME_DB_DIR" \
  --baits           my_baits.faa \
  --species         "$SPECIES" \
  --threads         "$THREADS"
