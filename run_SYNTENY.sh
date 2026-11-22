#!/bin/bash
# Locus-level synteny screen for NOX5, IL1F10 and PPEF2.
# Edit the paths below for your machine, then: bash run_SYNTENY.sh
set -e
cd "$(dirname "$0")"

# The reference supplies BOTH the query proteins and the proteome that identifies every gene model,
# so it must be a zip downloaded with 'Protein (FASTA)' AND 'Annotation features (GFF)'.
#   - human GCF_000001405.40 (below) is what TABLE1 and FIGURE5 used: every gene in this experiment
#     is annotated in it, and the identification step stays identical to the rest of the paper.
#   - to query with BAT proteins instead, download Rousettus aegyptiacus GCF_014176215.1 with
#     Protein + GFF and point REFERENCE at that zip. Nothing else changes; the run log records which
#     reference each query came from.
# Rousettus aegyptiacus GCF_014176215.1: all 15 genes of the three clusters and both controls are
# annotated in it, in the order of the cluster diagrams, so every query is a bat protein.
REFERENCE="/path/to/human_GCF_000001405.40.zip"   # NCBI Datasets: Protein (FASTA) + Annotation features (GFF)
# The human reference used by TABLE1 and FIGURE5, if you would rather query with human proteins:
# REFERENCE="<PATH>/OneDrive/Desktop/BATCH GENOMES/Group 12/COMPLETE_Homo-Sapiens_ncbi_dataset.zip"

DB_DIR="/path/to/blast_databases"                 # NOT inside OneDrive/Dropbox
# Its own folder, so this run does not keep rebuilding over the human proteome database that
# TABLE1 and FIGURE5 built in ~/blastdb (both are named human_proteome_db inside it).
PROTEOME_DB_DIR="$HOME/blastdb_rousettus"                  # under WSL keep this on the Linux filesystem
GENOMES="genomes.tsv"                                      # last column = your downloaded genome zips
OUT="synteny_results"
THREADS=8

# Cluster 1  IL1RN ---- IL1F10 ---- [IL36RN] ---- IL37      target IL1F10
# Cluster 2  SPESP1 ---- NOX5 ---- GLCE                      target NOX5
# Cluster 3  NAAA ---- PPEF2 ---- USO1                       target PPEF2
# '|' lists fall-back anchors outward from the target, used only where the nearer one is not found -
# IL36RN is unannotated in several of these assemblies, so IL37 is the far anchor on that side, and
# PSD4 / PAX8 back up IL1RN on the other.
FLANKS="NOX5:SPESP1,GLCE;IL1F10:IL1RN|PSD4|PAX8,IL36RN|IL37;PPEF2:NAAA,USO1"

# Unlinked positive controls: genes on other chromosomes that every one of these genomes contains.
# A genome where the screen cannot find them is a genome where the screen is not working, and an
# ABSENT call in it means nothing.
CONTROLS="ACE,SELE"

SPECIES="Rhinolophus_sinicus,Rhinolophus_ferrumequinum,Rhinolophus_affinis,Rhinolophus_hipposideros,Hipposideros_armiger,Hipposideros_larvatus,Aselliscus_stoliczkanus,Macroderma_gigas,Megaderma_spasma,Pteropus_alecto,Rousettus_aegyptiacus,Myotis_myotis,Nyctalus_leisleri,Pipistrellus_kuhlii,Molossus_molossus,Phyllostomus_discolor,Homo_sapiens"

# --locations-only: write what was found and where - chromosome, scaffold, coordinates, strand,
# genomic span, predicted protein length, internal stops, bits, identity, coverage - and nothing else.
# No verdicts, no controls summary, no figure: the interpretation is left to you.
# Blank this to get the full screen (verdicts, controls, figure) as well.
MODE="--locations-only"

# Only used when MODE is blank. Put --no-figure here for tables without the figure.
NO_FIGURE=""

PY=python
command -v "$PY" >/dev/null 2>&1 || PY=python3

"$PY" SYNTENY_SCAN.py $MODE $NO_FIGURE \
  --reference       "$REFERENCE" \
  --genomes         "$GENOMES" \
  --out             "$OUT" \
  --flanks          "$FLANKS" \
  --controls        "$CONTROLS" \
  --species         "$SPECIES" \
  --db-dir          "$DB_DIR" \
  --proteome-db-dir "$PROTEOME_DB_DIR" \
  --threads         "$THREADS"
