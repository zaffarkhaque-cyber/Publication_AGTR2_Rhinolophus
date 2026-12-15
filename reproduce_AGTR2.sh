#!/bin/bash
# Re-run Table 1, Figure 2, Figure 3 and Figure 4 from the NCBI accessions alone, then compare
# every result with the deposited checksums. See REPRODUCE.md.
#
#   conda env create -f environment.yml && conda activate agtr2
#   export AGTR2_GENOME_DIR=/data/agtr2_genomes     # ~50 GB, local disk, not a cloud-synced folder
#   export AGTR2_DB_DIR=/data/agtr2_blastdb         # BLAST databases, about the same again
#   bash reproduce_AGTR2.sh
#
# Run it on a fresh clone: it overwrites the deposited results/ folders, and VERIFY_RESULTS.py
# then compares them with RESULTS_MD5.tsv (git diff shows the same thing line by line).
set -e
cd "$(dirname "$0")"

: "${AGTR2_GENOME_DIR:?set AGTR2_GENOME_DIR to the folder for the downloaded assemblies}"
: "${AGTR2_DB_DIR:?set AGTR2_DB_DIR to the folder for the BLAST databases}"
export AGTR2_DB_DIR
export AGTR2_REFERENCE="${AGTR2_REFERENCE:-$AGTR2_GENOME_DIR/GCF_000001405.40_reference.zip}"
export AGTR2_PROTEOME_DB_DIR="${AGTR2_PROTEOME_DB_DIR:-$AGTR2_DB_DIR/human_proteome}"
export AGTR2_THREADS="${AGTR2_THREADS:-8}"
mkdir -p "$AGTR2_DB_DIR" "$AGTR2_PROTEOME_DB_DIR"

PY=python3
echo "== 1/5 download the 27 assemblies and the human reference by accession"
"$PY" download_genomes.py --dest "$AGTR2_GENOME_DIR"

echo "== 2/5 Table 1 and Figure 2 (query: human AGTR2)"
bash TABLE1/run_TABLE1.sh

echo "== 3/5 Figure 3, intergenic scan (baits: M. lucifugus and A. apus AGTR2)"
bash FIGURE3_Intergenic_Pseudogene_Screen/run_INTERGENIC.sh

echo "== 4/5 Figure 4, whole-genome orthology screen (bait: M. lucifugus AGTR2)"
bash AGTR2_Genomic_Orthology/run_ORTHOLOGY.sh

echo "== 5/5 compare every result with the deposited checksums"
"$PY" VERIFY_RESULTS.py --reference "$AGTR2_REFERENCE"
