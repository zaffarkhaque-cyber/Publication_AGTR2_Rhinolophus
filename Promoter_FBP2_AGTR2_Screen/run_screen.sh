#!/usr/bin/env bash
# Promoter screen: search the user-supplied promoter sequences against whole genomes.
#
# The queries are every FASTA file in user_sequences/ - at present nine: AGTR2, FBP2 and the ACE2
# control locus, each from Rousettus aegyptiacus, Hipposideros armiger and Apus apus. They were
# taken from the UCSC Genome
# Browser by the authors and are searched exactly as supplied. Nothing in this pipeline locates a
# gene, reads annotation, or derives a coordinate from an assembly.
#
# Paths come from the environment so that nothing machine-specific is committed:
#   AGTR2_DB_DIR   where the BLAST databases live (built on first use)
#   AGTR2_THREADS  threads for blastn
# The genome list defaults to ../TABLE1/genomes_local.tsv (real paths, not committed) and falls
# back to ../TABLE1/genomes.tsv.
set -euo pipefail
cd "$(dirname "$0")"

DB_DIR="${AGTR2_DB_DIR:-$HOME/bat_promoter_blast_databases}"
THREADS="${AGTR2_THREADS:-4}"
GENOMES="../TABLE1/genomes_local.tsv"
[ -f "$GENOMES" ] || GENOMES="../TABLE1/genomes.tsv"

# Species to search, in the order they should appear in the figure. Rousettus and Apus are the two
# species the queries came from; they are included so that each query must recover itself, which is
# the first control.
SPECIES="Megaderma_spasma,Macroderma_gigas,\
Rhinolophus_ferrumequinum,Rhinolophus_hipposideros,Rhinolophus_sinicus,Rhinolophus_affinis,\
Aselliscus_stoliczkanus,Hipposideros_armiger,Hipposideros_larvatus,Hipposideros_caffer,\
Rousettus_aegyptiacus,Myotis_myotis,\
Archilochus_colubris,Calypte_anna,Heliangelus_exortis,Apus_apus"

mkdir -p results

echo "genome list : $GENOMES"
echo "databases   : $DB_DIR"
echo "threads     : $THREADS"
echo

python3 -u PROMOTER_SCREEN.py \
  --queries  user_sequences \
  --genomes  "$GENOMES" \
  --species  "$SPECIES" \
  --db-dir   "$DB_DIR" \
  --out      results \
  --threads  "$THREADS"

echo
# Annotate the queries with their interspersed repeats and test whether any reported locus is
# explained by one. Needs the network the first time; the API responses are cached under
# results/raw_repeats/ so later runs are offline.
python3 -u REPEATS.py \
  --queries user_sequences \
  --screen  results/SCREEN.tsv \
  --out     results

echo
python3 -u make_screen_figure.py \
  --screen results/SCREEN_annotated.tsv \
  --out    results/PROMOTER_figure

echo
echo "Done. Deposited in results/:"
echo "  SCREEN.tsv              one row per species per query - every number in the figure"
echo "  SCREEN_queries.tsv      every supplied sequence, its UCSC header, track, md5"
echo "  SCREEN_hsps.tsv         every alignment found, not only the reported locus"
echo "  SCREEN_repeats.tsv      every repeat in each query window, from UCSC"
echo "  SCREEN_annotated.tsv    SCREEN.tsv plus the repeat-overlap columns"
echo "  SCREEN_repeats_log.txt  the API URLs and UCSC download times"
echo "  SCREEN_controls.txt     self-hit, noise floor, symmetry, query lengths, repeats"
echo "  SCREEN_methods.txt      the Methods paragraph, written from this run"
echo "  SCREEN_run_log.txt      md5s, BLAST version, thresholds, assemblies"
echo "  PROMOTER_figure.png/pdf drawn from SCREEN.tsv and nothing else"
