#!/usr/bin/env bash
# Download the NCBI web-BLAST results that support the MIR SINE paragraph, by RID.
#
# WHY THIS EXISTS
#
#   The two 104 bp AGTR2 promoter signals reported in Rhinolophus were traced to a MIR
#   SINE. Three lines of evidence support that: the repeat annotation already deposited in
#   results/SCREEN_repeats.tsv, the UCSC RepeatMasker track, and a set of NCBI web BLAST
#   searches run by hand. Only the first is in this repository. The NCBI searches live on
#   NCBI's servers under a Request ID (RID) and are DELETED when the RID expires, which is
#   a day or two after the search. A screenshot is not the output and will not satisfy a
#   reviewer who asks to see it.
#
#   This script retrieves each result while its RID is still alive and writes it to disk in
#   two forms: the full report with alignments, and the hit table.
#
# WHAT IT SENDS
#
#   One HTTP GET per RID per format, to blast.ncbi.nlm.nih.gov, carrying nothing but the
#   RID and the format arguments. No sequence, no account, no identifying information.
#
# WHEN IT STOPS WORKING
#
#   An expired RID returns a short page saying the RID cannot be found rather than an HTTP
#   error. The script checks the size and first line of every file it writes and reports
#   any that look like an expiry notice, so a silent failure cannot pass as a saved result.
#
# USAGE
#   bash fetch_blast_rids.sh              # writes into blast_verification/
#   bash fetch_blast_rids.sh somewhere    # writes into somewhere/

set -u

OUT="${1:-blast_verification}"
mkdir -p "$OUT"

BASE="https://blast.ncbi.nlm.nih.gov/Blast.cgi"

# RID  <TAB>  what it was. Keep this table in step with the manuscript.
read -r -d '' JOBS <<'EOF'
J7S0C8P7016|Rousettus_AGTR2_promoter_query_9-112_104bp_vs_core_nt
J7S7WEHY016|R_sinicus_AGTR2_hit_110bp_vs_core_nt
J7SF41KC014|R_sinicus_AGTR2_hit_110bp_vs_genome_RSI-T2T
J7SJNSF6016|AGTR2_hit_110bp_vs_core_nt_second_run
J7T4CZY2014|AGTR2_hit_110bp_vs_core_nt_organism_filtered_Rhinolophus_hipposideros
J7TJFGZ0016|R_hipposideros_AGTR2_hit_110bp_vs_nt
EOF

echo "FETCHING NCBI WEB BLAST RESULTS BY RID"
echo "======================================================================"
echo "out  $OUT"
echo

ok=0
bad=0

check () {
    # $1 = path. Report anything that is too small or reads like an expiry notice.
    local f="$1"
    if [ ! -s "$f" ]; then
        echo "      EMPTY      $f"
        return 1
    fi
    local bytes
    bytes=$(wc -c < "$f" | tr -d ' ')
    if grep -qiE 'cannot be found|expired|Status=UNKNOWN|Error: *[0-9]' "$f"; then
        echo "      EXPIRED?   $f  ($bytes bytes) - contains an error or expiry notice"
        return 1
    fi
    if [ "$bytes" -lt 400 ]; then
        echo "      SUSPICIOUS $f  ($bytes bytes) - too small to be a report"
        return 1
    fi
    echo "      ok         $f  ($bytes bytes)"
    return 0
}

while IFS='|' read -r rid label; do
    [ -z "${rid:-}" ] && continue
    echo "  $rid  $label"

    # 1. Full report, with alignments.
    f1="$OUT/${rid}_${label}_report.txt"
    curl -sS -G "$BASE" \
        --data-urlencode "CMD=Get" \
        --data-urlencode "RID=$rid" \
        --data-urlencode "FORMAT_TYPE=Text" \
        --data-urlencode "FORMAT_OBJECT=Alignment" \
        --data-urlencode "DESCRIPTIONS=5000" \
        --data-urlencode "ALIGNMENTS=5000" \
        -o "$f1"
    if check "$f1"; then ok=$((ok+1)); else bad=$((bad+1)); fi

    sleep 3   # NCBI asks for no more than one request every few seconds

    # 2. Hit table, one line per alignment - the machine-readable form.
    f2="$OUT/${rid}_${label}_hittable.tsv"
    curl -sS -G "$BASE" \
        --data-urlencode "CMD=Get" \
        --data-urlencode "RID=$rid" \
        --data-urlencode "FORMAT_TYPE=Text" \
        --data-urlencode "FORMAT_OBJECT=Alignment" \
        --data-urlencode "ALIGNMENT_VIEW=Tabular" \
        --data-urlencode "DESCRIPTIONS=5000" \
        --data-urlencode "ALIGNMENTS=5000" \
        -o "$f2"
    if check "$f2"; then ok=$((ok+1)); else bad=$((bad+1)); fi

    sleep 3
    echo
done <<< "$JOBS"

# A note saying what each file is, written next to them.
{
    echo "NCBI web BLAST results retrieved by RID on $(date -u '+%Y-%m-%d %H:%M UTC')"
    echo
    echo "These are the searches behind the statement that the 104 bp AGTR2 promoter"
    echo "signals in Rhinolophus hipposideros and Rhinolophus sinicus are MIR SINE and not"
    echo "AGTR2. A RID is deleted by NCBI a day or two after the search, so these files are"
    echo "the only durable record."
    echo
    while IFS='|' read -r rid label; do
        [ -z "${rid:-}" ] && continue
        echo "  $rid   $label"
    done <<< "$JOBS"
    echo
    echo "Two files per RID: _report.txt is the full report with alignments,"
    echo "_hittable.tsv is one line per alignment."
} > "$OUT/README.txt"

echo "======================================================================"
echo "  $ok file(s) written, $bad problem(s)"
echo "  index: $OUT/README.txt"
if [ "$bad" -gt 0 ]; then
    echo
    echo "  A problem usually means the RID has expired. Re-running will not help."
    echo "  If the result still opens in a browser, save it from there with Download All."
    exit 1
fi
