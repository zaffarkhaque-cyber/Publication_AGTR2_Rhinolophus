# TOGA2 rhinolophoid and hummingbird screen

Gene-loss calls for **AGTR1, FBP2, FBP1, ACE2, PLS3, AGTR2, SLC6A14** read from
the published TOGA2 annotations, across the rhinolophid and hipposiderid bats,
other bats, and the hummingbirds, swifts and treeswift.

This is a second, independent reading of the question the tblastn screen in
[`../TABLE1`](../TABLE1) asks. That screen is tblastn plus reciprocal best hit,
run on assembly FASTA. TOGA2 instead projects reference transcripts through
whole-genome alignment chains. The two share no step and no software, so
agreement between them is corroboration rather than repetition.

Nothing here carries a table or figure number. Numbering belongs to the
manuscript; a number baked into a filename has to be chased through every
script, log and path the first time the manuscript is rearranged. The Word
tables take an optional caption label at the point of writing
(`--label "Table 1B"`), and nothing else ever sees it.

## Running it

Nothing is needed beyond Python 3.8+ and a network connection; no BLAST, no
local genomes.

    python3 TOGA2_SCREEN.py --dry-run      # what it would fetch, and how big
    python3 TOGA2_SCREEN.py                # calls and locations (about 1.1 GB)
    python3 TOGA2_SCREEN.py --no-locations # calls only (about 230 MB)

Downloads are cached under `~/toga2_screen` and re-used, so an interrupted run
can be started again and will pick up where it stopped. Nothing large is written
into this folder or into OneDrive; `MANIFEST.md` records where the cache is and
how big it got.

## Two reference sets

No single TOGA2 reference covers both clades:

| clade | reference |
|---|---|
| bats | `reference_human_hg38` |
| hummingbirds, swifts | `reference_chicken_HLgalGal7-GCF_016699485.2` |

A mammal call and a bird call therefore come from different projections and are
**not interchangeable**. The reference is recorded in every row.

## Outputs (`results/`)

| file | what it holds |
|---|---|
| `gene_calls.tsv` | one row per species, best assembly |
| `gene_calls_all_assemblies.tsv` | every assembly of every species |
| `assembly_selection.tsv` | every assembly found, whether it was chosen, and why |
| `run_log.txt` | URLs, byte counts and md5 of everything downloaded |

Per gene each row carries: the yes/no call, TOGA2's own status code, which
source that status came from, the best-across-transcripts status as an
independent cross-check, the location in the query assembly, how many
distinct places were found, how many pieces the reported place is split
into, and every reference transcript's individual status.

## How a call is made

**The call is TOGA2's own gene-level verdict**, read from the `GENE` lines of
`loss_summary.tsv`. It is not an aggregation computed here.

TOGA2 also publishes a status per reference transcript. Those are all kept,
and the best of them by the order `FI > I > PI > UL > L > PG > PM > M > N` is
recorded in its own column as a cross-check on the gene-level verdict. The
two agree for every gene-by-assembly value in the present run.
`<GENE>_status_source` says which source was used for each call, so a
fallback would be visible in the deposited file rather than silent.

Reading the gene-level verdict needs care, because the two reference sets do
not key it the same way, and the chicken set is itself mixed: most of its
genes are keyed by a chicken Ensembl gene id and the rest by bare symbol.
Both key spaces, plus the human one, are tried for every lookup. A lookup
that handles only some of them finds nothing for the others and reports a
silent fallback, which is indistinguishable from a gene TOGA2 never called.

The tables and the workbook print **TOGA2's own status code**, unchanged.
There is no vocabulary of ours between the reader and the source. Six codes
occur in this data set; their definitions are quoted from Malovichko *et al.*
in the *Legend* sheet of `TOGA2_gene_calls.xlsx`.

| code | TOGA2's name |
|---|---|
| FI | Fully Intact |
| I | Intact |
| PI | Partially Intact |
| UL | Uncertain Loss |
| L | Lost |
| M | Missing |

`PG` (ParaloGous), `PP` (Processed Pseudogene) and `N` (Undefined) are TOGA2
categories that never occur here, so the legend does not define them; the
legend is generated from the codes present, and the script stops rather than
print a code it cannot define from the source paper.

`L` is the only status TOGA2 defines as evidence of loss. `M` carries, in
TOGA2's words, "no evidence for gene loss", and `UL` is explicitly
insufficient to conclude loss; neither is reported here as a loss.

## Which species are screened

Bats: every *Rhinolophus* and every hipposiderid in the human reference set,
plus the bats listed under `Other bats` in `../TABLE1/genomes.tsv` — that file
is read at run time, so the two tables cannot drift apart.

Birds: hummingbirds, swifts and treeswifts in the chicken reference set,
selected by genus, with a second pass on the common name.

An assembly whose common name looks Apodiform but whose genus is not in the
lists (a hermit thrush, a brown thornbill, a fairywren, a swift parrot) is
**not** screened and is written to `assembly_selection.tsv` as
`needs_review`, so that a genuine miss is visible rather than silent. Check that
column before treating the bird list as complete.

Where a species has several assemblies, the one carrying a published accession
wins, preferring an accession already used in `../TABLE1`, then haplotype A, then
the later assembly. The rule is applied identically everywhere; no assembly is
chosen by hand.

## Checking it

Two scripts verify the deposited files; neither is needed to produce them.

    python3 AUDIT_TOGA2.py                 # re-derive and check every value
    python3 COMPARE_CACHES.py --old A --new B   # two downloads, file by file

`AUDIT_TOGA2.py` re-reads the cached TOGA2 files and re-derives every value
in `results/`, the workbook and the Word tables, then compares. It
deliberately **does not import** `TOGA2_SCREEN.py`: the constants, the
parsing and the rules are written out a second time, because a verifier that
shares the producer's code shares the producer's mistakes. It exits non-zero
on any failure, and treats a row it could not audit, or a call that is not
TOGA2's own gene-level verdict, as a failure rather than a note.

`COMPARE_CACHES.py` compares two downloads of the release by md5 and reports
anything that differs. Directory-index HTML is excluded, since the server's
listings gain assemblies over time and are not data.

## What this is not

The published TOGA2 output files are downloaded and read here. **TOGA2 is not
run.** Running it requires whole-genome alignment chains and cluster compute
and is the work of the group that built it.

## Source

TOGA2: Malovichko *et al.*, bioRxiv 2026.06.30.735536.
Downloads: <https://genome.senckenberg.de/download/TOGA2/TOGA2/>
