# Promoter retention screen — AGTR2, FBP2 and ACE2

**Question:** is sequence homologous to the AGTR2 promoter region still present in *Rhinolophus*,
and if it is not, is that a real absence or a failure of the method?

Everything else here exists to answer the second half. A screen that returns nothing proves nothing
unless the same screen, in the same genomes, with the same method and the same window length,
returns something when the sequence is there.

## The design

Three genes from each of three source species, fully crossed — nine query windows, searched against
sixteen assemblies:

| | *Rousettus aegyptiacus* (bat) | *Hipposideros armiger* (bat) | *Apus apus* (bird) |
|---|---|---|---|
| **AGTR2** | test | test | test |
| **FBP2** | test | test | test |
| **ACE2** | control locus | control locus | control locus |

No gene is represented by fewer sources than any other, so no panel of the figure is asked an
easier question than another.

**ACE2 is the control locus.** It answers one question: can this method recover a 1000 bp
non-coding window in these genomes at all? If ACE2 is recovered across the bats and AGTR2 is not,
in the same assemblies with the same method, then the AGTR2 result is about AGTR2 and not about the
method.

***Hipposideros armiger* is the closest-relative control.** Hipposideridae is the sister family to
Rhinolophidae, so a query taken from it is the strongest available test of whether a *Rousettus*
negative is an artefact of evolutionary distance. It is also the only hipposiderid that can be
used: the other three in the genome list are GenBank-only assemblies with no gene models at all, so
the window-selection rule cannot be applied to them. See `user_sequences/PROVENANCE.md` §10.

## Where the sequences come from

**Nothing about the queries is computed here.** Each window was taken from the UCSC Genome Browser
by the authors, and the UCSC header — assembly, annotation track, transcript, coordinate range,
strand and masking state — is deposited with the sequence, so every window can be regenerated from
its header alone. This program does not locate genes, read annotation, parse GFF files or find
transcription start sites.

`user_sequences/PROVENANCE.md` is the record: for each file, the assembly, scaffold, coordinates,
strand, length, GC, transcript, track, md5, and the rule used to choose the window. It is the only
source for the coordinates quoted in the Methods, and it records what the gene models do and do not
support — including that all nine windows are anchored on predicted (`XM_`) models, because no
curated annotation exists for these assemblies.

The selection rule, applied without exception:

> Up to 1000 bp immediately 5' of the annotated 5' end of the gene, truncated where a neighbouring
> annotated gene intervenes.

One window is shorter than 1000 bp: the *Apus apus* FBP2 window is 630 bp, because FBP1 — the
adjacent paralogue — intervenes. That is the rule working, not an inconsistency. Because the
windows are not all the same length, results are reported as the **proportion of each query
recovered**, never as raw aligned-base counts.

`VERIFY_HANDOVER.py` re-reads the authors' own source file and compares every deposited sequence
against it base by base. Depositing a sequence is a transcription step, and an unchecked
transcription step can be silently wrong: a single substituted base would not raise an error
anywhere downstream — the search would run, the controls would pass, and the figure would be drawn
from a sequence that is not the one supplied.

## What the analysis does

1. **Searches each query against the whole of each assembly** with `blastn`, DUST filtering off.
2. **Chains alignments into loci.** Alignments within 50 kb of one another on one scaffold are
   treated as a single locus; the locus with the highest summed bit score is reported. Query bases
   are counted once each.
3. **Measures a noise floor for every species and query.** The reported locus is excised with 10 kb
   of flank, the query is shuffled 100 times by the Altschul–Erikson procedure, which preserves
   dinucleotide composition, and each shuffle is searched against that excised sequence. The floor
   is the greater of the best shuffle score and the mean plus three standard deviations. The seed
   is fixed, so the floors are identical on re-running.
4. **Annotates interspersed repeats.** `REPEATS.py` compares each window against the RepeatMasker
   annotation of its own assembly and reports, per alignment, the aligned bases lying inside and
   outside annotated repeat elements.

A promoter is called **detected** only when it clears the noise floor **and** has E < 1e-5 **and**
aligns at least 100 query bases. The floor alone is not enough: with a floor of zero, any chance
match would qualify.

**Repeats are annotated, not removed.** Alignments overlapping repeats are retained rather than
discarded, because discarding them removes real orthologous sequence (Osipova *et al.*,
RepeatFiller). Where a repeat annotation changes a count, the figure quoted is the one **less
favourable to the hypothesis being tested**: retention is quoted on non-repeat bases, while an
alignment lying wholly within a repeat is still counted as a detection and flagged as
repeat-derived.

## Controls

Six controls run on every execution and are written to `results/SCREEN_controls.txt`. The run must
be read there, not summarised from memory. In outline:

- **Self-hit.** Each query is searched against the genome it names and must recover ~100% of itself
  at ~100% identity. This is what catches a sequence labelled as one species and taken from
  another. Where UCSC serves the GenBank copy of an assembly and the genome list names the RefSeq
  copy, the two are matched on the accession core and the agreement of their sequence is *reported*
  rather than assumed.
- **Noise floor.** Reported for every locus, with the shuffle method recorded so a fallback to
  plain shuffling cannot pass unnoticed.
- **Cross-class specificity.** Bats and birds are separated by roughly 300 million years and
  non-coding sequence does not survive that, so bat queries must not be recovered in bird genomes
  or the reverse.
- **Symmetry.** Every gene is searched the same way in every species, genome-wide; none is searched
  in a restricted interval.

## Running it

```
bash run_screen.sh
```

Set `AGTR2_THREADS` and `AGTR2_DB_DIR` to override the defaults. The script runs all three steps in
order: `PROMOTER_SCREEN.py`, then `REPEATS.py`, then `make_screen_figure.py`.

For the submitted figure, which carries no title inside the artwork because the caption supplies
it:

```
python3 make_screen_figure.py --screen results/SCREEN_annotated.tsv \
        --out results/PROMOTER_figure_notitle --no-title
```

Whole-genome `blastn` results are cached per query md5, so re-running after a change to the
reporting code reuses the searches and reproduces every number exactly.

Self-tests, all of which should pass before a run is trusted:

```
python3 VERIFY_HANDOVER.py --source "<the authors' own sequence file>"
python3 TEST_PROMOTER_SCREEN.py
python3 TEST_FIGURE.py
```

Requirements: Python 3.8+, NCBI BLAST+ 2.13+ (`blastn`, `makeblastdb`, `blastdbcmd`) on the `PATH`,
`matplotlib` for the figure, and network access for `REPEATS.py`, which reads the UCSC REST API.

## Output

| File | Contents |
|---|---|
| `SCREEN.tsv` | one row per species per query: call, aligned bp, proportion of query, identity, bit score, E-value, noise floor, locus coordinates |
| `SCREEN_annotated.tsv` | `SCREEN.tsv` plus the repeat columns; this is what the figure reads |
| `SCREEN_repeats.tsv` | every annotated repeat element overlapping a query window |
| `SCREEN_hsps.tsv` | every aligned block in query and scaffold coordinates |
| `SCREEN_queries.tsv` | one row per query: length, GC, md5, assembly, scaffold, span, strand, annotation track, transcript, and its UCSC header verbatim |
| `SCREEN_controls.txt` | the six controls, in full |
| `SCREEN_methods.txt` | Methods generated from the parameters of the run |
| `SCREEN_run_log.txt` | script and query checksums, random seed, every parameter, interpreter version, assembly provenance |
| `PROMOTER_figure.png` / `.pdf` | the figure, with a title, for reading on its own |
| `PROMOTER_figure_notitle.png` / `.pdf` | the figure without a title, for submission |

## Notes

- BLAST databases must not sit in a cloud-synced folder; BLAST memory-maps them and placeholder
  files cannot be mapped (`Database memory map file error`).
- The genome assemblies are not redistributed here. Each is identified by its NCBI accession in
  `TABLE1/genomes.tsv` and again in the run log.
- Two windows for one gene are not necessarily the same element: the rule anchors on each species'
  own annotated 5' end, and gene models differ in how much 5' untranslated sequence they annotate.
  This is measured rather than assumed, and reported in `SCREEN_methods.txt`. Each bar in the
  figure is labelled by its query and reports the proportion of *that* query recovered.

## Licence

MIT — see [LICENSE](LICENSE). The licence covers the code, not the third-party assemblies it
analyses.
