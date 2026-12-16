# Figure 5 — promoter sequences supplied by the user

Every sequence searched in this analysis is supplied by the user. Nothing here is derived,
extracted or inferred by script from an assembly. This file is the record of what was supplied,
and it is the only source for the coordinates quoted in the Methods.

## Assay definition (confirmed by the user, 2026-12-15)

> **The promoter window is up to 1000 bp immediately 5' of the annotated 5' end of the gene,
> truncated where a neighbouring annotated gene intervenes.**

This is the only definition used. It is applied identically to every sequence in the figure, and the
coordinates below are the user's own, not derived by script from any assembly.

Wording note: the window was first described as "1000 bp upstream from the ATG". It is not measured
from the start codon — for both genes the start codon lies some kilobases further into the gene, so
that wording would send a reader to different coordinates. The user confirmed the 5'-end-of-gene
wording on 2026-12-15, and it is the wording the Methods must use.

---

## 1. AGTR2 promoter — *Apus apus*

| Field | Value |
|---|---|
| File | `AGTR2_promoter_Apus_apus.fna` |
| Supplied | 2026-12-15, pasted in chat by the user |
| Species | *Apus apus* (common swift) |
| Assembly | GCF_020740795.1, bApuApu2.pri.cur (Nov 2021) |
| Sequence | NC_067293.1 (chr12) |
| UCSC header, verbatim | `GCF_020740795.1_ncbiRefSeq_XM_051630604.1 range=NC_067293.1:3727313-3728312 5'pad=0 3'pad=0 strand=- repeatMasking=none` |
| Track / transcript | ncbiRefSeq, **XM_051630604.1** |
| Span | NC_067293.1:**3,727,313–3,728,312**, minus strand, no padding |
| Length | 1000 bp — matches the range exactly |
| Composition | A 207, C 266, G 273, T 254, N 0; GC 53.9% |
| md5 (sequence) | `2dacfe48e96fca5f21a5ea707bbf20b4` |

**Consistency note:** XM_051630604.1 is the same *Apus apus* AGTR2 transcript that supplied the
Figure 3 bait. One transcript therefore defines this gene in both analyses.

### CLOSED 2026-12-15 — wording settled; the coordinates were always correct

The user's stated definition is *1000 bp upstream from the ATG*. The supplied sequence does not
start at the ATG. In the user's own 3 kb UCSC view (chr12:3,726,313–3,729,312) the 5'-most
annotated block of the AGTR2 model ends immediately to the left of where YourSeq begins: the two
**abut and do not overlap**. AGTR2 is on the minus strand, so its 5' end is at the high-coordinate
side, and the supplied sequence is therefore the 1000 bp immediately 5' of the **5' end of the
annotated gene model** — upstream of the transcript, not of the start codon. The start codon lies
further into the gene and is not inside this window.

This does not affect the assay: the sequence searched is exactly the sequence supplied. It affects
only the sentence in the Methods. If the Methods says "1000 bp upstream of the ATG" while the
deposited sequence is 1000 bp upstream of the gene's 5' end, anyone recomputing the window from the
stated rule will obtain different coordinates and a different sequence.

**To close:** the user confirms which wording is correct, and the same wording is then used for every
species, so that one rule produces every sequence in the figure.

---

## 2. FBP2 promoter — *Apus apus*

| Field | Value |
|---|---|
| File | `FBP2_promoter_Apus_apus.fna` |
| Supplied | 2026-12-15, pasted in chat by the user |
| Species | *Apus apus* (common swift) |
| Assembly | GCF_020740795.1, bApuApu2.pri.cur (Nov 2021) |
| Sequence | NC_067312.1 (chrZ) |
| UCSC header, verbatim | `GCF_020740795.1_ncbiRefSeq_XM_051643371.1 range=NC_067312.1:47351598-47352227 5'pad=0 3'pad=0 strand=+ repeatMasking=none` |
| Track / transcript | ncbiRefSeq, **XM_051643371.1** |
| Span | NC_067312.1:**47,351,598–47,352,227**, plus strand, no padding |
| Length | **630 bp** — matches the range exactly |
| Composition | sum 630, no ambiguity codes; GC 39.5% |
| md5 (sequence) | `b85011094025f795909a507d5f64c87f` |

**REVISED 2026-12-15.** This window was first supplied as 640 bp starting at 47,351,588. The user
then re-cut it 10 bp further in, to 47,351,598, tightening the FBP1 boundary. The earlier 640 bp
version (md5 `6a30455ce4dcc4d17aa9174c61faa22c`) is superseded and must not be used; the deposited
file now holds the 630 bp version. This is the only sequence that changed between supplies.
| 5' boundary | the 3' end of **FBP1** (annotated as LOC127395891) |
| 3' boundary | the 5' end of the FBP2 gene model |

**The window is 630 bp, not 1000 bp, because FBP1 lies immediately upstream of FBP2.** The sequence fills
the whole FBP1–FBP2 intergenic gap and stops at FBP1 rather than running into it. FBP1 and FBP2 are
adjacent paralogues, so a query that crossed into FBP1 would carry coding sequence of a gene present
in essentially every vertebrate genome, and would score hits everywhere regardless of FBP2. Stopping
at the boundary is what prevents that.

**Consequence for the figure:** the queries are not the same length (AGTR2 1000 bp, FBP2 640 bp).
Bars must therefore be plotted as a proportion of each query recovered, or the query length must be
printed beside each bar. Raw aligned-base counts are not comparable between the two panels.

---

## The rule actually used, across both sequences

> Up to 1000 bp immediately 5' of the annotated 5' end of the gene model, truncated where a
> neighbouring annotated gene intervenes.

AGTR2 ran to the full 1000 bp; FBP2 was truncated at 630 bp by FBP1. One rule, stated once, produces
every window. **Confirmed by the user on 2026-12-15**; this is the wording the Methods must use.

One caveat belongs with the rule, and §10(d) sets it out: anchoring on each species' *own* annotated
5' end does not guarantee that windows from different species cover homologous sequence, because the
models differ in how much 5' UTR they carry. The rule is applied identically everywhere; the
annotation it reads is not identical everywhere.

---

## Correction to an earlier claim of mine (2026-12-15)

Searching the human FBP2 protein against NC_067312 returns two complete gene-shaped sets of tblastn
hits. I described these as "two tandem FBP2 copies". **That was wrong.** The user identified the
upstream one as **FBP1** — the adjacent paralogue, which is the normal arrangement in vertebrates,
not a duplication. The two loci are FBP1 and FBP2, and the supplied promoter sits between them.

---

## Still to be supplied

| Sequence | Status |
|---|---|
| AGTR2 promoter, *Apus apus* | received, 1000 bp |
| FBP2 promoter, *Apus apus* | received, 630 bp |
| FBP2 promoter, *Rousettus aegyptiacus* | received, 1000 bp |
| AGTR2 promoter, *Rousettus aegyptiacus* | received, 1000 bp |

| AGTR2 promoter, *Hipposideros armiger* | received, 1000 bp (second bat query, the closest-relative control) |
| FBP2 promoter, *Hipposideros armiger* | received, 1000 bp (second bat query, the closest-relative control) |

| ACE2 promoter, *Hipposideros armiger* | received, 1000 bp (control locus, bat) |
| ACE2 promoter, *Apus apus* | received, 1000 bp (control locus, bird) |
| ACE2 promoter, *Rousettus aegyptiacus* | received, 1000 bp (control locus, bat) |

**THE QUERY SET IS COMPLETE AND FINAL: 9 sequences, 8,630 bp.** The design is fully crossed: three
genes (AGTR2, FBP2, ACE2) from each of three sources (*Rousettus aegyptiacus* and *Hipposideros
armiger* for the bats, *Apus apus* for the birds). Every window was cut by the same rule and every
one carries its UCSC header. No gene is represented by fewer sources than any other, so no panel of
the figure is asked an easier question than another.

All nine, grouped by source. Every value below is `VERIFY_HANDOVER.py` output, not a recollection;
**the script, not this table, is the authority — re-run it after any change and trust its numbers
over these.** That is the point of keeping it: a hand-maintained table is itself a transcription
step, and this document exists because transcription steps go wrong silently.

| Query | Transcript | Span | Strand | Length | GC | md5 (sequence) |
|---|---|---|---|---|---|---|
| AGTR2_promoter_Rousettus_aegyptiacus | XM_016159011.2 | NW_023416312.1:70,843,053–70,844,052 | + | 1000 bp | 35.5% | `aed1f265979cbe78ad6cb609400029c7` |
| FBP2_promoter_Rousettus_aegyptiacus | XM_016159476.2 | NW_023416306.1:72,520,413–72,521,412 | + | 1000 bp | 35.9% | `322848e5c09ff93e7691f11b18a6dc04` |
| ACE2_promoter_Rousettus_aegyptiacus | XM_016118926.2 | NW_023416312.1:4,290,285–4,291,284 | − | 1000 bp | 37.7% | `44b21b2a437c65f74cf78871f0413908` |
| AGTR2_promoter_Apus_apus | XM_051630604.1 | NC_067293.1:3,727,313–3,728,312 | − | 1000 bp | 53.9% | `2dacfe48e96fca5f21a5ea707bbf20b4` |
| FBP2_promoter_Apus_apus | XM_051643371.1 | NC_067312.1:47,351,598–47,352,227 | + | 630 bp | 39.5% | `b85011094025f795909a507d5f64c87f` |
| ACE2_promoter_Apus_apus | XM_051623400.1 | CM036503.1:112,569,249–112,570,248 | + | 1000 bp | 38.4% | `c20dc74b896d63e9ae82ff49957b9b55` |
| AGTR2_promoter_Hipposideros_armiger | XM_019634537.1 | JXIK01001719.1:101,127–102,126 | − | 1000 bp | 29.7% | `7df9e8c2e03a6691f35e779f61fd9266` |
| FBP2_promoter_Hipposideros_armiger | XM_019668783.1 | JXIK01000540.1:182,007–183,006 | − | 1000 bp | 38.8% | `2384599bbb1e65034a818a2c45de68c2` |
| ACE2_promoter_Hipposideros_armiger | XM_019667391.1 | JXIK01000014.1:1,311,159–1,312,158 | − | 1000 bp | 43.7% | `1d1459992cc2913d22a6b19f086222bb` |

**Independent check passed:** for all nine, the number of bases in the deposited file equals the
number of bases implied by the `range=` field of the UCSC header. Nothing was truncated, padded or
mis-transcribed in the handover.

**Second independent check passed (`VERIFY_HANDOVER.py`, 2026-12-15, all nine).** Putting a sequence
into this repository is a transcription step, and an unchecked transcription step can be silently
wrong: a single substituted base would not raise an error anywhere downstream — the search would
run, the controls would pass, and the figure would be drawn from a sequence that is not the one
supplied. `VERIFY_HANDOVER.py` re-reads the user's own source file and compares every deposited
sequence against it base by base. All nine are byte-identical. Re-run it after any change to this
folder:

```
python3 VERIFY_HANDOVER.py --source "<the user's own sequence file>"
```

Every window is regenerable from its header alone, with no step performed by this project: paste the
header's assembly, transcript and range into the UCSC browser and the same sequence comes back.

Nothing is open before the run. The repeat-reporting question under entry 4 was closed on
2026-12-16, and the annotation audit is at §10. The run itself completed with all six controls
passing; see `results/SCREEN_controls.txt`.

## 3. FBP2 promoter — *Rousettus aegyptiacus*

| Field | Value |
|---|---|
| File | `FBP2_promoter_Rousettus_aegyptiacus.fna` |
| Supplied | 2026-12-15, pasted in chat by the user |
| Species | *Rousettus aegyptiacus* (Egyptian rousette) |
| Assembly | GCF_014176215.1, mRouAeg1.p (Aug 2020), **RefSeq-annotated** |
| Sequence | NW_023416306.1 |
| UCSC header, verbatim | `GCF_014176215.1_ncbiRefSeq_XM_016159476.2 range=NW_023416306.1:72520413-72521412 5'pad=0 3'pad=0 strand=+ repeatMasking=none` |
| Track / transcript | ncbiRefSeq, **XM_016159476.2** |
| Span | NW_023416306.1:**72,520,413–72,521,412**, plus strand, no padding |
| Length | 1000 bp — the full window; no truncation needed; matches the range exactly |
| Composition | A/C/G/T sum to 1000, no ambiguity codes; GC 35.9% |
| md5 (sequence) | `322848e5c09ff93e7691f11b18a6dc04` |
| 3' boundary | the 5' end of the FBP2 gene model, at ~72,521,413 |
| FBP1 | far upstream in this genome (~72,478,000–72,505,000), ~15 kb away, so it does not truncate the window |

A second track in the same view, `BLAT 339aa NW_023416306.1:72523072`, places the FBP2 **protein** at
~72,523,072. That is about 1,659 bp beyond the 3' end of this promoter window, which is the measure
of FBP2's 5' leader in this species and confirms once more that the window is anchored on the gene's
5' end and not on the start codon.

---

## 4. AGTR2 promoter — *Rousettus aegyptiacus*

| Field | Value |
|---|---|
| File | `AGTR2_promoter_Rousettus_aegyptiacus.fna` |
| Supplied | 2026-12-15, pasted in chat by the user |
| UCSC header, verbatim | `GCF_014176215.1_ncbiRefSeq_XM_016159011.2 range=NW_023416312.1:70843053-70844052 5'pad=0 3'pad=0 strand=+ repeatMasking=none` |
| Assembly | GCF_014176215.1, mRouAeg1.p (Aug 2020) |
| Track / transcript | ncbiRefSeq, **XM_016159011.2** |
| Sequence | NW_023416312.1 |
| Span | **70,843,053–70,844,052**, plus strand, no padding |
| Length | 1000 bp — the full window |
| Composition | A/C/G/T sum to 1000, no ambiguity codes; GC 35.5% |
| md5 (sequence) | `aed1f265979cbe78ad6cb609400029c7` |
| 3' boundary | the 5' end of the AGTR2 gene model, at 70,844,053 |

This is the best-documented of the four: the UCSC header names the assembly, the annotation track,
the transcript, the exact range, the strand and the masking state, so the window can be regenerated
by anyone from the header alone. A second track in the same view, `BLAT 360aa
NW_023416312.1:70845810`, places the AGTR2 protein about 1.76 kb beyond the end of the window —
again confirming the anchor is the gene's 5' end, not the start codon. `repeatMasking=none` means
the sequence is unmasked; the all-lowercase rendering is UCSC's output format, not soft-masking, and
no bases have been altered.

### CLOSED 2026-12-16 — repeat content in this query

The reporting approach proposed below was confirmed by the user ("report both and lead with
non-repeat") and is now implemented in `REPEATS.py`, which annotates every query against the UCSC
`repeatMasker` track and records, per alignment, the aligned bases inside and outside annotated
repeats. Measured content: this window is **24.5% repeat** (MIR 1–197, MIRb 205–252). The agreed
rule is recorded here so it cannot drift:

> **Where a repeat annotation changes a count, the reported figure is the one less favourable to the
> hypothesis.** Repeat-overlapping alignments are annotated and kept, never discarded — following
> Osipova *et al.*'s RepeatFiller result that discarding repeat-overlapping alignments loses tens of
> megabases of real orthologous sequence between mammals.

The run settled the question outright. The *H. armiger* AGTR2 query carries **0.0% repeat — no
annotated repeat elements at all** — and recovers nothing in any of the four *Rhinolophus*, while the
only *Rhinolophus* hits from this *Rousettus* query are 104 bp lying **100% inside the MIR**. Two
independent queries agree, one of them with zero repeat content, so the negative does not rest on
any judgement about repeats. This also makes the proposal to trim all windows to 630 bp unnecessary;
it was never acted on and should not be.

### The original note, retained for the record

The user's RepeatMasker track shows **MIR and MIRb elements occupying roughly the first third of this
window**, from about 70,843,053 (the start of the window) to about 70,843,395. MIRs are ancient
mammalian interspersed repeats present in every mammalian genome, so alignments falling inside that
region can arise from the repeat rather than from an orthologous promoter, in any mammal searched.

This is the same class of hazard as FBP1 was for the bird FBP2 window, and it must not be left
implicit. The window itself should **not** be trimmed or masked — it is the user's sequence, cut by
the stated rule, and altering it would break the rule. The fix is in the reporting: the result table
records, for every alignment, **which bases of the query aligned**, and the repeat interval is
printed alongside. An alignment confined to query positions 1–340 is then visibly repeat-driven,
while one spanning the unique remainder is not. No sequence changes, no extra complexity, and the
reader can see the distinction for themselves.

**To close:** confirm this reporting approach, and check the repeat track over the other three
windows so the same information is recorded for all four. — *Done; see the CLOSED note above. The
repeat track was read for all nine windows, not three, and the figures are in
`results/SCREEN_repeats.tsv` and `results/SCREEN_annotated.tsv`.*

---

### Choice of the bat source, and the rule behind it

The bat source is ***Rousettus aegyptiacus*** (GCF_014176215.1).

**Why not a megadermatid, after all.** *Macroderma gigas* was chosen first, being inside
Rhinolophoidea and therefore closer to the test species. The user then established that **neither
*Macroderma* nor *Megaderma* is annotated on UCSC**. Both are GenBank assemblies with no RefSeq gene
set, so there is no annotated 5' end to measure from, and the selection rule cannot be applied to
them at all. *Rousettus* is RefSeq-annotated, so the rule applies cleanly and the boundary is a
published coordinate rather than a judgement call. A defensible boundary beats a closer relative.

**What the greater distance does and does not cost.** *Rousettus* (Pteropodidae) is sister to the
whole of Rhinolophoidea, so it sits one step further from *Rhinolophus* than a megadermatid would,
though still within the same suborder and far closer than *Myotis*, which is in the other suborder.
This does **not** weaken the argument, because the argument does not rest on the bait being close.
It rests on the internal comparison: the same bait is recovered in *Megaderma*, *Macroderma*,
*Aselliscus* and *Hipposideros*, none of which is any closer to *Rousettus* than *Rhinolophus* is.
A bait that crosses that distance successfully in those species and fails in *Rhinolophus* cannot be
explained by divergence. Bait distance would only matter if the bait failed everywhere.

**For the previously considered megadermatid sources, retained for the record:** Megadermatidae sits inside Rhinolophoidea
together with Rhinolophidae and Hipposideridae, so this bait is far closer to the test species than
one from the other bat suborder would be.

**Selection rule, applied without exception: a promoter is only taken from a species in which that
gene is intact and carries no premature stop codon.** The same rule excluded two otherwise attractive
sources:

| Rejected | Gene | Why |
|---|---|---|
| *Hipposideros* (all species), *Aselliscus* | AGTR2 | FOUND_DISRUPTED in Table 1 — *H. caffer* 10 in-frame stops, *larvatus* 7, *armiger* 4, *Aselliscus* 3 |
| *Megaderma spasma* | FBP2 | one in-frame stop; coding remnant rather than intact |

Applying the rule consistently matters more than the small differences between candidates. A promoter
taken from a decaying copy invites the question of whether the promoter is decaying too, and there is
no clean answer to it.

*Macroderma gigas* passes for both genes: AGTR2 FOUND, 100% coverage, 94.2% identity, 0 stops, one
continuous reading frame (Table 1); FBP2 intact with 0 stops.

**TO CONFIRM:** the FBP2 integrity figures for both megadermatids come from the superseded run, not
from Table 1 (which covers AGTR2 only). Since the choice between the two rests on exactly this
number, confirm that the *Macroderma* FBP2 model is unbroken while locating its 5' end. Note also
that FBP2 coverage was only 86% in both megadermatids, which in a draft GenBank assembly usually
means a gap rather than a deletion — worth a glance, and it does not favour either species.

The user confirms **FBP1 is the neighbour of FBP2 in the bat as well**, so the bat FBP2 window is
expected to be truncated by FBP1 in the same way, and may again come in under 1000 bp. That is the
rule working, not an inconsistency.

---

## 5. AGTR2 promoter — *Hipposideros armiger* (second bat query)

| Field | Value |
|---|---|
| File | `AGTR2_promoter_Hipposideros_armiger.fna` |
| Supplied | 2026-12-15, pasted in chat by the user |
| Species | *Hipposideros armiger* (great roundleaf bat), Hipposideridae |
| Assembly in the header | **GCA_001890085.1** (the GenBank copy UCSC serves) |
| Assembly searched here | **GCF_001890085.2** (the RefSeq copy named in `TABLE1/genomes.tsv`) |
| Sequence | JXIK01001719.1 |
| UCSC header, verbatim | `GCA_001890085.1_ncbiRefSeqPredicted_XM_019634537.1 range=JXIK01001719.1:101127-102126 5'pad=0 3'pad=0 strand=- repeatMasking=none` |
| Track / transcript | **ncbiRefSeqPredicted**, XM_019634537.1 |
| Span | JXIK01001719.1:**101,127–102,126**, minus strand, no padding |
| Length | 1000 bp — the full window; matches the range exactly |
| md5 (sequence) | `7df9e8c2e03a6691f35e779f61fd9266` |

## 6. FBP2 promoter — *Hipposideros armiger* (second bat query)

| Field | Value |
|---|---|
| File | `FBP2_promoter_Hipposideros_armiger.fna` |
| Supplied | 2026-12-15, pasted in chat by the user |
| Assembly in the header | **GCA_001890085.1**; searched here as GCF_001890085.2 |
| Sequence | JXIK01000540.1 |
| UCSC header, verbatim | `GCA_001890085.1_ncbiRefSeq_XM_019668783.1 range=JXIK01000540.1:182007-183006 5'pad=0 3'pad=0 strand=- repeatMasking=none` |
| Track / transcript | `ncbiRefSeq` in the header (UCSC's union track); the record itself sits in **`ncbiRefSeqPredicted`** — see §10 |
| Span | JXIK01000540.1:**182,007–183,006**, minus strand, no padding |
| Length | 1000 bp — the full window; no truncation needed |
| md5 (sequence) | `2384599bbb1e65034a818a2c45de68c2` |

Neither window was truncated, so **FBP1 does not lie within 1000 bp of FBP2 in this assembly**, unlike
the arrangement in *Apus*.

### Two things about these two sequences that must not be glossed over

**(a) The accession in the header is not the accession searched.** UCSC serves the GenBank copy,
`GCA_001890085.1`; the genome list names the RefSeq copy, `GCF_001890085.2`. These are the GenBank
and RefSeq releases of one assembly submission, but they are *not* assumed here to be identical. Two
pieces of code were changed so that this is tested rather than waved through:

- `PROMOTER_SCREEN.py` previously matched a query to its home genome on the accession string, so
  these two queries would have had their **self-hit control silently skipped** — the one control that
  proves a query came from the genome it names. It now matches on the accession core
  (`001890085`), runs the control, prints a note saying the two accessions differ, and lets the
  self-hit result itself be the evidence. If the two releases differ in this interval, the self-hit
  will come in below 100% and say so.
- `make_screen_figure.py` previously resolved a query's class (bat or bird) by looking its source
  assembly up in the genome list, **falling back to the class of the species being searched** when it
  was not found. With `GCA_001890085.1` absent from that list, the fallback would have fired, and a
  query that is same-class everywhere is accepted into both panels — the precise mechanism by which a
  whole panel was once drawn from the wrong query. It now matches on the accession core and, if the
  source assembly still cannot be resolved, **stops with an error rather than guessing**.

`TEST_PROMOTER_SCREEN.py` and `TEST_FIGURE.py` both carry regression checks for this, including a
negative check that an unresolvable source assembly halts the figure.

**(b) The AGTR2 window comes from a *predicted* gene model — and so does every other window in this
figure.** The header for this one reads `ncbiRefSeqPredicted` while the other eight read `ncbiRefSeq`,
which looks like an asymmetry and is not one. **§10 records the audit: all nine windows are anchored
on `XM_` model RefSeqs, and neither *H. armiger* nor *Rousettus* has any curated annotation at all.**

An earlier version of this file stated that the FBP2, ACE2 and *Rousettus* windows came from the
curated track. **That was wrong, and it has been corrected in the tables above.** `ncbiRefSeq` is
UCSC's union track, which contains the predicted records; it is not a synonym for curated. The
distinction matters enough to get right, because claiming a curated provenance the data does not
support is exactly the kind of overstatement this project is trying to avoid.

`SCREEN_queries.tsv` records the annotation track reported in each header, so what UCSC emitted is in
the deposited data. §10 records what the underlying records actually are. An earlier version of the
header parser demanded the literal string `ncbiRefSeq_` and would have recorded the transcript as `-`
for exactly the pseudogenised genes this study is about.

### Why the no-premature-stop selection rule does not exclude these

The rule stated above — *a promoter is only taken from a species in which that gene is intact and
carries no premature stop codon* — explicitly rejected *Hipposideros* AGTR2 as a bait. These two
sequences are **not baits chosen as intact references**, and the rule is not being bent for them.
They serve the opposite purpose, and the distinction is worth stating plainly because a reviewer will
ask:

- A **bait** is chosen to be a fair, undecayed representative of the ancestral promoter, so that
  failure to find it somewhere is informative. For that job a decaying copy is disqualifying, because
  one cannot then tell whether the promoter or the bait is the problem. *Rousettus* and *Apus* are
  baits.
- These are a **closest-relative control**. The question they answer is: *does the promoter sequence
  of the nearest relative that still retains this region find anything in* Rhinolophus? Hipposideridae
  is the sister family to Rhinolophidae, so this is the strongest available test of whether the
  *Rousettus* negative is an artefact of evolutionary distance. Here the fact that *H. armiger* AGTR2
  is pseudogenised **while its promoter is retained at 100%** is not a defect in the query — it is the
  central observation of the figure.

If the closest available relative's own promoter sequence also recovers nothing in *Rhinolophus*, the
negative cannot be attributed to the bait being too diverged. That is a claim the *Rousettus* query
alone cannot support.

---

## 7. ACE2 promoter — *Hipposideros armiger* (control locus, bat)

| Field | Value |
|---|---|
| File | `ACE2_promoter_Hipposideros_armiger.fna` |
| Supplied | 2026-12-15, pasted in chat by the user |
| Assembly in the header | **GCA_001890085.1**; searched here as GCF_001890085.2 |
| Sequence | JXIK01000014.1 (an **unplaced** scaffold in this assembly) |
| UCSC header, verbatim | `GCA_001890085.1_ncbiRefSeq_XM_019667391.1 range=JXIK01000014.1:1311159-1312158 5'pad=0 3'pad=0 strand=- repeatMasking=none` |
| Track / transcript | `ncbiRefSeq` in the header (union track); the record sits in **`ncbiRefSeqPredicted`** — see §10 |
| Span | JXIK01000014.1:**1,311,159–1,312,158**, minus strand, no padding |
| Length | 1000 bp — the full window; no truncation needed |

## 8. ACE2 promoter — *Apus apus* (control locus, bird)

| Field | Value |
|---|---|
| File | `ACE2_promoter_Apus_apus.fna` |
| Supplied | 2026-12-15, pasted in chat by the user |
| Assembly in the header | **GCA_020740795.1**; searched here as GCF_020740795.1 |
| Sequence | CM036503.1 (chr1) |
| UCSC header, verbatim | `GCA_020740795.1_ncbiRefSeq_XM_051623400.1 range=CM036503.1:112569249-112570248 5'pad=0 3'pad=0 strand=+ repeatMasking=none` |
| Track / transcript | `ncbiRefSeq` in the header (union track); **XM_ is a model RefSeq, not curated** — see §10 |
| Span | CM036503.1:**112,569,249–112,570,248**, plus strand, no padding |
| Length | 1000 bp — the full window; no truncation needed |

A second track in the same view, `BLAT 805aa CM036503.1:112570381`, places the ACE2 protein about
133 bp beyond the end of this window — confirming once more that the anchor is the gene's 5' end and
not the start codon.

**Note: this is the second species where the UCSC accession is the GenBank copy and the genome
searched is the RefSeq copy** (GCA_020740795.1 against GCF_020740795.1). The other two *Apus*
queries, AGTR2 and FBP2, carry the **RefSeq** accession and RefSeq scaffold names (NC_067293.1,
NC_067312.1), so the three *Apus* windows do not all come from the same UCSC copy of the assembly.
That is not a problem — the search is against whole genomes and the self-hit control tests the
sequence directly — but it is recorded here so nobody later reads the inconsistency as an error.

### What ACE2 is doing in this figure, and what it is not

ACE2 is a **control locus**, not a test locus. It answers one question: *can this method recover a
1000 bp non-coding promoter window in these genomes at all?* If the ACE2 promoter is recovered across
the bats and the AGTR2 promoter is not, in the same assemblies with the same method and the same
window length, then the AGTR2 negative is about AGTR2 and not about the method.

**Why ACE2 rather than AGTR1.** AGTR1 was considered first, being AGTR2's paralogue and already the
control for the *gene* in Table 1. It was rejected for this figure on two grounds. First, AGTR1 is
autosomal (human 3q24) while AGTR2 is X-linked (Xq23), so it controls for nothing about the X.
Second, promoters of paralogues can retain similarity, and an AGTR1 promoter query producing hits
near the AGTR2 locus would confound the one comparison that has to stay clean. ACE2 is X-linked in
human (Xp22.2), is in the same renin-angiotensin pathway, and is not a paralogue of AGTR2.

**The X-linkage claim — strengthened 2026-12-15 by the *Rousettus* window.** The claim was first
written here at its weakest, because in *H. armiger* the window lies on an **unplaced scaffold** and
in *Apus* on chr1, which is only consistent with the long-established homology between the mammalian
X and avian chromosomes 1 and 4. The third ACE2 window settles it far better, and from data this
project already held:

| Gene | Location in *Rousettus aegyptiacus* |
|---|---|
| **ACE2** (promoter window, entry 9) | NW_023416312.1:4,290,285–4,291,284 |
| PLS3 | NW_023416312:70,510,771–70,531,902 |
| **AGTR2** | NW_023416312:70,845,729–70,846,805 |
| SLC6A14 | NW_023416312:71,047,467–71,077,464 |

**All four lie on one scaffold.** ACE2 sits about 66.5 Mb from the PLS3–AGTR2–SLC6A14 block, which is
the spacing expected between Xp22.2 and Xq23 on a ~156 Mb human X. The PLS3, AGTR2 and SLC6A14
coordinates are not new work: they are in `TABLE1/results/TABLE1.tsv`, and the ACE2 coordinate is in
the user's own UCSC header. Anyone can check the claim from the two deposited files.

The scaffold is labelled "unplaced" in the assembly's own metadata, so this is not a formal
chromosome assignment. But a scaffold longer than 71 Mb carrying four genes that are X-linked in
human is the X on any reasonable reading. **The defensible statement is therefore that ACE2 is
linked to AGTR2 on a single scaffold in *Rousettus*, and that both are X-linked in human** — which
is what the control actually needs. A formal chromosome-level assignment is still absent and should
not be asserted.

**Why the bird panel also has ACE2, though the X argument does not apply to birds.** Birds have Z and
W rather than X, so ACE2 cannot serve as an X-linked control there. It is included in the bird panel
so that the same control locus is applied to both halves of the figure and neither half is given an
easier question than the other, which is the same symmetry principle the controls already enforce
between AGTR2 and FBP2.

---

## 9. ACE2 promoter — *Rousettus aegyptiacus* (control locus, bat)

| Field | Value |
|---|---|
| File | `ACE2_promoter_Rousettus_aegyptiacus.fna` |
| Supplied | 2026-12-15, pasted in chat by the user |
| Assembly | GCF_014176215.1 — the **RefSeq** accession, matching the genome list exactly; no GCA/GCF discrepancy for this one |
| Sequence | **NW_023416312.1 — the same scaffold that carries this species' AGTR2 window** |
| UCSC header, verbatim | `GCF_014176215.1_ncbiRefSeq_XM_016118926.2 range=NW_023416312.1:4290285-4291284 5'pad=0 3'pad=0 strand=- repeatMasking=none` |
| Track / transcript | `ncbiRefSeq` in the header (union track); **XM_ is a model RefSeq, not curated** — see §10 |
| Span | NW_023416312.1:**4,290,285–4,291,284**, minus strand, no padding |
| Length | 1000 bp — the full window; no truncation needed |
| md5 (sequence) | `44b21b2a437c65f74cf78871f0413908` |

A second track in the same view, `BLAT 805aa NW_023416312.1:4251495`, places the ACE2 protein about
39 kb into the gene from the 5' end of the window — consistent with a minus-strand gene of roughly
the length of human ACE2 (~41 kb), and confirming again that the anchor is the gene's 5' end rather
than the start codon.

This window completes the crossed design: every one of the three genes is now represented by the
same three sources. It is also the window that establishes ACE2–AGTR2 linkage in a bat; see the
table under entry 7.

**What ACE2 does not do.** It is not syntenically adjacent to AGTR2. The locus-matched controls are
PLS3 and SLC6A14, the X-linked genes flanking AGTR2, and those are already covered by Table 1, which
measures the PLS3-SLC6A14 interval directly in every assembly and reports its length, total N and
longest N run. Figure 5 should cite those numbers rather than re-derive them.

---

## 10. Annotation audit — predicted vs curated, and why the windows are not all homologous

Added 2026-12-16, after the question was raised whether a *Hipposideros* window could be anchored on
a curated rather than a predicted gene model. It cannot, and neither can any of the others. Every
statement below was read from the UCSC REST API (`api.genome.ucsc.edu`) and can be re-read by anyone.

### (a) The sequences are real; only the anchors are predicted

Nothing in any deposited `.fna` is modelled, imputed or reconstructed. Each is genomic DNA read out
of an assembly, and the user BLAST-verified several of them at NCBI at 1000/1000, 100% identity.
"Predicted" describes only the gene model used to decide **where to start measuring** — it does not
describe the sequence.

### (b) All nine windows rest on predicted models

NCBI's `XM_` prefix marks a *model* RefSeq produced by the automated annotation pipeline; `NM_` marks
a curated one. **All nine transcripts in `SCREEN_queries.tsv` are `XM_`.** There is no curated
anchor anywhere in this figure, and there is no asymmetry between *H. armiger* and the rest.

| Assembly | `ncbiRefSeqCurated` track |
|---|---|
| GCF_001890085.2 (*H. armiger*) | listed in the hub, **returns HTTP 400 — no data** |
| GCF_014176215.1 (*Rousettus*) | listed in the hub, **returns HTTP 400 — no data** |

Both assemblies' AGTR2 records were pulled directly and both sit in `ncbiRefSeqPredicted`, including
*Rousettus* XM_016159011.2, whose header reads `ncbiRefSeq`. For non-model mammals curated gene
models essentially do not exist, so requiring one would mean having no bat query at all.

### (c) No other hipposiderid can be used

| Species | Accession | RefSeq annotation |
|---|---|---|
| *Aselliscus stoliczkanus* | GCA_043727835.1 | **none** |
| ***Hipposideros armiger*** | **GCF_001890085.2** | present (predicted only) |
| *Hipposideros larvatus* | GCA_031876335.1 | **none** |
| *Hipposideros caffer* | GCA_985608535.3 | **none** |

*H. armiger* is the only GCF accession among the four, and NCBI issues a GCF only for assemblies it
has annotated. The other three are GenBank-only and have no gene models anywhere — not merely none
at UCSC. The same is true of *Megaderma* and *Macroderma*. **There is no annotated bat between
Hipposideridae and *Rousettus*.** *H. armiger* is not a compromise; it is the only hipposiderid to
which the selection rule can be applied at all.

### (d) The windows are not all homologous, because annotated 5' ends differ

The rule was applied correctly to every window. But it anchors on each species' *own* annotated 5'
end, and those differ in how much 5' UTR the model carries. Measured from the gene models:

| Gene model | Span | Model length | Annotated 5' UTR |
|---|---|---|---|
| AGTR2 *H. armiger* XM_019634537.1 | NW_017733068.1:100,040–101,126 (−) | **1086 bp** | **none — CDS only** |
| AGTR2 *Rousettus* XM_016159011.2 | NW_023416312.1:70,844,052–70,847,041 (+) | 2989 bp | **~1.68 kb** |

AGTR2's coding sequence is ~1090 bp, so the *H. armiger* model is a bare CDS with no UTR, while the
*Rousettus* model carries a long leader. One rule, two annotation depths, two different windows.
Where each query lands in the other bat's genome:

| Gene | *H. armiger* query lands in *Rousettus* at | *Rousettus* window | Relationship |
|---|---|---|---|
| ACE2 | 4,290,095–4,291,160 | 4,290,285–4,291,284 | **overlapping** |
| AGTR2 | 70,844,719–70,845,725 | 70,843,053–70,844,052 | **no overlap** |
| FBP2 | 72,521,925–72,522,961 | 72,520,413–72,521,412 | **no overlap** |

**The exact overlap and gap sizes are computed by `PROMOTER_SCREEN.py` and printed in
`results/SCREEN_methods.txt`; take them from there, not from this table.** The comparison is made
only where the scaffold names agree, so nothing is inferred across the GenBank and RefSeq copies of
an assembly. It is reciprocal in the other direction, so this is a property of the annotation and
not an alignment artefact. ACE2 overlaps because both its models are full-length multi-exon
reconstructions with comparable 5' ends.

**This must be stated, not discovered by a reviewer.** The two bat AGTR2 bars are *not* the same
element. Each bar is labelled by its query and plots per cent of **that** query, so the figure itself
is accurate; the Methods and legend must not imply otherwise.

**It strengthens the result rather than weakening it.** The two AGTR2 queries together tile roughly
2.7 kb upstream of the *Rousettus* AGTR2 coding sequence, and **none of it is recovered in any of the
four *Rhinolophus***. The *Rousettus* window is anchored on an annotated transcript start, so it is
the promoter proper; the *H. armiger* window abuts the start codon. Both are absent. Whichever
definition of "promoter" a reader prefers, the answer is the same.

**No fix is available and none is needed.** *H. armiger* has no annotated transcript start for
AGTR2 — the model begins at the ATG — so there is no annotation to re-anchor on. Re-cutting the
window would mean deriving coordinates from alignments, which is precisely what this figure was
reset on 2026-12-15 to avoid.
