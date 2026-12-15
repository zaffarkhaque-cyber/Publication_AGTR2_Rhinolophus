# Materials and Methods — Figure 3: scan of the PLS3–SLC6A14 interval for residual AGTR2 sequence

Every number on this page is copied from the deposited run's own records:
`results/INTERGENIC_run_log.txt` and `results/INTERGENIC_methods.txt`, both written by `INTERGENIC.py`
(md5 ea0d51de385667d2e0cdba2f7f6aa5fa), started 2026-12-15T07:49:20. Nothing is transcribed from
elsewhere, except the bait download sources and the Python and matplotlib versions, which the author
supplied.

The previous run (2026-12-14, `INTERGENIC.py` md5 f38291e15df17d67e8d3d5e7c5f7d6a1) imported an older
copy of `TABLE1.py` (md5 c716ff3158718a07cf6061019daba8d7) kept in this folder. That copy was deleted
and the analysis rerun with the `TABLE1.py` that makes Table 1. `INTERGENIC.tsv`,
`INTERGENIC_detection_limit.tsv`, `INTERGENIC_controls.txt`, `INTERGENIC_methods.txt` and the figure
image were byte-for-byte identical between the two runs (`git diff`). The genome list read by this
run has content md5 bb1fdf19d66e899c485a544b8b8f2dbc, the same as Table 1's and the orthology screen's.

## Sequence sources

### Genome assemblies

All assemblies were downloaded from NCBI Datasets as 'Genome sequences (FASTA)', and are identified
by accession. `TABLE1.py` checks that each downloaded file contains the accession listed in
`genomes.tsv`, and stops if it does not.

| Species | Role in Figure 3 | NCBI assembly | PLS3–SLC6A14 interval scanned |
|---|---|---|---|
| *Myotis myotis* | intact control | GCA_014108235.2 | CM138265:44,696,332–45,285,312 |
| *Hipposideros larvatus* | scanned | GCA_031876335.1 | CM063105:62,778,747–64,800,321 |
| *Hipposideros caffer* | remnant control | GCA_985608535.3 (haplotype 1) | OZ566563:79,462,858–80,188,887 |
| *Aselliscus stoliczkanus* | remnant control | GCA_043727835.1 | CM093061:45,502,978–46,252,592 |
| *Rhinolophus ferrumequinum* | scanned | GCF_004115265.2 | NC_046284:39,571,534–39,923,941 |
| *Rhinolophus sinicus* | scanned | GCF_057876585.1 | NC_142518:79,150,506–79,565,336 |
| *Rhinolophus hipposideros* | scanned | GCF_964194185.1 | NC_138046:37,773,972–38,155,033 |
| *Rhinolophus affinis* | scanned | GCA_043728065.1 | CM093093:82,189,919–82,498,148 |
| *Apus apus* | intact control | GCF_020740795.1 | NC_067293:3,689,427–3,739,771 |
| *Calypte anna* | scanned | GCF_003957555.1 | NC_044247:4,523,818–4,565,255 |

The interval coordinates are those the script located (next section); they are not annotation
coordinates. The *H. caffer* assembly is chromosome-level haplotype 1 with 16 chromosomes and a
mitochondrion; none of the chromosomes is labelled X, and the flanking genes and AGTR2 lie on the
sequence named chromosome 9 (OZ566563.1).

### Human reference

The human RefSeq assembly GCF_000001405.40 was downloaded from NCBI Datasets with 'Protein (FASTA)'
and 'Annotation features (GFF)'. It supplied the flanking-gene queries, PLS3 (NP_001129497.1) and
SLC6A14 (NP_009162.1), and the complete human proteome used for reciprocal-best-hit tests.

### AGTR2 baits

Two AGTR2 coding sequences were supplied by the author as genomic nucleotide sequence, in
`AGTR2_bait_DNA.fna` (md5 6151df9f23c007754b14283a385fced4). Each was translated by the script, and
both the DNA and the protein are checksummed in the run log:

| Bait | Source record (as in the FASTA header) | DNA | Protein |
|---|---|---|---|
| *Myotis lucifugus* | Ensembl ENSMLUG00000004283.1, assembly GCA_000147115.1 (Myoluc2.0), Ensembl release 2026-07 | 1,089 nt, md5 921c555a061460f82d6033de6e1c319f | 362 aa, md5 83ff31ed96d25df1c455e884e8666f70 |
| *Apus apus* | RefSeq XM_051630604.1 on GCF_020740795.1, NC_067293.1:3,724,171–3,725,289 (− strand), no padding, no repeat masking; retrieved through the UCSC Genome Browser (GenArk assembly hub bApuApu2.pri.cur, 'NCBI RefSeq All' track, annotation release GCF_020740795.1-RS_2023_02; NCBI Gene ID 127389771) | 1,119 nt, md5 99455a60a11ec8a18829f264905843ee | 372 aa, md5 0390d33e81b3cc3a5e0b9bb1e7f44ed2 |

Two baits, one mammalian and one avian, were used so that a negative result would not depend on the
divergence between a single bait and the species scanned.

### Provenance of the *Myotis lucifugus* bait

The *M. lucifugus* AGTR2 protein is identical to that of *Myotis myotis*, so the species of origin was
checked at the nucleotide level. On 15 December 2026 the author searched NCBI web BLAST with the bait
and saved both hit tables to this folder, unaltered:

| File | md5 | Search | Top hit |
|---|---|---|---|
| `bait_provenance_blastn.csv` | de1c3d992cf08d60bb70e4b496b987bc | blastn, the 1,089-nt coding DNA (query `Query_311717`) | *M. lucifugus* XM_006082200.3: 100% identity, 1,089 of 1,089 nt aligned, 0 mismatches, 0 gaps |
| `bait_provenance_blastp.csv` | 3d2d0eecfec7d1ad421310ce5e389cda | blastp, the 362-aa protein, RefSeq Protein (RID J2C9GXV0014) | *M. lucifugus* XP_006082262.1 (type-2 angiotensin II receptor): 100% identity, 362 of 362 aa, 0 mismatches, 0 gaps, 743 bits |

In the blastn table the bait differs from *Myotis brandtii* (XM_005879917.2) at 4 nucleotides and from
*M. myotis* (XM_036303979.1) at 8, with no gaps in either. Because the proteins are identical, those 8
differences are synonymous. The bait is therefore the *M. lucifugus* sequence. Its identity of 100% to the
*M. myotis* AGTR2 protein (706 bits in the orthology screen, `../AGTR2_Genomic_Orthology`) reflects a
conserved protein, not a mislabelled sequence.

Both files are NCBI 'Hit Table (CSV)' downloads, which have no header row. The columns are: query,
subject accession, % identity, alignment length, mismatches, gap openings, query start, query end,
subject start, subject end, E-value, bit score; the blastp table has a thirteenth column, % positives.

## Locating the interval

The interval was located without using any assembly's annotation, by the same procedure as Table 1
(`../TABLE1/TABLE1.py`, md5 f1dff1e508404117f4f1ea7744c01aee, imported by `INTERGENIC.py`). Human PLS3 and
SLC6A14 were searched against each assembly with tblastn, hits were chained into collinear gene
models, and orthology was assigned by reciprocal best hit against the complete human proteome. Where
both flanking orthologues lay on one sequence, the DNA between them was read directly from the
assembly, and its length, total N content and longest run of N were recorded.

The strand and order of the two flanking genes were compared with human, where PLS3 precedes SLC6A14
on the same strand. This was recorded for every species and was not used to include or exclude any
species. In this run the arrangement differed from human only in *H. larvatus*, where PLS3 and
SLC6A14 lie on opposite strands.

*Hipposideros armiger* (GCF_001890085.2), the fourth hipposiderid in Table 1, was not scanned. In
that assembly PLS3, SLC6A14 and AGTR2 each lie on a different unplaced scaffold (NW_017731980,
NW_017732612 and NW_017733068; `TABLE1/results/TABLE1.tsv`), so there is no interval between the
flanking genes to read.

## Scan

Each bait protein was searched against each interval with tblastn (BLAST+ 2.17.0+), protein against
translated DNA, which retains sensitivity to diverged remnants that nucleotide comparison loses. The
score plotted is the number of identical amino acids in the best-scoring alignment (one HSP per bait
and interval). Bit scores, E-values, alignment lengths, the number of significant HSPs, and the bait
residues those HSPs cover together (to capture a remnant fragmented by frameshifts) are reported in
`results/INTERGENIC.tsv`.

**One sequence per search.** Every sequence (each interval, each shuffled or reversed replicate, each
simulated remnant) was searched in its own tblastn call. BLAST+ treats several sequences supplied
together as one database, which would make every E-value, and which weak alignments are reported at
all, depend on what else was searched. Alignments were reported up to E = 10.

**Fixed search space.** For the significance test, each E-value was rescaled to a fixed search space
of 2,500,000 bp, longer than any interval, by multiplying it by (2,500,000 / sequence length), so that
every sequence meets the same threshold.

## Criterion for a remnant

A hit was counted as a remnant only if it both exceeded the noise floor of its interval **and** had a
rescaled E < 0.001. Either test alone admits chance alignments in a long interval.

**Noise floor.** The floor was measured for each interval and bait rather than assumed. Each interval
was shuffled 100 times, preserving its dinucleotide composition (Altschul and Erickson 1985), and was
also scanned in reverse orientation without complementing: real sequence, with its repeats and
low-complexity tracts, but no coding sense. The floor is the greatest of the highest shuffled score,
the mean plus three standard deviations of the shuffled scores, and the reversed-sequence score. The
highest per-interval floor in this run was 32 identical residues for the *Myotis lucifugus* bait and
30 for the *Apus apus* bait; per-interval floors are in `results/INTERGENIC.tsv`.

## Detection limit

Each bait's coding sequence (stop codon removed) was mutated at 10%, 20%, 22.5%, 25%, 27.5%, 30%,
35%, 40%, 42.5%, 45%, 47.5%, 50%, 55% and 60% of sites under two models: substitutions only, and
substitutions with 10% of events being 1-nt insertions or deletions (frameshifts). Each mutated
sequence was embedded in 200,000 bp of dinucleotide-shuffled interval sequence and put through the
same scan and criterion, 50 replicates per rate and model. The detection limit is the highest
divergence at which at least 95% of replicates were detected, with every lower rate also meeting that
standard. For both baits it was 42.5% under substitutions only and 27.5% with indels.

## Controls

Two kinds of positive control were required to meet the criterion. Intact controls, in which an
intact AGTR2 lies in the interval (*M. myotis*, *A. apus*), show that the scan finds the gene.
Remnant controls, in which an AGTR2 pseudogene lies in the interval (*H. caffer*,
*A. stoliczkanus*), show that it finds decayed sequence; without them a negative result would be
uninterpretable. For every species with no remnant above the floor, the genome-wide AGTR2 call from
the Table 1 procedure, and the distance of any AGTR2 model from the interval, are reported alongside
the scan result, so that a gene that had moved elsewhere is not mistaken for a loss.

Each interval's length, N content and longest run of N are reported, because sequence lost in an
assembly gap cannot be scanned.

## Reproducibility

The master random seed was 20261117. Each interval's shuffles draw from their own random stream,
derived from the master seed and the interval's name, so an interval's noise floor does not depend on
which other species are in a run. With one sequence per search, neither do its alignment scores or
E-values. The highest per-interval floor, and the detection limit (which uses that floor, with
shuffled background drawn from the intervals in the run), do depend on the set of intervals analysed.
To test the per-interval independence, *A. apus* and *C. anna* were also run alone
(`results/subset_check/`); their floors, scores and E-values were identical to those in the full run.

Software: BLAST+ 2.17.0+ (Camacho et al. 2009); Python 3.14.7;
matplotlib 3.11.2 (figure only).

The exact command, as recorded in the run log (home-directory paths written as `<PATH>`):

```
INTERGENIC.py --reference <PATH>/Downloads/COMPLETE_Homo-Sapiens_ncbi_dataset.zip --genomes genomes_local.tsv --db-dir <PATH>/bat_promoter_blast_databases --proteome-db-dir <PATH>/blastdb --bait-dna AGTR2_bait_DNA.fna --shuffles 100 --det-reps 50 --search-space 2500000 --threads 8 --out results --species Myotis_myotis,Hipposideros_larvatus,Hipposideros_caffer,Aselliscus_stoliczkanus,Rhinolophus_ferrumequinum,Rhinolophus_sinicus,Rhinolophus_hipposideros,Rhinolophus_affinis,Apus_apus,Calypte_anna
```

`run_INTERGENIC.sh` in this folder runs the same analysis once its paths are edited for another
machine.

## References

Altschul SF, Erickson BW. 1985. Significance of nucleotide sequence alignments: a method for random
sequence permutation that preserves dinucleotide and codon usage. *Mol. Biol. Evol.* 2, 526–538.

Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, Madden TL. 2009. BLAST+:
architecture and applications. *BMC Bioinformatics* 10, 421.
