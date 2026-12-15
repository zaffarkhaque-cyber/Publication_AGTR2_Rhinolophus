# Material and methods — manuscript version (Table 1, Figures 2 and 3)

Condensed for the manuscript from `TABLE1/MATERIALS_AND_METHODS.md` and
`FIGURE3_Intergenic_Pseudogene_Screen/MATERIALS_AND_METHODS.md`, which remain the full record (checksums,
commands, seeds) and can be cited as electronic supplementary material. Every number below appears in
those files or in the run outputs they cite. Reference markers in square brackets are to be replaced by
the manuscript's own reference numbers.

---

## 2. Material and methods

### (a) Genome assemblies and query sequences

Twenty-seven genome assemblies were obtained from NCBI Datasets (electronic supplementary material,
table S1): four *Rhinolophus* species, four hipposiderids (*Aselliscus stoliczkanus*, *Hipposideros
armiger*, *H. larvatus* and *H. caffer*), twelve other bats, two other mammals (*Homo sapiens* and
*Camelus dromedarius*), three hummingbirds and two other birds (*Apus apus* and *Taeniopygia guttata*).
Genes were identified from genome sequence alone; no assembly annotation was used. The queries were
human AGTR2 (NP_000677.2, 363 aa), the flanking genes PLS3 (NP_001129497.1) and SLC6A14
(NP_009162.1), and AGTR1 (NP_000676.1), the closest paralogue of AGTR2, included so that an AGTR1
locus could not be mistaken for AGTR2. Queries and the complete human proteome used for orthology
tests were taken from the RefSeq annotation of GRCh38.p14 (GCF_000001405.40).

### (b) Gene identification and orthology

Each query was searched against each assembly with tblastn (BLAST+ 2.17.0 [Camacho et al. 2009];
E < 10⁻⁵). High-scoring segment pairs were chained into collinear gene models on a single sequence and
strand, allowing introns of up to 1 Mb. Orthology was assigned by reciprocal best hit: the translation
of each model, and of each exon hit within it, was searched with blastp against the human proteome, and
a model was accepted as an orthologue only if its best match was the query gene. AGTR2 was called
*intact* when an orthologous model recovered at least 60% of the human protein with no in-frame stop
codon, *disrupted* when such a model contained one or more in-frame stop codons, and *not found* when
no model in the assembly had human AGTR2 as its reciprocal best hit. Where AGTR2 was not found, the
best-scoring AGTR2-query hit and the human gene it matched were recorded. In every assembly the
sequence between the PLS3 and SLC6A14 orthologues was read from the assembly and its length and
content of unresolved bases (N) recorded, so that a gene missing within an assembly gap would not be
mistaken for a loss.

### (c) Inactivating mutations

In-frame stop codons and reading-frame changes were mapped onto human AGTR2 coordinates, and each stop
codon was read back from the genome sequence. All orthologous models at a locus were examined and stop
codons were deduplicated by genomic position, so that the number reported for each species (Table 1)
describes the locus rather than a single model. Stop codons within 10 residues of the end of an exon
hit, which could arise from an alignment extending past a splice junction, were counted but flagged;
there was one (*H. caffer*, residue 76). Mutations were scored as shared between species when stop
codons occurred at the same residue, or frameshifts within three residues of each other. Figure 2 was
drawn directly from these records; before drawing, the plotting script checks that the number of stop
codons shown for each species equals the number in Table 1.

### (d) Controls for gene calls

Species in which AGTR2 has been reported were required to return an intact orthologue, and the
hummingbirds, in which loss of AGTR2 has been reported [ref. 21], to return none; all 19 control
assemblies met this expectation. As a control for false disruption calls, none of the 16 assemblies
with an intact AGTR2 contained a stop codon or a frameshift.

### (e) Scan of the PLS3–SLC6A14 interval for AGTR2 remnants

The interval between the PLS3 and SLC6A14 orthologues, located as in (b), was extracted from ten
assemblies: the four *Rhinolophus* species, *H. larvatus*, *H. caffer*, *A. stoliczkanus*, *Myotis
myotis*, *A. apus* and *Calypte anna*. *Hipposideros armiger* was not scanned because PLS3, SLC6A14
and AGTR2 lie on three different unplaced scaffolds in its assembly. Two AGTR2 baits, one mammalian and
one avian, were used so that a negative result would not depend on divergence from a single bait:
*Myotis lucifugus* (Ensembl ENSMLUG00000004283; 362 aa) and *A. apus* (RefSeq XM_051630604.1; 372 aa),
each translated from its genomic coding sequence. Each bait was searched against each interval with
tblastn, one sequence per search, and E-values were rescaled to a common search space of 2.5 Mb so
that intervals of different length were held to the same threshold. The score reported is the number
of identical amino acids in the best alignment.

A remnant was called only if an alignment both exceeded the noise floor of its interval and had a
rescaled E < 0.001. The noise floor was estimated separately for each interval and bait as the
greatest of: the highest score among 100 dinucleotide-preserving shuffles of the interval [Altschul &
Erickson 1985], the mean plus three standard deviations of those scores, and the score of the interval
read in reverse without complementing. Intact controls (*M. myotis*, *A. apus*), in which an intact
AGTR2 lies in the interval, and remnant controls (*H. caffer*, *A. stoliczkanus*), in which an AGTR2
pseudogene lies in the interval, were required to meet this criterion. For species with no remnant,
the genome-wide AGTR2 call from (b) and the position of any AGTR2 model relative to the interval were
recorded, so that a relocated gene would not be mistaken for a loss.

Sensitivity was estimated by simulation. Each bait coding sequence was mutated at 14 rates between 10%
and 60% of nucleotide sites, either by substitution alone or with 10% of mutations being 1-nt
insertions or deletions, embedded in 200 kb of shuffled interval sequence, and scanned under the same
criterion (50 replicates per rate). The detection limit was defined as the highest mutation rate at
which at least 95% of replicates, and of replicates at every lower rate, were detected.

### (f) Software and reproducibility

Analyses used Python 3.14.7, BLAST+ 2.17.0 and matplotlib 3.11.2. Table 1 and Figures 2 and 3 were
generated by script from the analysis output; no value was entered by hand. Scripts, input lists, bait
sequences, results and run logs recording the checksum of every input are available (see Data
accessibility).

---

## Data accessibility

Code, genome accession lists, bait sequences, results and run logs are available at
https://github.com/zaffarkhaque-cyber/Publication_AGTR2_Rhinolophus [archived copy: DOI to be added].

---

## Electronic supplementary material, table S1. Genome assemblies analysed

| Species | Group | NCBI assembly | Assembly name |
|---|---|---|---|
| *Rhinolophus ferrumequinum* | *Rhinolophus* | GCF_004115265.2 | mRhiFer1_v1.p |
| *Rhinolophus hipposideros* | *Rhinolophus* | GCF_964194185.1 | mRhiHip2.hap1.1 |
| *Rhinolophus sinicus* | *Rhinolophus* | GCF_057876585.1 | RSI-T2T |
| *Rhinolophus affinis* | *Rhinolophus* | GCA_043728065.1 | ASM4372806v1 |
| *Aselliscus stoliczkanus* | Hipposideridae | GCA_043727835.1 | ASM4372783v1 |
| *Hipposideros armiger* | Hipposideridae | GCF_001890085.2 | ASM189008v1 |
| *Hipposideros larvatus* | Hipposideridae | GCA_031876335.1 | mHipLar1.pri |
| *Hipposideros caffer* | Hipposideridae | GCA_985608535.3 | mHipCaf2.1.hap1.mt_update |
| *Megaderma spasma* | Other bats | GCA_043880595.1 | ASM4388059v1 |
| *Macroderma gigas* | Other bats | GCA_055471755.1 | mMacGig1.2_20250303 |
| *Pteropus alecto* | Other bats | GCF_000325575.1 | ASM32557v1 |
| *Rousettus aegyptiacus* | Other bats | GCF_014176215.1 | mRouAeg1.p |
| *Artibeus jamaicensis* | Other bats | GCF_021234435.1 | CSHL_Jam_final |
| *Phyllostomus discolor* | Other bats | GCF_004126475.2 | mPhyDis1.pri.v3 |
| *Molossus molossus* | Other bats | GCA_014108415.2 | mMolMol1.pri |
| *Myotis myotis* | Other bats | GCA_014108235.2 | mMyoMyo1.pri |
| *Nyctalus leisleri* | Other bats | GCA_964264875.2 | mNycLei1.hap1.2 |
| *Pipistrellus kuhlii* | Other bats | GCA_014108245.2 | mPipKuh1.pri |
| *Plecotus auritus* | Other bats | GCF_963455305.1 | mPleAur1.1 |
| *Cnephaeus nilssonii* | Other bats | GCF_951640355.1 | mEptNil1.1 |
| *Homo sapiens* | Other mammals | GCF_000001405.40 | GRCh38.p14 |
| *Camelus dromedarius* | Other mammals | GCF_036321535.1 | mCamDro1.pat |
| *Archilochus colubris* | Hummingbirds | GCA_023079485.1 | ASM2307948v1 |
| *Calypte anna* | Hummingbirds | GCF_003957555.1 | bCalAnn1_v1.p |
| *Heliangelus exortis* | Hummingbirds | GCF_036169615.1 | bHelExo1.hap1 |
| *Apus apus* | Other birds | GCF_020740795.1 | bApuApu2.pri.cur |
| *Taeniopygia guttata* | Other birds | GCF_048771995.1 | bTaeGut7.mat |

The *H. caffer* assembly is haplotype 1 of a chromosome-level assembly with no chromosome labelled X;
PLS3, AGTR2 and SLC6A14 lie on the sequence named chromosome 9 (OZ566563.1).

---

## References to add to the reference list

Altschul SF, Erickson BW. 1985. Significance of nucleotide sequence alignments: a method for random
sequence permutation that preserves dinucleotide and codon usage. *Mol. Biol. Evol.* 2, 526–538.

Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, Madden TL. 2009. BLAST+:
architecture and applications. *BMC Bioinformatics* 10, 421.
