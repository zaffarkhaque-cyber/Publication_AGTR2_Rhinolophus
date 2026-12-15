# Materials and Methods — Table 1 and Figure 2: AGTR2 in 27 genome assemblies

Every number on this page is copied from the run's own records: `results/TABLE1_run_log.txt`,
`results/TABLE1_methods.txt`, `results/TABLE1_controls.txt` and `results/TABLE1_disruptions.tsv`,
written by `TABLE1.py` (md5 f1dff1e508404117f4f1ea7744c01aee) in the run started
2026-12-14T18:53:52. The assembly names
in the table below are taken from the file names recorded in that run log.

## Sequence sources

### Genome assemblies

All 27 assemblies were downloaded from NCBI Datasets as 'Genome sequences (FASTA)'. `TABLE1.py`
checks that each downloaded file contains the accession listed in `genomes.tsv`, and stops if it
does not. No genome annotation was used.

| Species | Group | Role | NCBI assembly | Assembly name |
|---|---|---|---|---|
| *Rhinolophus ferrumequinum* | Rhinolophus | test | GCF_004115265.2 | mRhiFer1_v1.p |
| *Rhinolophus hipposideros* | Rhinolophus | test | GCF_964194185.1 | mRhiHip2.hap1.1 |
| *Rhinolophus sinicus* | Rhinolophus | test | GCF_057876585.1 | RSI-T2T |
| *Rhinolophus affinis* | Rhinolophus | test | GCA_043728065.1 | ASM4372806v1 |
| *Aselliscus stoliczkanus* | Hipposideridae | test | GCA_043727835.1 | ASM4372783v1 |
| *Hipposideros armiger* | Hipposideridae | test | GCF_001890085.2 | ASM189008v1 |
| *Hipposideros larvatus* | Hipposideridae | test | GCA_031876335.1 | mHipLar1.pri |
| *Hipposideros caffer* | Hipposideridae | test | GCA_985608535.3 | mHipCaf2.1.hap1.mt_update |
| *Megaderma spasma* | Other bats | control: AGTR2 reported, must be found | GCA_043880595.1 | ASM4388059v1 |
| *Macroderma gigas* | Other bats | control: AGTR2 reported, must be found | GCA_055471755.1 | mMacGig1.2_20250303 |
| *Pteropus alecto* | Other bats | control: AGTR2 reported, must be found | GCF_000325575.1 | ASM32557v1 |
| *Rousettus aegyptiacus* | Other bats | control: AGTR2 reported, must be found | GCF_014176215.1 | mRouAeg1.p |
| *Artibeus jamaicensis* | Other bats | control: AGTR2 reported, must be found | GCF_021234435.1 | CSHL_Jam_final |
| *Phyllostomus discolor* | Other bats | control: AGTR2 reported, must be found | GCF_004126475.2 | mPhyDis1.pri.v3 |
| *Molossus molossus* | Other bats | control: AGTR2 reported, must be found | GCA_014108415.2 | mMolMol1.pri |
| *Myotis myotis* | Other bats | control: AGTR2 reported, must be found | GCA_014108235.2 | mMyoMyo1.pri |
| *Nyctalus leisleri* | Other bats | control: AGTR2 reported, must be found | GCA_964264875.2 | mNycLei1.hap1.2 |
| *Pipistrellus kuhlii* | Other bats | control: AGTR2 reported, must be found | GCA_014108245.2 | mPipKuh1.pri |
| *Plecotus auritus* | Other bats | control: AGTR2 reported, must be found | GCF_963455305.1 | mPleAur1.1 |
| *Cnephaeus nilssonii* | Other bats | control: AGTR2 reported, must be found | GCF_951640355.1 | mEptNil1.1 |
| *Homo sapiens* | Mammals | control: AGTR2 reported, must be found | GCF_000001405.40 | GRCh38.p14 |
| *Camelus dromedarius* | Mammals | control: AGTR2 reported, must be found | GCF_036321535.1 | mCamDro1.pat |
| *Archilochus colubris* | Hummingbirds | control: published loss, must not be found | GCA_023079485.1 | ASM2307948v1 |
| *Calypte anna* | Hummingbirds | control: published loss, must not be found | GCF_003957555.1 | bCalAnn1_v1.p |
| *Heliangelus exortis* | Hummingbirds | control: published loss, must not be found | GCF_036169615.1 | bHelExo1.hap1 |
| *Apus apus* | Other birds | control: AGTR2 reported, must be found | GCF_020740795.1 | bApuApu2.pri.cur |
| *Taeniopygia guttata* | Other birds | control: AGTR2 reported, must be found | GCF_048771995.1 | bTaeGut7.mat |

The *Hipposideros caffer* assembly is haplotype 1 of a chromosome-level assembly. It has no
chromosome labelled X, and PLS3, AGTR2 and SLC6A14 lie on the sequence named chromosome 9
(OZ566563.1).

### Human queries and proteome

The human RefSeq assembly GCF_000001405.40 was downloaded from NCBI Datasets with 'Protein (FASTA)'
and 'Annotation features (GFF)'. It supplied the four query proteins, AGTR2 (NP_000677.2), PLS3
(NP_001129497.1), SLC6A14 (NP_009162.1) and AGTR1 (NP_000676.1), and the complete human RefSeq
proteome used for reciprocal-best-hit tests. AGTR1 is included as the closest paralogue of AGTR2,
so that a model matching AGTR1 is never counted as AGTR2.

## Gene identification

The four human proteins were searched against each assembly with tblastn (BLAST+ 2.17.0+;
E < 1e-5). High-scoring segment pairs were chained into collinear gene models on a single scaffold
and strand, allowing introns of up to 1,000,000 bp. Orthology was assigned by reciprocal best hit:
the conceptual translation of each gene model, and of each exon hit within it, was searched with
blastp against the complete human RefSeq proteome, and a model was accepted as the orthologue only
if its best match was the query gene itself. Otherwise it is reported under the gene it matched;
`results/TABLE1_gene_models.tsv` lists every model and its assignment. Models recovering at least
60% of the query protein were called present.

## Calls

- **Intact (FOUND):** an AGTR2 orthologue recovering at least 60% of the query with no in-frame stop
  codon anywhere in the locus. Changes of reading frame are recorded (below) but do not enter the call.
- **Disrupted (FOUND_DISRUPTED):** the same, but with at least one in-frame stop codon in the locus.
  *Pseudogene* is the interpretation of this observation and is not used as a call.
- **Partial (PARTIAL):** an AGTR2 orthologue recovering less than 60% of the query. No assembly in
  this run received this call.
- **Absent (NOT_FOUND):** no model in the assembly whose reciprocal best hit is human AGTR2. Where AGTR2 was absent,
  the best remaining AGTR2-query hit is reported with the gene its translation matched, and whether
  it coincides with the AGTR1 orthologue locus.

For each assembly the PLS3–SLC6A14 interval was located, and its length, total N content and longest
run of N were measured directly from the assembly (blastdbcmd), so that an absence inside an
assembly gap is not mistaken for a loss.

## Disruptions (Table 1 stop-codon column and Figure 2)

In-frame stop codons, and changes of reading frame between consecutively aligned residues, were
recorded on human AGTR2 coordinates (NP_000677.2, 363 aa). Each stop codon was read back from the
genome. Every stop codon was counted. One lying within 10 residues of either end of an exon hit is
labelled as such in `results/TABLE1_disruptions.tsv`, since it may come from a hit running past an
exon boundary; in this run there was one, at residue 76 (TGA) in *H. caffer*. Every orthologous model at the
locus was read, not only the highest-scoring one, and stop codons were deduplicated by genome
position, so the count reported per species is a property of the locus. Lesions were counted as
shared between species when stop codons fell at the identical residue, and frame changes within 3
residues.

Figure 2 was drawn by `MAKE_FIGURE2.py` from `results/TABLE1_disruptions.tsv`,
`results/TABLE1_alignment.fasta` and `results/TABLE1.tsv`. It shows the four hipposiderids
(*A. stoliczkanus*, *H. armiger*, *H. larvatus*, *H. caffer*) against three intact controls (*Homo
sapiens*, *Myotis myotis*, *Megaderma spasma*). Nothing in the figure is typed by hand:

- each species' verdict ("intact" or "no intact ORF") is computed from its lesions and its call;
- positions are shaded when shared by at least two hipposiderids, by the rule above;
- before drawing, the script compares the number of stop codons it would draw for each species with
  the stop-codon column of `TABLE1.tsv`, and refuses to draw if they differ.

## Controls

- **Gene presence:** species with an AGTR2 orthologue reported in the literature were required to
  return an intact gene, and species with a published loss to return none: **19 of 19 passed**.
- **Disruption calling (negative control):** every species with an intact AGTR2 was required to show
  no stop codon and no frame change: **16 of 16 passed**.
- **Figure against table:** the guard in `MAKE_FIGURE2.py` passed for all four hipposiderids.

## Reproducibility

*H. caffer* was added to the 26 assemblies of the earlier deposited run with `TABLE1.py` unchanged
(md5 3d21a0b611ddbb160a64b51627854ff4). Every row for the other 26 assemblies in `TABLE1.tsv`,
`TABLE1_disruptions.tsv`, `TABLE1_gene_models.tsv`, `TABLE1_alignment.fasta` and
`TABLE1_controls.txt` was reproduced identically, so adding an assembly did not change any existing
result.

`TABLE1.py` was then corrected in its text only: its description of the stop-codon rule wrongly said
that stop codons within 10 residues of a hit end were not reported, when the code counts and labels
them. The code was not changed. The analysis was re-run with the corrected script (md5
f1dff1e508404117f4f1ea7744c01aee), and `TABLE1.tsv`, `TABLE1_disruptions.tsv`,
`TABLE1_gene_models.tsv`, `TABLE1_alignment.fasta`, `TABLE1_controls.txt` and
`TABLE1_shared_disruptions.txt` were byte-identical to those of the previous run; only
`TABLE1_methods.txt` and the run log changed.

The genome list that was read has content md5 bb1fdf19d66e899c485a544b8b8f2dbc, taken over species,
group, expected AGTR2 and accession only. The deposited `genomes.tsv` gives the same value, so the
input can be checked from the repository without machine paths.

Software: Python 3.14.7; BLAST+ 2.17.0+ (tblastn, blastp, makeblastdb, blastdbcmd; Camacho et al.
2009); matplotlib 3.11.2 for the figures.

The exact command, as recorded in the run log (home-directory paths written as `<PATH>`):

```
TABLE1.py --reference <PATH>/Downloads/COMPLETE_Homo-Sapiens_ncbi_dataset.zip --genomes genomes_local.tsv --out results --db-dir <PATH>/bat_promoter_blast_databases --proteome-db-dir <PATH>/blastdb --threads 8
```

followed by `TABLE1_stop_codon_map.py results`, `MAKE_FIGURE2.py results results/FIGURE2` and
`TABLE1_to_excel.py results TABLE1_results.xlsx`. `run_TABLE1.sh` in this folder runs all of them
once its paths are edited for another machine.

## References

Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K, Madden TL. 2009. BLAST+:
architecture and applications. *BMC Bioinformatics* 10, 421.
