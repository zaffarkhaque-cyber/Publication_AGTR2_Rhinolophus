# Methods passages that cannot be derived from the run

MAKE_METHODS.py builds the Materials and Methods from the run's own log, tables and checksums.
Three passages are not in the run: why this panel of assemblies, what the screen can and cannot
detect, and where the code lives. They are judgements about the work, so they are written here and
read in, rather than typed into MATERIALS_AND_METHODS.md, which is overwritten on every run.

Each `## heading` below is a key MAKE_METHODS.py looks up. Emptying a section does not quietly drop
it: the placeholder and the end-of-run to-do list come back.

## panel

The panel was chosen to bracket the loss phylogenetically rather than to sample bat diversity
evenly. Every *Rhinolophus* assembly available at the time of the search was included, and then
progressively more distant outgroups: Hipposideridae and *Aselliscus*, Megadermatidae, the two
pteropodid genera, Vespertilionidae, Molossidae and Phyllostomidae, with *Homo sapiens* as the
non-chiropteran outgroup. The nearest lineage that retains a gene is what places an upper bound on
when that gene was lost, so the panel is built outwards from the lineage carrying the loss until
the gene is recovered intact.

## cutoff

Status was assigned from the measurements in the table alone. Intact: at least 60% of the reference
protein recovered, with no stop codon shared with another species. Degraded: less than that
recovered, or a stop codon found at the same residue in another species. Absent: no model of the
gene, although its locus is identified by at least two anchor genes. Undetermined: no model and
fewer than two anchors, so the locus itself is not identified.

An absence is therefore conditional on the locus, and the limit of the screen should be read that
way. It states that the gene is not present between its anchors in that assembly. It does not state
that no copy of the gene exists anywhere in that genome: a sequence that had moved to another locus
would not be recovered by a search framed on the ancestral neighbourhood, and no claim is made
against that possibility. For the same reason an absence is reported only where the anchor interval
is both present and readable, and a low recovery figure over a locus that is at least 10% ambiguous
bases is withdrawn to Undetermined rather than reported as degradation.

## availability

All code, result tables and figure sources are available at
<https://github.com/zaffarkhaque-cyber/Publication_AGTR2_Rhinolophus>, and the repository will be
archived with a DOI on acceptance. Genome assemblies are not redistributed; each is identified by
its NCBI accession in `genomes.tsv` and is obtained from NCBI by the reader.
