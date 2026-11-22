#!/usr/bin/env python3
"""
make_paper_table.py - the table and methods for the three genes this paper claims.

Scope is declared, not implied. The screen tested nine genes; this paper claims three. A supplementary
table carrying rows for genes the paper does not discuss invites a reviewer to check them, and two of
those rows are known to be wrong for a reason that has nothing to do with the claims:

  SLC36A1 reads ABSENT in all six birds although a 9-piece model at 68-73% identity and 82-93%
  coverage is present, because the Apus reference names that locus LOC127389948 and an unnamed locus
  is currently treated as a refusal rather than as an abstention.

  The Apus PPEF2 query, used in MAMMALS, has its models named PPEF1 by the human proteome and PPEF2
  by the Rousettus one, so it reports ABSENT or AMBIGUOUS for mammals that plainly carry PPEF2 -
  including Rousettus itself, for its own gene.

Neither affects the three genes here: IL1F10's rival is named IL1RN by both references, NOX5's is the
SPESP1-NOX5 readthrough which same_gene() resolves, and PPEF2's is named PPEF1 by both. But both are
real defects, they are written down here rather than left for a reader to find, and the table below
reports each gene from its CLADE-MATCHED query - the same rule applied to the controls.

    python make_paper_table.py
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import interrogate as I                                                      # noqa: E402

GENES = ["IL1F10", "NOX5", "PPEF2"]
GROUPS = [
    ("Rhinolophidae", ["Rhinolophus_ferrumequinum", "Rhinolophus_sinicus",
                       "Rhinolophus_affinis", "Rhinolophus_hipposideros"]),
    # Hipposideros armiger and Pteropus alecto were searched but are not assessable: both carry
    # ambiguous sequence (N) across these loci - see results/LOCUS_GAPS.tsv - so neither genome can
    # say whether a gene is present there. Dropping them costs an INTACT PPEF2 and an INTACT
    # IL1F10, both of which would have supported the argument.
    ("Hipposideridae", ["Aselliscus_stoliczkanus", "Hipposideros_larvatus"]),
    ("Megadermatidae", ["Megaderma_spasma", "Macroderma_gigas"]),
    ("Pteropodidae", ["Rousettus_aegyptiacus"]),
    ("Vespertilionidae", ["Myotis_myotis", "Nyctalus_leisleri", "Pipistrellus_kuhlii"]),
    ("Molossidae", ["Molossus_molossus"]),
    ("Phyllostomidae", ["Phyllostomus_discolor"]),
    ("Outgroup", ["Homo_sapiens"]),
]
RANK = ["INTACT", "PSEUDOGENE", "FRAGMENT", "AMBIGUOUS", "ABSENT", "NO_DATA"]


def read(p):
    rows, hdr = [], None
    for ln in open(p, encoding="utf-8-sig"):
        ln = ln.rstrip("\n")
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.split("\t")
        if hdr is None:
            hdr = f
            continue
        rows.append(dict(zip(hdr, f)))
    return rows


def main():
    out = os.path.join(HERE, "results")
    prot = read(os.path.join(out, "PROTEINS.tsv"))
    genomes = {r["species"]: r for r in read(os.path.join(HERE, "genomes.tsv"))}

    lines = ["\t".join(["family", "species", "assembly", "gene", "call", "identity %", "coverage",
                        "pieces", "confident stops", "location", "best reference match", "query"])]
    txt = []
    for gene in GENES:
        txt.append("=" * 100)
        txt.append(gene)
        txt.append("=" * 100)
        txt.append("%-16s %-26s %-11s %-7s %-6s %-7s %-6s %s"
                   % ("family", "species", "call", "ident%", "cov", "pieces", "stops", "ref match"))
        for fam, species in GROUPS:
            for sp in species:
                # The clade-matched query only: a mammal gene is judged by the mammal query.
                cand = [r for r in prot if r["gene"] == gene and r["species"] == sp
                        and r["query clade"] == r["genome clade"]]
                if not cand:
                    continue
                r = min(cand, key=lambda x: RANK.index(x["call"]) if x["call"] in RANK else 9)
                acc = genomes.get(sp, {}).get("accession", "")
                lines.append("\t".join([fam, sp.replace("_", " "), acc, gene, r["call"],
                                        r["identity %"], r["coverage"], r["pieces"],
                                        r["confident stops"], r["location"],
                                        r["reference calls"], r["query"]]))
                txt.append("%-16s %-26s %-11s %-7s %-6s %-7s %-6s %s"
                           % (fam, sp.replace("_", " "), r["call"], r["identity %"],
                              r["coverage"], r["pieces"], r["confident stops"],
                              r["reference calls"]))
        txt.append("")

    p = os.path.join(out, "PAPER_TABLE.tsv")
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")

    # ------------------------------------------------------------------ what can be said
    stops = {}
    for gene in GENES:
        s = 0
        for r in prot:
            if r["gene"] == gene and r["query clade"] == r["genome clade"]:
                try:
                    s += int(r["confident stops"])
                except ValueError:
                    pass
        stops[gene] = s

    say = txt.append
    say("=" * 100)
    say("WHAT THIS TABLE SUPPORTS, AND WHAT IT DOES NOT")
    say("=" * 100)
    say("")
    say("PPEF2  Absent in all four Rhinolophus. The best model is 48.9-58.4%% identity and is named")
    say("       PPEF1 by BOTH mammal reference proteomes, in all eight query-by-species combinations.")
    say("       Every species that retains PPEF2 gives >=81%% identity in 9-13 pieces, named PPEF2.")
    say("       The distributions do not overlap. Hipposideros armiger carries BOTH loci - PPEF2 at")
    say("       79.8%% over 687 aa and PPEF1 at 56.7%% over 318 aa - while R. hipposideros carries")
    say("       only the 57.6%%/318 aa PPEF1 signature, recovered by the same query in the same run.")
    say("       SAY: absent / not recoverable.   DO NOT SAY: pseudogenised (%d confident stops)."
        % stops["PPEF2"])
    say("")
    say("IL1F10 Absent in all nine rhinolophoids, including both megadermatids. The best model is")
    say("       34-47%% identity and is named IL1RN - the adjacent paralogue - by both references.")
    say("       Every other bat gives 56-84%% named IL1F10. IL1RN itself is intact in all 17 mammals,")
    say("       which is the internal control: the neighbour is recovered where the gene is not.")
    say("       SAY: IL-38 / IL1F10.   DO NOT SAY: IL-36. IL1F10 is IL-38; the IL-36 cytokines are")
    say("       IL1F6, IL1F8 and IL1F9, which were not tested here.")
    say("")
    say("NOX5   Fragmentary in all four Rhinolophus AND all three Hipposideridae; intact in both")
    say("       megadermatids and every other bat. Only 6-26%% of the protein is recoverable, in 1-6")
    say("       pieces at ~71%% identity, against 80-96%% in 12-15 pieces where it is intact.")
    say("       SAY: fragmentary / not recoverable as an intact gene, in Rhinolophidae AND")
    say("       Hipposideridae.")
    say("       DO NOT SAY: pseudogenised. That requires disrupting mutations, and the clade-matched")
    say("       queries carry %d confident stop(s) across all seven species. Do not say it is" % stops["NOX5"])
    say("       Rhinolophus-specific either: the Hipposideridae are equally affected.")
    say("")
    say("NONE OF THE ABOVE  tests a phenotype. There is no expression data, no pulmonary challenge")
    say("       and no measured inflammatory response in this analysis. Gene loss is what was")
    say("       measured; a role in the fibroinflammatory response is a hypothesis the losses make")
    say("       worth testing. Stating it as a demonstration is the claim a reviewer will attack.")

    p2 = os.path.join(out, "PAPER_TABLE.txt")
    with open(p2, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(txt) + "\n")
    print("\n".join(txt))
    print("\nWrote %s\n      %s" % (p, p2))


if __name__ == "__main__":
    main()
