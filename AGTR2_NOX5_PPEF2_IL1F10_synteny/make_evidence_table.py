#!/usr/bin/env python3
"""One row per gene per genome, carrying every piece of evidence behind its call.

The three things that can make a call wrong are checked in three different places, so they are
joined here into one table that can be read end to end:

  the call        from the figure's own source data, so the table cannot disagree with the figure
  assembly gap    LOCUS_N.tsv - a low recovery figure over a gappy locus means nothing
  paralogy        PARALOGUE_MARGIN.tsv - whether the gene outscores its own relatives there

and a "concerns" column names, for each row, every reason the call should not be taken at face
value. A blank concerns column is the claim that nothing is wrong, made explicitly, for every
one of the 221 cells rather than for the handful anyone thought to question.

Nothing here re-decides a call. It assembles what the call rests on.

Usage:
    python3 make_evidence_table.py --values ../Gene_Loss_By_Depth_Rhinolophoid_Tree/status_heatmap_source_data.csv \
        --locus-n LOCUS_N.tsv --margins PARALOGUE_MARGIN.tsv --out EVIDENCE_TABLE.tsv
"""
import argparse
import csv
import os

ap = argparse.ArgumentParser()
ap.add_argument("--values", required=True)
ap.add_argument("--locus-n", required=True)
ap.add_argument("--margins", required=True)
ap.add_argument("--out", default="EVIDENCE_TABLE.tsv")
ap.add_argument("--max-locus-pct-n", type=float, default=10.0)
a = ap.parse_args()


def read_tsv(path):
    with open(path, encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


cells = list(csv.DictReader(open(a.values, encoding="utf-8-sig")))
ngap = {(r["gene"], r["species"]): r for r in read_tsv(a.locus_n)}
marg = {(r["gene"], r["species"]): r for r in read_tsv(a.margins)}

cols = ["gene", "species", "lineage", "status", "label_on_figure", "percent_recovered",
        "anchors_found_in_locus", "species_specific_stop", "locus_pct_N", "longest_N_run",
        "orthologous_bits", "best_paralogue_bits", "paralogue_margin", "top_paralogue",
        "concerns"]

out, n_flagged = [], 0
for c in cells:
    k = (c["gene"], c["species"])
    n = ngap.get(k, {})
    m = marg.get(k, {})
    concerns = []

    pn = n.get("pct N", "")
    try:
        pnf = float(pn)
    except ValueError:
        pnf = None
    if pnf is not None and pnf >= a.max_locus_pct_n:
        concerns.append("locus is %.1f%% N (longest run %s bp)" % (pnf, n.get("longest N run", "?")))

    if m.get("equivocal") == "yes":
        concerns.append("paralogue %s outscores the gene (%s vs %s bits)"
                        % (m.get("top paralogue"), m.get("best paralogue bits"),
                           m.get("best orthologous bits")))

    try:
        if m.get("best orthologous bits") and float(m["best orthologous bits"]) < 100:
            concerns.append("gene recovered on only %s bits" % m["best orthologous bits"])
    except ValueError:
        pass

    if m.get("orthologous model rank") not in (None, "", "1"):
        concerns.append("the orthologous model is rank %s, not the best hit at this locus"
                        % m["orthologous model rank"])

    if c["status"] == "Degraded" and c["percent_recovered"]:
        concerns.append("Degraded on coverage alone (%s%%), no counted stop codon"
                        if c["species_specific_stop"] == "no" else "")
        concerns = [x for x in concerns if x]
        if c["species_specific_stop"] == "no":
            concerns[-1] = concerns[-1] % c["percent_recovered"]

    if concerns:
        n_flagged += 1
    out.append({
        "gene": c["gene"], "species": c["species"], "lineage": c["lineage"],
        "status": c["status"], "label_on_figure": c["label_on_figure"],
        "percent_recovered": c["percent_recovered"],
        "anchors_found_in_locus": c["anchors_found_in_locus"],
        "species_specific_stop": c["species_specific_stop"],
        "locus_pct_N": pn, "longest_N_run": n.get("longest N run", ""),
        "orthologous_bits": m.get("best orthologous bits", ""),
        "best_paralogue_bits": m.get("best paralogue bits", ""),
        "paralogue_margin": m.get("margin", ""),
        "top_paralogue": m.get("top paralogue", ""),
        "concerns": "; ".join(concerns),
    })

with open(a.out, "w", encoding="utf-8", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)

print("%d cells, %d carrying at least one concern" % (len(out), n_flagged))
print()
print("=== every cell with a concern ===")
for r in sorted(out, key=lambda r: (r["gene"], r["species"])):
    if r["concerns"]:
        print("  %-9s %-27s %-13s %-7s %s"
              % (r["gene"], r["species"], r["status"], r["label_on_figure"], r["concerns"]))
print()
print("wrote %s" % os.path.abspath(a.out))
