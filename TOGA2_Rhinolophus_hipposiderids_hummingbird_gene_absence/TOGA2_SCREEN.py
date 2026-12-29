#!/usr/bin/env python3
"""
TOGA2_SCREEN.py

Table 1B: TOGA2 gene-loss calls for seven genes across the rhinolophoid bats,
the other bats of Table 1, and the hummingbirds and swifts.

TOGA2 (Malovichko et al., bioRxiv 2026.06.30.735536; downloads at
https://genome.senckenberg.de/download/TOGA2/TOGA2/) projects reference
transcripts
into query assemblies through whole-genome alignment chains and publishes, per
assembly, a loss status for every reference transcript. That is a different
method from the tblastn + reciprocal-best-hit screen behind Table 1, so the two
tables are independent readings of the same question.

Two reference sets are used, because no single one covers both clades:
  mammals  -> reference_human_hg38
  birds    -> reference_chicken_HLgalGal7-GCF_016699485.2
A mammal call and a bird call therefore come from different projections and are
NOT interchangeable. The reference used is recorded in every row.

TOGA2's own status codes, which are what `<GENE>_TOGA2_status` carries and
what every table and figure prints:
  FI  Fully Intact          I   Intact              PI  Partially Intact
  UL  Uncertain Loss        L   Lost                M   Missing
  PG  ParaloGous            PP  Processed Pseudogene    N   Undefined
Definitions are quoted, verbatim, in the deposited legend
(`TOGA2_gene_calls.Legend.csv`). Do not paraphrase them here or anywhere
else: use TOGA2's own wording. Only FI, I, PI, UL, L and M occur in this
data set.

`L` is the only status TOGA2 defines as evidence of loss. `M` carries, in
TOGA2's words, "no evidence for gene loss" - it means less than half the CDS
is present, which can follow from an assembly gap OR from no alignment chain
spanning the transcript. `UL` is explicitly insufficient to conclude loss.
`N` means "Undefined": discarded for technical reasons before alignment. It
does NOT mean "no projection obtained".

`<GENE>_call` below is a LEGACY convenience column (YES / PARTIAL /
UNCERTAIN / NO / MISSING). It is a label of ours, not TOGA2's, it is no
longer printed anywhere, and `<GENE>_TOGA2_status` is authoritative. It is
retained only so the deposited file does not change shape; prefer the status
column for any analysis.

A gene may carry several reference transcripts. This script takes the BEST
status among them, in the order above, and writes every transcript's own status
beside it, so the aggregation can be checked and nothing is hidden.

Outputs (--out, default ./results):
  gene_calls.tsv                one row per species, the best assembly
  gene_calls_all_assemblies.tsv every assembly of every species
  assembly_selection.tsv        which assemblies were found, which was chosen,
                                why the species is in the screen (`reason`),
                                and for every assembly not chosen, the step of
                                the selection rule it lost at
                                (`not_selected_because`)
  run_log.txt                   run log: URLs, sizes, checksums, versions

No output carries a table or figure number: numbering belongs to the
manuscript, not to a filename that scripts, logs and paths have to chase the
first time the manuscript is rearranged.
  MANIFEST.md                  cache location and size (large data stays in $HOME)

Usage:
  python3 TOGA2_SCREEN.py --dry-run          # what it would fetch, and how big
  python3 TOGA2_SCREEN.py                    # calls + locations
  python3 TOGA2_SCREEN.py --no-locations     # calls only (about 20x less data)

Downloads are cached under --cache (default ~/toga2_screen) and re-used, so an
interrupted run can simply be started again. Nothing is written inside OneDrive.
Standard library only.
"""
import argparse
import datetime
import hashlib
import os
import re
import sys
import time
import urllib.error
import urllib.request

BASE = "https://genome.senckenberg.de/download/TOGA2/TOGA2/"
REF_MAMMAL = "reference_human_hg38"
REF_BIRD = "reference_chicken_HLgalGal7-GCF_016699485.2"
UA = {"User-Agent": "research-script"}

# Human GRCh38 order: karyotype, then ascending start coordinate.  This sets
# the column order of every output file, so the deposited TSVs, the workbook
# and the Word tables all read the same way round.  AGTR2 is not placed first
# or last; it falls where the reference puts it.  Coordinates and the
# retrieval date are recorded in the same block in MAKE_TABLES.py.
GENES = ["AGTR1", "FBP2", "FBP1", "ACE2", "PLS3", "AGTR2", "SLC6A14"]

# Ensembl human gene IDs.  loss_summary.tsv carries a GENE-level line, which
# is TOGA2's OWN verdict for the gene, and that is what this screen reports.
# The two reference sets key it differently: the human-referenced half uses
# the human Ensembl gene id.  The chicken-referenced half is MIXED: of its
# 20,166 GENE entries, 17,058 are keyed by a chicken Ensembl gene id
# (ENSGALG...) and 3,108 by bare symbol, depending on whether the gene is
# Ensembl- or RefSeq-modelled in galGal7.  Six of our seven genes fall on the
# Ensembl side and one, SLC6A14, on the RefSeq side, so a lookup that tries
# only the human id and the bare symbol resolved SLC6A14 and silently found
# nothing for the other six - every bird call then fell back to our own
# transcript aggregation instead of being TOGA2's verdict.  All three key
# spaces are therefore tried.
ENSG = {
    "AGTR1":   "ENSG00000144891",
    "FBP2":    "ENSG00000130957",
    "FBP1":    "ENSG00000165140",
    "ACE2":    "ENSG00000130234",
    "PLS3":    "ENSG00000102024",
    "AGTR2":   "ENSG00000180772",
    "SLC6A14": "ENSG00000268104",
}

# Chicken galGal7 gene ids, read out of the release's own query_genes.tsv,
# which maps each projection to the gene id the GENE block is keyed by.
# Identical in every bird assembly checked.  SLC6A14 is RefSeq-modelled in
# galGal7, so its GENE line is keyed by the bare symbol; that is not a
# special case in the code, only in this table.
#
# query_genes.tsv also prefixes a LOST query gene with 'lost_' and can suffix
# a second copy with '_b'.  Those forms appear only in that file: the GENE
# block itself always uses the plain id (verified: zero GENE keys with either
# form in any cached bird file), so the plain id is what is listed here.
ENSGALG = {
    "AGTR1":   "ENSGALG00010017056",
    "FBP2":    "ENSGALG00010010323",
    "FBP1":    "ENSGALG00010010327",
    "ACE2":    "ENSGALG00010001524",
    "PLS3":    "ENSGALG00010018752",
    "AGTR2":   "ENSGALG00010018860",
    "SLC6A14": "SLC6A14",
}


def gene_level_status(gene_level, g):
    """TOGA2's own GENE-level verdict for symbol g, or None.

    Tries the human id, then the chicken id, then the bare symbol.  The three
    key spaces cannot collide, so the order does not matter; what matters is
    that all three are tried, because a miss is indistinguishable from a gene
    that TOGA2 never called.
    """
    for key in (ENSG.get(g), ENSGALG.get(g), g):
        if key and key in gene_level:
            return gene_level[key]
    return None


# best -> worst; used ONLY as a fallback when a gene has no GENE-level line,
# and as a cross-check that is written to its own column either way
PRECEDENCE = ["FI", "I", "PI", "UL", "L", "PG", "PM", "M", "N"]
# LEGACY. These labels are ours, not TOGA2's, and their glosses were wrong:
# "MISSING" was read as "assembly gap" when TOGA2's M means less than half
# the CDS is present with no evidence of loss, and "NO_PROJECTION" was read
# as TOGA2's N when N means "Undefined". Nothing is printed from this map any
# more - the tables carry <GENE>_TOGA2_status, TOGA2's own code, unchanged.
# It survives only to fill the <GENE>_call column so the deposited file keeps
# its shape. Do not use it for anything new.
YESNO = {"FI": "YES", "I": "YES", "PI": "PARTIAL", "UL": "UNCERTAIN",
         "L": "NO", "PG": "PARALOG", "PM": "MISSING", "M": "MISSING",
         "N": "NO_PROJECTION"}

# Clades selected by genus. Edit here to widen or narrow the screen; the
# selection actually made is always written to assembly_selection.tsv.
RHINOLOPHIDAE = ["Rhinolophus"]
HIPPOSIDERIDAE = ["Hipposideros", "Aselliscus", "Doryrhina", "Coelops",
                  "Macronycteris", "Asellia", "Paracoelops"]
TROCHILIDAE = ["Archilochus", "Calypte", "Florisuga", "Heliangelus",
               "Oreotrochilus", "Phaethornis", "Selasphorus", "Topaza",
               "Eugenes", "Amazilia", "Chlorostilbon", "Lampornis",
               "Loddigesia", "Patagona", "Sephanoides", "Thalurania",
               "Colibri", "Ensifera", "Aglaiocercus", "Metallura",
               "Coeligena", "Boissonneaua", "Doryfera", "Glaucis",
               "Threnetes", "Eutoxeres", "Anthracothorax", "Campylopterus",
               "Chaetocercus", "Discosura", "Heliomaster", "Myrtis",
               "Rhodopis", "Trochilus", "Chalcostigma", "Oxypogon",
               "Ramphomicron", "Opisthoprora", "Chalybura", "Eriocnemis",
               "Haplophaedia", "Ocreatus", "Lesbia", "Polyonymus",
               "Heliodoxa", "Urosticte", "Adelomyia", "Phlogophilus",
               "Aglaeactis", "Lafresnaya", "Pterophanes", "Heliangelus"]
APODIDAE = ["Apus", "Chaetura", "Hirundapus", "Streptoprocne", "Tachornis",
            "Aerodramus", "Collocalia", "Cypseloides", "Panyptila",
            "Cypsiurus", "Telacanthura", "Neafrapus", "Zoonavena"]
HEMIPROCNIDAE = ["Hemiprocne"]
# A second net on the common name, for a genus missing from the lists above.
# Only words that cannot belong to anything outside Apodiformes are allowed to
# select on their own: "hermit", "thornbill" and "fairy" name thrushes, acanthizid
# warblers and fairywrens as well as hummingbirds, and "swift parrot" is a parrot.
# Everything else that merely looks Apodiform is written to the selection file as
# needs_review and NOT screened, so a miss is visible rather than silent.
STRICT_WORDS = {
    "Trochilidae (hummingbird)": ["hummingbird"],
    "Apodidae (swift)": ["swiftlet", "needletail", "swift"],
}
NOT_APODIFORM = ["parrot", "thrush", "wren", "bluebird", "warbler",
                 "finch", "babbler", "pigeon", "dove"]
REVIEW_WORDS = [
    "hermit", "jacobin", "sunangel", "sylph", "coquette", "woodstar",
    "starthroat", "sabrewing", "puffleg", "inca", "velvetbreast",
    "brilliant", "trainbearer", "metaltail", "thornbill", "starfrontlet",
    "mountaingem", "woodnymph", "emerald", "mango", "topaz", "sapphire",
    "violetear", "fairy", "awlbill", "lancebill", "sicklebill",
    "barbthroat", "plumeleteer", "hillstar", "helmetcrest", "spinetail"]


# ---------------------------------------------------------------- fetching
def tilde(path):
    """$HOME/x -> ~/x, so a deposited file never carries a home directory."""
    home = os.path.expanduser("~")
    p = os.path.abspath(path)
    return "~" + p[len(home):] if p.startswith(home) else p


def fetch(url, timeout=600, tries=3):
    last = None
    for n in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            return urllib.request.urlopen(req, timeout=timeout).read()
        except Exception as e:        # noqa: BLE001 - report and retry
            last = e
            if n + 1 < tries:
                time.sleep(3 * (n + 1))
    raise RuntimeError("%s -> %s" % (url, last))


def cached(url, path, log, dry=False):
    """Download url to path unless already there. Returns bytes or None."""
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return open(path, "rb").read()
    if dry:
        return None
    os.makedirs(os.path.dirname(path), exist_ok=True)
    data = fetch(url)
    tmp = path + ".part"
    with open(tmp, "wb") as fh:
        fh.write(data)
    os.replace(tmp, path)
    log("downloaded %-70s %8.2f MB  md5 %s"
        % (url[len(BASE):], len(data) / 1e6,
           hashlib.md5(data).hexdigest()))
    return data


def listing(ref, cache, log, dry=False):
    path = os.path.join(cache, "listing_%s.html" % ref)
    data = cached(BASE + ref + "/", path, log, dry=False)
    html = data.decode("utf-8", "replace")
    return sorted(set(re.findall(
        r'href="([A-Z][A-Za-z]+_[a-z]+__[^"/]*)/?"', html)))


# ---------------------------------------------------------------- selection
def parse_dir(d):
    """Genus_species__common_name__HLtag__ACCESSION -> dict (accession may be absent)."""
    parts = d.split("__")
    sp = parts[0]
    common = parts[1].replace("_", " ") if len(parts) > 1 else ""
    tag = parts[2] if len(parts) > 2 else ""
    acc = parts[3] if len(parts) > 3 else ""
    bits = sp.split("_")
    return {"dir": d, "species": "_".join(bits[:2]), "genus": bits[0],
            "common": common, "tag": tag, "accession": acc}


def table1_species(path, log):
    """Species and accessions from TABLE1/genomes.tsv, by group."""
    out = {}
    if not os.path.exists(path):
        log("NOTE: %s not found - the Table 1 bats will be skipped" % path)
        return out
    for line in open(path, encoding="utf-8"):
        if not line.strip() or line.startswith("#"):
            continue
        c = [x.strip() for x in line.split("\t")]
        if len(c) >= 4:
            out[c[0]] = {"group": c[1], "accession": c[3]}
    return out


def select(pool, ref_label, t1, log):
    """Return list of candidate dicts with clade and the reason selected."""
    recs = [parse_dir(d) for d in pool]
    chosen = []

    def take(rec, clade, reason):
        r = dict(rec)
        r["clade"] = clade
        r["reason"] = reason
        r["reference"] = ref_label
        chosen.append(r)

    if ref_label == "human_hg38":
        t1_bats = set(s for s, v in t1.items() if v["group"] == "Other bats")
        for r in recs:
            if r["genus"] in RHINOLOPHIDAE:
                take(r, "Rhinolophidae", "genus in Rhinolophidae")
            elif r["genus"] in HIPPOSIDERIDAE:
                take(r, "Hipposideridae", "genus in Hipposideridae")
            elif r["species"] in t1_bats:
                take(r, "Other bats", "species is in TABLE1/genomes.tsv")
    else:
        for r in recs:
            cl = None
            why = None
            low = r["common"].lower()
            if r["genus"] in TROCHILIDAE:
                cl, why = "Trochilidae (hummingbird)", "genus in Trochilidae"
            elif r["genus"] in APODIDAE:
                cl, why = "Apodidae (swift)", "genus in Apodidae"
            elif r["genus"] in HEMIPROCNIDAE:
                cl, why = "Hemiprocnidae (treeswift)", "genus in Hemiprocnidae"
            elif not any(x in low for x in NOT_APODIFORM):
                for clade, words in STRICT_WORDS.items():
                    hit = next((w for w in words if w in low), None)
                    if hit:
                        cl = clade
                        why = "common name contains %r" % hit
                        break
            if cl:
                take(r, cl, why)
            elif any(w in low for w in REVIEW_WORDS):
                # looks Apodiform by common name but the genus is not listed:
                # recorded so the miss is visible, not screened
                r2 = dict(r)
                r2["clade"] = "needs_review"
                r2["reason"] = ("common name contains %r but genus %s is not "
                                "in the Trochilidae/Apodidae lists - NOT "
                                "screened"
                                % (next(w for w in REVIEW_WORDS if w in low),
                                   r["genus"]))
                r2["reference"] = ref_label
                r2["review_only"] = True
                chosen.append(r2)
    return chosen


# The selection rule, step by step, in the order it is applied. One entry per
# component of selection_key() below, in the same order, and the wording is
# what assembly_selection.tsv prints as the reason an assembly was not
# selected. Methods (h) states this rule in the manuscript; if a step is added
# or reordered here, both lists move together or the deposited file stops
# matching the paper.
SELECTION_STEPS = (
    "an assembly already used in the tblastn screen was available",
    "an assembly carrying a published accession was available",
    "a haplotype A assembly was available",
    "an assembly with a higher assembly number was available",
    "an assembly with a higher accession version was available",
    "an assembly with a higher accession was available",
)


def selection_key(r, t1):
    """The sort key of the selection rule: one component per step, highest
    wins.

    Kept separate from best_of() so that the reason an assembly was NOT
    selected is derived from the very comparison that selected the winner,
    rather than written out a second time somewhere else and left free to
    drift from it.
    """
    acc = r["accession"]
    in_t1 = 1 if acc and any(
        v["accession"].split(".")[0] == acc.split(".")[0]
        for v in t1.values() if v["accession"]) else 0
    # an assembly with no published accession cannot be cited, so it is
    # only chosen when nothing else is available for the species
    has_acc = 1 if acc else 0
    hapA = 1 if r["tag"].endswith("A") else 0
    m = re.search(r"(\d+)[AB]?$", r["tag"])
    num = int(m.group(1)) if m else 0
    ver = 0
    mv = re.search(r"\.(\d+)$", acc)
    if mv:
        ver = int(mv.group(1))
    return (in_t1, has_acc, hapA, num, ver, acc)


def deciding_step(best, other, t1):
    """Which step of the rule rejected `other`: the first component of the key
    where the selected assembly beat it.

    Two assemblies of one species that produce identical keys would mean the
    rule did not decide between them and the sort order did. That is exactly
    the hand-curation the rule exists to avoid, so it stops here rather than
    writing a file whose selection cannot be reproduced.
    """
    bk = selection_key(best, t1)
    ok = selection_key(other, t1)
    for i, (b, o) in enumerate(zip(bk, ok)):
        if b != o:
            return SELECTION_STEPS[i]
    raise SystemExit(
        "ERROR: %s assemblies %s and %s produce identical selection keys, so "
        "the rule does not decide between them and the sort order would.\n"
        "       Add a further step to selection_key() and to SELECTION_STEPS "
        "rather than letting this pass."
        % (other["species"], best["tag"], other["tag"]))


def best_of(records, t1):
    """Deterministic pick of one assembly per species. Returns (best, others)."""
    ordered = sorted(records, key=lambda r: selection_key(r, t1), reverse=True)
    return ordered[0], ordered[1:]


# ---------------------------------------------------------------- parsing
def gene_status(loss_text, genes):
    """symbol -> (status, source, transcript_best, [(transcript, status), ...])

    The reported status is TOGA2's OWN GENE-level verdict wherever the file
    carries one.  That is the number TOGA2 publishes for the gene, and it is
    not this script's opinion about how to combine transcripts.

    The transcript-derived best status is computed as well and returned
    alongside, so that the two can be compared for every record rather than
    one of them being taken on trust.  Where a gene has no GENE-level line,
    the transcript-derived status is used and `source` says so, so a fallback
    is always visible in the output rather than silent.
    """
    found = {g: [] for g in genes}
    want = set(genes)
    gene_level = {}
    for line in loss_text.splitlines():
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        level, entry, status = parts[0], parts[1], parts[2].strip()
        if level == "TRANSCRIPT":
            if "#" not in entry:
                continue
            tx, sym = entry.split("#", 1)
            sym = sym.split("#")[0]
            if sym in want:
                found[sym].append((tx, status))
        elif level == "GENE":
            gene_level[entry] = status

    out = {}
    for g in genes:
        # transcript-derived best, kept as the cross-check
        tbest = None
        if found[g]:
            for s in PRECEDENCE:
                if any(st == s for _, st in found[g]):
                    tbest = s
                    break
            if tbest is None:                 # status outside the vocabulary
                tbest = sorted(set(st for _, st in found[g]))[0]

        # TOGA2's own verdict, looked up across all three key spaces.
        glevel = gene_level_status(gene_level, g)

        if glevel is not None:
            out[g] = (glevel, "GENE", tbest, sorted(found[g]))
        elif tbest is not None:
            out[g] = (tbest, "TRANSCRIPT", tbest, sorted(found[g]))
        else:
            out[g] = (None, "", None, [])
    return out


def gene_locations(bed_text, genes):
    """symbol -> ('scaffold:start-end(strand)', n projections, n fragments)

    What is counted here is DISTINCT PROJECTIONS, not BED lines and not
    distinct coordinate tuples.

    Three properties of query_annotation.bed drive this function, and each
    one has already produced a wrong number in this screen:

    1. The file carries one line per reference transcript, so a single locus
       appears once for every transcript the reference set happens to
       annotate.  Human hg38 gives AGTR2 one transcript and chicken galGal7
       gives it ten, so the same intact single-copy gene emits one line in a
       bat and ten identical lines in a bird.  Counting lines measures the
       reference set, not the animal: Apus apus, where AGTR2 is intact, emits
       ten identical lines.  Identical coordinates are therefore collapsed.

    2. One projection can be SPLIT INTO FRAGMENTS when the locus falls across
       a scaffold break, and each fragment is its own BED line with its own
       coordinates and a '$N' suffix on the name field.  Counting distinct
       coordinate tuples therefore counts fragments: Rhinolophus pusillus
       SLC6A14 is one projection in seven pieces, which a tuple count reports
       as seven loci.  Fragments are grouped back onto their projection by
       stripping that suffix, and the fragment count is reported in its own
       column rather than being folded into the locus count, so a split locus
       is visible instead of masquerading as a duplication.

    3. Two fragments can TIE on length.  Hipposideros galeritus FBP2 has two
       at exactly 2408 bp, and max() breaks a tie by iteration order; set
       iteration order depends on string hashing, which Python randomises per
       process.  The reported location for that gene therefore changed from
       run to run.  Every comparison below is broken deterministically by
       sorting on the coordinate tuple itself, so the output of this function
       depends only on the file.

    The reported location is the longest fragment of the projection with the
    greatest total aligned span.  It is a position to look at, not a measure
    of the locus: for a fragmented projection read the fragment count with it.
    """
    want = set(genes)
    # symbol -> projection name (with any '$N' stripped) -> {(seq,st,en,strand)}
    seen = {g: {} for g in genes}
    for line in bed_text.splitlines():
        c = line.split("\t")
        if len(c) < 6 or "#" not in c[3]:
            continue
        sym = c[3].split("#", 1)[1].split("#")[0]
        if sym not in want:
            continue
        try:
            st, en = int(c[1]), int(c[2])
        except ValueError:
            continue
        proj = c[3].rsplit("$", 1)[0] if "$" in c[3] else c[3]
        seen[sym].setdefault(proj, set()).add((c[0], st, en, c[5]))

    out = {}
    for g in genes:
        projections = seen[g]
        if not projections:
            out[g] = ("", 0, 0)
            continue
        # Two projections that occupy exactly the same coordinates are ONE
        # place annotated through two reference transcripts, not two loci.
        # Counting projection names instead would re-create the very artefact
        # point 1 above describes: chicken galGal7 annotates ten AGTR2
        # transcripts, so an intact bird AGTR2 is ten names over one set of
        # coordinates.  Places are therefore keyed by the coordinates.
        places = {}
        for frags in projections.values():
            places.setdefault(frozenset(frags), frags)
        ranked = []
        for frags in places.values():
            total = sum(en - st for _s, st, en, _d in frags)
            # longest fragment; ties broken on the tuple, never on hash order
            rep = sorted(frags, key=lambda pl: (-(pl[2] - pl[1]), pl))[0]
            ranked.append((-total, rep, len(frags)))
        ranked.sort()
        _t, (seq, st, en, strand), nfrag = ranked[0]
        out[g] = ("%s:%d-%d(%s)" % (seq, st, en, strand),
                  len(places), nfrag)
    return out


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    here = os.path.dirname(os.path.abspath(__file__))
    ap.add_argument("--out", default=os.path.join(here, "results"))
    ap.add_argument("--cache",
                    default=os.path.expanduser("~/toga2_screen"))
    ap.add_argument("--table1-genomes",
                    default=os.path.join(here, "..", "TABLE1", "genomes.tsv"))
    ap.add_argument("--genes", default=",".join(GENES))
    ap.add_argument("--no-locations", action="store_true",
                    help="skip query_annotation.bed (about 20x less data)")
    ap.add_argument("--all-assemblies", action="store_true",
                    help="put every assembly in gene_calls.tsv, not one per species")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    genes = [g.strip() for g in a.genes.split(",") if g.strip()]
    os.makedirs(a.out, exist_ok=True)
    os.makedirs(a.cache, exist_ok=True)
    logf = open(os.path.join(a.out, "run_log.txt"), "w",
                encoding="utf-8")

    def log(msg):
        print(msg)
        logf.write(msg + "\n")
        logf.flush()

    log("TOGA2_SCREEN.py  %s" % datetime.datetime.now(
        datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC"))
    log("python %s" % sys.version.split()[0])
    log("source %s" % BASE)
    log("genes  %s" % ", ".join(genes))
    log("cache  %s" % tilde(a.cache))
    log("")

    t1 = table1_species(os.path.abspath(a.table1_genomes), log)
    log("TABLE1 genome list: %d species" % len(t1))

    cands = []
    for ref, label in ((REF_MAMMAL, "human_hg38"), (REF_BIRD, "chicken_galGal7")):
        pool = listing(ref, a.cache, log)
        got = select(pool, label, t1, log)
        log("%-16s %4d assemblies listed, %3d selected"
            % (label, len(pool), len(got)))
        for r in got:
            r["ref_dir"] = ref
        cands += got
    log("")

    # records flagged needs_review are reported but never screened
    review = [r for r in cands if r.get("review_only")]
    cands = [r for r in cands if not r.get("review_only")]
    if review:
        log("%d assembly(ies) look Apodiform by common name but their genus "
            "is not in the lists - NOT screened, see the selection file:"
            % len(review))
        for r in sorted(review, key=lambda x: x["species"]):
            log("   %-28s %s" % (r["species"], r["common"]))
        log("")

    # group by species and pick the best assembly
    by_sp = {}
    for r in cands:
        by_sp.setdefault((r["reference"], r["species"]), []).append(r)

    sel_path = os.path.join(a.out, "assembly_selection.tsv")
    with open(sel_path, "w", encoding="utf-8") as fh:
        # `reason` says why the SPECIES is in the screen at all. It is not a
        # rejection reason, and on its own it left the deposited file unable
        # to support the claim that the file gives the reason for each
        # assembly not selected. `not_selected_because` is that reason: the
        # step of the rule the assembly lost at, computed from the same
        # comparison that picked the winner.
        fh.write("reference\tclade\tspecies\tassembly_tag\taccession\t"
                 "common_name\tchosen\treason\tnot_selected_because\n")
        for (ref, sp), recs in sorted(by_sp.items()):
            best, others = best_of(recs, t1)
            for r in recs:
                why = "" if r is best else deciding_step(best, r, t1)
                fh.write("\t".join([
                    r["reference"], r["clade"], r["species"], r["tag"],
                    r["accession"], r["common"],
                    "yes" if r is best else "no", r["reason"], why]) + "\n")
        for r in sorted(review, key=lambda x: x["species"]):
            # never a candidate, so no step of the rule applies: `reason`
            # already carries the whole story for these.
            fh.write("\t".join([
                r["reference"], r["clade"], r["species"], r["tag"],
                r["accession"], r["common"], "no", r["reason"],
                "not a candidate: see reason"]) + "\n")
    log("wrote %s" % sel_path)

    targets = []
    for (ref, sp), recs in sorted(by_sp.items()):
        best, others = best_of(recs, t1)
        best["is_best"] = True
        targets.append(best)
        for o in others:
            o["is_best"] = False
            targets.append(o)

    per_asm = 4.6 + (0 if a.no_locations else 11.0)
    log("")
    log("%d species, %d assemblies -> about %.1f GB to download"
        % (len(by_sp), len(targets), len(targets) * per_asm / 1000.0))
    if a.dry_run:
        log("")
        log("dry run - nothing downloaded. Assemblies that would be read:")
        for r in targets:
            log("   %-12s %-28s %-14s %s%s"
                % (r["reference"], r["species"], r["tag"], r["accession"],
                   "" if r["is_best"] else "   (extra assembly)"))
        logf.close()
        return

    rows = []
    for i, r in enumerate(targets, 1):
        url = BASE + r["ref_dir"] + "/" + r["dir"] + "/"
        sub = os.path.join(a.cache, r["ref_dir"], r["dir"])
        log("[%d/%d] %s %s" % (i, len(targets), r["species"], r["tag"]))
        try:
            loss = cached(url + "loss_summary.tsv",
                          os.path.join(sub, "loss_summary.tsv"), log)
        except RuntimeError as e:
            log("   FAILED loss_summary: %s" % e)
            r["error"] = "loss_summary unavailable"
            rows.append((r, {}, {}))
            continue
        st = gene_status(loss.decode("utf-8", "replace"), genes)
        loc = {g: ("", 0, 0) for g in genes}
        if not a.no_locations:
            try:
                bed = cached(url + "query_annotation.bed",
                             os.path.join(sub, "query_annotation.bed"), log)
                loc = gene_locations(bed.decode("utf-8", "replace"), genes)
            except RuntimeError as e:
                log("   FAILED query_annotation.bed: %s" % e)
        rows.append((r, st, loc))
        calls = "  ".join("%s=%s" % (g, YESNO.get(st.get(g, (None,))[0],
                                                  "ABSENT_FROM_REFERENCE"))
                          for g in genes)
        log("   %s" % calls)

    header = ["species", "clade", "reference", "assembly_tag", "accession",
              "common_name", "is_best_assembly"]
    for g in genes:
        # _TOGA2_status is TOGA2's own GENE-level verdict; _status_source
        # says whether it came from the GENE line or, failing that, from the
        # transcripts; _transcript_best is the independent cross-check.
        # _loci counts DISTINCT PROJECTIONS, with identical coordinates
        # collapsed and scaffold-split fragments grouped back together;
        # _fragments is how many pieces the reported projection is in.  See
        # gene_locations() for why a BED line count and a coordinate-tuple
        # count are both wrong, and in which species each one went wrong.
        header += ["%s_call" % g, "%s_TOGA2_status" % g,
                   "%s_status_source" % g, "%s_transcript_best" % g,
                   "%s_location" % g, "%s_loci" % g, "%s_fragments" % g,
                   "%s_transcripts" % g]

    def row_cells(r, st, loc):
        cells = [r["species"], r["clade"], r["reference"], r["tag"],
                 r["accession"], r["common"],
                 "yes" if r.get("is_best") else "no"]
        for g in genes:
            best, source, tbest, all_tx = st.get(g, (None, "", None, []))
            if best is None:
                cells += ["ABSENT_FROM_REFERENCE", "", "", "", "",
                          "0", "0", ""]
            else:
                where, n, nfrag = loc.get(g, ("", 0, 0))
                cells += [YESNO.get(best, best), best, source, tbest or "",
                          where, str(n), str(nfrag),
                          ";".join("%s=%s" % (t, s) for t, s in all_tx)]
        return cells

    full = os.path.join(a.out, "gene_calls_all_assemblies.tsv")
    with open(full, "w", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for r, st, loc in rows:
            fh.write("\t".join(row_cells(r, st, loc)) + "\n")
    log("wrote %s (%d rows)" % (full, len(rows)))

    main_rows = [x for x in rows if x[0].get("is_best")] \
        if not a.all_assemblies else rows
    tab = os.path.join(a.out, "gene_calls.tsv")
    with open(tab, "w", encoding="utf-8") as fh:
        fh.write("\t".join(header) + "\n")
        for r, st, loc in sorted(main_rows,
                                 key=lambda x: (x[0]["clade"],
                                                x[0]["species"])):
            fh.write("\t".join(row_cells(r, st, loc)) + "\n")
    log("wrote %s (%d rows)" % (tab, len(main_rows)))

    # MANIFEST: large data stays in $HOME, its location recorded here
    total = 0
    for root, _d, files in os.walk(a.cache):
        for f in files:
            total += os.path.getsize(os.path.join(root, f))
    man = os.path.join(here, "MANIFEST.md")
    with open(man, "w", encoding="utf-8") as fh:
        fh.write("# MANIFEST\n\n")
        fh.write("Downloaded TOGA2 files are not kept in this folder. They "
                 "live outside OneDrive, under the user's WSL home.\n\n")
        fh.write("| item | location | size |\n|---|---|---|\n")
        fh.write("| TOGA2 per-assembly files (loss_summary.tsv%s) | `%s` "
                 "| %.1f GB |\n"
                 % ("" if a.no_locations else ", query_annotation.bed",
                    tilde(a.cache), total / 1e9))
        fh.write("\nRe-create them by running `TOGA2_SCREEN.py`; it skips "
                 "anything already cached.\n")
        fh.write("\nSource: %s\nRetrieved: %s\n"
                 % (BASE, datetime.date.today().isoformat()))
    log("wrote %s" % man)

    n_no = sum(1 for r, st, _l in rows if r.get("is_best")
               and st.get("AGTR2", (None,))[0] == "L")
    log("")
    log("AGTR2 called lost (L) in %d of %d species" % (n_no, len(by_sp)))
    logf.close()


if __name__ == "__main__":
    main()
