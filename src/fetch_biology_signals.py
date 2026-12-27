#!/usr/bin/env python3
"""Fetch simple, public biology signals for every candidate gene.

All of it comes from the Open Targets Platform in two kinds of query:

  cancer association   how strongly each kind of evidence ties the gene to
                       cancer (tumour RNA, somatic mutation, genetics, ...)
  target annotation    normal-tissue specificity and distribution, antibody
                       accessibility, and a text-mined paper count

These are not a target-ranking method. They are the ingredients such methods
use, fetched so the audit can ask which of them survive attention matching.

Usage:  python src/fetch_biology_signals.py     (after build_labels.py)
Writes: data/processed/biology_signals.tsv
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common
from common import PROC, gene_table, surfaceome

CANCER = "MONDO_0004992"
ASSOCIATIONS = """query assoc($id: String!, $index: Int!, $size: Int!) { disease(efoId: $id) { name
  associatedTargets(page: {index: $index, size: $size}) { count
    rows { target { id } score datatypeScores { id score } } } } }"""
TARGETS = """query targets($ids: [String!]!) { targets(ensemblIds: $ids) { id
  prioritisation { items { key value } }
  tractability { label modality value }
  literatureOcurrences { count } } }"""
PAGE, BATCH = 3000, 200
# Antibody tractability buckets that describe where the protein is, not whether a drug exists.
SURFACE_EVIDENCE = {"UniProt loc high conf", "GO CC high conf", "UniProt loc med conf",
                    "UniProt SigP or TMHMM", "GO CC med conf", "Human Protein Atlas loc"}
CLINICAL = {"Approved Drug", "Advanced Clinical", "Phase 1 Clinical"}


def candidate_genes() -> dict[str, str]:
    """symbol -> Ensembl gene id, for both surface definitions and every known target."""
    table = gene_table()
    symbols = set(surfaceome("keyword")) | set(surfaceome("topology"))
    for path in PROC.glob("*_targets.tsv"):
        with path.open() as fh:
            symbols |= {r["symbol"] for r in csv.DictReader(fh, delimiter="\t")}
    return {s: table[s]["ensembl"] for s in sorted(symbols) if s in table and table[s]["ensembl"]}


def cancer_associations() -> dict[str, dict]:
    out, index = {}, 0
    while True:
        page = common.ot_query(ASSOCIATIONS, {"id": CANCER, "index": index, "size": PAGE})
        assoc = page["disease"]["associatedTargets"]
        for row in assoc["rows"]:
            rec = {"cancer_overall": row["score"]}
            rec.update({"cancer_" + d["id"]: d["score"] for d in row["datatypeScores"]})
            out[row["target"]["id"]] = rec
        index += 1
        if index * PAGE >= assoc["count"] or not assoc["rows"]:
            return out


def target_annotations(ensembl_ids: list[str]) -> dict[str, dict]:
    out = {}
    for i in range(0, len(ensembl_ids), BATCH):
        for t in common.ot_query(TARGETS, {"ids": ensembl_ids[i:i + BATCH]})["targets"]:
            rec = {"prio_" + item["key"]: item["value"] for item in (t.get("prioritisation") or {}).get("items", [])}
            antibody = [b for b in t.get("tractability") or [] if b["modality"] == "AB"]
            if antibody:
                rec["ab_surface_evidence"] = sum(bool(b["value"]) for b in antibody if b["label"] in SURFACE_EVIDENCE)
                rec["ab_clinical"] = int(any(b["value"] for b in antibody if b["label"] in CLINICAL))
            # the same buckets for small molecules: the negative-control label set is built from these
            small = [b for b in t.get("tractability") or [] if b["modality"] == "SM"]
            if small:
                rec["sm_approved"] = int(any(b["value"] for b in small if b["label"] == "Approved Drug"))
            rec["ot_literature_count"] = (t.get("literatureOcurrences") or {}).get("count")
            out[t["id"]] = rec
    return out


def main() -> None:
    genes = candidate_genes()
    assoc = cancer_associations()
    annot = target_annotations(sorted(set(genes.values())))
    columns = sorted({k for rec in list(assoc.values()) + list(annot.values()) for k in rec})
    with (PROC / "biology_signals.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["symbol", "ensembl"] + columns)
        for sym, ens in genes.items():
            rec = {**assoc.get(ens, {}), **annot.get(ens, {})}
            w.writerow([sym, ens] + ["" if rec.get(c) is None else rec.get(c) for c in columns])
    print(f"genes: {len(genes)}   with a cancer association: {sum(e in assoc for e in genes.values())}   "
          f"with a target record: {sum(e in annot for e in genes.values())}")
    print("columns:", ", ".join(columns))


if __name__ == "__main__":
    main()
