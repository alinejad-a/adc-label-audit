#!/usr/bin/env python3
"""Does Open Targets know the antibody target of the drugs ChEMBL leaves blank?

For every drug in data/processed/{adc,bispecific}_drugs.tsv without a ChEMBL
target, ask the Open Targets Platform for its mechanisms of action. One
approved ADC is the control: it must come back with its target.

Usage:  python src/open_targets_check.py      (after build_labels.py)
"""
from __future__ import annotations

import csv
import datetime as dt
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common
from common import PROC

QUERY = ("query drug($id: String!) { drug(chemblId: $id) { id name drugType maximumClinicalStage "
         "mechanismsOfAction { rows { mechanismOfAction actionType targets { id approvedSymbol } } } } }")
PAYLOAD = ("TUB", "TOP1", "TOP2")          # tubulins and topoisomerases are the payload's targets
CONTROL = ("trastuzumab emtansine", "CHEMBL1743082")
EMPTY = {"found": False, "targets": [], "antibody_targets": []}


def lookup(chembl_id: str) -> dict:
    try:
        drug = common.ot_query(QUERY, {"id": chembl_id}).get("drug")
    except RuntimeError:                       # Open Targets has no record of this molecule
        drug = None
    if not drug:
        return dict(EMPTY)
    rows = (drug.get("mechanismsOfAction") or {}).get("rows") or []
    targets = sorted({t["approvedSymbol"] for row in rows for t in row.get("targets") or []})
    return {"found": True, "name": drug.get("name"), "stage": drug.get("maximumClinicalStage"),
            "targets": targets, "antibody_targets": [t for t in targets if not t.startswith(PAYLOAD)]}


def main() -> None:
    out = {"source": "Open Targets Platform GraphQL API, drug.mechanismsOfAction",
           "checked": dt.date.today().isoformat(), "query": QUERY,
           "control": {"drug": CONTROL[0], "chembl_id": CONTROL[1], **lookup(CONTROL[1])}}
    for mod in ("adc", "bispecific"):
        path = PROC / f"{mod}_drugs.tsv"
        if not path.exists():
            continue
        with path.open() as fh:
            blank = [r for r in csv.DictReader(fh, delimiter="\t") if not r["chembl_genes"]]
        drugs = [{"drug": r["drug"], "chembl_id": r["chembl_id"],
                  **(lookup(r["chembl_id"]) if r["chembl_id"] else EMPTY)} for r in blank]
        out[mod] = {"drugs_without_chembl_target": len(blank),
                    "with_open_targets_record": sum(d["found"] for d in drugs),
                    "antibody_target_recovered": sum(bool(d["antibody_targets"]) for d in drugs),
                    "at_approval_stage": sorted(d["drug"] for d in drugs if d.get("stage") == "APPROVAL"),
                    "drugs": drugs}
        print(f"[{mod}] {len(blank)} drugs without a ChEMBL target; Open Targets has a record for "
              f"{out[mod]['with_open_targets_record']} and an antibody target for "
              f"{out[mod]['antibody_target_recovered']}")
    print("control:", out["control"]["drug"], "->", out["control"]["antibody_targets"])
    (PROC / "open_targets_check.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
