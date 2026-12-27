#!/usr/bin/env python3
"""Why do the label routes miss four clinically tested targets? Check each against the registry.

A published shortlist marks EDNRB, FGFR3, SLC44A4 and MMP14 as clinically
tested, and none of this audit's routes finds them. For each, a company code
(data/curated/missing_target_codes.tsv, a hand-made input) is searched in
ClinicalTrials.gov, and every record found is read for two things: does it
name the target gene, and does it call the drug an antibody-drug conjugate?

Usage:  python src/check_missing_targets.py
Writes: data/processed/missing_targets_checked.tsv
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CURATED, PROC, ct_search, gene_table

ADC_WORDS = re.compile(r"antibody[- ]drug conjugate|\bADCs?\b|immunoconjugate", re.I)


def main() -> None:
    genes = gene_table()
    with (CURATED / "missing_target_codes.tsv").open() as fh:
        wanted = list(csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t"))
    rows = []
    for item in wanted:
        aliases = sorted((a for a in genes[item["symbol"]]["aliases"] if len(a) >= 3), key=len, reverse=True)
        names_gene = re.compile("|".join(re.escape(a) for a in aliases), re.I)
        found = {}
        for where in ("intr", "term"):
            for st in ct_search(item["code"], where):
                found[st["nct"]] = st
        for nct, st in sorted(found.items(), key=lambda kv: kv[1]["registered"]):
            text = " | ".join([st["title"], st["official"], st["summary"]] + [
                " ".join([iv["name"], iv["desc"], " ".join(iv["other"])]) for iv in st["interventions"]])
            hit = names_gene.search(text)
            rows.append([item["symbol"], item["code"], nct, st["registered"], hit.group(0) if hit else "",
                         int(bool(ADC_WORDS.search(text)))])
    with (PROC / "missing_targets_checked.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["symbol", "code", "nct", "registered", "target_named_as", "record_says_adc"])
        w.writerows(rows)
    for item in wanted:
        mine = [r for r in rows if r[0] == item["symbol"]]
        print(f"{item['symbol']:8s} {item['code']:10s} trials {len(mine)}   naming the target {sum(bool(r[4]) for r in mine)}   "
              f"calling it an ADC {sum(r[5] for r in mine)}")


if __name__ == "__main__":
    main()
