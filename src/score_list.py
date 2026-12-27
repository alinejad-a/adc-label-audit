#!/usr/bin/env python3
"""Check any gene list against attention: one command, no network.

Given a list of candidate ADC targets, say a method's top 100, this answers
two questions the usual "we recovered known targets" sentence leaves open:

  1. Is the list simply better studied than the rest of the surfaceome?
  2. Does it hold more known ADC targets than a list with the same
     publication counts would hold by chance?

For the second, every listed gene is swapped for one drawn from the ten genes
just below and the ten just above it in publication count, 10,000 times.

Usage:  python src/score_list.py my_genes.txt [--json]
        one gene symbol per line (anything after a tab or comma is ignored;
        lines starting with # are skipped)
Reads:  data/processed/universe.tsv, which ships with the repository
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import PROC, list_check

DRAWS = 10000


def read_symbols(path: Path) -> list[str]:
    out = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if line and not line.startswith("#"):
            out.append(re.split(r"[\t,; ]", line)[0].strip().upper())
    return list(dict.fromkeys(s for s in out if s))


def load_universe(path: Path = PROC / "universe.tsv"):
    with path.open() as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    genes = [r["symbol"] for r in rows]
    counts = [float(r["n_pubmed"]) for r in rows]
    known = {r["symbol"] for r in rows if r["adc_target"] == "1"}
    return genes, counts, known


def score(symbols: list[str], draws: int = DRAWS) -> dict:
    genes, counts, known = load_universe()
    by_upper = {g.upper(): g for g in genes}
    inside = [by_upper[s] for s in symbols if s in by_upper]
    out = {"genes_given": len(symbols), "in_the_audit_gene_pool": len(inside),
           "not_in_the_pool": [s for s in symbols if s not in by_upper],
           "pool_size": len(genes), "known_adc_targets_in_pool": len(known)}
    if len(inside) >= 5:
        out.update(list_check(inside, genes, counts, known, draws))
    return out


def p_text(p: float, draws: int = DRAWS) -> str:
    return f"p < {1 / draws:.4f}" if p == 0 else f"p = {p}"


def verdict(r: dict) -> str:
    if "known_targets_in_list" not in r:
        return "Too few of these genes are in the audit's gene pool to score (5 needed)."
    hits, expected = r["known_targets_in_list"], r["expected_if_attention_matched"]
    p = p_text(r["p_at_least_this_many"])
    studied = ("better studied than" if r["attention_auc"] > 0.6 else
               "less studied than" if r["attention_auc"] < 0.4 else "about as well studied as")
    if hits == 0:
        tail = "It holds no known ADC target, so recall says nothing here."
    elif r["p_at_least_this_many"] < 0.05:
        tail = (f"It holds {hits} known ADC targets where attention alone would give about {expected}: "
                f"more than its publication counts explain ({p}).")
    else:
        tail = (f"It holds {hits} known ADC targets where attention alone would give about {expected}: "
                f"no more than its publication counts explain ({p}).")
    return f"The list is {studied} the rest of the pool (attention AUC {r['attention_auc']}). {tail}"


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("gene_list", type=Path)
    ap.add_argument("--json", action="store_true", help="print the full result as JSON")
    args = ap.parse_args()
    r = score(read_symbols(args.gene_list))
    if args.json:
        print(json.dumps(r, indent=1))
        return
    print(f"genes given                    {r['genes_given']}")
    print(f"in the audit's gene pool       {r['in_the_audit_gene_pool']} of {r['pool_size']:,} surface genes")
    if r["not_in_the_pool"]:
        shown = ", ".join(r["not_in_the_pool"][:12]) + (" ..." if len(r["not_in_the_pool"]) > 12 else "")
        print(f"not in the pool (left out)     {len(r['not_in_the_pool'])}: {shown}")
    if "known_targets_in_list" in r:
        print(f"median PubMed records          {r['median_records']:.0f} (rest of the pool: {r['median_records_rest']:.0f})")
        print(f"attention AUC, list vs rest    {r['attention_auc']}")
        print(f"known ADC targets in the list  {r['known_targets_in_list']}"
              + (f"  ({', '.join(r['known_targets'])})" if r["known_targets"] else ""))
        print(f"expected if picked at random   {r['expected_if_random']}")
        print(f"expected from attention alone  {r['expected_if_attention_matched']}"
              f"  (95th percentile {r['attention_matched_95th_percentile']})")
        print(f"swapped lists doing as well    {round(r['p_at_least_this_many'] * DRAWS)} in {DRAWS:,}")
    print("\n" + verdict(r))


if __name__ == "__main__":
    main()
