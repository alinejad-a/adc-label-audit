#!/usr/bin/env python3
"""Normal-tissue expression for every candidate gene, from the GTEx Portal.

An independent check on the two normal-tissue signals that come from the Open
Targets Platform (which are built on the Human Protein Atlas). For each gene:

  gtex_tau                  tissue specificity, 0 (even across tissues) to 1 (one tissue only)
  gtex_tissues_expressed    how many tissues reach a median of 10 TPM or more
  gtex_max_tpm              the highest tissue median

Usage:  python src/fetch_gtex.py     (after build_labels.py)
Writes: data/processed/gtex_signals.tsv
"""
from __future__ import annotations

import csv
import hashlib
import json
import sys
import time
import urllib.parse
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np

import common
from common import CACHE, PROC
from fetch_biology_signals import candidate_genes

API = "https://gtexportal.org/api/v2"
RELEASE, GENCODE = "gtex_v8", "v26"
BATCH = 50
EXPRESSED_TPM = 10.0


def _gtex_rows(endpoint: str, params: list[tuple[str, str]]) -> list[dict]:
    """Every row of a paged GTEx Portal answer."""
    rows, page = [], 0
    while True:
        query = urllib.parse.urlencode(params + [("itemsPerPage", "1000"), ("page", str(page))])
        with common._open(f"{API}/{endpoint}?{query}", 120) as r:
            answer = json.load(r)
        rows += answer["data"]
        page += 1
        if page >= answer["paging_info"]["numberOfPages"]:
            return rows


def _resolve(ensembl_ids: list[str]) -> list[str]:
    """Versioned GENCODE ids for bare Ensembl gene ids, as this GTEx release names them."""
    rows = _gtex_rows("reference/gene", [("geneId", i) for i in ensembl_ids] + [("gencodeVersion", GENCODE)])
    return [row["gencodeId"] for row in rows]


def _medians(gencode_ids: list[str]) -> list[list]:
    """[gencode id, tissue, median TPM] for each gene in each tissue."""
    rows = _gtex_rows("expression/medianGeneExpression",
                      [("gencodeId", i) for i in gencode_ids] + [("datasetId", RELEASE)])
    return [[row["gencodeId"], row["tissueSiteDetailId"], float(row["median"])] for row in rows]


def cached(kind: str, call, ids: list[str]) -> list:
    """One batch's answer, kept on disk so a rebuild needs no network."""
    path = CACHE / ("gtex_" + hashlib.sha1((kind + RELEASE + "|".join(ids)).encode()).hexdigest() + ".json")
    if path.exists():
        return json.loads(path.read_text())
    answer = call(ids)
    path.write_text(json.dumps(answer))
    time.sleep(0.3)
    return answer


def tau(values: np.ndarray) -> float:
    """Yanai's tissue-specificity index on log-scaled expression."""
    x = np.log2(values + 1)
    return float((1 - x / x.max()).sum() / (len(x) - 1)) if x.max() > 0 else float("nan")


def main() -> None:
    genes = candidate_genes()                                  # symbol -> Ensembl gene id
    ensembl = sorted(set(genes.values()))
    wanted = set(ensembl)
    ids = []
    for i in range(0, len(ensembl), BATCH):
        ids += [g for g in cached("resolve", _resolve, ensembl[i:i + BATCH]) if g.split(".")[0] in wanted]
    ids = sorted(set(ids))
    medians: dict[str, dict[str, float]] = defaultdict(dict)
    for i in range(0, len(ids), BATCH):
        for gencode, tissue, value in cached("medians", _medians, ids[i:i + BATCH]):
            medians[gencode.split(".")[0]][tissue] = value
    tissues = sorted({t for m in medians.values() for t in m})
    with (PROC / "gtex_signals.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["symbol", "ensembl", "gtex_tau", "gtex_tissues_expressed", "gtex_max_tpm"])
        for sym, ens in genes.items():
            if ens not in medians:
                continue
            v = np.array([medians[ens].get(t, 0.0) for t in tissues])
            w.writerow([sym, ens, "" if np.isnan(tau(v)) else round(tau(v), 4),
                        int((v >= EXPRESSED_TPM).sum()), round(float(v.max()), 2)])
    print(f"genes: {len(genes)}   found in GTEx {RELEASE}: {sum(e in medians for e in genes.values())}   "
          f"tissues: {len(tissues)}")


if __name__ == "__main__":
    main()
