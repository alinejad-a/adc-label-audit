#!/usr/bin/env python3
"""Tumour protein signals for every gene, from two Human Protein Atlas cancer tables.

Three signals, each fixed before it was scored:

  cptac_max_logfc     the largest log2 fold change, tumour against matched normal
                      tissue, over the 11 cancer types with mass-spectrometry
                      proteomes (CPTAC). This is the audit's only measured
                      tumour-against-normal contrast.
  cptac_detected      1 if the protein was quantified in any of those proteomes.
                      A companion to the first: a gene the contrast cannot score
                      ranks last, so part of that signal is simply "was detected".
  ihc_tumour_max_h    the highest quasi H-score over 20 tumour types, from antibody
                      staining: 100 x (1 x low + 2 x medium + 3 x high) / patients.
                      Tumour level only, with no normal-tissue side.

Usage:  python src/build_hpa_cancer_signals.py
Reads:  data/raw/cancer_cptac.tsv.zip, data/raw/cancer_data.tsv.zip
        (https://www.proteinatlas.org/download/tsv/<name>)
Writes: data/processed/hpa_cancer_signals.tsv
"""
from __future__ import annotations

import csv
import io
import sys
import zipfile
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import PROC, get_file
from fetch_biology_signals import candidate_genes

BASE = "https://www.proteinatlas.org/download/tsv/"


def table(name: str) -> list[dict]:
    with zipfile.ZipFile(get_file(BASE + name, name)) as z:
        with z.open(z.namelist()[0]) as fh:
            return list(csv.DictReader(io.TextIOWrapper(fh, "utf-8"), delimiter="\t"))


def main() -> None:
    fold: dict[str, float] = {}
    for r in table("cancer_cptac.tsv.zip"):
        fold[r["Gene"]] = max(fold.get(r["Gene"], float("-inf")), float(r["logFC"]))
    stain: dict[str, float] = defaultdict(float)
    for r in table("cancer_data.tsv.zip"):
        low, medium, high, none = (int(r[k]) for k in ("Low", "Medium", "High", "Not detected"))
        patients = low + medium + high + none
        if patients:
            stain[r["Gene"]] = max(stain[r["Gene"]], 100 * (low + 2 * medium + 3 * high) / patients)
    genes = candidate_genes()                                  # symbol -> Ensembl gene id
    with (PROC / "hpa_cancer_signals.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["symbol", "ensembl", "cptac_max_logfc", "cptac_detected", "ihc_tumour_max_h"])
        for sym, ens in genes.items():
            w.writerow([sym, ens, round(fold[ens], 4) if ens in fold else "", int(ens in fold),
                        round(stain[ens], 1) if ens in stain else ""])
    print(f"genes: {len(genes)}   with a tumour-against-normal fold change: {sum(e in fold for e in genes.values())}   "
          f"with tumour staining: {sum(e in stain for e in genes.values())}")


if __name__ == "__main__":
    main()
