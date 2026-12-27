#!/usr/bin/env python3
"""Tumour and normal-tissue expression breadth for every gene, from the Human Protein Atlas.

The Atlas's per-gene table classes each gene by how widely its RNA is detected
across TCGA cancer types and across normal tissues, on the same five-step
scale. Two signals are built from those two columns, and were fixed before
either was scored:

  hpa_tumour_breadth        0 not detected, 1 single, 2 some, 3 many, 4 all cancer types
  hpa_tumour_minus_normal   tumour breadth minus normal-tissue breadth (-4 to 4):
                            positive when a gene is detected in more cancer types
                            than its normal-tissue spread would suggest

These are categories, not expression levels: the table carries no per-cancer
TPM for every gene, so this is a coarse stand-in for a tumour-versus-normal
contrast, not the contrast itself.

Usage:  python src/build_hpa_signals.py
Reads:  data/raw/proteinatlas.tsv.zip  (https://www.proteinatlas.org/download/proteinatlas.tsv.zip)
Writes: data/processed/hpa_signals.tsv
"""
from __future__ import annotations

import csv
import io
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import PROC, get_file
from fetch_biology_signals import candidate_genes

SOURCE = "https://www.proteinatlas.org/download/proteinatlas.tsv.zip"
BREADTH = {"Not detected": 0, "Detected in single": 1, "Detected in some": 2,
           "Detected in many": 3, "Detected in all": 4}


def main() -> None:
    archive = get_file(SOURCE, "proteinatlas.tsv.zip")
    csv.field_size_limit(10 ** 9)
    with zipfile.ZipFile(archive) as z:
        with z.open(z.namelist()[0]) as fh:
            rows = {r["Ensembl"]: r for r in csv.DictReader(io.TextIOWrapper(fh, "utf-8"), delimiter="\t")}
    genes = candidate_genes()                                  # symbol -> Ensembl gene id
    kept = 0
    with (PROC / "hpa_signals.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["symbol", "ensembl", "hpa_tumour_breadth", "hpa_normal_breadth", "hpa_tumour_minus_normal"])
        for sym, ens in genes.items():
            r = rows.get(ens)
            if not r or r["RNA cancer distribution"] not in BREADTH or r["RNA tissue distribution"] not in BREADTH:
                continue
            tumour, normal = BREADTH[r["RNA cancer distribution"]], BREADTH[r["RNA tissue distribution"]]
            w.writerow([sym, ens, tumour, normal, tumour - normal])
            kept += 1
    print(f"genes: {len(genes)}   with both Atlas classes: {kept}")


if __name__ == "__main__":
    main()
