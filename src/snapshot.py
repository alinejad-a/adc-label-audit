#!/usr/bin/env python3
"""Freeze or restore the downloaded inputs, so a result can be rebuilt after the sources change.

  python src/snapshot.py save      writes snapshot.tar.gz from data/raw
  python src/snapshot.py restore   unpacks snapshot.tar.gz into data/raw

The archive holds every cached API response (ClinicalTrials.gov, ChEMBL, Open
Targets, GTEx, PubMed date calibration), NCBI gene_info, the PubMed IDs per
gene and three Human Protein Atlas tables.
With it in place the scripts make no request for anything it holds.
"""
from __future__ import annotations

import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import RAW, ROOT

ARCHIVE = ROOT / "snapshot.tar.gz"
MEMBERS = ("http_cache", "gene_info.gz", "universe_pmids.json.gz", "proteinatlas.tsv.zip",
           "cancer_cptac.tsv.zip", "cancer_data.tsv.zip")


def main() -> None:
    action = sys.argv[1] if len(sys.argv) > 1 else ""
    if action == "save":
        with tarfile.open(ARCHIVE, "w:gz") as tar:
            for name in MEMBERS:
                tar.add(RAW / name, arcname=name)
        print(f"wrote {ARCHIVE.name}, {ARCHIVE.stat().st_size / 1e6:.1f} MB")
    elif action == "restore":
        with tarfile.open(ARCHIVE) as tar:
            tar.extractall(RAW, filter="data")
        print(f"restored {', '.join(MEMBERS)} into {RAW.relative_to(ROOT)}")
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
