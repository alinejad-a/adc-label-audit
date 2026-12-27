#!/usr/bin/env python3
"""Sort every known target into blood-cancer or solid-tumour, by rule, from its own trials.

Lineage markers such as CD19 are restricted to a few tissues by nature, so a
finding about tissue restriction has to be shown separately for targets used
in blood cancers and targets used in solid tumours. Nothing here is decided
by hand: a trial counts as a blood-cancer trial when its title, official
title or keywords name one, and a gene is a blood-cancer target when at
least half of the trials behind it are.

The trials behind a gene are those of the drugs mapped to it (ADCs and
bispecifics), plus the trials whose text names it as an ADC or CAR target.

Usage:  python src/classify_indications.py     (after build_labels.py, every modality)
Writes: data/processed/target_indications.tsv
"""
from __future__ import annotations

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_labels as bl
from common import PROC

BLOOD_WORDS = re.compile(r"lymphoma|leuk(a)?emi|myeloma|myelodysplas|h(a)?ematolog|hodgkin|waldenstr|plasmacytoma",
                         re.I)
BLOOD_ACRONYMS = re.compile(r"\b(AML|CLL|NHL|DLBCL|MDS|B-ALL|T-ALL|CML|MCL|PTCL|CTCL)\b")
BLOOD_SHARE = 0.5


def is_blood_trial(study: dict) -> bool:
    text = " ; ".join([study["title"], study["official"], " ; ".join(study["keywords"])])
    return bool(BLOOD_WORDS.search(text) or BLOOD_ACRONYMS.search(text))


def targets_of(mod: str) -> list[dict]:
    path = PROC / f"{mod}_targets.tsv"
    if not path.exists():
        return []
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> None:
    studies: dict[str, dict] = {}
    behind: dict[str, set[str]] = defaultdict(set)          # gene -> trials
    routes: dict[str, set[str]] = defaultdict(set)

    for mod, harvest in (("adc", bl.harvest_adc), ("bispecific", lambda: bl.harvest_bispecific(write=False))):
        found, raw = harvest()
        studies.update(found)
        drugs, _, _ = bl.collapse_spellings(raw)
        for row in targets_of(mod):
            for drug in filter(None, row["drugs"].split(";")):
                if drug in drugs:
                    behind[row["symbol"]] |= drugs[drug]
                    routes[row["symbol"]].add(mod)

    found, named, _ = bl.adc_text_trials()
    studies.update(found)
    for row in targets_of("adctext"):
        behind[row["symbol"]] |= named[row["symbol"]]
        routes[row["symbol"]].add("adctext")

    found, named = bl.cart_trials()
    studies.update(found)
    for row in targets_of("cart"):
        behind[row["symbol"]] |= named[row["symbol"]]
        routes[row["symbol"]].add("cart")

    every = {row["symbol"] for mod in ("adc", "adctext", "bispecific", "cart") for row in targets_of(mod)}
    counts = {"blood": 0, "solid": 0, "unclassified": 0}
    with (PROC / "target_indications.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["symbol", "trials", "blood_trials", "blood_share", "group", "routes"])
        for g in sorted(every):
            trials = sorted(behind.get(g, ()))
            blood = sum(is_blood_trial(studies[n]) for n in trials)
            if trials:
                group = "blood" if blood / len(trials) >= BLOOD_SHARE else "solid"
                share = round(blood / len(trials), 3)
            else:
                group, share = "unclassified", ""
            counts[group] += 1
            w.writerow([g, len(trials), blood, share, group, ";".join(sorted(routes.get(g, ())))])
    print(f"targets on any list: {len(every)}   " + "   ".join(f"{k}: {v}" for k, v in counts.items()))


if __name__ == "__main__":
    main()
