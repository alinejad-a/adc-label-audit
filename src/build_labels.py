#!/usr/bin/env python3
"""Build ADC target label set v1 by rule, with no hand curation.

Step 1  ClinicalTrials.gov: find ADC generic names by WHO INN payload suffix.
Step 2  ChEMBL: map each drug to its antibody target, excluding payload targets.

Writes data/raw/ct_adc_drugs.json and data/processed/adc_drug_target_map.json.

Usage:  python src/build_labels.py
"""
from __future__ import annotations

import json
import re
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
for d in (RAW, PROC):
    d.mkdir(parents=True, exist_ok=True)

UA = {"User-Agent": "adc-label-audit/0.1 (research pilot)"}
CT = "https://clinicaltrials.gov/api/v2/studies"
CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"

# WHO INN payload/linker suffixes used in ADC generic names.
SUFFIXES = [
    "vedotin", "deruxtecan", "emtansine", "ozogamicin", "mafodotin",
    "tesirine", "govitecan", "ravtansine", "soravtansine", "pelidotin",
    "rilsodotin", "duocarmazine", "tirumotecan", "mertansine",
]

# Targets belonging to the cytotoxic warhead, not the antibody.
PAYLOAD_TARGETS = {"tubulin", "topoisomerase", "dna", "microtubule", "rna polymerase"}

STOP = {"and", "or", "with", "plus", "versus", "vs", "of", "the", "in",
        "arm", "group", "drug", "biological", "injection", "infusion", "iv"}


def get_json(url: str, timeout: int = 90) -> dict:
    req = urllib.request.Request(url, headers=UA)
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return json.loads(r.read())


def extract_names(intervention: str, suffix: str) -> set[str]:
    """Pull '<stem> <suffix>' generic names out of a trial intervention string."""
    tokens = re.findall(r"[A-Za-z]+", intervention)
    names: set[str] = set()
    for i, tok in enumerate(tokens):
        low = tok.lower()
        if not low.endswith(suffix):
            continue
        if low == suffix:                       # 'Trastuzumab Deruxtecan'
            prev = tokens[i - 1].lower() if i else ""
            if prev and prev not in STOP and len(prev) > 4:
                names.add(f"{prev} {suffix}")
        elif len(low) > len(suffix) + 4:        # 'brentuximabvedotin'
            names.add(f"{low[:-len(suffix)]} {suffix}")
    return names


def harvest_trials() -> dict[str, dict]:
    """ClinicalTrials.gov -> {generic name: {nct: [...], phases: [...]}}."""
    trials: dict[str, set[str]] = defaultdict(set)
    phases: dict[str, set[str]] = defaultdict(set)
    for suffix in SUFFIXES:
        token = None
        while True:
            params = {"query.intr": suffix, "pageSize": "1000",
                      "fields": "NCTId,InterventionName,OverallStatus,Phase"}
            if token:
                params["pageToken"] = token
            data = get_json(CT + "?" + urllib.parse.urlencode(params))
            for study in data.get("studies", []):
                section = study["protocolSection"]
                nct = section["identificationModule"]["nctId"]
                study_phases = section.get("designModule", {}).get("phases", [])
                interventions = section.get("armsInterventionsModule", {}).get("interventions", [])
                for iv in interventions:
                    for name in extract_names(iv.get("name") or "", suffix):
                        trials[name].add(nct)
                        phases[name].update(study_phases)
            token = data.get("nextPageToken")
            if not token:
                break
            time.sleep(0.2)
        time.sleep(0.2)
    return {name: {"nct": sorted(ncts), "phases": sorted(phases[name])}
            for name, ncts in sorted(trials.items(), key=lambda kv: -len(kv[1]))}


def chembl(path: str, **params) -> dict:
    return get_json(f"{CHEMBL}/{path}.json?" + urllib.parse.urlencode(params), timeout=60)


def map_targets(drugs: dict[str, dict]) -> tuple[list[dict], list[tuple[str, str]]]:
    """ChEMBL drug -> antibody target gene, skipping payload targets."""
    records: list[dict] = []
    unmapped: list[tuple[str, str]] = []
    for drug, meta in drugs.items():
        try:
            molecules = chembl("molecule", pref_name__iexact=drug.upper(),
                               limit=5).get("molecules", [])
            if not molecules:
                unmapped.append((drug, "no ChEMBL molecule"))
                continue
            cid = molecules[0]["molecule_chembl_id"]
            max_phase = molecules[0].get("max_phase")
            mechanisms = chembl("mechanism", molecule_chembl_id=cid,
                                limit=20).get("mechanisms", [])
            target_ids = {
                m["target_chembl_id"] for m in mechanisms
                if m.get("target_chembl_id")
                and not any(p in (m.get("mechanism_of_action") or "").lower()
                            for p in PAYLOAD_TARGETS)
            }
            if not target_ids:
                unmapped.append((drug, f"{cid}: no non-payload target"))
                continue
            for tid in target_ids:
                targets = chembl("target", target_chembl_id=tid, limit=1).get("targets", [])
                for comp in (targets[0].get("target_components", []) if targets else []):
                    for syn in comp.get("target_component_synonyms", []):
                        if syn.get("syn_type") == "GENE_SYMBOL":
                            records.append({
                                "drug": drug, "chembl": cid, "max_phase": max_phase,
                                "target_chembl": tid, "gene": syn["component_synonym"],
                                "n_trials": len(meta["nct"]),
                                "phases": ";".join(meta["phases"]),
                            })
        except Exception as exc:                      # noqa: BLE001 - report and continue
            unmapped.append((drug, type(exc).__name__))
        time.sleep(0.15)
    return records, unmapped


def main() -> None:
    drugs = harvest_trials()
    (RAW / "ct_adc_drugs.json").write_text(json.dumps(drugs, indent=1))
    print(f"ADC generic names in registered trials: {len(drugs)}")

    records, unmapped = map_targets(drugs)
    (PROC / "adc_drug_target_map.json").write_text(
        json.dumps({"records": records, "unmapped": unmapped}, indent=1))

    genes = sorted({r["gene"] for r in records})
    print(f"drugs mapped to a target: {len({r['drug'] for r in records})}/{len(drugs)}")
    print(f"distinct target genes: {len(genes)}")
    print(genes)
    print(f"\nunmapped ({len(unmapped)}):")
    for drug, why in unmapped:
        print(f"   {drug:32s} {why}")

    with (PROC / "adc_targets_v1.tsv").open("w") as f:
        f.write("symbol\tn_trials_max\tdrugs\n")
        by_gene: dict[str, list[dict]] = defaultdict(list)
        for r in records:
            by_gene[r["gene"]].append(r)
        for gene in genes:
            rs = by_gene[gene]
            f.write(f"{gene}\t{max(r['n_trials'] for r in rs)}\t"
                    f"{';'.join(sorted({r['drug'] for r in rs}))}\n")
    print(f"\nwrote {PROC / 'adc_targets_v1.tsv'}")


if __name__ == "__main__":
    main()
