#!/usr/bin/env python3
"""Build a target label set for one drug modality by rule, with no hand curation.

  1. ClinicalTrials.gov  find the drugs by naming convention
  2. edit distance       collapse registrant misspellings
  3. ChEMBL              map each drug to its antibody target
  4. trial text          name the target from the trials' own wording, a rule
                         first scored against ChEMBL on the drugs ChEMBL maps
  5. code names          date each drug by its earliest trial under any name
  6. hand list (ADC)     check every hand-assembled target against a registered trial

CAR-T products have no generic names to harvest, so that modality is built
from the trial text alone (step 4 only).

Usage:  python src/build_labels.py [--modality adc|bispecific|cart|adctext] [--sweep]
"""
from __future__ import annotations

import argparse
import csv
import json
import re
import urllib.error
import urllib.parse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from difflib import SequenceMatcher
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (CHEMBL_API, CURATED, PROC, alias_index, ct_search, gene_table,
                    get_json, surfaceome, target_mentions)

# WHO INN payload/linker suffixes used in ADC generic names.
ADC_SUFFIXES = ["vedotin", "deruxtecan", "emtansine", "ozogamicin", "mafodotin", "tesirine",
                "govitecan", "ravtansine", "soravtansine", "pelidotin", "rilsodotin",
                "duocarmazine", "tirumotecan", "mertansine"]
# Mechanisms that belong to the cytotoxic payload, not the antibody.
PAYLOAD = ("tubulin", "topoisomerase", "dna", "microtubule", "rna polymerase")
# The T-cell-engaging arm of a bispecific is not the tumour-side target.
CD3_COMPLEX = {"CD3E", "CD3D", "CD3G", "CD247"}
STOP = {"and", "or", "with", "plus", "versus", "vs", "of", "the", "in", "arm", "group", "drug",
        "biological", "injection", "infusion", "iv"}
MERGE_RATIO = 0.94
# Share of a drug's trials whose own intervention record must call it bispecific.
# Set by reading data/processed/bispecific_candidates.tsv: partner drugs from
# combination trials sit below it, and so do two real bispecifics, which are lost.
BISPECIFIC_SHARE = 0.05
PLATFORM_ARMS = 10      # trials listing more interventions than this are not used for dating
SWEEP = (0.02, 0.05, 0.10, 0.15, 0.25, 0.40)
# A company code name: letters and at least two digits, as in SKB264 or DS8201a.
CODE = re.compile(r"^(?=.*[a-z])(?=(?:.*\d){2})[a-z0-9]{5,12}$")
CAR_WORDS = {"car", "cart", "cars", "carts", "chimeric"}
CAR_BRIDGE = {"targeted", "targeting", "directed", "specific", "redirected"}
# Signalling and hinge domains of the receptor itself are not what it targets.
CAR_PARTS = CD3_COMPLEX | {"CD28", "TNFRSF9", "ICOS", "CD8A", "CD4"}
CAR_MIN_TRIALS = 2      # the same support the text rule asks of a drug with three or more trials
# How a trial record says "antibody-drug conjugate", as word sequences.
ADC_PHRASES = (("adc",), ("adcs",), ("antibody", "drug", "conjugate"), ("antibody", "drug", "conjugates"),
               ("immunoconjugate",))
ADC_AIM = {"targeting", "targets", "targeted", "against", "directed", "specific", "binding", "anti"}
ADC_FILLER = {"a", "an", "the", "human", "to", "that", "which"}
# ADC vocabulary that happens to be a gene alias too: payloads, and DAR (drug-to-antibody ratio).
ADC_JARGON = {"dm1", "dm4", "mmae", "mmaf", "sn38", "dxd", "pbd", "dar"}


# ------------------------------------------------------------------ 1. harvest
def adc_names(text: str, suffix: str) -> set[str]:
    tokens = re.findall(r"[A-Za-z]+", text)
    names = set()
    for i, tok in enumerate(tokens):
        low = tok.lower()
        if not low.endswith(suffix):
            continue
        if low == suffix:                                  # 'Trastuzumab Deruxtecan'
            prev = tokens[i - 1].lower() if i else ""
            if prev and prev not in STOP and len(prev) > 4:
                names.add(f"{prev} {suffix}")
        elif len(low) > len(suffix) + 4:                   # 'brentuximabvedotin'
            names.add(f"{low[:-len(suffix)]} {suffix}")
    return names


def harvest_adc():
    studies, drug_trials = {}, defaultdict(set)
    for suffix in ADC_SUFFIXES:
        for st in ct_search(suffix):
            studies[st["nct"]] = st
            for iv in st["interventions"]:
                for name in adc_names(iv["name"], suffix):
                    drug_trials[name].add(st["nct"])
    return studies, drug_trials


def says_bispecific(iv: dict) -> bool:
    blob = " ".join([iv["name"], iv["desc"], " ".join(iv["other"])]).lower()
    return "bispecific" in blob or "bi-specific" in blob


def harvest_bispecific(share: float = BISPECIFIC_SHARE, write: bool = True):
    """Antibodies whose own intervention records call them bispecific.

    A partner drug in a combination trial is often described next to the word
    ("bevacizumab, given with the bispecific ..."), so one mention is not enough:
    a name is kept only if its own records say so in a fair share of its trials.
    """
    seeds = {}
    for term in ("bispecific", "bi-specific"):
        for st in ct_search(term):
            seeds[st["nct"]] = st
    names = set()
    for st in seeds.values():
        for iv in st["interventions"]:
            if not says_bispecific(iv):
                continue
            inn = [t.lower() for t in re.findall(r"[A-Za-z]+", iv["name"])
                   if len(t) >= 9 and t.lower().endswith(("mab", "mig"))]
            if len(inn) == 1:
                names.add(inn[0])
    studies, drug_trials, shares = {}, defaultdict(set), {}
    for name in sorted(names):
        own, said = set(), set()
        found = {}
        for st in ct_search(name):
            mine = [iv for iv in st["interventions"] if name in iv["name"].lower()]
            if not mine:
                continue
            found[st["nct"]] = st
            own.add(st["nct"])
            if any(says_bispecific(iv) for iv in mine):
                said.add(st["nct"])
        shares[name] = (len(said), len(own))
        if own and len(said) / len(own) >= share:
            studies.update(found)
            drug_trials[name] = own
    if write:
        with (PROC / "bispecific_candidates.tsv").open("w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["name", "trials_calling_it_bispecific", "trials", "share", "kept"])
            for name, (a, b) in sorted(shares.items(), key=lambda kv: -kv[1][0] / max(kv[1][1], 1)):
                w.writerow([name, a, b, f"{a / max(b, 1):.3f}", int(name in drug_trials)])
    return studies, drug_trials


# ------------------------------------------------------------------ 2. misspellings
def collapse_spellings(drug_trials):
    """Merge a rarer name into a commoner one when they are near-identical."""
    order = sorted(drug_trials, key=lambda n: (-len(drug_trials[n]), n))
    canon: dict[str, set[str]] = {}
    merged: dict[str, str] = {}
    for name in order:
        home = next((c for c in canon if name.split()[-1] == c.split()[-1]
                     and SequenceMatcher(None, name, c).ratio() >= MERGE_RATIO), None)
        if home:
            canon[home] |= drug_trials[name]
            merged[name] = home
        else:
            canon[name] = set(drug_trials[name])
    names = list(canon)
    closest = max(((SequenceMatcher(None, a, b).ratio(), a, b)
                   for i, a in enumerate(names) for b in names[i + 1:]), default=(0, "", ""))
    return canon, merged, closest


# ------------------------------------------------------------------ 3. ChEMBL
def chembl_targets(drug: str) -> dict:
    def call(path, **params):
        return get_json(f"{CHEMBL_API}/{path}.json?" + urllib.parse.urlencode(params), timeout=60)
    try:
        mols = call("molecule", pref_name__iexact=drug.upper(), limit=5).get("molecules", [])
        if not mols:
            return {"chembl": "", "genes": [], "codes": [], "status": "no ChEMBL molecule"}
        cid = mols[0]["molecule_chembl_id"]
        codes = [x["molecule_synonym"] for x in mols[0].get("molecule_synonyms") or []
                 if x.get("syn_type") in ("RESEARCH_CODE", "OTHER")]
        genes = set()
        for mech in call("mechanism", molecule_chembl_id=cid, limit=20).get("mechanisms", []):
            action = (mech.get("mechanism_of_action") or "").lower()
            tid = mech.get("target_chembl_id")
            if not tid or any(p in action for p in PAYLOAD):
                continue
            targets = call("target", target_chembl_id=tid, limit=1).get("targets", [])
            for comp in (targets[0].get("target_components", []) if targets else []):
                for syn in comp.get("target_component_synonyms", []):
                    if syn.get("syn_type") == "GENE_SYMBOL":
                        genes.add(syn["component_synonym"])
        return {"chembl": cid, "genes": sorted(genes), "codes": codes,
                "status": "mapped" if genes else "no target annotation"}
    except (urllib.error.HTTPError, RuntimeError) as exc:
        return {"chembl": "", "genes": [], "codes": [], "status": f"lookup failed ({type(exc).__name__})"}


# ------------------------------------------------------------------ 4. trial text
def drug_fields(study: dict, stem: str) -> list[str]:
    fields = [study["title"], study["official"], study["summary"], " ; ".join(study["keywords"])]
    for iv in study["interventions"]:
        blob = " ; ".join([iv["name"], iv["desc"], " ; ".join(iv["other"])])
        if stem in blob.lower():
            fields.append(blob)
    return fields


def text_counts(stem, ncts, studies, index, require_trigger=True):
    counts, example = Counter(), {}
    for nct in sorted(ncts):
        found = set()
        for field in drug_fields(studies[nct], stem):
            found |= target_mentions(field, index, require_trigger)
        for gene in found:
            counts[gene] += 1
            example.setdefault(gene, nct)
    return counts, example


def text_call(counts: Counter, n_trials: int, dominance: dict, max_targets: int) -> list[str]:
    """The target(s) the trials name, or [] when the wording does not settle it."""
    ranked = sorted(((c, g) for g, c in counts.items() if dominance.get(g, 0) <= 0.25),
                    key=lambda t: (-t[0], t[1]))
    need = 2 if n_trials >= 3 else 1
    if not ranked or ranked[0][0] < need:
        return []
    top = ranked[0][0]
    close = [g for c, g in ranked if c >= need and 2 * c > top]
    return close if len(close) <= max_targets else []


# ------------------------------------------------------------------ 5. code names
def norm(text: str) -> str:
    return "".join(re.findall(r"[^\W_]+", text)).lower()


def code_names(drug: str, chembl_codes, ncts, studies, index) -> dict[str, set[str]]:
    """Company code names of a drug: ChEMBL's, and the 'other names' its own trial records give it.

    Returned as normalised code -> spellings seen. Anything that reads as a
    target ('anti-CD30') is not a code name.
    """
    parts = drug.lower().split()             # every word: 'trastuzumab' alone is another drug
    spell: dict[str, set[str]] = defaultdict(set)
    seen: Counter = Counter()
    for nct in ncts:
        here = set()
        for iv in studies[nct]["interventions"]:
            name = iv["name"].lower()
            if all(w in name for w in parts) and not re.search(r"\+|/|\band\b|\bwith\b", name):
                for other in iv["other"]:
                    here.add(norm(other)); spell[norm(other)].add(other.strip())
        seen.update(here)
    need = 2 if len(ncts) >= 3 else 1
    keep = {c for c, k in seen.items() if k >= need}
    for code in chembl_codes:
        keep.add(norm(code)); spell[norm(code)].add(code.strip())
    return {c: spell[c] for c in sorted(keep)
            if CODE.match(c) and not c.startswith("anti")
            and not target_mentions(" ".join(spell[c]), index, require_trigger=False)}


def trials_by_code(codes: dict[str, set[str]]) -> dict[str, dict]:
    """Trials whose intervention records carry one of the code names."""
    hits = {}
    for key, spellings in codes.items():
        for spelling in sorted(spellings):
            try:
                found = ct_search(f'"{spelling}"')
            except (urllib.error.HTTPError, RuntimeError):
                continue
            for st in found:
                blob = norm(" ".join(iv["name"] + " " + " ".join(iv["other"]) for iv in st["interventions"]))
                if key in blob:
                    hits[st["nct"]] = st
    return hits


def earliest(trials: dict[str, dict]) -> tuple[str, str]:
    """(date, NCT) of the earliest ordinary trial. A platform trial registers once
    and adds arms for years, so its date says nothing about one drug."""
    dated = {n: t for n, t in trials.items() if t["registered"]}
    plain = {n: t for n, t in dated.items() if len(t["interventions"]) <= PLATFORM_ARMS} or dated
    if not plain:
        return "", ""
    nct = min(plain, key=lambda n: (plain[n]["registered"], n))
    return plain[nct]["registered"], nct


# ------------------------------------------------------------------ CAR-T: text only
def car_targets(text: str, index: dict[str, set[str]]) -> set[str]:
    """Genes named as what a CAR is aimed at: 'CD19 CAR-T', 'BCMA-directed CAR', 'CD19/CD22 CAR'."""
    words = re.findall(r"[^\W_]+", text)
    lower = [w.lower() for w in words]
    found: set[str] = set()
    starts: set[int] = set()
    for i in range(len(words) - 1, -1, -1):
        for n in (1, 2, 3, 4):
            if i + n > len(words):
                break
            joined = "".join(words[i:i + n])
            if joined.lower() in CAR_WORDS:
                continue
            key = joined if (len(joined) <= 5 and joined.isalpha()) else joined.lower()
            hit = index.get(key)
            if not hit:
                continue
            nxt = lower[i + n:i + n + 2]
            direct = bool(nxt) and (nxt[0] in CAR_WORDS or (len(nxt) > 1 and nxt[0] in CAR_BRIDGE
                                                           and nxt[1] in CAR_WORDS))
            if direct or (i + n) in starts:              # or the next word is itself a CAR target
                found |= hit
                starts.add(i)
    return found


def adc_targets_in_text(text: str, index: dict[str, set[str]], show: list | None = None) -> set[str]:
    """Genes a trial record names as what an ADC is aimed at.

    Either the target comes first, 'TROP2 ADC', 'B7-H3-directed antibody-drug
    conjugate', or the ADC does, 'an antibody-drug conjugate (ADC) targeting
    CDH6'. ADC vocabulary that is also a gene alias (DM1, DAR) never counts,
    an alias shared by two genes names neither, and where two aliases start at
    the same word the longer one wins.
    """
    words = re.findall(r"[^\W_]+", text)
    lower = [w.lower() for w in words]
    n_words = len(words)
    starts, ends = set(), set()                     # where an ADC phrase begins, and where one ends
    for i in range(n_words):
        for phrase in ADC_PHRASES:
            if tuple(lower[i:i + len(phrase)]) == phrase:
                starts.add(i); ends.add(i + len(phrase))
    if not starts:
        return set()
    found: set[str] = set()
    for i in range(n_words):
        for n in (4, 3, 2, 1):                      # longest alias first
            if i + n > n_words:
                continue
            joined = "".join(words[i:i + n])
            if joined.lower() in ADC_JARGON:
                continue
            key = joined if (len(joined) <= 5 and joined.isalpha()) else joined.lower()
            hit = index.get(key)
            if not hit:
                continue
            if len(hit) > 1:                        # an alias two genes share names neither
                break
            after = i + n
            if after < n_words and lower[after].isdigit() and len(lower[after]) == 1:
                after += 1                          # the isoform digit of 'CLDN18.2'
            target_first = after in starts or (after + 1 in starts and lower[after] in CAR_BRIDGE)
            adc_first = any(e in ends and any(w in ADC_AIM for w in lower[e:i])
                            and all(w in ADC_AIM or w in ADC_FILLER for w in lower[e:i])
                            for e in range(max(0, i - 4), i))
            if target_first or adc_first:
                found |= hit
                if show is not None:
                    show.append(" ".join(words[max(0, i - 6):i + n + 6]))
            break
    return found


def adc_text_trials() -> tuple[dict, dict[str, set[str]], dict[str, str]]:
    """Every trial record that mentions an ADC, the trials naming each gene as an ADC
    target, and one example of the wording per gene."""
    studies = {}
    for term in ("antibody-drug conjugate", "antibody drug conjugate", "ADC"):
        for where in ("intr", "term"):
            for st in ct_search(term, where):
                studies[st["nct"]] = st
    studies.update(harvest_adc()[0])
    genes = gene_table()
    index = alias_index(genes, set(surfaceome()) | set(surfaceome("topology")))
    trials: dict[str, set[str]] = defaultdict(set)
    example: dict[str, str] = {}
    for nct, st in studies.items():
        fields = [st["title"], st["official"], st["summary"]] + [
            " ; ".join([iv["name"], iv["desc"], " ; ".join(iv["other"])]) for iv in st["interventions"]]
        for field in fields:
            show: list[str] = []
            for g in adc_targets_in_text(field, index, show):
                trials[g].add(nct)
                example.setdefault(g, show[0])
    return studies, trials, example


def build_adc_from_text() -> None:
    """ADC targets read straight from trial records, with no drug list and no database.

    This was meant to catch drugs that only ever had a company code name, which
    the harvest by generic name cannot see. The genes it may name are every gene
    in either surface-protein definition, so no list of known targets shapes it.
    """
    studies, trials, example = adc_text_trials()
    kept = {g: t for g, t in trials.items() if len(t) >= CAR_MIN_TRIALS}
    with (PROC / "adctext_targets.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["symbol", "chembl", "text", "hand", "hand_trial", "hand_named", "first_registered",
                    "drugs", "n_trials", "first_nct", "example_text"])
        for g in sorted(kept, key=lambda g: (-len(kept[g]), g)):
            date, nct = earliest({n: studies[n] for n in kept[g]})
            w.writerow([g, 0, 1, 0, 0, 0, date, "", len(kept[g]), nct, example[g]])
    # how much of the other label sets does this recover?
    recovered = {}
    path = PROC / "adc_targets.tsv"
    if path.exists():
        with path.open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        for name, flag in (("rule_built_from_chembl", "chembl"), ("hand_assembled", "hand")):
            want = {r["symbol"] for r in rows if r[flag] == "1"}
            recovered[name] = {"targets": len(want), "also_found_in_trial_text": len(want & set(kept)),
                               "not_found": sorted(want - set(kept))}
        recovered["new_to_every_other_list"] = sorted(set(kept) - {r["symbol"] for r in rows})
    summary = {"modality": "adctext", "trials_searched": len(studies), "genes_named_once_or_more": len(trials),
               "min_trials": CAR_MIN_TRIALS, "genes_kept": len(kept), "recovery": recovered,
               "trials_per_gene": {g: len(t) for g, t in sorted(trials.items(), key=lambda kv: (-len(kv[1]), kv[0]))}}
    (PROC / "adctext_labels_summary.json").write_text(json.dumps(summary, indent=1))
    print(f"[adctext] trials searched: {len(studies)}   genes named as an ADC target: {len(trials)}   "
          f"in {CAR_MIN_TRIALS}+ trials: {len(kept)}")
    print("[adctext]  ", ", ".join(f"{g} {len(t)}" for g, t in sorted(kept.items(), key=lambda kv: (-len(kv[1]), kv[0]))))
    print("[adctext]   recovery:", recovered)


def cart_trials() -> tuple[dict, dict[str, set[str]]]:
    """Every CAR-T trial record, and for each gene the trials that name it as a CAR target."""
    studies = {}
    for term in ("chimeric antigen receptor", "CAR-T", "CAR T"):
        for st in ct_search(term):
            studies[st["nct"]] = st
    genes = gene_table()
    index = alias_index(genes, surfaceome())
    trials: dict[str, set[str]] = defaultdict(set)
    for nct, st in studies.items():
        fields = [st["title"], st["official"]] + [" ; ".join([iv["name"], iv["desc"], " ; ".join(iv["other"])])
                                                  for iv in st["interventions"]]
        named = set()
        for field in fields:
            named |= car_targets(field, index)
        for g in named - CAR_PARTS:
            trials[g].add(nct)
    return studies, trials


def build_cart() -> None:
    studies, trials = cart_trials()
    kept = {g: t for g, t in trials.items() if len(t) >= CAR_MIN_TRIALS}
    with (PROC / "cart_targets.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["symbol", "chembl", "text", "hand", "hand_trial", "hand_named", "first_registered",
                    "drugs", "n_trials", "first_nct"])
        for g in sorted(kept, key=lambda g: (-len(kept[g]), g)):
            date, nct = earliest({n: studies[n] for n in kept[g]})
            w.writerow([g, 0, 1, 0, 0, 0, date, "", len(kept[g]), nct])
    summary = {"modality": "cart", "trials_searched": len(studies), "genes_named_once_or_more": len(trials),
               "min_trials": CAR_MIN_TRIALS, "genes_kept": len(kept),
               "trials_per_gene": {g: len(t) for g, t in sorted(trials.items(), key=lambda kv: (-len(kv[1]), kv[0]))}}
    (PROC / "cart_labels_summary.json").write_text(json.dumps(summary, indent=1))
    print(f"[cart] trials searched: {len(studies)}   genes named as a CAR target: {len(trials)}   "
          f"in {CAR_MIN_TRIALS}+ trials: {len(kept)}")
    print("[cart]  ", ", ".join(f"{g} {len(t)}" for g, t in sorted(kept.items(), key=lambda kv: (-len(kv[1]), kv[0]))))


# ------------------------------------------------------------------ main
def build(mod: str, share: float = BISPECIFIC_SHARE, write: bool = True) -> dict:
    """Build one modality's labels. With write=False nothing is saved or dated
    and the gene sets are returned, which is what the threshold sweep uses."""
    max_targets = 1 if mod == "adc" else 2
    exclude = set() if mod == "adc" else CD3_COMPLEX
    say = print if write else (lambda *a, **k: None)

    studies, raw_trials = harvest_adc() if mod == "adc" else harvest_bispecific(share, write)
    drugs, merged, closest = collapse_spellings(raw_trials)
    say(f"[{mod}] names harvested: {len(raw_trials)}   distinct drugs: {len(drugs)}   "
        f"spellings merged: {len(merged)}")
    say(f"[{mod}] closest pair left distinct: {closest[1]} / {closest[2]}  ratio {closest[0]:.3f}")

    with ThreadPoolExecutor(max_workers=6) as pool:
        chembl = dict(zip(drugs, pool.map(chembl_targets, drugs)))

    genes = gene_table()
    surf = surfaceome()
    hand = []
    if mod == "adc":
        with (CURATED / "adc_targets_hand.tsv").open() as fh:
            hand = list(csv.DictReader(fh, delimiter="\t"))
    known = {g for c in chembl.values() for g in c["genes"]} | {h["symbol"] for h in hand}
    index = alias_index(genes, set(surf) | known)

    counts = {d: text_counts(d.split()[0], ncts, studies, index) for d, ncts in drugs.items()}
    tops = Counter(max(c.items(), key=lambda kv: (kv[1], kv[0]))[0] for c, _ in counts.values() if c)
    dominance = {g: n / len(drugs) for g, n in tops.items()}
    calls = {d: [g for g in text_call(counts[d][0], len(drugs[d]), dominance, max_targets)
                 if g not in exclude] for d in drugs}

    agree = disagree = silent = 0
    for d, c in chembl.items():
        truth = set(c["genes"]) - exclude
        if not truth:
            continue
        if not calls[d]:
            silent += 1
        elif set(calls[d]) <= truth:
            agree += 1
        else:
            disagree += 1
            say(f"[{mod}]   text disagrees with ChEMBL: {d}: text {calls[d]} vs ChEMBL {sorted(truth)}")
    validation = {"drugs_with_chembl_target": agree + disagree + silent, "text_agrees": agree,
                  "text_disagrees": disagree, "text_makes_no_call": silent}
    say(f"[{mod}] text rule against ChEMBL: {validation}")

    if not write:
        from_chembl = {g for c in chembl.values() for g in set(c["genes"]) - exclude}
        from_text = {g for d, c in chembl.items() if not (set(c["genes"]) - exclude) for g in calls[d]}
        return {"drugs": len(drugs), "chembl": from_chembl, "rule": from_chembl | from_text}

    # Date each drug by its earliest trial under its generic name or a code name.
    by_name, registered, first_nct, codes_used = {}, {}, {}, {}
    for d, ncts in drugs.items():
        by_name[d] = earliest({n: studies[n] for n in ncts})
        codes = code_names(d, chembl[d]["codes"], ncts, studies, index)
        both = {**{n: studies[n] for n in ncts}, **trials_by_code(codes)}
        registered[d], first_nct[d] = earliest(both)
        codes_used[d] = sorted(codes)
    moved = sum(1 for d in drugs if registered[d] < by_name[d][0])
    print(f"[{mod}] dated by code name as well: {moved} of {len(drugs)} drugs have an earlier first trial")

    with (PROC / f"{mod}_drugs.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["drug", "n_trials", "first_registered", "first_nct", "first_registered_by_name",
                    "code_names", "chembl_id", "chembl_status", "chembl_genes", "text_genes",
                    "text_trials", "text_example_nct", "spellings_merged"])
        for d in drugs:
            c, (cnt, ex) = chembl[d], counts[d]
            w.writerow([d, len(drugs[d]), registered[d], first_nct[d], by_name[d][0],
                        ";".join(codes_used[d]), c["chembl"], c["status"],
                        ";".join(g for g in c["genes"] if g not in exclude), ";".join(calls[d]),
                        ";".join(str(cnt[g]) for g in calls[d]),
                        ";".join(ex[g] for g in calls[d]),
                        ";".join(sorted(m for m, home in merged.items() if home == d))])

    # gene-level label table
    rows: dict[str, dict] = {}

    def row(sym):
        return rows.setdefault(sym, {"symbol": sym, "chembl": 0, "text": 0, "hand": 0,
                                     "hand_trial": 0, "hand_named": 0, "first_registered": "",
                                     "drugs": set()})

    def stamp(r, date, drug):
        r["drugs"].add(drug)
        if date and (not r["first_registered"] or date < r["first_registered"]):
            r["first_registered"] = date

    for d, c in chembl.items():
        for g in set(c["genes"]) - exclude:
            r = row(g); r["chembl"] = 1; stamp(r, registered[d], d)
    unmapped = [d for d, c in chembl.items() if not (set(c["genes"]) - exclude)]
    for d in unmapped:
        for g in calls[d]:
            r = row(g); r["text"] = 1; stamp(r, registered[d], d)

    hand_report = []
    for h in hand:
        sym, example = h["symbol"], h["example_adc"].strip()
        key = example.lower()
        if key in drugs:
            pool_ = {n: studies[n] for n in drugs[key]}
            codes = code_names(key, chembl[key]["codes"], drugs[key], studies, index)
        else:
            pool_ = {s["nct"]: s for s in ct_search(f'"{example}"')}
            codes = code_names(key, chembl_targets(example)["codes"], set(pool_), pool_, index)
        by_code = {n: t for n, t in trials_by_code(codes).items() if n not in pool_}
        pool_ = {**pool_, **by_code}
        ncts = set(pool_)
        own = alias_index(genes, [sym])
        named = 0
        for nct in ncts:                       # the target named anywhere in the trial's record
            st = pool_[nct]
            text = " ; ".join([st["title"], st["official"], st["summary"], " ; ".join(st["keywords"])]
                              + [" ; ".join([iv["name"], iv["desc"], " ; ".join(iv["other"])])
                                 for iv in st["interventions"]])
            named += bool(target_mentions(text, own, require_trigger=False))
        date, first = earliest(pool_)
        r = row(sym)
        r["hand"] = 1
        r["hand_trial"] = int(bool(ncts))
        r["hand_named"] = int(named > 0)
        if ncts:
            stamp(r, date, example.lower())
        hand_report.append({"symbol": sym, "example_adc": example, "n_trials": len(ncts),
                            "found_by_code_name": len(by_code), "code_names": ";".join(sorted(codes)),
                            "first_nct": first, "first_registered": date,
                            "trials_naming_target": named})
    if hand:
        with (PROC / "adc_hand_list_checked.tsv").open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(hand_report[0]), delimiter="\t")
            w.writeheader(); w.writerows(hand_report)
        ok = sum(1 for h in hand_report if h["n_trials"] and h["trials_naming_target"])
        print(f"[{mod}] hand list: {len(hand)} targets, {sum(1 for h in hand_report if h['n_trials'])} "
              f"with a registered trial, {ok} with the target named in that trial's text")

    with (PROC / f"{mod}_targets.tsv").open("w", newline="") as fh:
        cols = ["symbol", "chembl", "text", "hand", "hand_trial", "hand_named",
                "first_registered", "drugs"]
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for sym in sorted(rows):
            r = rows[sym]
            w.writerow([r[c] if c != "drugs" else ";".join(sorted(r["drugs"])) for c in cols])

    status = Counter(c["status"] for c in chembl.values())
    summary = {"modality": mod, "names_harvested": len(raw_trials), "distinct_drugs": len(drugs),
               "spellings_merged": merged, "closest_distinct_pair": list(closest),
               "chembl_status": dict(status), "drugs_without_target": unmapped,
               "text_recovered": {d: calls[d] for d in unmapped if calls[d]},
               "text_rule_validation": validation,
               "drugs_dated_earlier_by_code_name": moved,
               "genes_chembl": sorted(g for g, r in rows.items() if r["chembl"]),
               "genes_text_only": sorted(g for g, r in rows.items() if r["text"] and not r["chembl"])}
    (PROC / f"{mod}_labels_summary.json").write_text(json.dumps(summary, indent=1))
    print(f"[{mod}] ChEMBL: {dict(status)}")
    print(f"[{mod}] genes from ChEMBL: {len(summary['genes_chembl'])}   "
          f"drugs without a target: {len(unmapped)}   recovered from trial text: "
          f"{len(summary['text_recovered'])}")
    for d in unmapped:
        print(f"[{mod}]   {d:32s} -> {calls[d] or 'no call'}   "
              f"{dict(counts[d][0].most_common(3))}")
    return summary


def sweep() -> None:
    """How the bispecific label set changes with the share threshold."""
    with (PROC / "bispecific_threshold_sweep.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["share", "drugs", "n_targets", "targets"])
        for share in SWEEP:
            got = build("bispecific", share, write=False)
            w.writerow([share, got["drugs"], len(got["rule"]), ";".join(sorted(got["rule"]))])
            print(f"[bispecific] share >= {share:.2f}: {got['drugs']} drugs, {len(got['rule'])} targets")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--modality", choices=["adc", "bispecific", "cart", "adctext"], default="adc")
    ap.add_argument("--sweep", action="store_true", help="bispecific label sets across share thresholds")
    args = ap.parse_args()
    if args.sweep:
        sweep()
    elif args.modality == "cart":
        build_cart()
    elif args.modality == "adctext":
        build_adc_from_text()
    else:
        build(args.modality)


if __name__ == "__main__":
    main()
