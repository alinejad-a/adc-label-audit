"""Shared paths, cached HTTP, gene aliases and statistics for the label audit."""
from __future__ import annotations

import gzip
from collections import defaultdict
import hashlib
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
CURATED = ROOT / "data" / "curated"
PROC = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
CACHE = RAW / "http_cache"
for _d in (RAW, PROC, RESULTS, CACHE):
    _d.mkdir(parents=True, exist_ok=True)

UA = {"User-Agent": "adc-label-audit/0.2 (research audit; github.com/alinejad-a/adc-label-audit)"}
CT_API = "https://clinicaltrials.gov/api/v2/studies"
CHEMBL_API = "https://www.ebi.ac.uk/chembl/api/data"
GENE2PUBMED = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2pubmed.gz"
GENE_INFO = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
UNIPROT_BASE = "https://rest.uniprot.org/uniprotkb/search?fields=gene_primary&format=tsv&size=500&query="
# Two definitions of the cell surface. 'keyword' is the main one; 'topology' is the check.
SURFACE_QUERIES = {
    "keyword": "organism_id:9606 AND reviewed:true AND keyword:KW-1003",
    "topology": "organism_id:9606 AND reviewed:true AND (ft_topo_dom:Extracellular OR ft_lipid:GPI-anchor)",
}
OT_API = "https://api.platform.opentargets.org/api/v4/graphql"


# ---------------------------------------------------------------- HTTP, cached on disk
def _open(url: str, timeout: int):
    return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout)


def get_json(url: str, timeout: int = 90, retries: int = 4) -> dict:
    """GET a JSON document; every response is cached under data/raw/http_cache."""
    path = CACHE / (hashlib.sha1(url.encode()).hexdigest() + ".json")
    if path.exists():
        return json.loads(path.read_text())
    last: Exception | None = None
    for attempt in range(retries):
        try:
            with _open(url, timeout) as r:
                data = json.loads(r.read())
            path.write_text(json.dumps(data))
            return data
        except urllib.error.HTTPError as exc:
            if exc.code in (400, 403, 404):
                raise
            last = exc
        except Exception as exc:                      # noqa: BLE001 - retried, then raised
            last = exc
        time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"GET failed after {retries} attempts: {url[:120]} ({last})")


def get_file(url: str, name: str, timeout: int = 300) -> Path:
    path = RAW / name
    if not path.exists():
        with _open(url, timeout) as r:
            path.write_bytes(r.read())
    return path


def _ot_post(query: str, variables: dict) -> dict:
    body = json.dumps({"query": query, "variables": variables}).encode()
    req = urllib.request.Request(OT_API, data=body, headers={**UA, "Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.load(r)


def ot_query(query: str, variables: dict) -> dict:
    """The 'data' object of an Open Targets Platform GraphQL query, cached on disk."""
    key = hashlib.sha1((query + json.dumps(variables, sort_keys=True)).encode()).hexdigest()
    path = CACHE / f"ot_{key}.json"
    if path.exists():
        return json.loads(path.read_text())
    answer = _ot_post(query, variables)
    data = answer.get("data")
    if not data:
        raise RuntimeError(f"Open Targets query failed: {str(answer.get('errors'))[:300]}")
    path.write_text(json.dumps(data))
    time.sleep(0.5)
    return data


# ---------------------------------------------------------------- ClinicalTrials.gov
CT_FIELDS = ("NCTId,BriefTitle,OfficialTitle,BriefSummary,Keyword,StudyFirstSubmitDate,Phase,"
             "InterventionName,InterventionDescription,InterventionOtherName")


def ct_search(term: str, where: str = "intr") -> list[dict]:
    """Every study whose interventions match the term (where="term": whose record
    matches it anywhere), flattened to the fields we use."""
    out, token = [], None
    while True:
        params = {"query." + where: term, "pageSize": "1000", "fields": CT_FIELDS}
        if token:
            params["pageToken"] = token
        data = get_json(CT_API + "?" + urllib.parse.urlencode(params))
        for study in data.get("studies", []):
            ps = study.get("protocolSection", {})
            ident = ps.get("identificationModule", {})
            out.append({
                "nct": ident.get("nctId"),
                "title": ident.get("briefTitle") or "",
                "official": ident.get("officialTitle") or "",
                "summary": ps.get("descriptionModule", {}).get("briefSummary") or "",
                "keywords": ps.get("conditionsModule", {}).get("keywords") or [],
                "registered": ps.get("statusModule", {}).get("studyFirstSubmitDate") or "",
                "phases": ps.get("designModule", {}).get("phases") or [],
                "interventions": [
                    {"name": iv.get("name") or "", "desc": iv.get("description") or "",
                     "other": iv.get("otherNames") or []}
                    for iv in ps.get("armsInterventionsModule", {}).get("interventions", [])],
            })
        token = data.get("nextPageToken")
        if not token:
            return out


# ---------------------------------------------------------------- candidate pool
def _uniprot_page(url: str) -> dict:
    """One page of a UniProt search with the headers that carry the next page and the release, cached."""
    path = CACHE / f"uniprot_{hashlib.sha1(url.encode()).hexdigest()}.json"
    if path.exists():
        return json.loads(path.read_text())
    with _open(url, 120) as r:
        page = {"text": r.read().decode(), "link": r.headers.get("Link", ""),
                "release": r.headers.get("X-UniProt-Release", "")}
    path.write_text(json.dumps(page))
    time.sleep(0.2)
    return page


def surfaceome(kind: str = "keyword") -> list[str]:
    """Gene symbols of reviewed human UniProt entries on the cell surface.

    'keyword': annotated with the keyword Cell membrane (KW-1003).
    'topology': an annotated extracellular domain or a GPI anchor.
    """
    path = PROC / ("surfaceome_uniprot.tsv" if kind == "keyword" else f"surfaceome_{kind}.tsv")
    if path.exists():
        return [line.split("\t")[0] for line in path.read_text().splitlines()[1:]]
    symbols, release = set(), ""
    url = UNIPROT_BASE + urllib.parse.quote(SURFACE_QUERIES[kind])
    while url:
        page = _uniprot_page(url)
        release = page["release"] or release
        symbols |= {ln.split("\t")[-1].strip() for ln in page["text"].splitlines()[1:] if ln.strip()}
        m = re.search(r'<([^>]+)>;\s*rel="next"', page["link"])
        url = m.group(1) if m else None
    symbols.discard("")
    ids = gene_table()
    # UniProt and NCBI rename genes at different times: fall back on an NCBI
    # synonym when it points to exactly one gene.
    synonym = defaultdict(set)
    for sym, rec in ids.items():
        for alt in rec["synonyms"]:
            synonym[alt].add(sym)
    current = {s if s in ids else next(iter(synonym[s])) for s in symbols
               if s in ids or len(synonym.get(s, ())) == 1}
    rows = sorted((s, ids[s]["id"]) for s in current)
    path.write_text("symbol\tentrezgene\n" + "".join(f"{s}\t{i}\n" for s, i in rows))
    (PROC / "uniprot_release.txt").write_text(release + "\n")
    return [s for s, _ in rows]


# ---------------------------------------------------------------- genes and aliases
def gene_table() -> dict[str, dict]:
    """symbol -> {id, aliases} from NCBI gene_info (symbol, synonyms, names)."""
    text = gzip.decompress(get_file(GENE_INFO, "gene_info.gz").read_bytes()).decode()
    table = {}
    for line in text.splitlines()[1:]:
        p = line.split("\t")
        names = [p[2]] + p[4].split("|") + re.split(r",\s*", p[8]) + p[13].split("|")
        ensembl = re.search(r"Ensembl:(ENSG\d+)", p[5])
        table[p[2]] = {"id": p[1], "aliases": [n for n in names if n and n != "-"],
                       "synonyms": [n for n in p[4].split("|") if n and n != "-"],
                       "ensembl": ensembl.group(1) if ensembl else ""}
    return table


def alias_key(text: str) -> str | None:
    """Normalised lookup key: letters and digits only.

    Short all-letter names (MET, KIT, AXL) stay case-sensitive so they do not
    match ordinary words; everything else is matched case-insensitively.
    """
    key = "".join(re.findall(r"[^\W_]+", text))
    if len(key) < 3 or key.isdigit():
        return None
    if len(key) <= 5 and key.isalpha():
        return key
    return key.lower()


def alias_index(genes: dict[str, dict], symbols) -> dict[str, set[str]]:
    index: dict[str, set[str]] = {}
    for sym in symbols:
        for alias in genes.get(sym, {}).get("aliases", []):
            key = alias_key(alias)
            if key:
                index.setdefault(key, set()).add(sym)
    return index


TRIGGER_BEFORE = {"anti", "against", "targeting", "targets", "target", "targeted", "directed"}
TRIGGER_AFTER = {"directed", "targeting", "targeted", "specific", "antibody", "adc", "bispecific"}


def target_mentions(text: str, index: dict[str, set[str]], require_trigger: bool = True) -> set[str]:
    """Genes named as a drug target: an alias with a targeting word beside it.

    'anti-Nectin-4', 'TROP2-directed', 'targeting CDH6' count. 'HER2-negative
    breast cancer' does not, which is the point: disease descriptions name
    genes too. With require_trigger=False any alias counts.
    """
    words = re.findall(r"[^\W_]+", text)
    lower = [w.lower() for w in words]
    found: set[str] = set()
    for i in range(len(words)):
        for n in (1, 2, 3, 4):
            if i + n > len(words):
                break
            joined = "".join(words[i:i + n])
            key = joined if (len(joined) <= 5 and joined.isalpha()) else joined.lower()
            hit = index.get(key)
            if not hit:
                continue
            before = set(lower[max(0, i - 2):i])
            after = set(lower[i + n:i + n + 3])
            if not require_trigger or before & TRIGGER_BEFORE or after & TRIGGER_AFTER:
                found |= hit
    return found


# ---------------------------------------------------------------- statistics
def ranks(values) -> np.ndarray:
    """Ranks from 1, ties sharing their average rank."""
    values = np.asarray(values, float)
    order = values.argsort(kind="mergesort")
    _, first, count = np.unique(values[order], return_index=True, return_counts=True)
    out = np.empty(len(values))
    out[order] = np.repeat(first + (count + 1) / 2.0, count)
    return out


def auc(pos, neg) -> float:
    """ROC-AUC by ranks, ties averaged."""
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    r = ranks(np.concatenate([pos, neg]))
    return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def spearman(a, b) -> float:
    ra, rb = ranks(a), ranks(b)
    return float(np.corrcoef(ra, rb)[0, 1])


def average_precision(pos, neg) -> float:
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    labels = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
    order = (-np.concatenate([pos, neg])).argsort(kind="mergesort")
    labels = labels[order]
    precision = np.cumsum(labels) / np.arange(1, len(labels) + 1)
    return float((precision * labels).sum() / labels.sum())


def bootstrap_ci(pos, neg, n: int = 2000, seed: int = 0) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    draws = np.sort([auc(rng.choice(pos, len(pos)), rng.choice(neg, len(neg))) for _ in range(n)])
    return float(draws[int(0.025 * n)]), float(draws[int(0.975 * n) - 1])


def matched_rivals(attention, is_pos, is_bg, k: int = 10) -> list[tuple[int, np.ndarray]]:
    """For each matchable positive, the background genes it is compared with.

    They are the k background genes just below it in attention, the k just
    above, and any that tie with it. A positive with fewer than k background
    genes on either side cannot be matched and is left out.
    """
    attention = np.asarray(attention, float)
    bg_index = np.flatnonzero(is_bg)
    order = bg_index[np.argsort(attention[bg_index], kind="mergesort")]
    sorted_attention = attention[order]
    out = []
    for i in np.flatnonzero(is_pos):
        lo = np.searchsorted(sorted_attention, attention[i], "left")
        hi = np.searchsorted(sorted_attention, attention[i], "right")
        if lo >= k and len(order) - hi >= k:
            out.append((int(i), order[lo - k:hi + k]))
    return out


def matched_wins(score, rivals) -> np.ndarray:
    """Per positive, the share of its rivals it outscores (ties count half)."""
    score = np.asarray(score, float)
    return np.array([((score[i] > score[r]).sum() + 0.5 * (score[i] == score[r]).sum()) / len(r)
                     for i, r in rivals])


def matched_auc(score_pos, score_neg, attn_pos, attn_neg, k: int = 10) -> dict:
    """AUC of a score against attention-matched background genes.

    Each positive is compared with the k background genes just below it in
    publication count, the k just above, and any that tie with it. A score that
    is nothing but attention wins every comparison below, loses every one above
    and draws the ties, so it lands on exactly 0.5; whatever a method scores
    above 0.5 is signal that publication count does not explain.
    """
    score = np.concatenate([np.asarray(score_pos, float), np.asarray(score_neg, float)])
    attention = np.concatenate([np.asarray(attn_pos, float), np.asarray(attn_neg, float)])
    is_pos = np.arange(len(score)) < len(score_pos)
    wins = matched_wins(score, matched_rivals(attention, is_pos, ~is_pos, k))
    return {"auc": float(wins.mean()) if len(wins) else float("nan"),
            "positives_matched": int(len(wins)), "positives_total": int(len(score_pos))}


def holm(p_values) -> list[float]:
    """Holm's step-down adjustment for testing several things at once."""
    p = np.asarray(p_values, float)
    order = np.argsort(p)
    adjusted = np.empty(len(p))
    running = 0.0
    for rank, j in enumerate(order):
        running = max(running, min(1.0, (len(p) - rank) * p[j]))
        adjusted[j] = running
    return [float(x) for x in adjusted]


def list_check(picks, genes, counts, known, draws: int = 10000, seed: int = 0, k: int = 10) -> dict:
    """Does a gene list hold more known targets than its publication counts alone would give?

    genes and counts describe the whole pool; picks and known are sets of genes
    in it. Null: every listed gene is swapped for one drawn from the k genes
    just below and the k just above it in publication count, and the known
    targets in the swapped list are counted.
    """
    genes = list(genes)
    counts = np.asarray(counts, float)
    picks = [g for g in dict.fromkeys(picks) if g in set(genes)]
    order = np.argsort(counts, kind="mergesort")
    ordered = [genes[j] for j in order]
    rank = {g: r for r, g in enumerate(ordered)}
    is_known = np.array([g in known for g in ordered])
    is_pick = np.array([g in set(picks) for g in genes])
    rng = np.random.default_rng(seed)
    swapped = np.zeros(draws, int)
    for g in picks:
        lo, hi = max(0, rank[g] - k), min(len(ordered), rank[g] + k + 1)
        near = np.delete(is_known[lo:hi], rank[g] - lo)
        swapped += rng.choice(near, draws)
    hits = sorted(set(picks) & set(known))
    return {"genes": len(picks), "median_records": float(np.median(counts[is_pick])) if picks else None,
            "median_records_rest": float(np.median(counts[~is_pick])),
            "attention_auc": round(auc(counts[is_pick], counts[~is_pick]), 3) if picks else None,
            "known_targets_in_list": len(hits), "known_targets": hits,
            "expected_if_random": round(len(picks) * len(set(known) & set(genes)) / len(genes), 1),
            "expected_if_attention_matched": round(float(swapped.mean()), 1),
            "attention_matched_95th_percentile": int(np.quantile(swapped, 0.95)),
            "p_at_least_this_many": round(float((swapped >= len(hits)).mean()), 4)}
