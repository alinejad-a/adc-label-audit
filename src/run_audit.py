#!/usr/bin/env python3
"""Run the audit: every number, table and figure the repository reports.

Reads the label tables written by build_labels.py and asks, for each modality:

  how well literature attention alone (PubMed records NCBI links to a gene)
      recovers each label set, on two definitions of the cell surface
  whether that attention was already there before the first trial, and how
      well a frozen literature forecasts the targets that came later
  which simple biology signals keep their score once attention is matched
  whether a published shortlist's hits exceed what attention alone gives

Usage:  see README, "Run it". Everything lands in results/results.json.
"""
from __future__ import annotations

import csv
import datetime as dt
import gzip
import hashlib
import json
import re
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from common import (CURATED, EUTILS, GENE2PUBMED, PROC, RAW, RESULTS, ROOT, auc, average_precision,
                    bootstrap_ci, gene_table, get_file, get_json, holm, list_check, matched_rivals,
                    matched_wins, ranks, spearman, surfaceome)

GLASS, INK, MUTED, RULE = "#131220", "#ECEAF6", "#A5A1BF", "#34324A"
STROMA, VESSEL, PINK, LAV, MID = "#4A4962", "#3FD0BF", "#FF9CC6", "#CFC9FF", "#9B63C6"
STYLE = {
    "figure.facecolor": GLASS, "axes.facecolor": GLASS, "savefig.facecolor": GLASS,
    "text.color": INK, "axes.labelcolor": INK, "axes.titlecolor": INK, "xtick.color": MUTED,
    "ytick.color": MUTED, "axes.edgecolor": RULE, "axes.spines.top": False,
    "axes.spines.right": False, "font.family": "sans-serif", "font.size": 11,
    "axes.titlesize": 11, "axes.labelsize": 11, "xtick.labelsize": 9, "ytick.labelsize": 9,
    "axes.titlelocation": "left", "xtick.direction": "out", "ytick.direction": "out",
    "savefig.dpi": 400, "savefig.bbox": "tight",
}
EARLIER_YEARS = 5
CENSOR_YEAR = 2005        # ClinicalTrials.gov registration was not routine before this
LAST_YEAR = 2026
MODALITIES = ("adc", "adctext", "bispecific", "cart")     # adctext: ADC targets read from trial text alone
FORECAST_YEARS = (2010, 2015, 2020)
FORWARD_YEARS = (2015, 2020)          # freeze attention here, score signals on targets first tried later
NULL_DRAWS = 10000
SHORTLIST_DRAWS = 10000
# Signals to score, fixed before any of them was evaluated: the two normal-tissue
# measures, antibody accessibility, and every kind of cancer evidence Open
# Targets returns. Each is read as "higher is better for a target". Seven were
# added later, in three rounds: two GTEx measures as a second, independent source
# for normal-tissue expression; two Human Protein Atlas classes of expression
# breadth; and three tumour protein measures (build_hpa_cancer_signals.py). Each
# was defined in its own script before it was scored. All biology signals are one
# family for the multiple-testing correction, so every addition makes it stricter.
# (label, column in the signal tables, kind)
SIGNALS = [
    ("Normal-tissue specificity", "prio_tissueSpecificity", "biology"),
    ("Normal-tissue restriction", "prio_tissueDistribution", "biology"),
    ("Normal-tissue specificity (GTEx)", "gtex_tau", "biology"),
    ("Normal-tissue restriction (GTEx)", "gtex_restriction", "biology"),
    ("Tumour expression breadth", "hpa_tumour_breadth", "biology"),
    ("Tumour minus normal breadth", "hpa_tumour_minus_normal", "biology"),
    ("Tumour over matched normal, protein", "cptac_max_logfc", "biology"),
    ("Detected in tumour proteomes", "cptac_detected", "biology"),
    ("Tumour staining level", "ihc_tumour_max_h", "biology"),
    ("Antibody accessibility", "ab_surface_evidence", "biology"),
    ("Somatic mutation evidence", "cancer_somatic_mutation", "biology"),
    ("Genetic association", "cancer_genetic_association", "biology"),
    ("Animal model evidence", "cancer_animal_model", "biology"),
    ("Pathway evidence", "cancer_affected_pathway", "biology"),
    ("Cancer literature score", "cancer_literature", "literature"),
    ("Text-mined paper count", "ot_literature_count", "literature"),
    ("Clinical evidence (holds the labels)", "cancer_clinical", "control"),
]


# ---------------------------------------------------------------- inputs
def read_targets(mod: str) -> list[dict]:
    path = PROC / f"{mod}_targets.tsv"
    if not path.exists():
        return []
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def gene_pmids(ids: set[str]) -> dict[str, np.ndarray]:
    """Sorted PubMed IDs linked to each requested human gene (NCBI gene2pubmed)."""
    cache = RAW / "universe_pmids.json.gz"
    if cache.exists():
        stored = json.loads(gzip.decompress(cache.read_bytes()))
        if ids <= set(stored):
            return {g: np.array(stored[g], dtype=np.int64) for g in ids}
    out: dict[str, list[int]] = {g: [] for g in ids}
    with gzip.open(get_file(GENE2PUBMED, "gene2pubmed.gz"), "rt") as fh:
        next(fh)
        for line in fh:
            if line.startswith("9606\t"):
                _, gid, pmid = line.rstrip("\n").split("\t")
                if gid in out:
                    out[gid].append(int(pmid))
    for g in out:
        out[g].sort()
    cache.write_bytes(gzip.compress(json.dumps(out).encode()))
    return {g: np.array(v, dtype=np.int64) for g, v in out.items()}


def pmid_calendar(max_pmid: int) -> tuple[np.ndarray, np.ndarray]:
    """PubMed IDs are issued in order of entry, so a date maps to a PMID threshold.

    One calibration point per year: the median PMID among records entered in the
    second week of January.
    """
    years, pmids = [], []
    for year in range(1990, dt.date.today().year + 1):
        term = f'("{year}/01/08"[EDAT] : "{year}/01/14"[EDAT])'
        url = (f"{EUTILS}/esearch.fcgi?db=pubmed&retmode=json&retmax=200&term="
               + term.replace(" ", "+").replace('"', "%22"))
        fresh = not (RAW / "http_cache" / (hashlib.sha1(url.encode()).hexdigest() + ".json")).exists()
        ids = get_json(url).get("esearchresult", {}).get("idlist", [])
        if fresh:
            time.sleep(0.4)
        if ids:
            years.append(year + 11 / 365)
            pmids.append(float(np.median([int(i) for i in ids])))
    years.append(max(years) + 1.0)                 # everything issued since the last point
    pmids.append(float(max_pmid))
    pmids = np.maximum.accumulate(np.array(pmids))
    return np.array(years), pmids


def year_of(date: str) -> float:
    d = dt.date.fromisoformat(date[:10]) if len(date) >= 10 else dt.date(int(date[:4]), 7, 1)
    return d.year + d.timetuple().tm_yday / 365


class Context:
    """Everything the analyses share: genes, their PubMed IDs, and the date calendar."""

    def __init__(self):
        self.pool = surfaceome("keyword")
        self.pool_topology = surfaceome("topology")
        table = gene_table()
        extra = {r["symbol"] for mod in MODALITIES for r in read_targets(mod)}
        for genes in read_shortlists().values():
            extra |= genes
        self.ids = {g: table[g]["id"] for g in set(self.pool) | set(self.pool_topology) | extra if g in table}
        self.pmids = gene_pmids(set(self.ids.values()))
        self.calendar = pmid_calendar(max(int(a[-1]) for a in self.pmids.values() if len(a)))

    def counts(self, genes, year: float | None = None) -> np.ndarray:
        """Linked records per gene, to date or as they stood at a given year."""
        arrays = [self.pmids[self.ids[g]] for g in genes]
        if year is None:
            return np.array([len(a) for a in arrays], float)
        cut = float(np.interp(year, *self.calendar))
        return np.array([np.searchsorted(a, cut) for a in arrays], float)


def shortlist_rows(path: Path) -> list[list[str]]:
    return [ln.split("\t") for ln in path.read_text().splitlines() if ln.strip() and not ln.startswith("#")]


def read_shortlists() -> dict[str, set[str]]:
    """Published shortlists to re-score: data/curated/shortlists/<name>.txt, one gene symbol per line.

    Two optional tab-separated columns: the paper's own score for the gene, and
    1 if the paper counts the gene as already validated.
    """
    return {path.stem: {row[0].strip() for row in shortlist_rows(path)}
            for path in sorted((CURATED / "shortlists").glob("*.txt"))}


# ---------------------------------------------------------------- analysis
def describe(pos, neg) -> dict:
    lo, hi = bootstrap_ci(pos, neg)
    ap = average_precision(pos, neg)
    base = len(pos) / (len(pos) + len(neg))
    return {"n": int(len(pos)), "roc_auc": round(auc(pos, neg), 3), "ci95": [round(lo, 3), round(hi, 3)],
            "pr_auc": round(ap, 3), "pr_baseline": round(base, 4), "pr_lift": round(ap / base, 1),
            "median_records": float(np.median(pos))}


def roc_curve(pos, neg):
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    thr = np.unique(np.concatenate([pos, neg]))[::-1]
    return (np.r_[0, [(neg >= t).mean() for t in thr], 1], np.r_[0, [(pos >= t).mean() for t in thr], 1])


def percentile_of(values: np.ndarray, i: int) -> float:
    return float(((values < values[i]).sum() + 0.5 * ((values == values[i]).sum() - 1)) / (len(values) - 1))


def audit(mod: str, ctx: Context) -> dict | None:
    rows = read_targets(mod)
    if not rows:
        return None
    flag = lambda r, k: r.get(k, "0") == "1"
    sets = {"chembl": {r["symbol"] for r in rows if flag(r, "chembl")},
            "text": {r["symbol"] for r in rows if flag(r, "text")},
            "hand": {r["symbol"] for r in rows if flag(r, "hand")},
            "hand_trial": {r["symbol"] for r in rows if flag(r, "hand_trial")},
            "hand_named": {r["symbol"] for r in rows if flag(r, "hand") and flag(r, "hand_trial")
                           and flag(r, "hand_named")}}
    known = {r["symbol"] for r in rows if r["symbol"] in ctx.ids}
    # Genes kept out of the background. For the text-only ADC labels that is every
    # ADC target on any list, so a known target is never counted as a negative.
    shielded = set(known)
    if mod == "adctext":
        shielded |= {r["symbol"] for r in read_targets("adc") if r["symbol"] in ctx.ids}
    universe = sorted(set(ctx.pool) | shielded)
    now = ctx.counts(universe)
    count = dict(zip(universe, now.astype(int).tolist()))
    position = {g: i for i, g in enumerate(universe)}
    bg = np.array([count[g] for g in universe if g not in shielded], float)
    vals = lambda s: np.array([count[g] for g in sorted(s) if g in count], float)

    rule = (sets["chembl"] | sets["text"]) & known
    label_sets = {"rule_chembl": sets["chembl"], "rule_chembl_plus_text": rule,
                  "rule_surface_only": rule & set(ctx.pool)}
    if sets["hand"]:
        label_sets.update({"hand": sets["hand"], "hand_with_trial": sets["hand_trial"],
                           "hand_named_in_trial": sets["hand_named"]})
    if mod == "adctext":
        label_sets["every_adc_list_together"] = shielded
    out = {"modality": mod, "universe": len(universe), "background": int(len(bg)),
           "known_targets": len(known), "background_median_records": float(np.median(bg)),
           "rule_targets": sorted(rule), "rule_targets_outside_surface_set": sorted(rule - set(ctx.pool)),
           "label_sets": {k: describe(vals(s), bg) for k, s in label_sets.items() if len(s) >= 5}}

    # the same labels against a second definition of the cell surface
    topo_bg = ctx.counts(sorted(set(ctx.pool_topology) - shielded))
    out["second_surface_definition"] = {
        "genes": len(ctx.pool_topology), "shared_with_main": len(set(ctx.pool_topology) & set(ctx.pool)),
        "rule_targets_it_contains": len(rule & set(ctx.pool_topology)), "rule_targets": len(rule),
        **{k: describe(vals(rule), topo_bg)[k] for k in ("roc_auc", "ci95")}}

    found, missed = sets["chembl"], known - sets["chembl"]
    if found and missed:
        out["curation"] = {"found_n": len(found), "found_median": float(np.median(vals(found))),
                           "missed_n": len(missed), "missed_median": float(np.median(vals(missed)))}

    # attention matched: what a score is worth once attention is held fixed
    is_pos = np.array([g in rule for g in universe])
    is_bg = np.array([g not in shielded for g in universe])
    rivals = matched_rivals(now, is_pos, is_bg)
    null = null_matched(rivals, len(universe))
    out["attention_matched"] = {
        "label_set": "rule_chembl_plus_text", "neighbours_each_side": 10, "null_draws": NULL_DRAWS,
        "positives_matched": len(rivals), "positives_total": int(is_pos.sum()),
        "citation_only_auc": round(float(matched_wins(now, rivals).mean()), 3),
        "random_score_mean": round(float(null.mean()), 3), "random_score_sd": round(float(null.std()), 3),
        "random_score_95th_percentile": round(float(np.quantile(null, 0.95)), 3)}

    # attention at the first registered trial
    dated = []
    for r in rows:
        g, date = r["symbol"], r["first_registered"]
        if g not in count or not date:
            continue
        i = position[g]
        then = ctx.counts(universe, year_of(date))
        earlier = ctx.counts(universe, year_of(date) - EARLIER_YEARS)
        dated.append({"symbol": g, "first_registered": date, "records_then": int(then[i]),
                      "records_now": int(now[i]), "percentile_then": round(percentile_of(then, i), 4),
                      "percentile_now": round(percentile_of(now, i), 4),
                      "percentile_five_years_earlier": round(percentile_of(earlier, i), 4),
                      "curation_found": int(g in found), "drugs": r.get("drugs", "")})
    dated.sort(key=lambda d: d["first_registered"])
    with (PROC / f"{mod}_attention_at_first_trial.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=[k for k in dated[0] if k != "drugs"], delimiter="\t",
                           extrasaction="ignore")
        w.writeheader(); w.writerows(dated)
    then = np.array([d["percentile_then"] for d in dated])
    now_pct = np.array([d["percentile_now"] for d in dated])
    earlier = np.array([d["percentile_five_years_earlier"] for d in dated])
    out["before_first_trial"] = {
        "genes_dated": len(dated), "median_percentile_then": round(float(np.median(then)), 3),
        "mean_percentile_then": round(float(then.mean()), 3),
        "mean_percentile_now": round(float(now_pct.mean()), 3),
        "median_percentile_now": round(float(np.median(now_pct)), 3),
        "mean_percentile_five_years_earlier": round(float(earlier.mean()), 3),
        "moved_up": int((now_pct > then).sum()), "moved_down": int((now_pct < then).sum()),
        "median_records_then": float(np.median([d["records_then"] for d in dated])),
        "earliest": dated[0]["first_registered"],
        "share_top_quartile_then": round(float((then >= 0.75).mean()), 3),
        "share_top_decile_then": round(float((then >= 0.90).mean()), 3)}

    # a forecast: freeze the literature at a year, predict the targets that come after it
    out["forecast"] = {}
    first_year = {d["symbol"]: year_of(d["first_registered"]) for d in dated}
    for year in FORECAST_YEARS:
        future = [g for g, y in first_year.items() if y >= year]
        if len(future) < 5:
            continue
        frozen = ctx.counts(universe, float(year))
        f_pos = np.array([frozen[position[g]] for g in future])
        f_bg = np.array([frozen[position[g]] for g in universe if g not in shielded])
        lo, hi = bootstrap_ci(f_pos, f_bg)
        out["forecast"][str(year)] = {
            "targets_first_tried_later": len(future), "known_targets_left_out": len(known) - len(future),
            "roc_auc": round(auc(f_pos, f_bg), 3), "ci95": [round(lo, 3), round(hi, 3)],
            "roc_auc_with_today_counts": round(auc(vals(future), bg), 3)}

    # is the curation gap a lag? compare registration years of mapped and unmapped drugs
    drugs_path = PROC / f"{mod}_drugs.tsv"
    if drugs_path.exists():
        with drugs_path.open() as fh:
            drugs = list(csv.DictReader(fh, delimiter="\t"))
        yr = lambda ds: [year_of(d["first_registered"]) for d in ds if d["first_registered"]]
        mapped = [d for d in drugs if d["chembl_genes"]]
        unmapped = [d for d in drugs if not d["chembl_genes"]]
        out["drugs"] = {"distinct": len(drugs), "with_chembl_target": len(mapped),
                        "without_chembl_target": len(unmapped),
                        "median_first_year_with": round(float(np.median(yr(mapped))), 1) if mapped else None,
                        "median_first_year_without": round(float(np.median(yr(unmapped))), 1) if unmapped else None,
                        "recovered_from_text": sum(1 for d in unmapped if d["text_genes"]),
                        "dated_earlier_by_code_name": sum(1 for d in drugs if d["first_registered"]
                                                          < d["first_registered_by_name"])}
    out["_plot"] = {"bg": bg, "found": vals(found), "missed": vals(missed), "null": null,
                    "sets": {k: vals(s) for k, s in label_sets.items()}, "dated": dated,
                    "universe": universe, "count": count, "sets_raw": sets, "rule": rule, "known": known,
                    "shielded": shielded}
    return out


def support_sweep(ctx: Context, res: dict) -> dict:
    """CAR-T targets by how many trials name them: does the result depend on the cut-off?"""
    p = res["_plot"]
    out = {}
    for need in (2, 5, 10):
        genes = {r["symbol"] for r in read_targets("cart") if int(r.get("n_trials") or 0) >= need}
        v = np.array([p["count"][g] for g in sorted(genes) if g in p["count"]], float)
        out[str(need)] = {"n": len(v), "roc_auc": round(auc(v, p["bg"]), 3)}
    return out


def threshold_sweep(ctx: Context) -> list[dict]:
    """Bispecific labels at each share threshold: does the result depend on the one chosen?"""
    path = PROC / "bispecific_threshold_sweep.tsv"
    if not path.exists():
        return []
    out = []
    with path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            genes = {g for g in r["targets"].split(";") if g in ctx.ids}
            pos = ctx.counts(sorted(genes))
            bg = ctx.counts(sorted(set(ctx.pool) - genes))
            lo, hi = bootstrap_ci(pos, bg, n=1000)
            out.append({"share": float(r["share"]), "drugs": int(r["drugs"]), "targets": len(genes),
                        "roc_auc": round(auc(pos, bg), 3), "ci95": [round(lo, 3), round(hi, 3)]})
    return out


def null_matched(rivals, n_genes: int, draws: int = NULL_DRAWS, seed: int = 0) -> np.ndarray:
    """Matched AUC of a score that is pure noise, once per draw."""
    lengths = np.array([len(r) for _, r in rivals])
    pos = np.repeat([i for i, _ in rivals], lengths)
    flat = np.concatenate([r for _, r in rivals])
    starts = np.concatenate([[0], np.cumsum(lengths)[:-1]])
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(0, draws, 500):
        noise = rng.random((500, n_genes), dtype=np.float32)
        wins = np.add.reduceat((noise[:, pos] > noise[:, flat]).astype(np.float32), starts, axis=1) / lengths
        out.append(wins.mean(axis=1))
    return np.concatenate(out)[:draws]


def signal_table() -> dict[str, dict]:
    """Every per-gene signal, from whichever signal tables have been built."""
    table: dict[str, dict] = {}
    for name in ("biology_signals.tsv", "gtex_signals.tsv", "hpa_signals.tsv", "hpa_cancer_signals.tsv"):
        path = PROC / name
        if path.exists():
            with path.open() as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    table.setdefault(r["symbol"], {}).update(r)
    for rec in table.values():
        if rec.get("gtex_tissues_expressed", "") != "":
            rec["gtex_restriction"] = -float(rec["gtex_tissues_expressed"])     # fewer tissues is better
    return table


def indications() -> dict[str, str]:
    """symbol -> 'blood' or 'solid' (not a blood cancer), from classify_indications.py."""
    path = PROC / "target_indications.tsv"
    if not path.exists():
        return {}
    with path.open() as fh:
        return {r["symbol"]: r["group"] for r in csv.DictReader(fh, delimiter="\t") if r["group"] != "unclassified"}


def pooled_plot(ctx: Context, plots: dict) -> dict:
    """One gene universe for label sets that cut across drug classes."""
    known = set().union(*(set(p["shielded"]) for p in plots.values()))
    universe = sorted(set(ctx.pool) | known)
    count = dict(zip(universe, ctx.counts(universe).astype(int).tolist()))
    first = {}
    for p in plots.values():
        for d in p["dated"]:
            first[d["symbol"]] = min(first.get(d["symbol"], 9999.0), year_of(d["first_registered"]))
    return {"universe": universe, "count": count, "known": known, "shielded": known, "first_year": first}


def signal_label_sets(plots: dict, table: dict) -> list[tuple[str, str, set, set]]:
    """(name, whose gene universe it uses, positives, genes kept out of the background).

    The ADC rule-built set is where the signals were first read. The others test
    that reading: ADC targets found a different way; two other drug classes, with
    and without the ADC targets; every class pooled and split into blood-cancer
    and other targets, because lineage markers are tissue-restricted by nature;
    and a negative control, surface proteins with an approved small-molecule drug
    and no antibody in the clinic.
    """
    adc = plots["adc"]
    every_adc = set(adc["known"]) | (set(plots["adctext"]["shielded"]) if "adctext" in plots else set())
    sets = [("rule_chembl_plus_text", "adc", set(adc["rule"]), set(adc["known"])),
            ("all_known", "adc", set(adc["known"]), set(adc["known"]))]
    if "adctext" in plots:
        t = plots["adctext"]
        sets.append(("adc_from_trial_text", "adctext", set(t["known"]), set(t["shielded"])))
    for mod in ("bispecific", "cart"):
        if mod in plots:
            known = set(plots[mod]["known"])
            sets.append((mod, mod, known, known))
            sets.append((mod + "_not_adc", mod, known - every_adc, known | every_adc))
    group = indications()
    everything = set(plots["all"]["known"])
    if group:
        for name, members in (("any_class", everything), ("adc", every_adc),
                              ("cart", set(plots["cart"]["known"]) if "cart" in plots else set())):
            for kind in ("solid", "blood"):
                sets.append((f"{name}_{kind}", "all", {g for g in members if group.get(g) == kind}, everything))
    control = {g for g in plots["all"]["universe"] if g not in everything and g in table
               and table[g].get("sm_approved") == "1" and table[g].get("ab_clinical") != "1"}
    sets.append(("small_molecule_control", "all", control, everything | control))
    return [x for x in sets if len(x[2]) >= 8]


def score_signals(set_name: str, universe: list, attention, mined, is_pos, is_bg, table: dict,
                  signals: list) -> tuple[dict, list[dict]]:
    """Raw and attention-matched AUC of every signal on one label set."""
    rivals = matched_rivals(attention, is_pos, is_bg)
    null = null_matched(rivals, len(universe))
    info = {"n": int(is_pos.sum()), "positives_matched": len(rivals),
            "null_sd": round(float(null.std()), 3), "null_95th_percentile": round(float(np.quantile(null, 0.95)), 3)}
    if mined is not None:
        # an index that holds both attention measures: the mean of the two ranks
        both = (ranks(attention) + ranks(mined)) / 2
        rivals_mined = matched_rivals(mined, is_pos, is_bg)
        rivals_both = matched_rivals(both, is_pos, is_bg)
        # how far a pure attention score sits from 0.5 when both measures are matched at once
        info["record_count_when_both_matched"] = round(float(matched_wins(attention, rivals_both).mean()), 3)
        info["text_mined_count_when_both_matched"] = round(float(matched_wins(mined, rivals_both).mean()), 3)
    rows = []
    for label, column, kind in signals:
        raw = np.array([float(table[g][column]) if g in table and table[g].get(column, "") != ""
                        else np.nan for g in universe])
        have = ~np.isnan(raw)
        score = np.where(have, raw, -np.inf)             # a gene the signal cannot score ranks last
        lo, hi = bootstrap_ci(score[is_pos], score[is_bg], n=1000)
        wins = matched_wins(score, rivals)
        rng = np.random.default_rng(0)
        resampled = wins[rng.integers(0, len(wins), (2000, len(wins)))].mean(axis=1)
        m_lo, m_hi = np.quantile(resampled, [0.025, 0.975])
        row = {"label": label, "column": column, "kind": kind, "label_set": set_name,
               "coverage": round(float(have.mean()), 3),
               "spearman_with_attention": round(spearman(raw[have], attention[have]), 3),
               "roc_auc": round(auc(score[is_pos], score[is_bg]), 3), "ci95": [round(lo, 3), round(hi, 3)],
               "matched_auc": round(float(wins.mean()), 3),
               "matched_ci95": [round(float(m_lo), 3), round(float(m_hi), 3)],
               "positives_matched": len(rivals),
               "p_above_random": round(float((1 + (null >= wins.mean()).sum()) / (1 + len(null))), 4)}
        if mined is not None:
            row["matched_auc_on_text_mined_count"] = round(float(matched_wins(score, rivals_mined).mean()), 3)
            row["matched_auc_on_both"] = round(float(matched_wins(score, rivals_both).mean()), 3)
        rows.append(row)
    in_family = [r for r in rows if r["kind"] == "biology"]
    for r, adjusted in zip(in_family, holm([r["p_above_random"] for r in in_family])):
        r["p_holm"] = round(adjusted, 4)
    return info, rows


def biology_signals(ctx: Context, plots: dict) -> dict | None:
    """Raw and attention-matched AUC of each simple signal, on every label set.

    Matching is done three ways: on NCBI record counts (the main one), on a
    text-mined paper count, and on both at once (the mean of the two ranks).
    The interval on a matched AUC resamples the matched targets.
    """
    table = signal_table()
    if not table:
        return None
    signals = [x for x in SIGNALS if any(rec.get(x[1], "") != "" for rec in table.values())]
    family = [x[1] for x in signals if x[2] == "biology"]
    out = {"signals": [], "label_sets": {},
           "family": {"signals_in_family": len(family), "correction": "Holm", "null_draws": NULL_DRAWS}}
    mined_of = lambda universe: np.array([float(table[g]["ot_literature_count"]) if g in table
                                          and table[g].get("ot_literature_count", "") != "" else 0.0 for g in universe])
    for set_name, mod, positives, shielded in signal_label_sets(plots, table):
        p = plots[mod]
        universe = p["universe"]
        attention = np.array([p["count"][g] for g in universe], float)
        info, rows = score_signals(set_name, universe, attention, mined_of(universe),
                                   np.array([g in positives for g in universe]),
                                   np.array([g not in shielded for g in universe]), table, signals)
        out["label_sets"][set_name] = {**info, "gene_universe": mod}
        out["signals"] += rows

    # forward in time: attention frozen at a year, positives are targets first tried in any class after it
    p = plots["all"]
    group = indications()
    out["forward"] = {}
    for year in FORWARD_YEARS:
        frozen = ctx.counts(p["universe"], float(year))
        future = {g for g, y in p["first_year"].items() if y >= year}
        for name, positives in ((f"first_tried_from_{year}", future),
                                (f"first_tried_from_{year}_solid", {g for g in future if group.get(g) == "solid"})):
            if len(positives) < 8:
                continue
            info, rows = score_signals(name, p["universe"], frozen, None,
                                       np.array([g in positives for g in p["universe"]]),
                                       np.array([g not in p["known"] for g in p["universe"]]), table, signals)
            out["forward"][name] = {**info, "attention_frozen_at": year,
                                    "signals": [r for r in rows if r["kind"] == "biology"]}

    # which biology signals hold up, and where
    out["replication"] = {}
    for label, column, kind in signals:
        if kind != "biology":
            continue
        rows = {r["label_set"]: r for r in out["signals"] if r["column"] == column}
        out["replication"][column] = {
            "label": label,
            "passes_holm_in": [k for k, r in rows.items() if r["p_holm"] < 0.05],
            "above_half_in": [k for k, r in rows.items() if r["matched_auc"] > 0.5],
            "label_sets": len(rows)}
    return out


def second_attention(ctx: Context, res: dict) -> dict | None:
    """The headline result with a text-mined paper count in place of gene2pubmed."""
    path = PROC / "biology_signals.tsv"
    if not path.exists():
        return None
    with path.open() as fh:
        mined = {r["symbol"]: float(r["ot_literature_count"]) for r in csv.DictReader(fh, delimiter="\t")
                 if r.get("ot_literature_count", "") != ""}
    p = res["_plot"]
    have = [g for g in p["universe"] if g in mined]
    a = np.array([mined[g] for g in have]); b = np.array([p["count"][g] for g in have], float)
    bg = np.array([mined[g] for g in have if g not in p["known"]])
    out = {"measure": "Open Targets literature occurrences (Europe PMC text mining)",
           "genes_with_a_count": len(have), "universe": len(p["universe"]),
           "spearman_with_gene2pubmed": round(spearman(a, b), 3), "label_sets": {}}
    for key, genes in (("rule_chembl", p["sets_raw"]["chembl"]), ("rule_chembl_plus_text", p["rule"]),
                       ("hand", p["sets_raw"]["hand"])):
        pos = np.array([mined[g] for g in sorted(genes) if g in mined])
        lo, hi = bootstrap_ci(pos, bg, n=1000)
        out["label_sets"][key] = {"n": len(pos), "roc_auc": round(auc(pos, bg), 3),
                                  "ci95": [round(lo, 3), round(hi, 3)]}
    return out


def shortlist_check(ctx: Context, res: dict) -> dict:
    """Is a published shortlist better studied than the rest, and does attention explain its hits?

    Null: swap every shortlisted gene for one drawn from the ten genes just
    below and the ten just above it in publication count, and count how many
    known targets the swapped list holds. Scored twice: with every listed gene,
    and with only those inside this audit's own gene universe.
    """
    p = res["_plot"]
    known = p["known"]
    out = {}
    for name, genes in read_shortlists().items():
        recognised = sorted(g for g in genes if g in ctx.ids)
        out[name] = {"genes_listed": len(genes), "genes_recognised": len(recognised),
                     "not_recognised": sorted(genes - set(recognised))}
        for key, picks in (("all_listed", recognised),
                           ("within_audit_universe", [g for g in recognised if g in set(p["universe"])])):
            universe = sorted(set(p["universe"]) | set(picks))
            out[name][key] = list_check(picks, universe, ctx.counts(universe), known, SHORTLIST_DRAWS)
        # the paper's own score and its own "already validated" flags, against attention
        extra = [row for row in shortlist_rows(CURATED / "shortlists" / f"{name}.txt")
                 if len(row) >= 3 and row[0].strip() in ctx.ids]
        if len(extra) >= 10:
            symbols = [row[0].strip() for row in extra]
            records = ctx.counts(symbols)
            scores = np.array([float(row[1]) for row in extra])
            tested = np.array([row[2].strip() == "1" for row in extra])
            lo, hi = bootstrap_ci(records[tested], records[~tested], n=1000)
            out[name]["papers_own_validation"] = {
                "marked_already_tested": int(tested.sum()), "not_marked": int((~tested).sum()),
                "median_records_marked": float(np.median(records[tested])),
                "median_records_not_marked": float(np.median(records[~tested])),
                "attention_auc_marked_vs_not": round(auc(records[tested], records[~tested]), 3),
                "ci95": [round(lo, 3), round(hi, 3)],
                "marked_and_in_this_audits_known_set": int(sum(g in known for g, t in zip(symbols, tested) if t)),
                "evidence_score_spearman_with_attention": round(spearman(scores, records), 3)}
    return out


# ---------------------------------------------------------------- figures
def strip(ax, groups):
    rng = np.random.default_rng(0)
    for i, (label, vals, colour) in enumerate(groups):
        y = np.log10(vals + 1)
        if len(y) > 500:
            for body in ax.violinplot([y], positions=[i], widths=0.6, showextrema=False)["bodies"]:
                body.set_facecolor(colour); body.set_alpha(0.75); body.set_edgecolor(colour)
        else:
            x = i + np.linspace(-0.19, 0.19, len(y)) + rng.normal(0, 0.012, len(y))
            ax.scatter(x, y, s=13, color=colour, alpha=0.9, linewidths=0, zorder=3)
        med = float(np.median(y))
        ax.plot([i - 0.30, i + 0.30], [med, med], color=colour, lw=2.6, solid_capstyle="butt", zorder=4)
        ax.annotate(f"{int(np.median(vals)):,}", (i + 0.33, med), ha="left", va="center",
                    color=colour if len(y) <= 500 else MUTED, fontsize=9, zorder=5)
    ax.set_xticks(range(len(groups))); ax.set_xticklabels([g[0] for g in groups])
    ax.set_xlim(-0.55, len(groups) - 0.2)
    ax.set_yticks([0, 1, 2, 3, 4]); ax.set_yticklabels(["0", "10", "100", "1k", "10k"])
    ax.set_ylabel("Linked PubMed records"); ax.margins(y=0.12)


def letter(ax, s, dx=-0.20):
    ax.annotate(s, (dx, 1.03), xycoords="axes fraction", fontweight="bold", fontsize=12)


def figure_main(res: dict, path: Path, tall: bool = False):
    """Three panels side by side, or stacked for a narrow screen."""
    p = res["_plot"]
    if tall:
        fig, (a, b, c) = plt.subplots(3, 1, figsize=(4.4, 11.4), layout="constrained",
                                      gridspec_kw={"height_ratios": [1.05, 1, 0.8]})
    else:
        fig, (a, b, c) = plt.subplots(1, 3, figsize=(11.2, 4.0), layout="constrained",
                                      gridspec_kw={"width_ratios": [1.05, 1, 0.95]})
    strip(a, [("Other\nsurface genes", p["bg"], STROMA), ("Missed by\ncuration", p["missed"], PINK),
              ("Found by\ncuration", p["found"], LAV)])
    a.set_title("Curation misses the\nleast-studied targets")
    a.annotate(f"n = {len(p['bg']):,} / {len(p['missed'])} / {len(p['found'])}; bar = median",
               (0.5, 0.015), xycoords="axes fraction", ha="center", fontsize=9, color=MUTED)

    b.plot([0, 1], [0, 1], color=RULE, lw=1.0, ls="--", zorder=1)
    for key, name, colour, y in (("rule_chembl", "Rule-built", LAV, 0.22), ("hand", "Hand-assembled", PINK, 0.06)):
        fx, fy = roc_curve(p["sets"][key], p["bg"])
        b.plot(fx, fy, color=colour, lw=2.2, zorder=3)
        b.annotate(f"{name}   AUC {res['label_sets'][key]['roc_auc']:.3f}", (0.99, y), ha="right",
                   color=colour, fontsize=9)
    b.set_xlabel("False positive rate"); b.set_ylabel("True positive rate")
    b.set_title("Attention alone recovers\nADC targets")
    b.set_xlim(-0.02, 1.02); b.set_ylim(-0.02, 1.08)

    rows = [("hand", "Hand-assembled", PINK), ("rule_chembl_plus_text", "Rule-built, plus targets\nnamed in trial text", MID),
            ("rule_chembl", "Rule-built\nfrom ChEMBL", LAV)]
    for j, (key, name, colour) in enumerate(rows):
        s = res["label_sets"][key]
        c.plot(s["ci95"], [j, j], color=colour, lw=2.2, solid_capstyle="round", zorder=3)
        c.plot([s["roc_auc"]], [j], "o", color=colour, ms=7, zorder=4)
        c.annotate(f"{s['roc_auc']:.3f}", (s["roc_auc"], j + 0.22), ha="center", fontsize=9, color=colour)
    c.axvline(0.5, color=RULE, lw=1.0, ls="--", zorder=1)
    c.set_yticks(range(3))
    c.set_yticklabels([f"{name}\nn = {res['label_sets'][key]['n']}" for key, name, _ in rows])
    c.set_ylim(-0.75, 2.8); c.set_xlim(0.45, 1.0)
    c.set_xlabel("ROC-AUC from attention alone")
    c.set_title("The bias depends on\nhow the labels are built")
    c.annotate("chance", (0.505, -0.63), ha="left", fontsize=9, color=MUTED)
    for ax, s in ((a, "a"), (b, "b"), (c, "c")):
        letter(ax, s)
    fig.savefig(path)
    return fig


def figure_dates(res: dict, path: Path):
    dated = res["_plot"]["dated"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 4.0), layout="constrained",
                               gridspec_kw={"width_ratios": [1.25, 1]})
    for found, colour, name in ((1, LAV, "Found by curation"), (0, PINK, "Missed by curation")):
        d = [x for x in dated if x["curation_found"] == found]
        a.scatter([year_of(x["first_registered"]) for x in d], [100 * x["percentile_then"] for x in d],
                  s=26, color=colour, alpha=0.9, linewidths=0, zorder=3, label=name)
        b.scatter([100 * x["percentile_then"] for x in d], [100 * x["percentile_now"] for x in d],
                  s=26, color=colour, alpha=0.9, linewidths=0, zorder=3)
    med = 100 * res["before_first_trial"]["median_percentile_then"]
    a.axhline(med, color=VESSEL, lw=1.2, ls="--", zorder=2)
    a.annotate(f"median {med:.0f}", (0.985, med + 2), xycoords=("axes fraction", "data"),
               ha="right", fontsize=9, color=VESSEL)
    a.axvspan(1998.5, CENSOR_YEAR, color=RULE, alpha=0.35, zorder=0)
    a.annotate("registration\nnot routine", (1998.9, 6), fontsize=8.5, color=MUTED)
    a.set_xlim(1998.5, LAST_YEAR + 1); a.set_ylim(0, 103)
    a.set_xlabel("First registered ADC trial against the target")
    a.set_ylabel("Attention percentile at that date")
    a.set_title("Targets were already well studied\nbefore their first ADC trial")
    a.legend(loc="lower right", frameon=False, fontsize=9, handletextpad=0.3)
    b.plot([0, 100], [0, 100], color=RULE, lw=1.0, ls="--", zorder=1)
    b.set_xlim(0, 103); b.set_ylim(0, 103)
    b.set_xlabel("Percentile at first trial"); b.set_ylabel("Percentile today")
    b.set_title("Rank moved little afterwards")
    for ax, s in ((a, "a"), (b, "b")):
        letter(ax, s)
    fig.savefig(path)
    return fig


def figure_signals(signals: dict, path: Path):
    """Each signal's AUC before and after attention matching, on the rule-built ADC labels."""
    rows = [r for r in signals["signals"] if r["label_set"] == "rule_chembl_plus_text"][::-1]
    limit = signals["label_sets"]["rule_chembl_plus_text"]["null_95th_percentile"]
    colour = {"biology": LAV, "literature": PINK, "control": VESSEL}
    fig, ax = plt.subplots(figsize=(7.2, 0.52 * len(rows) + 1.5), layout="constrained")
    ax.axvspan(1 - limit, limit, color=RULE, alpha=0.45, zorder=0, lw=0)   # the mirror image is drawn for symmetry
    ax.axvline(0.5, color=MUTED, lw=1.0, ls="--", zorder=1)
    for j, r in enumerate(rows):
        c = colour[r["kind"]]
        ax.plot([r["roc_auc"], r["matched_auc"]], [j, j], color=c, lw=1.4, alpha=0.6, zorder=2)
        ax.plot([r["roc_auc"]], [j], "o", mfc=GLASS, mec=c, mew=1.6, ms=7, zorder=3)
        ax.plot([r["matched_auc"]], [j], "o", color=c, ms=7, zorder=4)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r["label"] for r in rows])
    for tick, r in zip(ax.get_yticklabels(), rows):
        tick.set_color(colour[r["kind"]])
    ax.set_ylim(-1.05, len(rows) - 0.4); ax.set_xlim(0.2, 1.0)
    ax.set_xlabel("AUC on rule-built ADC targets")
    handles = [ax.plot([], [], "o", mfc=GLASS, mec=INK, mew=1.6, ms=7, label="Raw ROC-AUC")[0],
               ax.plot([], [], "o", color=INK, ms=7, label="Attention-matched AUC")[0]]
    fig.legend(handles=handles, loc="outside lower center", ncols=2, frameon=False, fontsize=9)
    ax.set_title("What survives once attention is held fixed")
    fig.savefig(path)
    return fig


CLASS_PANELS = [("rule_chembl_plus_text", "ADC, rule-built"), ("adc_from_trial_text", "ADC, from trial text"),
                ("bispecific", "Bispecific"), ("cart", "CAR-T")]
# solid-tumour targets, blood-cancer targets, targets first tried from 2015, and the small-molecule control
TEST_PANELS = [("any_class_solid", "Solid tumours"), ("any_class_blood", "Blood cancers"),
               ("first_tried_from_2015", "New from 2015"), ("small_molecule_control", "Small molecules")]


def panel_rows(signals: dict, key: str) -> tuple[dict, float, int] | None:
    """One panel's biology rows by signal column, its noise limit, and its matched count."""
    if key in signals["label_sets"]:
        info = signals["label_sets"][key]
        rows = [r for r in signals["signals"] if r["label_set"] == key and r["kind"] == "biology"]
    elif key in signals.get("forward", {}):
        info = signals["forward"][key]
        rows = info["signals"]
    else:
        return None
    return {r["column"]: r for r in rows}, info["null_95th_percentile"], info["positives_matched"]


def figure_classes(signals: dict, path: Path, panels=CLASS_PANELS):
    """Attention-matched AUC of each biology signal, on four label sets side by side."""
    panels = [(k, t, panel_rows(signals, k)) for k, t in panels if panel_rows(signals, k)]
    order = [r["column"] for r in signals["signals"]
             if r["label_set"] == "rule_chembl_plus_text" and r["kind"] == "biology"][::-1]
    fig, axes = plt.subplots(1, len(panels), figsize=(7.2, 0.36 * len(order) + 1.6), sharey=True,
                             layout="constrained")
    for ax, (key, title, (rows, limit, matched)) in zip(axes, panels):
        ax.axvspan(1 - limit, limit, color=RULE, alpha=0.45, zorder=0, lw=0)
        ax.axvline(0.5, color=MUTED, lw=1.0, ls="--", zorder=1)
        for j, column in enumerate(order):
            r = rows[column]
            ax.plot(r["matched_ci95"], [j, j], color=LAV, lw=1.3, alpha=0.7, zorder=2)
            holds = r["p_holm"] < 0.05
            ax.plot([r["matched_auc"]], [j], "o", ms=6, zorder=3, mew=1.5, mec=LAV, mfc=LAV if holds else GLASS)
        ax.set_title(f"{title}\nn = {matched}", fontsize=9)
        ax.set_xlim(0.2, 0.9); ax.set_xticks([0.3, 0.5, 0.7, 0.9])
        ax.set_ylim(-0.7, len(order) - 0.3)
    axes[0].set_yticks(range(len(order)))
    axes[0].set_yticklabels([next(l for l, c, _ in SIGNALS if c == column) for column in order])
    fig.supxlabel("Attention-matched AUC (bar: 95% interval)", fontsize=10)
    handles = [axes[0].plot([], [], "o", color=LAV, ms=6, label="Passes after correcting for every signal tested")[0],
               axes[0].plot([], [], "o", mfc=GLASS, mec=LAV, mew=1.5, ms=6, label="Does not")[0]]
    fig.legend(handles=handles, loc="outside upper center", ncols=2, frameon=False, fontsize=9)
    fig.savefig(path)
    return fig


# ---------------------------------------------------------------- page data
PAGE_SIGNALS = ("prio_tissueSpecificity", "cptac_max_logfc", "cancer_somatic_mutation", "ot_literature_count")


def page_match_data(plot: dict, order: list[str]) -> dict:
    """What the page needs to redo the attention-matched AUC in the browser.

    The rule-built ADC targets, and a few signals per gene in the page's gene
    order. A gene a signal cannot score is null and ranks last, as in
    score_signals. The page's numbers are tested against results.json.
    """
    table = signal_table()
    labels = {column: label for label, column, _ in SIGNALS}
    value = lambda g, c: float(table[g][c]) if g in table and table[g].get(c, "") != "" else None
    return {"rule": sorted(plot["rule"]),
            "signals": [{"column": c, "label": labels[c], "values": [value(g, c) for g in order]}
                        for c in PAGE_SIGNALS if any(rec.get(c, "") != "" for rec in table.values())]}


def write_page_data(plot: dict, drugs_by_gene: dict, results: dict):
    page = ROOT / "docs" / "index.html"
    if not page.exists():
        return
    found, known = plot["sets_raw"]["chembl"], plot["known"]
    genes = sorted(([g, plot["count"][g], 2 if g in found else (1 if g in known else 0),
                     "; ".join(drugs_by_gene.get(g, []))] for g in plot["universe"]),
                   key=lambda r: (-r[1], r[0]))
    dated = [[d["symbol"], round(year_of(d["first_registered"]), 2), d["percentile_then"], d["percentile_now"],
              d["percentile_five_years_earlier"], d["records_then"], d["records_now"], d["curation_found"],
              d["first_registered"]] for d in plot["dated"]]
    data = {"generated": results["generated"], "n_genes": len(genes), "genes": genes, "dated": dated,
            "match": page_match_data(plot, [g[0] for g in genes]),
            "results": {k: v for k, v in results.items() if k != "generated"}}
    html = page.read_text()
    html, n = re.subn(r"const DATA = .*?;\n", lambda _: "const DATA = " + json.dumps(data, separators=(",", ":")) + ";\n",
                      html, count=1, flags=re.S)
    if n:
        page.write_text(html)


# ---------------------------------------------------------------- main
def main() -> None:
    plt.rcParams.update(STYLE)
    ctx = Context()
    table = gene_table()
    results = {"generated": dt.date.today().isoformat(),
               "sanity_records": {g: int(len(ctx.pmids[table[g]["id"]])) for g in ("ERBB2", "EGFR")}}
    plots = {}
    for mod in MODALITIES:
        res = audit(mod, ctx)
        if res:
            plots[mod] = res.pop("_plot")
            results[mod] = res
    adc = {**results["adc"], "_plot": plots["adc"]}
    plots["all"] = pooled_plot(ctx, plots)

    signals = biology_signals(ctx, plots)
    if signals:
        results["biology_signals"] = signals
        results["second_attention_measure"] = second_attention(ctx, adc)
    results["bispecific_threshold_sweep"] = threshold_sweep(ctx)
    if "cart" in plots:
        results["cart"]["by_trial_support"] = support_sweep(ctx, {"_plot": plots["cart"]})
    results["shortlists"] = shortlist_check(ctx, adc)

    figure_main(adc, RESULTS / "attention_bias_adc_targets.png")
    figure_main(adc, RESULTS / "attention_bias_adc_targets_tall.png", tall=True)     # for narrow screens
    figure_dates(adc, RESULTS / "attention_before_first_trial.png")
    if signals:
        figure_signals(signals, RESULTS / "biology_signals_matched.png")
        figure_classes(signals, RESULTS / "biology_signals_by_class.png")
        figure_classes(signals, RESULTS / "biology_signals_tests.png", TEST_PANELS)
    plt.close("all")

    by_gene = {r["symbol"]: r["drugs"].split(";") for r in read_targets("adc")}
    p = plots["adc"]
    with (PROC / "universe.tsv").open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["symbol", "entrezgene", "n_pubmed", "adc_target", "found_by_curation",
                    "in_uniprot_keyword_set", "in_uniprot_topology_set"])
        keyword, topology = set(ctx.pool), set(ctx.pool_topology)
        for g in p["universe"]:
            w.writerow([g, ctx.ids[g], p["count"][g], int(g in p["known"]), int(g in p["sets_raw"]["chembl"]),
                        int(g in keyword), int(g in topology)])

    ot = PROC / "open_targets_check.json"
    if ot.exists():
        check = json.loads(ot.read_text())
        results["open_targets_check"] = {
            "checked": check["checked"], "control_antibody_targets": check["control"]["antibody_targets"],
            **{m: {k: v for k, v in check[m].items() if k != "drugs"} for m in ("adc", "bispecific") if m in check}}
    missing = PROC / "missing_targets_checked.tsv"
    if missing.exists():
        with missing.open() as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        results["missing_targets"] = {
            g: {"code": next(r["code"] for r in rows if r["symbol"] == g),
                "trials": sum(r["symbol"] == g for r in rows),
                "first_registered": min(r["registered"] for r in rows if r["symbol"] == g),
                "trials_naming_the_target": sum(r["symbol"] == g and bool(r["target_named_as"]) for r in rows),
                "trials_calling_it_an_adc": sum(r["symbol"] == g and r["record_says_adc"] == "1" for r in rows)}
            for g in sorted({r["symbol"] for r in rows})}
    for mod in MODALITIES:
        summary = PROC / f"{mod}_labels_summary.json"
        if mod in results and summary.exists():
            s = json.loads(summary.read_text())
            keep = ("names_harvested", "distinct_drugs", "chembl_status", "text_rule_validation",
                    "closest_distinct_pair", "trials_searched", "genes_named_once_or_more", "min_trials",
                    "recovery")
            results[mod]["labels"] = {k: s[k] for k in keep if k in s}
            if "spellings_merged" in s:
                results[mod]["labels"]["spellings_merged"] = len(s["spellings_merged"])
    (RESULTS / "results.json").write_text(json.dumps(results, indent=1))
    write_page_data(p, by_gene, results)

    def sha(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()[:16] if path.exists() else None
    release = (PROC / "uniprot_release.txt").read_text().strip() if (PROC / "uniprot_release.txt").exists() else ""
    prov = {"results_dated": results["generated"], "uniprot_release": release,
            "universe_pmids_sha256": sha(RAW / "universe_pmids.json.gz"),
            "gene_info_sha256": sha(RAW / "gene_info.gz"),
            "pmid_calendar": {str(int(y)): int(v) for y, v in zip(*ctx.calendar)}}
    (PROC / "provenance.json").write_text(json.dumps(prov, indent=1))
    report(results)


def report(results: dict) -> None:
    for mod in MODALITIES:
        if mod not in results:
            continue
        r = results[mod]
        print(f"\n== {mod} ==  universe {r['universe']:,}  background {r['background']:,}  "
              f"background median {r['background_median_records']:.0f}")
        for k, s in r["label_sets"].items():
            print(f"  {k:24s} n={s['n']:>3}  ROC-AUC {s['roc_auc']:.3f} [{s['ci95'][0]:.3f}, {s['ci95'][1]:.3f}]"
                  f"  PR-AUC {s['pr_auc']:.3f} ({s['pr_lift']}x)  median {s['median_records']:.0f}")
        for key in ("curation", "drugs", "attention_matched", "second_surface_definition",
                    "before_first_trial", "forecast", "by_trial_support"):
            if key in r:
                print(f"  {key}: {r[key]}")
    if results.get("biology_signals"):
        print("\n== biology signals ==", results["biology_signals"]["label_sets"])
        for s in results["biology_signals"]["signals"]:
            print(f"  {s['label_set'][:14]:14s} {s['label']:36s} cover {s['coverage']:.2f}  rho {s['spearman_with_attention']:+.2f}"
                  f"  raw {s['roc_auc']:.3f}  matched {s['matched_auc']:.3f} [{s['matched_ci95'][0]:.2f}, {s['matched_ci95'][1]:.2f}]"
                  f"  p {s['p_above_random']:.4f}  holm {s.get('p_holm', float('nan')):.3f}"
                  f"  on mined {s['matched_auc_on_text_mined_count']:.3f}  on both {s['matched_auc_on_both']:.3f}")
        for name, f in results["biology_signals"]["forward"].items():
            print(f"  forward {name}: n {f['n']}, matched {f['positives_matched']}, null 95th {f['null_95th_percentile']}")
            for s in f["signals"]:
                print(f"      {s['label']:36s} raw {s['roc_auc']:.3f}  matched {s['matched_auc']:.3f} "
                      f"[{s['matched_ci95'][0]:.2f}, {s['matched_ci95'][1]:.2f}]  holm {s['p_holm']:.3f}")
        print("  second attention measure:", results["second_attention_measure"])
    print("\n== bispecific threshold sweep ==")
    for row in results["bispecific_threshold_sweep"]:
        print("  ", row)
    print("\n== shortlists ==", results["shortlists"] or "none supplied")


if __name__ == "__main__":
    main()
