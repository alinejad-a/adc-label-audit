#!/usr/bin/env python3
"""Attention-bias audit of ADC target labels.

Tests whether literature attention alone, with no biological features,
separates known ADC targets from the cell-surface background.

Usage:  python src/run_pilot.py
Needs:  matplotlib, numpy; network access to ftp.ncbi.nlm.nih.gov and
        rest.uniprot.org.
"""
from __future__ import annotations

import gzip
import re
import time
import urllib.request
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / "data" / "raw"
PROC = ROOT / "data" / "processed"
RESULTS = ROOT / "results"
for d in (RAW, PROC, RESULTS):
    d.mkdir(parents=True, exist_ok=True)

UA = {"User-Agent": "adc-label-audit/0.1 (research pilot)"}
GENE2PUBMED = "https://ftp.ncbi.nlm.nih.gov/gene/DATA/gene2pubmed.gz"
GENE_INFO = ("https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/"
             "Homo_sapiens.gene_info.gz")
UNIPROT = ("https://rest.uniprot.org/uniprotkb/search?"
           "query=organism_id:9606+AND+reviewed:true+AND+keyword:KW-1003"
           "&fields=gene_primary&format=tsv&size=500")
HUMAN_TAXID = "9606"

# ADC targets, v0. Hand-assembled; see README weakness 1.
APPROVED = {
    "ERBB2": "trastuzumab emtansine / deruxtecan",
    "TACSTD2": "sacituzumab govitecan", "NECTIN4": "enfortumab vedotin",
    "TNFRSF17": "belantamab mafodotin", "CD19": "loncastuximab tesirine",
    "CD22": "inotuzumab ozogamicin", "TNFRSF8": "brentuximab vedotin",
    "CD33": "gemtuzumab ozogamicin", "CD79B": "polatuzumab vedotin",
    "FOLR1": "mirvetuximab soravtansine", "F3": "tisotumab vedotin",
}
CLINICAL = {
    "MET": "telisotuzumab vedotin", "CD276": "ifinatamab deruxtecan",
    "ERBB3": "patritumab deruxtecan", "CEACAM5": "tusamitamab ravtansine",
    "DLL3": "rovalpituzumab tesirine", "MSLN": "anetumab ravtansine",
    "SLC34A2": "upifitamab rilsodotin", "SLC39A6": "ladiratuzumab vedotin",
    "CLDN18": "CMG901", "CDH6": "raludotatug deruxtecan",
    "ITGB6": "sigvotatug vedotin", "PTK7": "cofetuzumab pelidotin",
    "GUCY2C": "indusatumab vedotin", "SEZ6": "ABBV-011",
    "AXL": "enapotamab vedotin", "EGFR": "depatuxizumab mafodotin",
    "GPNMB": "glembatumumab vedotin", "FOLH1": "PSMA ADC",
    "STEAP1": "vandortuzumab vedotin", "ROR1": "zilovertamab vedotin",
    "CD70": "vorsetuzumab mafodotin", "CD74": "milatuzumab doxorubicin",
    "CD37": "naratuximab emtansine", "SDC1": "indatuximab ravtansine",
    "LY6E": "DLYE5953A", "ENPP3": "AGS-16C3F", "MUC16": "sofituzumab vedotin",
    "SLITRK6": "sirtratumab vedotin", "NOTCH3": "PF-06650808",
    "EFNA4": "PF-06647263", "FGFR2": "aprutumab ixadotin", "IGF1R": "W0101",
    "CDH3": "PCA062", "LRRC15": "samrotamab vedotin", "TPBG": "PF-06263507",
    "CLDN6": "TORL-1-23", "ADAM9": "IMGC936", "VTCN1": "felmetatug vedotin",
    "HAVCR1": "CDX-014", "LY75": "MEN1309", "IL2RA": "camidanlumab tesirine",
    "LAMP1": "SAR428926", "GPC3": "GPC3 ADC",
}


def fetch(url: str, timeout: int = 180) -> bytes:
    with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
        return r.read()


def cached(url: str, name: str) -> bytes:
    path = RAW / name
    if not path.exists():
        path.write_bytes(fetch(url))
    return path.read_bytes()


def publication_counts() -> dict[str, int]:
    """PubMed records NCBI links to each human gene."""
    counts: Counter[str] = Counter()
    with gzip.open(RAW / "gene2pubmed.gz", "rt") as fh:
        next(fh)
        for line in fh:
            tax, gid, _ = line.rstrip("\n").split("\t")
            if tax == HUMAN_TAXID:
                counts[gid] += 1
    return dict(counts)


def symbol_to_geneid() -> dict[str, str]:
    text = gzip.decompress(cached(GENE_INFO, "gene_info.gz")).decode()
    return {p[2]: p[1] for p in (ln.split("\t") for ln in text.splitlines()[1:])}


def surfaceome() -> set[str]:
    """Human reviewed proteins annotated to the cell membrane."""
    genes, url = set(), UNIPROT
    while url:
        with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=90) as r:
            text = r.read().decode()
            link = r.headers.get("Link", "")
        for line in text.splitlines()[1:]:
            if line.strip():
                genes.add(line.split("\t")[-1].strip())
        m = re.search(r'<([^>]+)>;\s*rel="next"', link)
        url = m.group(1) if m else None
        time.sleep(0.2)
    genes.discard("")
    return genes


def roc_auc(pos: np.ndarray, neg: np.ndarray) -> float:
    """Rank-based ROC-AUC with ties averaged."""
    allv = np.concatenate([pos, neg])
    order = allv.argsort()
    ranks = np.empty(len(allv), float)
    ranks[order] = np.arange(1, len(allv) + 1)
    for v in np.unique(allv):
        m = allv == v
        if m.sum() > 1:
            ranks[m] = ranks[m].mean()
    n_p, n_n = len(pos), len(neg)
    return (ranks[:n_p].sum() - n_p * (n_p + 1) / 2) / (n_p * n_n)


def average_precision(pos: np.ndarray, neg: np.ndarray) -> float:
    labels = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
    scores = np.concatenate([pos, neg])
    order = (-scores).argsort(kind="mergesort")
    labels = labels[order]
    tp = np.cumsum(labels)
    precision = tp / np.arange(1, len(labels) + 1)
    return float((precision * labels).sum() / labels.sum())


def roc_curve(pos: np.ndarray, neg: np.ndarray):
    thr = np.unique(np.concatenate([pos, neg]))[::-1]
    tpr = np.array([(pos >= t).mean() for t in thr])
    fpr = np.array([(neg >= t).mean() for t in thr])
    return np.r_[0, fpr, 1], np.r_[0, tpr, 1]


def draw(bg, clin, appr, fpr, tpr, auc, out: Path) -> None:
    plt.rcParams.update({
        "font.size": 11, "axes.labelsize": 11, "axes.titlesize": 11,
        "legend.fontsize": 10, "xtick.labelsize": 9, "ytick.labelsize": 9,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "xtick.direction": "out",
        "ytick.direction": "out", "savefig.dpi": 400, "savefig.bbox": "tight",
    })
    fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.8, 3.7), layout="constrained",
                                   gridspec_kw={"width_ratios": [1.12, 1]})
    groups = [("Other surface\ngenes", bg, "#9E9E9E"),
              ("ADC target,\nclinical", clin, "#4C72B0"),
              ("ADC target,\napproved", appr, "#C44E52")]
    rng = np.random.default_rng(0)
    for i, (_, vals, col) in enumerate(groups):
        y = np.log10(vals + 1)
        if len(y) > 500:
            for b in axa.violinplot([y], positions=[i], widths=0.62,
                                    showextrema=False)["bodies"]:
                b.set_facecolor(col); b.set_alpha(0.45)
                b.set_edgecolor(col); b.set_linewidth(0.8)
        else:
            x = i + np.linspace(-0.20, 0.20, len(y)) + rng.normal(0, 0.012, len(y))
            axa.scatter(x, y, s=12, color=col, alpha=0.75, linewidths=0, zorder=3)
        med = float(np.median(y))
        axa.plot([i - 0.31, i + 0.31], [med, med], color=col, lw=2.4,
                 solid_capstyle="butt", zorder=4)
        axa.annotate(f"{int(np.median(vals)):,}", (i + 0.34, med), ha="left",
                     va="center", color=col, fontsize=9, zorder=5)
    axa.set_xticks(range(3))
    axa.set_xticklabels([g[0] for g in groups])
    axa.set_xlim(-0.55, 2.75)
    axa.set_ylabel("Linked PubMed records")
    axa.set_yticks([0, 1, 2, 3, 4])
    axa.set_yticklabels(["0", "10", "100", "1k", "10k"])
    axa.set_title("Literature attention by label", loc="left")
    axa.margins(y=0.12)
    axa.annotate(f"n = {len(bg):,} / {len(clin)} / {len(appr)} genes; bar = median",
                 (0.5, 0.015), xycoords="axes fraction", ha="center",
                 fontsize=9, color="#6B6B6B")

    axb.plot([0, 1], [0, 1], color="#9E9E9E", lw=0.9, ls="--", zorder=1)
    axb.plot(fpr, tpr, color="#C44E52", lw=2.1, zorder=3)
    axb.set_xlabel("False positive rate")
    axb.set_ylabel("True positive rate")
    axb.set_title("ADC targets recovered\nby attention alone", loc="left")
    axb.annotate(f"ROC-AUC = {auc:.3f}", (0.97, 0.07), xycoords="axes fraction",
                 ha="right", fontsize=9, color="#C44E52")
    axb.annotate("chance", (0.70, 0.56), rotation=37, fontsize=9, color="#6B6B6B")
    axb.set_xlim(-0.02, 1.02)
    axb.set_ylim(-0.02, 1.06)
    for ax, letter in ((axa, "a"), (axb, "b")):
        ax.annotate(letter, (-0.18, 1.02), xycoords="axes fraction",
                    fontweight="bold", fontsize=12)
    fig.savefig(out)


def main() -> None:
    cached(GENE2PUBMED, "gene2pubmed.gz")
    counts = publication_counts()
    sym2id = symbol_to_geneid()

    labels = {**{s: "approved" for s in APPROVED}, **{s: "clinical" for s in CLINICAL}}
    examples = {**APPROVED, **CLINICAL}
    with (PROC / "adc_targets_v0.tsv").open("w") as f:
        f.write("symbol\tlabel_tier\texample_adc\n")
        for s, tier in labels.items():
            f.write(f"{s}\t{tier}\t{examples[s]}\n")

    universe = {g: sym2id[g] for g in surfaceome() if g in sym2id}
    for g in labels:
        if g not in universe and g in sym2id:
            universe[g] = sym2id[g]
    with (PROC / "universe.tsv").open("w") as f:
        f.write("symbol\tentrezgene\tn_pubmed\tlabel_tier\n")
        for g, gid in sorted(universe.items()):
            f.write(f"{g}\t{gid}\t{counts.get(gid, 0)}\t{labels.get(g, '')}\n")

    arr = lambda keep: np.array(
        [counts.get(gid, 0) for g, gid in universe.items() if keep(g)], float)
    bg = arr(lambda g: g not in labels)
    appr = arr(lambda g: labels.get(g) == "approved")
    clin = arr(lambda g: labels.get(g) == "clinical")
    pos = np.concatenate([appr, clin])

    auc = roc_auc(pos, bg)
    ap = average_precision(pos, bg)
    base = len(pos) / (len(pos) + len(bg))

    rng = np.random.default_rng(0)
    boots = np.sort([roc_auc(rng.choice(pos, len(pos)), rng.choice(bg, len(bg)))
                     for _ in range(2000)])

    print(f"universe={len(universe):,}  positives={len(pos)}  background={len(bg):,}")
    print(f"ROC-AUC = {auc:.3f}  95% CI [{boots[49]:.3f}, {boots[1949]:.3f}]")
    print(f"PR-AUC  = {ap:.3f}  (baseline {base:.3f}, lift {ap / base:.1f}x)")
    for name, vals in (("approved", appr), ("clinical", clin)):
        print(f"  {name:9s} n={len(vals):2d}  ROC-AUC={roc_auc(vals, bg):.3f}")
    print(f"median linked records: targets={np.median(pos):,.0f}  "
          f"background={np.median(bg):,.0f}")

    fpr, tpr = roc_curve(pos, bg)
    out = RESULTS / "attention_bias_adc_targets.png"
    draw(bg, clin, appr, fpr, tpr, auc, out)
    print(f"figure -> {out}")


if __name__ == "__main__":
    main()
