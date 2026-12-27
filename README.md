# Biology or citations? An audit of the ADC target benchmark

[![tests](https://github.com/alinejad-a/adc-label-audit/actions/workflows/tests.yml/badge.svg)](https://github.com/alinejad-a/adc-label-audit/actions/workflows/tests.yml)
[![python 3.13](https://img.shields.io/badge/python-3.13-blue.svg)](requirements.txt)
[![licence MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)

Methods that prioritise antibody-drug conjugate (ADC) targets are usually judged on how many of the targets already in the clinic they recover. This repository runs that benchmark with the biology removed. It ranks 4,112 human cell-surface genes by one number, the count of PubMed records linked to each gene, and that alone reaches ROC-AUC 0.890. It then builds a fairer version of the benchmark, shows what that version rewards, and gives you one command to run it on a gene list of your own.

**Live demo:** https://alinejad-a.github.io/adc-label-audit/

[![Biology or citations? Citation count alone scores 0.89 on the standard benchmark and 0.50 once attention is held fixed.](docs/preview.png)](https://alinejad-a.github.io/adc-label-audit/)

Built by Alireza Alinejad. Companion to [virtual-adc-demo](https://github.com/alinejad-a/virtual-adc-demo), a published ADC transport model run on real cell positions.

This is an audit of an evaluation metric. No ranking method was run here, and nothing in this repository is a claim about which genes make good ADC targets.

## What it demonstrates

| Decision | In this repository |
|---|---|
| Derive the labels, do not recall them | ADC drug names are harvested from ClinicalTrials.gov by payload suffix and mapped to targets through ChEMBL. A second label set is read from trial text alone. A hand-assembled list is kept only as a comparison. |
| Remove the biology and see what is left | The only ranking feature is the number of PubMed records NCBI links to a gene. |
| Ask whether the attention came first | Publications are counted up to each target's first registered trial, and a frozen literature is scored on the targets that came later. |
| Offer a fix | An attention-matched AUC on which a citation-only ranking scores exactly 0.5. |
| Test the fix where it was not tuned | Seventeen simple signals scored across three drug classes, split into blood and solid tumours, tested forward in time and against a negative control, with intervals and a correction for the number of signals tested. |
| Make it usable | `python src/score_list.py my_genes.txt` checks any gene list against attention, offline. The live demo runs the same check, and the matched metric itself, in the browser. |
| Make it checkable | 39 unit tests run on every push, pinned versions, one command, and a frozen snapshot of every downloaded input that rebuilds the numbers exactly. |

## Results in short

| Question | Answer |
|---|---|
| How far does counting papers get? | ROC-AUC **0.890** (0.850 to 0.925) on the 24 ADC targets derived by rule. |
| Is that one label set? | No. Seven label sets across three drug classes score **0.81 to 0.89**. The hand-assembled list scores lowest because curated databases drop the newest, least-studied targets: ChEMBL has no target for 11 of 42 ADCs. |
| Did the papers come before the trials? | Yes. At its first registered ADC trial the median target already sat at the **82nd percentile** for publications. The literature frozen in 2010 still forecasts the 48 targets first tried afterwards at ROC-AUC 0.745. |
| What does a fairer test reward? | Compare each target only with equally studied genes, and a citation-only ranking scores exactly **0.500**. Generic cancer evidence falls to chance (0.45 to 0.54). Tissue-restricted expression, invisible on the raw benchmark (0.50 and 0.46), scores 0.65 and 0.67. |
| Is that specific to ADC targets? | No. Small-molecule drug targets show it as strongly (0.70 to 0.73). What is specific is the tumour side: protein raised in tumour over matched normal scores **0.71** on solid-tumour targets and **0.27** on the control. |
| Do published shortlists survive it? | The two checked here do: 8 and 7 known targets where attention alone would give 1.9 and 0.4. |

<p align="center">
  <img src="results/biology_signals_tests.png" width="760" alt="Attention-matched AUC of fourteen biology signals on four tests: solid tumours, blood cancers, targets new from 2015, and small-molecule drug targets as a control. The four normal-tissue measures pass on all four. Tumour over matched normal passes on solid tumours and scores 0.27 on the control.">
</p>

*Attention-matched AUC of each biology signal on three harder tests and a control. Filled points pass a Holm correction across the 14 signals in their panel. The four tissue measures pass everywhere, the control included. Tumour over matched normal passes on solid tumours and falls to 0.27 on the control.*

**The fairer test.** Each known target is compared only with the ten background genes just below it in publication count and the ten just above. A score that is nothing but attention wins every comparison below and loses every one above, so it lands on 0.5; whatever a signal reaches beyond that is not explained by publication count.

**How far the tissue result replicates.** On the first label set it was a hint: 14 biology signals were tested on 25 matched targets, and after correcting for that only one tissue measure passes. On each of the four other label sets (ADC targets read from trial text, bispecific, CAR-T, and CAR-T with every ADC target removed) at least three of the four pass, in two independent expression datasets. All four pass on the 57 solid-tumour targets (0.64 to 0.70) and on the 56 targets first tried after publication counts were frozen at 2015 (0.65 to 0.67). The smallest subsets are weaker, and [METHODS.md](METHODS.md) reports them.

**What the tumour result rests on.** CPTAC proteomes are the only measured tumour-against-normal contrast here. Merely being detected in them scores 0.53, so it is not a detection effect, but it is one dataset and it was the last signal added.

The [live demo](https://alinejad-a.github.io/adc-label-audit/) shows all 14 signals on eleven tests. Every number, table and caveat is in [METHODS.md](METHODS.md).

## Check your own list

```bash
python src/score_list.py my_genes.txt      # one gene symbol per line
```

```
known ADC targets in the list  8  (CD276, EGFR, ERBB2, MSLN, MUC16, NCAM1, NECTIN4, SLC39A6)
expected if picked at random   0.9
expected from attention alone  1.7  (95th percentile 4)
swapped lists doing as well    0 in 10,000
```

It needs no network and no download: it reads `data/processed/universe.tsv`, which ships with the repository. Each listed gene is swapped for one drawn from its twenty nearest neighbours in publication count, 10,000 times. If your method's recall of known targets is no better than the swapped lists', the recall is not evidence that the method uses biology. The output above is the Kathad et al. shortlist, which passes.

## Run it

```bash
pip install -r requirements.txt
python src/run_all.py        # every step, in order
pytest                       # 39 tests, no network needed
```

The first run downloads NCBI `gene2pubmed` (about 300 MB) and makes a few thousand API requests; allow fifteen minutes. The sources drift, so a fresh run can differ from the published numbers by a few counts. Rebuilding them exactly needs the frozen snapshot of the downloaded inputs, `snapshot.tar.gz` (38 MB), which is too large to upload to the repository through the browser: it is attached to the repository's release when there is one, and otherwise available on request. Put it in the repository root and run `python src/snapshot.py restore` first. All results land in `results/results.json`, the source of every number here and on the live demo.

## What is borrowed and what is new

Borrowed: the idea of auditing target-prioritisation labels for literature bias. Pentyala (2026, preprint, [doi:10.20944/preprints202611.0748.v1](https://doi.org/10.20944/preprints202611.0748.v1)) did this for CAR-T targets and found that publication counts alone reach ROC-AUC 0.93.

The habit being audited: validating a target list by the known targets on it, as in Kathad et al. 2024 ([doi:10.1371/journal.pone.0308604](https://doi.org/10.1371/journal.pone.0308604)) and Razzaghdoust et al. 2021 ([doi:10.1155/2021/2670573](https://doi.org/10.1155/2021/2670573)). Both lists are scored here from their supplements, and both pass.

New here: the audit for ADC targets with labels derived by rule; the observation that curated sources lose the newest drugs and with them the less-studied targets; the dated analysis and the forecast; the attention-matched metric; the finding that generic cancer evidence does not survive it, that tissue restriction does but is shared with small-molecule drug targets, and that tumour-over-normal protein abundance is what marks solid-tumour antibody targets; and a check anyone can run on their own list.

## Limits

- **Attention is not shown to be a bias.** A gene may be well studied because it is a good target. The claim is narrower: a method can score well on this benchmark without using biology, so recall of known targets cannot by itself show that a method models ADC biology.
- **No ranking method was run.** Seventeen signals are ingredients of such methods, and two published lists were checked against attention, not reproduced.
- **Tissue restriction is not an ADC signal.** It is as strong on small-molecule drug targets.
- **The tumour-against-normal result rests on one dataset.** CPTAC covers eleven solid cancer types and 60% of the genes, it was the last signal added, and a gene it cannot score ranks last.
- **The replications are not independent.** Label sets share genes; only the CAR-T set with ADC targets removed shares none with the first.
- **The label sets are incomplete.** One published shortlist names four clinical targets none of my routes finds. Each was tried under a company code only, and two of the four records never name the target.
- **Small numbers, upper-bound dates, an unlabelled background, sources that drift.** See [METHODS.md](METHODS.md#limits).

## Files

| Path | Contents |
|---|---|
| `src/score_list.py` | check any gene list against attention, offline |
| `src/common.py` | cached downloads, gene aliases, AUC, bootstrap, attention matching, the list check |
| `src/build_labels.py` | drug harvest, ChEMBL mapping, text rules, code-name dating, CAR-T and text-only ADC targets |
| `src/classify_indications.py` | sorts every target into blood-cancer or solid-tumour from its own trials |
| `src/fetch_biology_signals.py`, `fetch_gtex.py`, `build_hpa_signals.py`, `build_hpa_cancer_signals.py` | per-gene signals from Open Targets, GTEx and the Human Protein Atlas |
| `src/check_missing_targets.py` | checks four clinical targets no route finds against the registry |
| `src/open_targets_check.py` | Open Targets lookup for the drugs ChEMBL leaves without a target |
| `src/run_audit.py` | every analysis, the figures, `results.json`, the data behind the live demo |
| `src/run_all.py`, `src/snapshot.py` | run everything; freeze or restore the downloaded inputs |
| `tests/` | unit tests for the metrics, the text rules, the list checker and the live demo's data |
| `data/curated/` | the 54 hand-assembled targets, four company codes, and published shortlists to score |
| `data/processed/` | label tables, drug tables, signal tables, the gene universe |
| `results/` | `results.json`, which holds every reported number, and the figures |
| `docs/` | the live demo, one self-contained page |
| `METHODS.md` | methods, full results and limits |

## Data

NCBI `gene2pubmed` and `gene_info` (public domain). UniProtKB release 2026_04 (CC BY 4.0). ClinicalTrials.gov API v2. ChEMBL web services (CC BY-SA 3.0). Open Targets Platform (CC0 1.0). GTEx Analysis V8, from the GTEx Portal. Human Protein Atlas version 26 (CC BY-SA 4.0): the per-gene table, the CPTAC tumour proteome comparison and the tumour staining table. Supplements of Kathad et al. 2024 and Razzaghdoust et al. 2021 (both CC BY 4.0).

## Cite

Use **Cite this repository** in the sidebar, which reads [`CITATION.cff`](CITATION.cff).

## Licence

MIT for the code. The processed tables derive from the sources above and keep their terms.
