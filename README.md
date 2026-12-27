# Biology or citations?

Methods that prioritise antibody-drug conjugate (ADC) targets are usually judged on how well they recover the targets already in the clinic. This repository runs that benchmark with the biology removed: it ranks 4,112 human cell-surface genes by one number, the count of PubMed records linked to each gene, and asks how much of the benchmark that satisfies. The answer is most of it. It then builds a fairer version of the benchmark, shows what that version rewards, and gives you one command to run it on a list of your own.

**Live demo:** https://alinejad-a.github.io/adc-label-audit/

Built by Alireza Alinejad. Companion to [virtual-adc-demo](https://github.com/alinejad-a/virtual-adc-demo), a published ADC transport model run on real cell positions.

This is an audit of an evaluation metric. No ranking method was run here, and nothing in this repository is a claim about which genes make good ADC targets.

![Attention alone recovers known ADC targets](results/attention_bias_adc_targets.png)

## What it demonstrates

| Decision | In this repository |
|---|---|
| Derive the labels, do not recall them | ADC drug names are harvested from ClinicalTrials.gov by payload suffix and mapped to targets through ChEMBL. A second label set is read from trial text alone. A hand-assembled list is kept only as a comparison. |
| Remove the biology and see what is left | The only ranking feature is the number of PubMed records NCBI links to a gene. |
| Ask whether the attention came first | Publications are counted up to each target's first registered trial, and a frozen literature is scored on the targets that came later. |
| Offer a fix | An attention-matched AUC on which a citation-only ranking scores exactly 0.5. |
| Test the fix where it was not tuned | Seventeen simple signals scored across three drug classes, split into blood and solid tumours, tested forward in time and against a negative control, with intervals and a correction for the number of signals tested. |
| Make it usable | `python src/score_list.py my_genes.txt` checks any gene list against attention, offline. The live page does the same in the browser. |
| Make it checkable | 35 unit tests, pinned versions, one command, and a frozen snapshot of every downloaded input. |

## Results in short

**Attention alone recovers the benchmark.** Ranking the surfaceome by publication count gives ROC-AUC 0.890 (0.850 to 0.925) on the 24 targets derived by rule, and 0.808 on 54 assembled by hand. The hand list scores lower because it reaches further into newer, less-studied targets, which the curated databases have not caught up with: ChEMBL has no target for 11 of 42 ADCs, and Open Targets recovers 0 of them.

**It is not an artefact of one label recipe or one drug class.**

| Labels | Targets | ROC-AUC, citations alone | 95% interval | Median percentile at first trial |
|---|---|---|---|---|
| ADC, rule-built from ChEMBL and trial text | 27 | 0.886 | 0.849 to 0.920 | 82 |
| ADC, read from trial text alone | 36 | 0.851 | 0.803 to 0.892 | 84 |
| Bispecific antibodies | 17 | 0.880 | 0.813 to 0.932 | 89 |
| CAR-T cell therapies | 56 | 0.816 | 0.769 to 0.861 | 86 |

For ADCs the percentile is taken over all 56 dated known targets, rule-built and hand-assembled.

**The attention was there before the trials.** At its first registered ADC trial the median target already sat at the 82nd percentile of the surfaceome for publications. Freeze the literature in 2010 and it still forecasts the 48 targets first tried afterwards at ROC-AUC 0.745.

**Hold attention fixed and the picture changes.** Compare each known target only with the ten background genes just below it in publication count and the ten just above. A citation-only ranking then scores exactly 0.500. On that attention-matched AUC, generic cancer evidence (somatic mutation, genetic association, animal models, pathways) cannot be told from a random score on any label set. Tissue-restricted expression goes the other way: invisible on the raw benchmark (0.50 and 0.46), it scores 0.65 and 0.67 once attention is matched.

**That finding replicates.** On the first label set it was a hint: 14 biology signals were tested on 25 matched targets, and after correcting for that only one tissue measure passes. On every other label set at least three of the four tissue measures pass, including two computed from a different expression dataset (GTEx) and including CAR-T targets with every ADC target removed.

| Signal | ADC, rule-built (25) | ADC, from trial text (33) | Bispecific (14) | CAR-T (52) | CAR-T, no ADC targets (30) |
|---|---|---|---|---|---|
| Normal-tissue specificity | 0.65 | **0.67** | **0.73** | **0.73** | **0.74** |
| Normal-tissue restriction | **0.67** | **0.68** | **0.79** | **0.71** | **0.70** |
| Normal-tissue specificity (GTEx) | 0.66 | **0.67** | **0.76** | **0.73** | **0.73** |
| Normal-tissue restriction (GTEx) | 0.62 | 0.63 | **0.77** | **0.70** | **0.71** |
| Somatic mutation evidence | 0.54 | 0.57 | 0.53 | 0.52 | 0.53 |
| Genetic association | 0.45 | 0.49 | 0.61 | 0.48 | 0.49 |
| Animal model evidence | 0.48 | 0.47 | 0.39 | 0.46 | 0.50 |
| Pathway evidence | 0.50 | 0.50 | 0.55 | 0.49 | 0.50 |

Attention-matched AUC; bold passes a Holm correction across the 14 biology signals in its column. The number after each label set is the count of matched targets. Only the four tissue measures and the four kinds of cancer evidence are shown; [METHODS.md](METHODS.md) has all 14.

**It survives three harder tests, and one of them narrows the claim.** It is not a blood-cancer artefact: on the 57 solid-tumour targets, sorted by rule from each target's own trials, the tissue measures score 0.64 to 0.70. It holds forward in time: with publication counts frozen at 2015, they score 0.65 to 0.67 on the 56 targets first tried later. But it is not specific to these drugs: on 298 surface proteins with an approved small-molecule drug and no antibody in the clinic they score 0.70 to 0.73. Tissue restriction marks drugged surface proteins in general.

**What is specific is the tumour side.** Protein abundance in tumour against matched normal tissue (CPTAC proteomes, the only measured tumour-against-normal contrast here) scores 0.71 on solid-tumour targets and 0.76 on solid-tumour ADC targets, both passing, and 0.27 on the control. Merely being detected in those proteomes scores 0.53.

**Two published shortlists survive the fairer test.** Kathad et al. (2024) shortlist 82 targets and Razzaghdoust et al. (2021) validate 23; both cite the known targets on their lists as validation. Their lists hold 8 and 7 known targets where attention alone would give 1.9 and 0.4. The 82 most-cited surface genes also hold 8 known targets, and for them that is what attention predicts.

Every number, table and caveat is in [METHODS.md](METHODS.md).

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

It needs no network and no download: it reads `data/processed/universe.tsv`, which ships with the repository. Each listed gene is swapped for one drawn from its twenty nearest neighbours in publication count, 10,000 times. If your method's recall of known targets is no better than the swapped lists', the recall is not evidence that the method uses biology.

## Run it

```bash
pip install -r requirements.txt
python src/run_all.py        # every step, in order
pytest                       # 35 tests, no network needed
```

The first run downloads NCBI `gene2pubmed` (about 300 MB) and makes a few thousand API requests; allow fifteen minutes. To rebuild the published numbers exactly, download `snapshot.tar.gz` from the Releases page into the repository root and run `python src/snapshot.py restore` first. All results land in `results/results.json`, the source of every number here and on the live page.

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
| `src/run_audit.py` | every analysis, the figures, `results.json`, the page data |
| `src/run_all.py`, `src/snapshot.py` | run everything; freeze or restore the downloaded inputs |
| `tests/` | unit tests for the metrics, the text rules and the list checker |
| `data/curated/` | the 54 hand-assembled targets, four company codes, and published shortlists to score |
| `data/processed/` | label tables, drug tables, signal tables, the gene universe |
| `results/results.json` | every reported number |
| `docs/` | the live page |

## Data

NCBI `gene2pubmed` and `gene_info` (public domain). UniProtKB release 2026_04 (CC BY 4.0). ClinicalTrials.gov API v2. ChEMBL web services (CC BY-SA 3.0). Open Targets Platform (CC0 1.0). GTEx Analysis V8, from the GTEx Portal. Human Protein Atlas version 26 (CC BY-SA 4.0): the per-gene table, the CPTAC tumour proteome comparison and the tumour staining table. Supplements of Kathad et al. 2024 and Razzaghdoust et al. 2021 (both CC BY 4.0).

## Licence

MIT for the code. The processed tables derive from the sources above and keep their terms.
