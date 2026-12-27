# Does "recovers known ADC targets" measure biology, or citations?

Methods that prioritise antibody-drug conjugate (ADC) targets are judged on how well they recover
the targets we already know. This repository tests what that benchmark measures, by running it with
the biology removed: one number per gene, the count of PubMed records NCBI links to it, and nothing
else.

Live demo: https://alinejad-a.github.io/adc-label-audit/

Built by Alireza Alinejad. Companion to [virtual-adc-demo](https://github.com/alinejad-a/virtual-adc-demo).

This is an audit of an evaluation metric. No published method was run or scored here, and nothing
below is a claim about which genes make good ADC targets.

## What it demonstrates

| Decision | In this repository |
|---|---|
| Audit the measurement, not the model | the question is not which method ranks targets best, but whether the score everyone reports can be earned without biology |
| Audit your own labels too | the hand-built label set is reported beside the rule-built one, and scores *worse*, which is the finding |
| Prefer a rule to a memory | ADC names follow the WHO INN convention, so the drug list is derived from ClinicalTrials.gov by suffix rather than recalled; the rule found two targets memory had dropped |
| Check whether a second source is a second source | Open Targets was used to repair ChEMBL's gaps, recovered none of them, and turned out to share ChEMBL's upstream |
| Report the step that failed | the planned independent-source test could not be run; what was done instead is labelled a sensitivity analysis, not a result |
| Say what moves the answer | every label set is reported with its interval, and the one hand-curated step is marked as such |
| Pin the inputs | each run writes the UniProt release, file hashes and counts to `data/processed/provenance.json` |

## Results in short

Share of the ranking explained by literature attention alone, against 4,055 other cell-surface genes:

| Label set | How built | n | ROC-AUC | 95% CI |
|---|---|---|---|---|
| v0 | assembled by hand from domain knowledge | 54 | 0.808 | 0.759–0.853 |
| v1 + gap closed | v1 plus 7 targets filled in by hand | 31 | 0.859 | 0.811–0.900 |
| v1 | ClinicalTrials.gov → ChEMBL, by rule | 24 | 0.890 | 0.849–0.925 |

**The more the label set depends on automated curation, the stronger the effect.** That ordering is
the result, and it runs opposite to the expectation that a reproducible pipeline gives cleaner labels.

The mechanism is visible in the data. ChEMBL has no annotated antibody target for the newest ADCs,
so a rule-based pipeline silently drops them, and those are the least-studied genes. Median linked
PubMed records: **428** for targets curation found, **200** for those it missed, **55** for the rest
of the surfaceome. Putting the missing seven back by hand moves the figure from 0.890 to 0.859, in
the predicted direction.

![Three panels showing the attention bias and its mechanism](results/attention_bias_adc_targets.png)

Open Targets recovered none of the eleven. It holds the drug records — ifinatamab deruxtecan is
there, correctly typed as a Phase 3 antibody-drug conjugate — with `mechanismsOfAction: null`. Its
drug records are a subset of ChEMBL's drugbase, so the two resources most people would cross-check
against each other fail on the same molecules.

ClinicalTrials.gov does not normalise intervention names. Five of 47 harvested names are registrant
misspellings (`disitamb vedotin`, `trastuzmab deruxtecan` and others); collapsing at edit ratio
≥ 0.90 leaves 43 distinct drugs. The fifth survives only because the drug it misspells is itself
unmapped, so duplicate entities and curation gaps interact.

## Run it

```
pip install -r requirements.txt
python src/build_labels.py   # ClinicalTrials.gov + ChEMBL -> label set v1
python src/run_pilot.py      # attention test, intervals, figure
```

`build_labels.py` queries ClinicalTrials.gov for 14 ADC payload suffixes and maps each drug through
ChEMBL's mechanism table. `run_pilot.py` downloads NCBI `gene2pubmed` and `gene_info`, queries
UniProt for the cell-membrane proteome, and writes `results/` and `data/processed/provenance.json`.
Needs network access to `clinicaltrials.gov`, `www.ebi.ac.uk`, `ftp.ncbi.nlm.nih.gov` and
`rest.uniprot.org`. The 283 MB `gene2pubmed.gz` is cached in `data/raw/` and not committed.

The Open Targets recovery step is not yet scripted; its result is stored in
`data/processed/opentargets_recovery.json`.

## Checks

| Check | Result |
|---|---|
| Standalone script reproduces the interactive session's numbers | ROC-AUC 0.808 both runs |
| Bootstrap interval, 2,000 resamples | 0.849–0.925 (v1), 0.759–0.853 (v0) |
| Candidate pool stability across runs | 4,112 vs 4,108 genes; AUC unchanged to three decimals |
| Known ADC targets present in the candidate pool | 46 of 54 by UniProt keyword; the other 8 added explicitly |
| Closing the curation gap by hand | 0.890 → 0.859, the predicted direction |
| Open Targets as an independent target source | recovered 0 of 11; drug records subset ChEMBL's |
| Misspelling collapse at edit ratio ≥ 0.90 | 47 harvested names → 43 distinct drugs |
| Sanity of the attention measure | TP53 20,413, ERBB2 17,050, EGFR 20,322 linked records |

## What is borrowed and what is new

Borrowed: the question. A CAR-T label audit reported publication counts alone reaching ROC-AUC 0.93
for CAR-T targets ([Pentyala 2026](https://doi.org/10.20944/preprints202611.0748.v1), preprint,
not peer reviewed), and noted that evidence features may track how widely a gene has been studied.

New: the ADC-specific measurement; the rule-based label pipeline from trial names; the finding that
the rule-built label set is *more* attention-biased than the hand-built one, with curation lag as the
mechanism; and the observation that Open Targets is not an independent check on ChEMBL.

## Limits

- **Attention and target status are confounded, and this design cannot separate them.** A gene may be
  well studied because it is a good target. The claim is narrower: a method can post a strong recall
  score without using biology, so recall against known targets cannot by itself show that a method
  models ADC biology.
- **The three AUCs are not independent.** 22 of the 24 v1 genes are also in v0. The intervals are not
  significance tests between rows; the ordering and the mechanism are the claim.
- **The gap-closing step is hand-curated on purpose.** Those 7 targets come from domain knowledge,
  which is the thing being audited. It shows direction, not magnitude, and its interval overlaps v1.
- **n is small.** 24 to 57 positives against about 4,055 background genes.
- **Negatives are unlabelled, not confirmed non-targets**, so precision figures are conservative.
- **`gene2pubmed` is itself curated**, so it measures curation effort as well as publication volume.
- **The surfaceome definition is imperfect.** UniProt keyword KW-1003 misses eight known ADC targets
  including TROP2, tissue factor, MET, B7-H3 and DLL3, added back explicitly. A union of three GO
  cell-surface terms was worse, covering 29 of 54.
- **The planned independent-source test was not run.** ADCdb was unreachable from the environment
  this was built in, and openFDA carries only approved products while most of the eleven missing
  drugs are investigational.
- **No pharmacologist or statistician has reviewed this.**

## Files

- `src/build_labels.py`: harvests ADC generic names from ClinicalTrials.gov by payload suffix and
  maps them to antibody targets through ChEMBL, excluding payload targets.
- `src/run_pilot.py`: builds the candidate pool and the attention measure, computes ROC-AUC, PR-AUC
  and bootstrap intervals, writes the figure and the provenance stamp.
- `docs/`: the page (`index.html`, data inlined) and its copy of the figure. Served by GitHub Pages.
- `data/processed/adc_targets_v0.tsv`: the hand-assembled label set, with an example ADC per target.
- `data/processed/adc_drug_target_map.json`: drug → ChEMBL → target records, and the unmapped drugs
  with the reason each failed.
- `data/processed/opentargets_recovery.json`: the Open Targets attempt and its null result.
- `data/processed/name_dedup.json`: which trial names collapse onto which resolved drug.
- `data/processed/universe.tsv`: every candidate gene with its PubMed count and label.
- `data/processed/provenance.json`: UniProt release, input file hashes and sizes, resulting counts.
- `results/attention_bias_adc_targets.png`: the three-panel figure.

## Data

- NCBI `gene2pubmed` and `Homo_sapiens.gene_info`, downloaded 27 December 2026. Public domain;
  see the [NCBI data policies](https://www.ncbi.nlm.nih.gov/home/about/policies/).
- UniProtKB release 2026_04 (4 November 2026), reviewed human entries with keyword KW-1003
  (Cell membrane). CC BY 4.0.
- ClinicalTrials.gov API v2, intervention search over 14 ADC payload suffixes, accessed
  27 December 2026. See their [terms](https://clinicaltrials.gov/about-site/terms-conditions).
- ChEMBL web services, molecule and mechanism endpoints, accessed 27 December 2026.
  [CC BY-SA 3.0](https://chembl.github.io/chembl-licensing/).
- Open Targets Platform GraphQL API, accessed 27 December 2026.
  [CC0 1.0](https://platform-docs.opentargets.org/licence).

No raw downloads are committed. `data/processed/` holds derived values only: per-gene publication
counts, label assignments and the drug-to-target map.

## Licence

The code and the page are under the MIT licence, see `LICENSE`. The derived values in
`data/processed/` are computed from the sources above and keep their terms, CC BY-SA 3.0 where they
derive from ChEMBL. Cite the sources, not this repository, for the underlying data.
