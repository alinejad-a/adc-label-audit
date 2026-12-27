# Methods, full results and limits

Everything the [README](README.md) summarises, in full. Every number below is read from `results/results.json`, which `src/run_audit.py` writes.

## Labels

**Gene pool.** UniProt reviewed human entries with the keyword "Cell membrane" (KW-1003), plus any known target that keyword misses: 4,112 genes, 4,055 of them background with a median of 55 linked records. A second definition, an annotated extracellular domain or GPI anchor, gives 3,119 genes, 2,473 shared.

**ADC targets by rule.** ADC generic names follow the WHO INN convention, antibody stem plus payload suffix. A ClinicalTrials.gov search over 14 payload suffixes returns 47 names, 42 distinct drugs once registrant misspellings are collapsed. ChEMBL's mechanism table maps 31 of them to an antibody target, payload targets excluded: 24 genes. For drugs ChEMBL leaves without a target, a rule reads the target from the wording of the drug's own trials; where the rule and ChEMBL both speak they agree on 16 ADCs and disagree on 0, and the rule declines to call 15. It adds 3 genes.

**ADC targets from trial text alone.** No drug list and no database: every trial record that mentions an ADC (4,605 records) is read for the gene the ADC is aimed at, as in "TROP2 ADC" or "an antibody-drug conjugate targeting CDH6". A gene counts when 2 or more trials name it. The genes it may name are every gene in either surface definition, so no list of known targets shapes it. Result: 36 genes. It finds 18 of the 24 ChEMBL-derived targets and 31 of the 54 hand-list targets, and adds four no other list has (CD274, CD38, CD46, IL3RA). I built this route expecting it to catch drugs known only by a company code and roughly double the positives. It did not.

**Hand list.** 54 targets assembled from memory and reviews before any of the above existed, kept as a comparison. Each was then checked against ClinicalTrials.gov by generic and code name: 53 have a registered trial and 38 are named as the target in its record.

**Bispecifics and CAR-T.** Bispecific drugs are harvested by name and mapped the same way, keeping a name only if at least 5% of its own trials call it bispecific: 33 drugs, 17 tumour-side targets. That threshold was chosen after looking at the candidates, so the result is reported across six thresholds. CAR-T targets are read from trial text (2,771 records, 56 genes named in two or more).

**Attention.** The count of PubMed records NCBI `gene2pubmed` links to a gene. PubMed identifiers are issued in order, so one calibration point per year turns a date into an identifier threshold and gives the count as of any past date. A second measure, Open Targets' text-mined literature occurrences, has rank correlation 0.895 with the first.

## Attention alone, on each label set

| Label set | Targets | ROC-AUC | 95% interval | PR-AUC | Chance |
|---|---|---|---|---|---|
| ADC, rule-built from ChEMBL | 24 | 0.890 | 0.850 to 0.925 | 0.121 | 0.006 |
| ADC, rule-built plus trial-text recoveries | 27 | 0.886 | 0.849 to 0.920 | 0.112 | 0.007 |
| ADC, hand-assembled | 54 | 0.808 | 0.758 to 0.854 | 0.084 | 0.013 |
| ADC, hand-assembled, with a registered trial | 53 | 0.806 | 0.755 to 0.852 | 0.083 | 0.013 |
| ADC, hand-assembled, named in that trial's record | 38 | 0.830 | 0.784 to 0.875 | 0.087 | 0.009 |
| ADC, from trial text alone | 36 | 0.851 | 0.803 to 0.892 | 0.114 | 0.009 |
| ADC, every list together | 61 | 0.824 | 0.780 to 0.867 | 0.108 | 0.015 |
| Bispecific | 17 | 0.880 | 0.813 to 0.932 | 0.171 | 0.004 |
| CAR-T | 56 | 0.816 | 0.769 to 0.861 | 0.113 | 0.014 |

Precision-recall is the stricter view at this class balance: far better than chance and still far from useful, which is the point. A high ROC-AUC here says little.

With the second surface definition the rule-built figure is 0.893; with the second attention measure it is 0.900 (rule-built) and 0.820 (hand). The CAR-T figure is lower than the 0.93 Pentyala reports for a CAR-T benchmark; the gene pool and the labels differ and I have not reproduced that set-up.

## Why the hand list scored lower

The 24 targets ChEMBL annotates have a median of 428 linked records; the 33 known targets it does not have a median of 200. ChEMBL has no target annotation for 9 ADCs and no molecule record for 2 more, 11 of 42 in all. Open Targets gives an antibody target for 0 of those 11 (control: trastuzumab emtansine returns ERBB2). The median first registration year is 2013.5 for mapped ADCs and 2019.8 for unmapped ones. A label set built from curated sources is therefore shifted toward older, better-studied targets, which inflates the benchmark.

## Dates and the forecast

Code names matter for dating: searching company codes as well as generic names moved 21 of 42 ADCs to an earlier first trial. For the 56 targets with a date, the median percentile at first registered trial was 0.818 (mean 0.778; mean today 0.807; mean five years before the trial 0.762). 64% were already in the top quartile.

| Literature frozen at | Targets first tried later | ROC-AUC | 95% interval | Same targets, today's counts |
|---|---|---|---|---|
| 2010 | 48 | 0.745 | 0.694 to 0.796 | 0.792 |
| 2015 | 21 | 0.750 | 0.663 to 0.830 | 0.777 |
| 2020 | 6 | 0.693 | 0.572 to 0.796 | 0.724 |

## The attention-matched AUC

Each known target is compared with the ten background genes just below it in record count, the ten just above, and any that tie with it. The score is the mean share of those comparisons a signal wins. A score that is nothing but record count wins every comparison below, loses every one above and draws the ties, so it lands on exactly 0.500. Targets with fewer than ten background genes on either side are dropped (2 of 27 on the rule-built ADC set).

- **Null.** 10,000 random scores: mean 0.500, SD 0.061, 95th percentile 0.599 on the rule-built ADC set.
- **Interval.** The matched targets are resampled 2,000 times. Rivals are shared between neighbouring targets, so this is conditional on the background.
- **Multiple testing.** The 14 biology signals are one family; p-values against the null are Holm-adjusted within each label set. The family grew from 7 to 11 to 14 as signals were added, and every figure here uses the final family.
- **Two measures at once.** Matching is repeated on the text-mined count, and on the mean of the two ranks. The last is rough: under it record count alone scores 0.43 and the text-mined count 0.56, not 0.50.

## Signals

Ten from the Open Targets Platform, fixed before any was scored (tumour RNA evidence was on the list and had to be dropped, because the platform does not return it for cancer). Seven added later in three rounds, each defined in its own script before it was scored:

- GTEx: Yanai's tau across 54 tissues, and the number of tissues with a median of 10 TPM or more (fewer is better).
- Human Protein Atlas, expression breadth: how widely the gene's RNA is detected across TCGA cancer types (five classes), and that class minus the same class for normal tissues.
- Human Protein Atlas, tumour protein: the largest log2 fold change of tumour against matched normal tissue over the 11 cancer types with CPTAC proteomes; whether the protein was quantified in any of them; and the highest quasi H-score from antibody staining over 20 tumour types.

On the rule-built ADC targets (25 matched):

| Signal | Raw ROC-AUC | Matched AUC | 95% interval | p | Holm p | Matched on text-mined count | Matched on both |
|---|---|---|---|---|---|---|---|
| Normal-tissue specificity | 0.501 | 0.648 | 0.56 to 0.73 | 0.0071 | 0.078 | 0.583 | 0.622 |
| Normal-tissue restriction | 0.459 | 0.671 | 0.58 to 0.76 | 0.0028 | 0.039 | 0.594 | 0.642 |
| Normal-tissue specificity (GTEx) | 0.496 | 0.655 | 0.56 to 0.74 | 0.0053 | 0.064 | 0.567 | 0.608 |
| Normal-tissue restriction (GTEx) | 0.403 | 0.621 | 0.54 to 0.70 | 0.0227 | 0.204 | 0.549 | 0.569 |
| Tumour expression breadth | 0.663 | 0.483 | 0.40 to 0.57 | 0.6065 | 1.000 | 0.527 | 0.509 |
| Tumour minus normal breadth | 0.647 | 0.590 | 0.50 to 0.68 | 0.0670 | 0.536 | 0.604 | 0.615 |
| Tumour over matched normal, protein | 0.796 | 0.662 | 0.55 to 0.77 | 0.0041 | 0.053 | 0.692 | 0.676 |
| Detected in tumour proteomes | 0.668 | 0.541 | 0.48 to 0.58 | 0.2566 | 1.000 | 0.553 | 0.538 |
| Tumour staining level | 0.624 | 0.492 | 0.37 to 0.60 | 0.5578 | 1.000 | 0.500 | 0.487 |
| Antibody accessibility | 0.715 | 0.646 | 0.55 to 0.74 | 0.0076 | 0.078 | 0.627 | 0.612 |
| Somatic mutation evidence | 0.614 | 0.538 | 0.45 to 0.63 | 0.2697 | 1.000 | 0.539 | 0.525 |
| Genetic association | 0.606 | 0.446 | 0.34 to 0.55 | 0.8078 | 1.000 | 0.462 | 0.457 |
| Animal model evidence | 0.629 | 0.480 | 0.37 to 0.59 | 0.6260 | 1.000 | 0.470 | 0.484 |
| Pathway evidence | 0.575 | 0.498 | 0.44 to 0.56 | 0.5143 | 1.000 | 0.495 | 0.488 |
| Cancer literature score | 0.907 | 0.764 | 0.65 to 0.87 | 0.0001 | n/a | 0.748 | 0.737 |
| Text-mined paper count | 0.894 | 0.656 | 0.57 to 0.73 | 0.0051 | n/a | 0.500 | 0.564 |
| Clinical evidence (holds the labels) | 0.926 | 0.858 | 0.78 to 0.92 | 0.0001 | n/a | 0.834 | 0.829 |

The control, Open Targets' clinical evidence, contains the labels and scores 0.858 matched, so the metric can still see a real signal. The text-mined paper count scores 0.656 after matching on record count: matching removes one measure of attention, not attention itself. Tumour breadth falls from 0.66 to 0.48: broadly expressed genes are well studied, and that was the whole of its score.

## Replication across label sets

![Attention-matched AUC of each biology signal on four label sets](results/biology_signals_by_class.png)

| Signal | ADC, rule-built (25) | ADC, from trial text (33) | Bispecific (14) | CAR-T (52) | CAR-T, no ADC targets (30) |
|---|---|---|---|---|---|
| Normal-tissue specificity | 0.65 | **0.67** | **0.73** | **0.73** | **0.74** |
| Normal-tissue restriction | **0.67** | **0.68** | **0.79** | **0.71** | **0.70** |
| Normal-tissue specificity (GTEx) | 0.66 | **0.67** | **0.76** | **0.73** | **0.73** |
| Normal-tissue restriction (GTEx) | 0.62 | 0.63 | **0.77** | **0.70** | **0.71** |
| Tumour expression breadth | 0.48 | 0.47 | 0.34 | 0.43 | 0.42 |
| Tumour minus normal breadth | 0.59 | 0.58 | 0.62 | **0.63** | 0.62 |
| Tumour over matched normal, protein | 0.66 | **0.69** | 0.56 | 0.57 | 0.57 |
| Detected in tumour proteomes | 0.54 | 0.57 | 0.46 | 0.50 | 0.48 |
| Tumour staining level | 0.49 | 0.51 | 0.43 | 0.45 | 0.50 |
| Antibody accessibility | 0.65 | 0.60 | 0.64 | **0.64** | 0.62 |
| Somatic mutation evidence | 0.54 | 0.57 | 0.53 | 0.52 | 0.53 |
| Genetic association | 0.45 | 0.49 | 0.61 | 0.48 | 0.49 |
| Animal model evidence | 0.48 | 0.47 | 0.39 | 0.46 | 0.50 |
| Pathway evidence | 0.50 | 0.50 | 0.55 | 0.49 | 0.50 |

Attention-matched AUC; bold passes the Holm correction in its column; the number after each label set is the count of matched targets. Intervals for the tissue measures on CAR-T targets that are not ADC targets: 0.68 to 0.81, 0.63 to 0.77, 0.65 to 0.81 and 0.64 to 0.78. Matched on both attention measures at once, the two Open Targets tissue measures score 0.62 and 0.64 on rule-built ADC targets and 0.72 and 0.70 on CAR-T targets.

The bispecific set with ADC targets removed has only 7 matched targets, and 1 of the 4 tissue measures passes there; it is in `results.json` and not in the table.

## Three harder tests

![Attention-matched AUC of each biology signal on solid-tumour targets, blood-cancer targets, targets first tried from 2015 and a small-molecule control](results/biology_signals_tests.png)

| Signal | Solid-tumour targets (53) | Blood-cancer targets (25) | First tried from 2015 (56) | First tried from 2020 (21) | Control: small-molecule targets (294) |
|---|---|---|---|---|---|
| Normal-tissue specificity | **0.70** | **0.70** | **0.67** | **0.74** | **0.73** |
| Normal-tissue restriction | **0.68** | **0.70** | **0.65** | **0.73** | **0.72** |
| Normal-tissue specificity (GTEx) | **0.69** | **0.72** | **0.66** | **0.76** | **0.71** |
| Normal-tissue restriction (GTEx) | **0.64** | **0.74** | **0.65** | **0.74** | **0.70** |
| Tumour expression breadth | 0.45 | 0.43 | 0.44 | 0.39 | 0.28 |
| Tumour minus normal breadth | **0.61** | 0.60 | 0.60 | 0.63 | 0.44 |
| Tumour over matched normal, protein | **0.71** | 0.47 | **0.63** | 0.64 | 0.27 |
| Detected in tumour proteomes | 0.53 | 0.45 | 0.50 | 0.47 | 0.38 |
| Tumour staining level | 0.44 | 0.49 | 0.50 | 0.43 | 0.38 |
| Antibody accessibility | **0.63** | 0.60 | **0.62** | 0.62 | **0.59** |
| Somatic mutation evidence | 0.51 | 0.53 | 0.54 | 0.54 | 0.51 |
| Genetic association | 0.50 | 0.48 | 0.55 | 0.43 | 0.54 |
| Animal model evidence | 0.49 | 0.43 | 0.52 | 0.48 | 0.50 |
| Pathway evidence | 0.48 | 0.50 | 0.50 | 0.52 | 0.50 |

**Blood against solid.** Lineage markers such as CD19 are tissue-restricted by nature. `classify_indications.py` sorts every target by rule: a trial is a blood-cancer trial when its title, official title or keywords name one, and a gene is a blood-cancer target when at least half of the trials behind it are. Of 97 targets on any list, 25 are blood-cancer targets, 57 are not, and 15 hand-list targets have no harvested trial and stay unclassified. "Solid" here means "not a blood cancer": it includes a few non-cancer targets of bispecifics. The tissue measures pass on both halves (4 of 4 and 4 of 4), and on solid-tumour ADC targets alone (3 of 4, 31 matched). The 12 blood-cancer ADC targets alone are too few to read: 0 of the 4 pass there.

**Forward in time.** Attention is frozen at a year, and the positives are the targets whose first trial in any class came later. Normal-tissue expression is not time-stamped, which is a fair assumption for bulk tissue; the Open Targets cancer-evidence signals are current and could only be helped by that, and they still score at chance. With solid-tumour targets only, from 2015 (34 targets) 2 of the 4 tissue measures pass and all four score 0.62 to 0.65; from 2020 (15 targets) 4 pass.

**Negative control.** Surface genes with an approved small-molecule drug and no antibody at any clinical stage, as Open Targets' tractability buckets record them, and on none of this audit's lists: 298 genes. The tissue measures score 0.70 to 0.73 on them. So tissue restriction, at matched attention, is a property of drugged surface proteins in general.

**The tumour side.** The CPTAC contrast scores 0.707 (0.63 to 0.78) on solid-tumour targets, 0.762 on solid-tumour ADC targets, 0.465 on blood-cancer targets, whose cancers it does not measure, and 0.272 on the control. Its raw ROC-AUC on solid-tumour targets is 0.805, so the raw benchmark overstates it. Detection alone scores 0.533, and the tumour staining level 0.444. On the first, rule-built ADC set the contrast scores 0.662 and does not pass the correction.

## The four targets no route finds

Kathad et al. mark 11 of their shortlisted targets as clinically tested as ADCs. This audit's known set holds 7; EDNRB, FGFR3, MMP14 and SLC44A4 are missing. `check_missing_targets.py` searches a company code for each (the codes are a hand-made input):

| Target | Code | Registered trials | Naming the target | Calling the drug an ADC |
|---|---|---|---|---|
| EDNRB | DEDN6526A | 1 | 0 | 0 |
| FGFR3 | LY3076226 | 1 | 1 | 1 |
| MMP14 | BT1718 | 1 | 1 | 0 |
| SLC44A4 | ASG-5ME | 2 | 0 | 0 |

None has a generic name with a payload suffix, so the name harvest cannot see them, and none is named as a target in two trial records, which is what the text route asks for. Two records never name the target at all. They were not added by hand.

## Published shortlists

| Published list | Genes | Median records | Known ADC targets | Expected from attention | Swapped lists that do as well |
|---|---|---|---|---|---|
| Kathad 2024, final shortlist | 81 | 165 | 8 | 1.9 | 5 in 10,000 |
| Kathad 2024, before its last two filters | 121 | 125 | 11 | 2.3 | 0 in 10,000 |
| Razzaghdoust 2021, validated candidates | 23 | 202 | 7 | 0.4 | 0 in 10,000 |
| Razzaghdoust 2021, before validation | 328 | 88 | 18 | 5.2 | 0 in 10,000 |

Kathad et al. 2024 filter the surfaceome by tumour and normal-tissue expression and offer as validation that 22 of their 82 targets have already been tested as ADCs. Razzaghdoust et al. 2021 mine the Human Protein Atlas and cite seven clinically relevant targets among their 23. Both lists are better studied than the surfaceome, and both hold several times the known targets that attention alone gives. Inside this audit's own gene pool the Kathad shortlist holds 8 against 1.7 expected.

Inside the Kathad shortlist the picture differs: the 22 targets the paper marks as tested have a median of 491 records against 105 for the rest (AUC 0.769), and its evidence score has rank correlation 0.522 with record count. That score counts literature, antibodies and trials, so it tracks attention by design.

My reading of the Kathad supplement reproduces the paper's score-5 and score-4 lists exactly and its count of 22. The Razzaghdoust tables were read out of a PDF by row shape; the parse returns 332 and 23 genes, the numbers the paper states, and finds the same seven known targets the paper counts.

## Checks

| Check | Result |
|---|---|
| Unit tests | 39 pass, none needs the network |
| Rebuild from the snapshot with the network cut | every value in `results.json` identical |
| Bootstrap interval, 2,000 resamples | 0.850 to 0.925 (rule-built), 0.758 to 0.854 (hand) |
| Second surface definition | 0.893 |
| Second attention measure | 0.900 (rule-built), 0.820 (hand) |
| Text rule against ChEMBL | ADCs: agrees 16, disagrees 0, no call 15. Bispecifics: 12, 1, 2 |
| Open Targets as an independent source | 0 of 11 ADCs, 0 of 18 bispecifics; control returns ERBB2 |
| Bispecific labels across six thresholds | ROC-AUC from 0.870 to 0.935 |
| CAR-T targets named in 2, 5 or 10 trials | 0.816, 0.849, 0.844 |
| Matched AUC of a citation-only ranking | 0.500 |
| Matched AUC of a control that contains the labels | 0.858 |
| Tissue measures from a second dataset | 0.655 and 0.621 (GTEx) against 0.648 and 0.671 |
| Solid-tumour targets only | tissue measures 0.64 to 0.70, 4 of 4 pass |
| Forward in time, attention frozen at 2015 and 2020 | 0.65 to 0.67 and 0.73 to 0.76 |
| Negative control, small-molecule drug targets | tissue measures 0.70 to 0.73; tumour over matched normal 0.272 |
| The list checker against the audit | command and page both return 8 known targets against 1.7 expected for the Kathad shortlist |
| The matched metric, recomputed by the live demo in the browser | exactly 0.500 for a citation-only ranking, and the published value for each of four signals |
| Open Targets through the repository's own request function | a batch of 200 targets fetched live equals the cached answer |
| Sanity of the attention measure | ERBB2 17,050 records, EGFR 20,322 |

## Limits

- **Attention is not shown to be a bias.** A gene may be well studied because it is a good target. The dated analysis shows the attention preceded the trials; it does not show the attention was undeserved.
- **No ranking method was run.** The signals are ingredients of such methods. The two published lists were checked against attention, not reproduced, and I read both papers partly through automated summaries of the full text.
- **The replications share genes and a metric.** 25 of 56 CAR-T targets are also ADC targets on some list. The CAR-T set without them shares no gene with the ADC sets, but CAR-T targets are mostly blood-lineage markers, tissue-restricted by nature, so agreement there was the likeliest outcome.
- **The tissue signals come from two datasets, not two biologies.** Open Targets' tissue measures derive from the Human Protein Atlas; GTEx is separate RNA-seq. Both are bulk normal tissue.
- **The tumour-against-normal result rests on one dataset and arrived last.** CPTAC covers 11 solid cancer types and 60% of the candidate genes, a gene it cannot score ranks last, and taking the largest fold change over cancer types favours proteins measured in more of them. It has not been replicated in RNA: the per-sample TCGA table was too large to bring in.
- **The control is one control.** Small-molecule surface targets are mostly receptors, channels and transporters. A control of approved unconjugated antibody targets outside oncology would be a sharper test and was not run.
- **Seven signals were added after the first ten were scored.** Each was defined before it was scored, but the decision to add tissue measures from GTEx followed the first tissue result, and the tumour measures followed the control.
- **The blood-or-solid rule is coarse.** It reads titles and keywords, not conditions, and "solid" means "not a blood cancer".
- **The label sets are incomplete.** Kathad et al. mark 11 of their targets as clinically tested; my known set holds 7. EDNRB, FGFR3, MMP14 and SLC44A4 are missing; the section above says why.
- **The text rules make mistakes.** The drug rule once took a combination partner's target for the drug's own (teclistamab and CD38). The CAR-T list holds at least three entries that look like construct or drug names read as genes (GEM, KIR3DL1, KLRK1). The ADC text rule drops aliases two genes share and ADC vocabulary that is also a gene alias (DM1, DAR), both fixed after reading its first output. None of the lists was pruned by hand.
- **Small numbers.** 24 to 61 ADC positives against about 4,055 background genes. Label sets overlap, so differences between them are not tested.
- **Dates are upper bounds,** even with code names, and two targets were first registered before 2005, when registration was not routine.
- **The background is unlabelled, not negative.** Some background genes will become targets.
- **`gene2pubmed` is itself curated,** and the second measure is correlated with it.
- **How the inputs were fetched here.** GTEx could not be reached by the repository's own request function from the environment that produced these files; `fetch_gtex.py` was run with its two request functions replaced by another client, and the answers are in the snapshot. The three Human Protein Atlas tables were downloaded by hand. The Open Targets answers were first fetched the same indirect way and later confirmed through the repository's own function.
- **Sources drift.** The processed tables and the snapshot are the state of 27 December 2026.
