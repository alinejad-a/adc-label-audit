# Published shortlists

Put a published shortlist of proposed targets here as `<name>.txt`, one HGNC gene symbol per line
(lines starting with `#` are ignored). `src/run_audit.py` then reports, under `shortlists` in
`results/results.json`:

- whether the listed genes are better studied than the rest of the surfaceome;
- how many known ADC targets the list contains;
- how many it would contain if every listed gene were swapped for one of its twenty nearest
  neighbours in publication count, which is what attention alone would give.

A file may carry two more tab-separated columns: the paper's own score for the gene, and 1 if the
paper counts the gene as already validated. With them the audit also reports whether the validated
genes are the better-studied ones.

From Kathad et al. 2024 (PLOS ONE, doi:10.1371/journal.pone.0308604, CC BY 4.0):

- `kathad2024_shortlist_82.txt`: the final shortlist, with its evidence score and tested flag (S2 File).
- `kathad2024_after_stem_cell_filter_94.txt` and `kathad2024_candidates_122.txt`: the two earlier stages (S1 File).
- `kathad2024_clinical_flags.tsv`: the shortlisted targets the paper marks as clinically tested, kept as a
  check on this audit's own label sets. It is not scored as a list.

From Razzaghdoust et al. 2021 (BioMed Research International, doi:10.1155/2021/2670573, CC BY 4.0),
read out of the supplementary PDF by row shape:

- `razzaghdoust2021_candidates_23.txt`: the 23 candidates that passed all three validation steps
  (Supplementary Table S3).
- `razzaghdoust2021_potential_332.txt`: the 332 potential targets before validation, with each gene's
  highest quasi H-score (Supplementary Tables S2 and S3).

To check a list of your own without adding it here: `python src/score_list.py my_genes.txt`.
