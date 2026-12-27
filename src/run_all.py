#!/usr/bin/env python3
"""Rebuild everything, in order. Each step is an ordinary script you can also run alone."""
import subprocess
import sys
from pathlib import Path

SRC = Path(__file__).resolve().parent
STEPS = [
    ["build_labels.py"],                               # ADC drugs, targets, dates, hand-list check
    ["build_labels.py", "--modality", "bispecific"],
    ["build_labels.py", "--sweep"],                    # bispecific labels across inclusion thresholds
    ["build_labels.py", "--modality", "cart"],
    ["build_labels.py", "--modality", "adctext"],      # ADC targets read from trial text alone
    ["classify_indications.py"],                       # blood-cancer or solid-tumour, from each target's trials
    ["fetch_biology_signals.py"],                      # Open Targets signals for every candidate gene
    ["fetch_gtex.py"],                                 # normal-tissue expression, GTEx
    ["build_hpa_signals.py"],                          # tumour and normal expression breadth, Protein Atlas
    ["build_hpa_cancer_signals.py"],                   # tumour against matched normal, and tumour staining
    ["open_targets_check.py"],
    ["check_missing_targets.py"],                      # four clinical targets no route finds: why
    ["run_audit.py"],                                  # every number, the figures, the page data
]

for step in STEPS:
    print(f"\n>>> python src/{' '.join(step)}", flush=True)
    if subprocess.run([sys.executable, str(SRC / step[0]), *step[1:]]).returncode:
        sys.exit(f"stopped at {step[0]}")
