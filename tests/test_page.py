"""The live demo ships its own copy of the numbers and recomputes one metric in the browser.

These tests read docs/index.html without a browser and check that the copy is
the audit's, and that the gene table the page carries is enough to reproduce
the attention-matched AUC the audit reports.
"""
import json
import re
from pathlib import Path

import numpy as np
import pytest

from common import auc, matched_rivals, matched_wins

ROOT = Path(__file__).resolve().parent.parent
PAGE = ROOT / "docs" / "index.html"


@pytest.fixture(scope="module")
def page():
    data = re.search(r"const DATA = (.*?);\n", PAGE.read_text(), re.S).group(1)
    return json.loads(data)


@pytest.fixture(scope="module")
def results():
    out = json.loads((ROOT / "results" / "results.json").read_text())
    out.pop("generated")
    return out


def test_page_carries_the_audits_numbers(page, results):
    assert page["results"] == results


def test_every_number_in_the_text_points_at_a_result(page):
    for key in set(re.findall(r'data-k="([^"]+)"', PAGE.read_text())):
        value = page["results"]
        for part in key.split("."):
            value = value[int(part)] if isinstance(value, list) else value[part]
        assert isinstance(value, (int, float, str)), key


def test_page_gene_table_reproduces_the_roc_auc(page, results):
    count = np.array([g[1] for g in page["genes"]], float)
    kind = np.array([g[2] for g in page["genes"]])
    assert round(auc(count[kind == 2], count[kind == 0]), 3) == results["adc"]["label_sets"]["rule_chembl"]["roc_auc"]


def test_page_gene_table_reproduces_the_matched_auc(page, results):
    genes, match = page["genes"], page["match"]
    attention = np.array([g[1] for g in genes], float)
    rule = set(match["rule"])
    is_pos = np.array([g[0] in rule for g in genes])
    is_bg = np.array([g[2] == 0 for g in genes])
    rivals = matched_rivals(attention, is_pos, is_bg)
    assert len(rivals) == results["adc"]["attention_matched"]["positives_matched"]
    assert matched_wins(attention, rivals).mean() == 0.5
    published = {r["column"]: r["matched_auc"] for r in results["biology_signals"]["signals"]
                 if r["label_set"] == "rule_chembl_plus_text"}
    assert match["signals"]
    for signal in match["signals"]:
        score = np.array([-np.inf if v is None else v for v in signal["values"]], float)
        assert round(float(matched_wins(score, rivals).mean()), 3) == published[signal["column"]], signal["column"]
