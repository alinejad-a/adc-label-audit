"""The one-command list checker, run on the tables that ship with the repository."""
from pathlib import Path

import score_list


def test_reads_symbols_from_a_messy_file(tmp_path):
    f = tmp_path / "genes.txt"
    f.write_text("# my picks\nerbb2\t0.91\nNECTIN4, top\n\nERBB2\n")
    assert score_list.read_symbols(f) == ["ERBB2", "NECTIN4"]


def test_known_targets_are_credited_and_strangers_reported():
    genes, counts, known = score_list.load_universe()
    picks = sorted(known)[:10] + ["NOT_A_GENE"]
    r = score_list.score([g.upper() for g in picks], draws=500)
    assert r["in_the_audit_gene_pool"] == 10 and r["not_in_the_pool"] == ["NOT_A_GENE"]
    assert r["known_targets_in_list"] == 10
    assert r["p_at_least_this_many"] < 0.05
    assert "more than its publication counts explain" in score_list.verdict(r)


def test_too_short_a_list_is_not_scored():
    r = score_list.score(["ERBB2", "EGFR"])
    assert "known_targets_in_list" not in r
    assert score_list.verdict(r).startswith("Too few")


def test_shipped_shortlist_matches_the_audit():
    path = Path(score_list.PROC).parent / "curated" / "shortlists" / "kathad2024_shortlist_82.txt"
    r = score_list.score(score_list.read_symbols(path))
    assert r["known_targets_in_list"] == 8 and r["expected_if_attention_matched"] < 3
