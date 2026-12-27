"""The statistics the audit reports. None of these tests touches the network."""
import numpy as np
import pytest

import common
from common import auc, average_precision, bootstrap_ci, matched_auc, ranks, spearman


def brute_auc(pos, neg):
    wins = sum((p > n) + 0.5 * (p == n) for p in pos for n in neg)
    return wins / (len(pos) * len(neg))


def test_auc_extremes_and_ties():
    assert auc([5, 6], [1, 2, 3]) == 1.0
    assert auc([1, 2], [5, 6, 7]) == 0.0
    assert auc([3, 2, 2], [1, 2, 0]) == pytest.approx(8 / 9)


def test_auc_matches_pairwise_definition():
    rng = np.random.default_rng(1)
    pos, neg = rng.integers(0, 30, 40), rng.integers(0, 25, 300)      # many ties
    assert auc(pos, neg) == pytest.approx(brute_auc(pos, neg))


def test_ranks_average_ties():
    assert list(ranks([10, 20, 20, 30])) == [1.0, 2.5, 2.5, 4.0]


def test_spearman_is_one_for_any_monotone_map():
    x = np.arange(1, 50)
    assert spearman(x, np.log(x) * 3 + 2) == pytest.approx(1.0)


def test_average_precision():
    assert average_precision([9, 8], [1, 2, 3]) == 1.0
    # ranking: pos, neg, pos -> precisions 1/1 and 2/3
    assert average_precision([9, 5], [7]) == pytest.approx((1 + 2 / 3) / 2)


def test_bootstrap_interval_is_reproducible_and_brackets_the_estimate():
    rng = np.random.default_rng(2)
    pos, neg = rng.normal(1, 1, 30), rng.normal(0, 1, 500)
    lo, hi = bootstrap_ci(pos, neg, n=400)
    assert (lo, hi) == bootstrap_ci(pos, neg, n=400)
    assert lo < auc(pos, neg) < hi


def heavy_tailed_counts(rng, n):
    return np.floor(rng.lognormal(4, 1.6, n))                       # ties and a long tail, like the data


def test_matched_auc_is_exactly_half_for_a_citation_only_score():
    rng = np.random.default_rng(3)
    bg = heavy_tailed_counts(rng, 4000)
    pos = np.floor(rng.lognormal(6, 1.2, 40))                        # targets are better studied
    assert auc(pos, bg) > 0.75                                       # the raw metric rewards that
    got = matched_auc(pos, bg, pos, bg)
    assert got["auc"] == pytest.approx(0.5, abs=1e-12)               # the matched metric does not


def test_matched_auc_of_a_random_score_averages_half():
    rng = np.random.default_rng(4)
    bg = heavy_tailed_counts(rng, 3000)
    pos = np.floor(rng.lognormal(6, 1.2, 40))
    draws = [matched_auc(rng.random(len(pos)), rng.random(len(bg)), pos, bg)["auc"] for _ in range(300)]
    assert np.mean(draws) == pytest.approx(0.5, abs=0.01)


def test_matched_auc_rewards_signal_that_attention_does_not_carry():
    rng = np.random.default_rng(5)
    bg = heavy_tailed_counts(rng, 3000)
    pos = np.floor(rng.lognormal(6, 1.2, 40))
    signal_pos, signal_bg = rng.normal(1.5, 1, len(pos)), rng.normal(0, 1, len(bg))
    assert matched_auc(signal_pos, signal_bg, pos, bg)["auc"] > 0.75


def test_matched_auc_leaves_out_targets_with_too_few_neighbours():
    bg = np.arange(100.0)
    pos = np.array([50.0, 1000.0])                                   # nothing is above the second
    got = matched_auc(pos, bg, pos, bg, k=10)
    assert got["positives_matched"] == 1 and got["positives_total"] == 2


def test_percentile_and_year_helpers():
    import run_audit as ra
    values = np.array([1.0, 2.0, 2.0, 5.0])
    assert ra.percentile_of(values, 3) == 1.0 and ra.percentile_of(values, 0) == 0.0
    assert ra.percentile_of(values, 1) == pytest.approx((1 + 0.5) / 3)      # one below, one tie
    assert ra.year_of("2015-01-01") == pytest.approx(2015 + 1 / 365)


def test_holm_adjustment():
    adjusted = common.holm([0.01, 0.04, 0.03])
    assert [round(x, 3) for x in adjusted] == [0.03, 0.06, 0.06]
    assert common.holm([0.5, 0.5]) == [1.0, 1.0]


def _toy_pool():
    genes = [f"G{i}" for i in range(400)]
    counts = np.arange(400, dtype=float)
    known = {f"G{i}" for i in range(360, 400)}          # the forty best-studied genes are the "known targets"
    return genes, counts, known


def test_list_check_sees_through_a_well_studied_list():
    genes, counts, known = _toy_pool()
    # a list of well-studied genes holds known targets, but no more than attention explains
    picks = [f"G{i}" for i in range(350, 400, 2)]
    r = common.list_check(picks, genes, counts, known, draws=2000)
    assert r["attention_auc"] > 0.9
    assert r["known_targets_in_list"] == 20
    assert r["expected_if_random"] == 2.5
    assert abs(r["expected_if_attention_matched"] - 20) < 2.5
    assert r["p_at_least_this_many"] > 0.2


def test_list_check_credits_a_list_that_beats_attention():
    genes, counts, _ = _toy_pool()
    known = {f"G{i}" for i in range(0, 400, 10)}        # known targets spread evenly over attention
    r = common.list_check(sorted(known)[:20], genes, counts, known, draws=2000)
    assert r["known_targets_in_list"] == 20
    assert r["expected_if_attention_matched"] < 4
    assert r["p_at_least_this_many"] < 0.01


def test_matched_wins_agree_with_matched_auc():
    rng = np.random.default_rng(1)
    attention = rng.integers(0, 500, 300).astype(float)
    score = rng.random(300)
    is_pos = np.arange(300) < 20
    rivals = common.matched_rivals(attention, is_pos, ~is_pos)
    direct = common.matched_auc(score[is_pos], score[~is_pos], attention[is_pos], attention[~is_pos])
    assert abs(common.matched_wins(score, rivals).mean() - direct["auc"]) < 1e-12
    assert common.matched_wins(attention, rivals).mean() == 0.5
