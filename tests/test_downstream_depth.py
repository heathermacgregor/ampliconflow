"""Depth-aware alpha comparison: the confound it catches, and the case it clears."""

import numpy as np

from ampliconflow.downstream.depth import alpha_metrics, depth_report, rarefy


def _two_depth_groups(seed=4, deep=40000, shallow=6000, per_group=15):
    rng = np.random.default_rng(seed)
    composition = rng.dirichlet(np.ones(200) * 0.3)
    counts = np.vstack([rng.multinomial(deep, composition, size=per_group),
                        rng.multinomial(shallow, composition, size=per_group)])
    labels = ["deep"] * per_group + ["shallow"] * per_group
    return counts, labels


def test_rarefy_equalises_library_size():
    counts, _ = _two_depth_groups()
    rarefied = rarefy(counts, 5000, seed=1)
    totals = rarefied.sum(axis=1)
    assert totals.max() <= 5000
    assert np.allclose(totals[:15], 5000)


def test_alpha_metrics_are_computed_for_every_metric():
    counts, _ = _two_depth_groups()
    metrics = alpha_metrics(counts)
    assert set(metrics) == {"observed", "shannon", "inverse_simpson", "pielou", "chao1"}
    assert metrics["observed"][0] > metrics["observed"][-1]   # deeper sample is richer


def test_raw_richness_difference_does_not_survive_equalising_depth():
    counts, labels = _two_depth_groups()
    report = depth_report(counts, labels, metric="observed")
    assert report.raw_p is not None and report.raw_p < 0.05
    assert report.rarefied_p is not None and report.rarefied_p >= 0.05
    assert "does not survive" in report.verdict
    assert report.correlation > 0.5


def test_equal_depth_leaves_a_real_difference_standing():
    rng = np.random.default_rng(9)
    # Same number of features in both groups, different evenness: a real richness difference
    # that depth cannot explain because both groups are sequenced to the same depth.
    rich = rng.dirichlet(np.ones(300) * 0.3)
    poor = rng.dirichlet(np.ones(300) * 8.0)
    counts = np.vstack([rng.multinomial(20000, rich, size=12),
                        rng.multinomial(20000, poor, size=12)])
    labels = ["rich"] * 12 + ["poor"] * 12
    report = depth_report(counts, labels, metric="observed")
    assert report.rarefied_p is not None and report.rarefied_p < 0.05
    assert "holds after equalising" in report.verdict


def test_no_groups_still_reports_depth():
    counts, _ = _two_depth_groups()
    report = depth_report(counts, None, metric="shannon")
    assert report.raw_p is None
    assert report.depth_chosen and report.depth_chosen > 0
