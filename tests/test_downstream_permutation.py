"""Restricted permutations and the geometry check."""

import numpy as np

from ampliconflow.downstream.permutation import geometry_report, permanova


def _euclidean(points):
    return np.sqrt(((points[:, None, :] - points[None, :, :]) ** 2).sum(-1))


def test_free_permutation_detects_a_planted_split():
    rng = np.random.default_rng(3)
    points = np.vstack([rng.normal(0, 0.3, (12, 2)), rng.normal(4, 0.3, (12, 2))])
    labels = ["a"] * 12 + ["b"] * 12
    result = permanova(_euclidean(points), labels, permutations=199)
    assert result.p_value < 0.05
    assert result.r_squared > 0.5
    assert result.strata is None


def test_restricted_permutation_keeps_repeated_measures():
    """Two subjects, each measured in both conditions: free permutation overstates evidence."""
    rng = np.random.default_rng(5)
    subject = np.repeat([0, 1], 6)
    labels = np.tile(["x", "y"], 6)
    points = rng.normal(0, 1, (12, 3))
    points[labels == "y"] += 0.4          # a real but small effect
    distances = _euclidean(points)
    free = permanova(distances, labels, permutations=299)
    restricted = permanova(distances, labels, strata=subject, permutations=299)
    assert restricted.strata == "within-subject"
    # The restricted test cannot be more confident than the free one on the same data.
    assert restricted.p_value >= free.p_value - 0.02


def test_euclidean_geometry_has_no_negative_axes():
    rng = np.random.default_rng(7)
    points = rng.normal(size=(15, 3))
    report = geometry_report(_euclidean(points))
    assert report.negative_share < 1e-8
    assert report.warning is None


def test_non_euclidean_distance_is_flagged():
    """A rank-based dissimilarity need not be Euclidean; the report must say so."""
    rng = np.random.default_rng(11)
    points = rng.normal(size=(20, 4))
    distances = _euclidean(points)
    ranks = np.argsort(np.argsort(distances, axis=1), axis=1).astype(float)
    ranks = (ranks + ranks.T) / 2
    np.fill_diagonal(ranks, 0.0)
    report = geometry_report(ranks / ranks.max())
    assert report.negative_share > 0.0
