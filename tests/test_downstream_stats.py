"""Permutation statistics: the tests the legacy corrected with, on known answers."""

from __future__ import annotations

import numpy as np
import pytest

from ampliconflow.downstream.stats import (
    bh_fdr,
    correlation_network,
    distance_decay,
    mantel,
    permanova,
    permdisp,
    stratified_fdr,
)


def blocks(
    within: float = 0.1, between: float = 1.0, size: int = 3
) -> tuple[np.ndarray, list[str]]:
    groups = [chr(ord("a") + i) for i in range(3)]
    labels = [g for g in groups for _ in range(size)]
    n = len(labels)
    d = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i != j:
                d[i, j] = within if labels[i] == labels[j] else between
    return d, labels


def test_permanova_finds_separated_groups() -> None:
    d, labels = blocks()
    out = permanova(d, labels, permutations=199)
    assert out["available"] and out["pseudo_f"] > 1
    assert out["p"] <= 0.05
    assert out["groups"] == {"a": 3, "b": 3, "c": 3}


def test_permanova_needs_two_groups() -> None:
    out = permanova(np.ones((3, 3)) - np.eye(3), ["a", "a", "a"])
    assert out["available"] is False


def test_permdisp_refuses_a_group_without_spread() -> None:
    d, labels = blocks()
    out = permdisp(d, labels, permutations=99)
    assert out["available"] is False
    assert "identical" in out["reason"]


def test_permdisp_runs_on_varied_within_group_distances() -> None:
    rng = np.random.default_rng(0)
    labels = ["a"] * 4 + ["b"] * 4
    d = rng.random((8, 8)) * 0.4
    d = (d + d.T) / 2
    np.fill_diagonal(d, 0.0)
    out = permdisp(d, labels, permutations=99)
    assert out["available"] is True
    assert 0 <= out["p"] <= 1


def test_mantel_of_a_matrix_with_itself_is_one() -> None:
    d, _ = blocks()
    out = mantel(d, d, permutations=49)
    assert out["r"] == pytest.approx(1.0)
    assert out["available"] is True


def test_mantel_rejects_mismatched_shapes() -> None:
    out = mantel(np.zeros((3, 3)), np.zeros((4, 4)))
    assert out["available"] is False


def test_bh_and_stratified_fdr() -> None:
    assert bh_fdr([]) == []
    q = bh_fdr([0.01, 0.04, 0.03, 0.2])
    assert q[0] == pytest.approx(0.04, abs=1e-6)
    assert all(0 <= value <= 1 for value in q)
    stratified = stratified_fdr([0.01, 0.04, 0.03, 0.2], ["x", "x", "y", "y"])
    assert stratified[0] == pytest.approx(0.02, abs=1e-6)
    assert stratified[2] == pytest.approx(0.06, abs=1e-6)


def test_correlation_network_reports_edges_not_a_dense_matrix() -> None:
    counts = np.zeros((10, 4), dtype=int)
    counts[:, 0] = 100
    counts[:, 1] = 100  # identical profile, correlation 1
    counts[:, 2] = np.arange(10)  # a gradient
    counts[0, 3] = 5  # too rare to keep
    out = correlation_network(counts, min_prevalence=5, min_abs_r=0.6)
    assert out["available"] is True
    assert out["features"] == 3
    assert all(abs(edge["r"]) >= 0.6 for edge in out["edges"])


def test_distance_decay_needs_coordinates() -> None:
    d, _ = blocks(size=2)
    out = distance_decay(d, np.array([1.0, 2.0, 3.0, 4.0, 5.0, np.nan]), np.arange(6, dtype=float))
    assert out["available"] is False
    assert "coordinates" in out["reason"]


def test_distance_decay_reports_a_slope_when_it_can_run() -> None:
    lat = np.array([29.1, 29.5, 29.9, 30.1, 29.3, 29.7])
    lon = np.array([-89.5, -90.2, -91.0, -92.1, -93.3, -91.5])
    community = np.abs(lat[:, None] - lat[None, :]) * 10
    out = distance_decay(community, lat, lon, permutations=99)
    assert out["available"] is True
    assert out["mean_km"] > 0 and out["max_km"] >= out["mean_km"]
    assert out["slope_per_km"] is not None
