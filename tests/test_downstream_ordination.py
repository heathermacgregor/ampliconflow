"""Constrained ordination and trajectories, on data whose answer is known."""

from __future__ import annotations

import numpy as np
import pytest

from ampliconflow.downstream.ordination import cca, hellinger, rda, trajectory


def gradient_counts(n: int = 24, species: int = 40, seed: int = 3) -> tuple[np.ndarray, np.ndarray]:
    """Counts on a clear gradient: every species scales with the same explanatory variable."""
    rng = np.random.default_rng(seed)
    x = np.linspace(-1, 1, n)
    base = rng.gamma(2.0, 1.0, size=species)
    counts = np.array([rng.poisson(base * np.exp(1.5 * x[i])) for i in range(n)])
    return counts, x


def test_hellinger_rows_are_unit_norm() -> None:
    counts, _ = gradient_counts(6, 8)
    out = hellinger(counts)
    assert np.allclose((out**2).sum(axis=1), 1.0)


def test_rda_recovers_a_strong_gradient() -> None:
    counts, x = gradient_counts()
    out = rda(counts, x, permutations=199)
    assert out["available"] is True
    assert out["r2"] > 0.05
    assert out["p"] <= 0.05
    assert out["f"] > 1
    assert sum(out["axes"]) <= 1.0001


def test_rda_refuses_mismatched_shapes() -> None:
    counts, _ = gradient_counts(6, 8)
    out = rda(counts, np.zeros(4), permutations=9)
    assert out["available"] is False


def test_cca_reports_canonical_correlations_bounded_by_one() -> None:
    counts, x = gradient_counts()
    out = cca(counts, x, permutations=99)
    assert out["available"] is True
    assert out["canonical_correlations"]
    assert all(0 <= value <= 1 for value in out["canonical_correlations"])
    assert 0 <= out["p"] <= 1


def test_trajectory_measures_a_straight_walk() -> None:
    ordinates = np.array([[0.0, 0.0], [1.0, 0.0], [2.0, 0.0], [3.0, 0.0]])
    out = trajectory(ordinates, ["a", "b", "c", "d"])
    assert out["available"] is True
    assert out["path_length"] == pytest.approx(3.0)
    assert out["displacement"] == pytest.approx(3.0)
    assert out["straightness"] == pytest.approx(1.0)


def test_trajectory_sees_a_detour() -> None:
    ordinates = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [2.0, 1.0]])
    out = trajectory(ordinates, ["a", "b", "c", "d"])
    # the walk is (0,0)->(1,0)->(1,1)->(2,1): three unit steps, ending sqrt(5) away
    assert out["path_length"] == pytest.approx(3.0, abs=1e-4)
    assert out["displacement"] == pytest.approx(np.sqrt(5.0), abs=1e-4)
    assert out["straightness"] < 0.8


def test_trajectory_needs_three_steps() -> None:
    out = trajectory(np.zeros((2, 2)), ["a", "b"])
    assert out["available"] is False
    assert "three steps" in out["reason"]


def test_trajectory_groups_repeated_levels() -> None:
    ordinates = np.array([[0.0, 0.0], [0.2, 0.0], [2.0, 0.0], [2.2, 0.0], [4.0, 0.0], [4.1, 0.0]])
    out = trajectory(ordinates, ["a", "a", "b", "b", "c", "c"])
    assert out["samples_per_level"] == {"a": 2, "b": 2, "c": 2}
    assert out["centroids"]["a"] == [pytest.approx(0.1), pytest.approx(0.0)]
    # centroids are 0.1, 2.1 and 4.05, so the walk is 2.0 + 1.95
    assert out["path_length"] == pytest.approx(3.95, abs=1e-6)
