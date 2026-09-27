"""Community state typing and the batch-bias audit."""

from __future__ import annotations

import numpy as np
import pytest

from ampliconflow.downstream.community import (
    adjusted_rand,
    batch_bias_audit,
    clr,
    community_state_typing,
    kmeans,
    silhouette,
)


def blobs(per_group: int = 12, features: int = 60, seed: int = 2) -> tuple[np.ndarray, np.ndarray]:
    """Three groups, each with its own exclusive high-abundance block."""
    rng = np.random.default_rng(seed)
    counts = rng.poisson(2, size=(per_group * 3, features)) + 1
    for group in range(3):
        rows = slice(group * per_group, (group + 1) * per_group)
        counts[rows, group * 15 : (group + 1) * 15] += 200
    return counts, np.repeat([0, 1, 2], per_group)


def test_clr_rows_sum_to_zero_and_is_scale_invariant() -> None:
    counts = np.array([[10, 20, 70], [5, 25, 70]], dtype=float)
    out = clr(counts, pseudocount=0.0)
    assert np.allclose(out.sum(axis=1), 0.0)
    doubled = clr(counts * 3, pseudocount=0.0)
    assert np.allclose(out, doubled)


def test_silhouette_is_one_for_tight_well_separated_groups() -> None:
    points = np.array(
        [[0.0, 0.0], [0.1, 0.0], [0.0, 0.1], [10.0, 10.0], [10.1, 10.0], [10.0, 10.1]]
    )
    labels = np.array([0, 0, 0, 1, 1, 1])
    assert silhouette(labels, points) > 0.9
    assert silhouette(np.array([0, 1, 0, 1, 0, 1]), points) < 0.2


def test_kmeans_recovers_exclusive_blocks() -> None:
    counts, truth = blobs()
    labels = kmeans(clr(counts), 3, seed=4)
    assert adjusted_rand(labels, truth) > 0.9


def test_state_typing_chooses_the_number_of_blocks() -> None:
    counts, truth = blobs()
    out = community_state_typing(counts, max_k=6, seed=4)
    assert out["available"] is True
    assert out["k"] == 3
    assert out["silhouette"] > 0.5
    assert adjusted_rand(out["labels"], truth) > 0.9
    assert sum(out["sizes"].values()) == counts.shape[0]


def test_state_typing_refuses_a_tiny_study() -> None:
    out = community_state_typing(np.ones((4, 10), dtype=int))
    assert out["available"] is False
    assert "six samples" in out["reason"]


def test_adjusted_rand_bounds() -> None:
    assert adjusted_rand([0, 0, 1, 1], [0, 0, 1, 1]) == pytest.approx(1.0)
    # a balanced 2x2 split scores below chance, which is what the index is for
    assert adjusted_rand([0, 0, 1, 1], [0, 1, 0, 1]) == pytest.approx(-0.5, abs=1e-6)
    assert adjusted_rand([0, 1, 0, 1], [1, 1, 0, 0]) < 0


def test_batch_audit_flags_states_that_are_the_batch() -> None:
    batch = ["b1"] * 12 + ["b2"] * 12
    aligned = [0] * 12 + [1] * 12
    out = batch_bias_audit(aligned, batch, permutations=199)
    assert out["available"] is True
    assert out["adjusted_rand"] == pytest.approx(1.0)
    assert out["p"] <= 0.01
    assert "align with the batch" in out["verdict"]
    assert out["composition"]["b1"]["0"] == 12


def test_batch_audit_accepts_independent_labels() -> None:
    rng = np.random.default_rng(0)
    batch = ["b1"] * 50 + ["b2"] * 50
    labels = rng.integers(0, 2, size=100).tolist()
    out = batch_bias_audit(labels, batch, permutations=199)
    assert out["available"] is True
    assert abs(out["adjusted_rand"]) < 0.2
    assert "no strong evidence" in out["verdict"]
