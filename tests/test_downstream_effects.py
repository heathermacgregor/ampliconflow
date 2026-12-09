"""PERMANOVA effect sizes: the number that matters travels with the p value."""

from __future__ import annotations

import numpy as np

from ampliconflow.downstream.stats import permanova


def _distances(labels: list[str], *, separation: float) -> np.ndarray:
    rng = np.random.default_rng(3)
    points = rng.normal(size=(len(labels), 2))
    for index, label in enumerate(labels):
        points[index, 0] += separation if label == "b" else 0.0
    return np.linalg.norm(points[:, None, :] - points[None, :, :], axis=-1)


def test_permanova_reports_the_share_explained() -> None:
    labels = ["a"] * 20 + ["b"] * 20
    result = permanova(_distances(labels, separation=0.0), labels, permutations=99)
    assert result["r2"] is not None
    assert 0.0 <= result["r2"] <= 1.0
    assert result["p"] >= 0.05  # no separation was built in


def test_a_real_separation_has_a_larger_r2_than_noise() -> None:
    labels = ["a"] * 20 + ["b"] * 20
    noise = permanova(_distances(labels, separation=0.0), labels, permutations=99)
    signal = permanova(_distances(labels, separation=4.0), labels, permutations=99)
    assert signal["r2"] > noise["r2"]
    assert signal["p"] < 0.05
