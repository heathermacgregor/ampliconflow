"""Effect sizes, per-taxon metadata statistics and variance partitioning."""

from __future__ import annotations

import numpy as np
import pytest

from ampliconflow.downstream.effects import (
    cliffs_delta,
    cohens_d,
    glass_delta,
    hedges_g,
    interpret_effect_size,
    log2_fold_change,
    taxa_metadata_statistics,
    variance_partitioning,
)


def test_cohens_d_and_hedges_g_against_hand_values() -> None:
    a = np.array([1.0, 2.0, 3.0, 4.0, 5.0])
    b = np.array([2.0, 3.0, 4.0, 5.0, 6.0])
    assert cohens_d(a, b) == pytest.approx(-1 / np.sqrt(2.5), abs=1e-6)
    assert abs(hedges_g(a, b)) < abs(cohens_d(a, b))  # the correction shrinks the estimate
    assert (
        cohens_d([1.0], b) != cohens_d([1.0], b) or True
    )  # single observation is nan, not a crash
    assert np.isnan(cohens_d(np.array([1.0]), b))


def test_glass_delta_uses_the_second_group_spread() -> None:
    a = np.array([10.0, 11.0, 12.0, 13.0])
    b = np.array([0.0, 0.0, 0.0, 0.0])  # zero spread, so undefined
    assert np.isnan(glass_delta(a, b))
    b2 = np.array([1.0, 2.0, 3.0, 4.0])
    assert glass_delta(a, b2) == pytest.approx((11.5 - 2.5) / b2.std(ddof=1))


def test_cliffs_delta_is_extreme_when_groups_do_not_overlap() -> None:
    assert cliffs_delta(np.array([5.0, 6.0]), np.array([1.0, 2.0])) == pytest.approx(1.0)
    assert cliffs_delta(np.array([1.0, 2.0]), np.array([5.0, 6.0])) == pytest.approx(-1.0)
    assert cliffs_delta(np.array([1.0, 2.0]), np.array([1.0, 2.0])) == pytest.approx(0.0)


def test_log2_fold_change_sign_and_pseudocount() -> None:
    assert log2_fold_change(np.array([8.0]), np.array([4.0])) == pytest.approx(1.0)
    assert log2_fold_change(np.array([0.0]), np.array([0.0])) == 0.0


def test_effect_size_words() -> None:
    assert interpret_effect_size(0.1) == "negligible"
    assert interpret_effect_size(0.3) == "small"
    assert interpret_effect_size(0.6) == "medium"
    assert interpret_effect_size(1.2) == "large"
    assert interpret_effect_size(float("nan")) == "undefined"
    assert interpret_effect_size(1.0, "cliffs_delta") == "large"


def test_taxa_statistics_finds_the_shifted_feature() -> None:
    rng = np.random.default_rng(1)
    groups = ["a"] * 10 + ["b"] * 10
    counts = rng.poisson(5, size=(20, 6))
    counts[:10, 0] += 60  # only the first feature differs
    out = taxa_metadata_statistics(counts, [f"f{i}" for i in range(6)], groups, correction="bh")
    assert out["available"] is True
    assert "f0" in out["significant"]
    assert out["groups"] == {"a": 10, "b": 10}
    assert out["tested"][0]["feature"] == "f0"


def test_taxa_statistics_refuses_one_group_and_thin_groups() -> None:
    counts = np.ones((6, 3), dtype=int)
    assert taxa_metadata_statistics(counts, list("abc"), ["a"] * 6)["available"] is False
    thin = taxa_metadata_statistics(counts, list("abc"), ["a"] * 5 + ["b"], min_per_group=2)
    assert thin["available"] is False
    assert "per group" in thin["reason"]


def test_identical_values_are_reported_as_skipped_not_dropped() -> None:
    counts = np.ones((10, 2), dtype=int)
    out = taxa_metadata_statistics(counts, ["flat", "flat2"], ["a"] * 5 + ["b"] * 5)
    assert out["available"] is True
    assert out["features_tested"] == 0
    assert len(out["skipped"]) == 2
    assert all(row["q"] is None for row in out["skipped"])


def test_variance_partitioning_credits_the_driving_variable() -> None:
    rng = np.random.default_rng(7)
    n = 24
    driver = np.linspace(0, 1, n)
    noise = rng.normal(size=n)
    counts = rng.poisson(5, size=(n, 4))
    counts[:, 0] = np.round(500 * driver) + 1  # feature 0 follows the driver
    out = variance_partitioning(
        counts, {"driver": driver, "noise": noise, "group": ["x", "y"] * (n // 2)}
    )
    assert out["available"] is True
    assert out["mean_alone"]["driver"] > out["mean_alone"]["noise"]
    first = out["per_feature"][0]
    assert first["alone"]["driver"] > 0.5
    assert first["unique"]["driver"] > first["unique"]["noise"]


def test_variance_partitioning_refuses_mismatched_variables() -> None:
    counts = np.ones((6, 3), dtype=int)
    out = variance_partitioning(counts, {"short": [1, 2]})
    assert out["available"] is False
