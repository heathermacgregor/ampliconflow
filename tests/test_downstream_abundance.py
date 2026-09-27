"""Differential abundance, feature ranking and power."""

from __future__ import annotations

import numpy as np
import pytest

from ampliconflow.downstream.abundance import differential_abundance, power_analysis, top_features


def table(seed: int = 4, shifted: bool = True) -> tuple[np.ndarray, list[str]]:
    rng = np.random.default_rng(seed)
    counts = rng.poisson(5, size=(20, 5))
    if shifted:
        counts[:10, 0] += 40
    return counts, [f"f{i}" for i in range(5)]


def labels() -> list[str]:
    return ["a"] * 10 + ["b"] * 10


def test_wilcoxon_finds_the_shifted_feature() -> None:
    counts, ids = table()
    out = differential_abundance(counts, ids, labels(), method="wilcoxon")
    assert out["available"] is True
    assert out["significant_count"] >= 1
    assert out["table"][0]["feature"] == "f0"
    assert out["table"][0]["q"] <= 0.05
    assert out["table"][0]["effect"] > 0


def test_clr_ttest_also_finds_it() -> None:
    counts, ids = table()
    out = differential_abundance(counts, ids, labels(), method="clr_ttest")
    assert out["available"] is True
    assert out["table"][0]["feature"] == "f0"


def test_r_backed_methods_are_named_as_gaps_not_results() -> None:
    counts, ids = table()
    for method in ("deseq2", "ancombc", "aldex2", "linda", "corncob"):
        out = differential_abundance(counts, ids, labels(), method=method)
        assert out["available"] is False
        assert "gap rather than a negative result" in out["reason"]


def test_differential_abundance_refusals() -> None:
    counts, ids = table()
    assert differential_abundance(counts, ids, ["a"] * 20)["available"] is False
    thin = differential_abundance(counts, ids, ["a"] * 18 + ["b"] * 2, min_per_group=3)
    assert thin["available"] is False
    assert "per group" in thin["reason"]
    assert differential_abundance(counts, ids, labels(), method="nope")["available"] is False


def test_identical_columns_are_recorded_as_skipped() -> None:
    counts = np.ones((10, 2), dtype=int)
    out = differential_abundance(counts, ["flat", "flat2"], ["a"] * 5 + ["b"] * 5)
    assert out["available"] is True
    assert out["features_tested"] == 0
    assert all(row["q"] is None for row in out["table"])


def test_top_features_rankings() -> None:
    counts, ids = table(shifted=False)
    counts[:, 1] = 500
    counts[0, 2] = 900  # high but rare
    by_mean = top_features(counts, ids, by="mean", n=2)
    assert by_mean["features"][0]["feature"] == "f1"
    by_prevalence = top_features(counts, ids, by="prevalence", n=5)
    assert len(by_prevalence["features"]) == 5
    by_variance = top_features(counts, ids, by="variance", n=1)
    assert by_variance["features"][0]["score"] > 0
    assert top_features(counts, ids, by="nope")["available"] is False


def test_power_analysis_closed_forms() -> None:
    power = power_analysis(effect=0.5, n=32)
    assert power["available"] is True
    assert power["power"] == pytest.approx(0.516, abs=0.01)
    required = power_analysis(effect=0.5, power=0.8)
    assert required["n_per_group"] == 63
    assert power_analysis(effect=0.0, n=10)["available"] is False
    assert power_analysis(effect=0.5)["available"] is False
