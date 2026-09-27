"""Spatial structure: Moran's I, the variogram and a gradient response."""

from __future__ import annotations

import numpy as np
import pytest

from ampliconflow.downstream.spatial import gradient_response, haversine_matrix, morans_i, variogram


def grid(n: int = 20) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    latitude = np.linspace(29.0, 30.0, n)
    longitude = np.linspace(-93.0, -90.0, n)
    return latitude, longitude, np.linspace(0.0, 1.0, n)


def test_haversine_is_zero_on_the_diagonal_and_symmetric() -> None:
    latitude, longitude, _ = grid(6)
    distances = haversine_matrix(latitude, longitude)
    assert np.allclose(np.diag(distances), 0.0)
    assert np.allclose(distances, distances.T)
    assert distances[0, -1] > 100  # hundreds of kilometres across the grid


def test_morans_i_flags_a_smooth_gradient_as_clustered() -> None:
    latitude, longitude, gradient = grid()
    smooth = gradient * 10
    out = morans_i(smooth, latitude, longitude, permutations=199)
    assert out["available"] is True
    assert out["i"] > out["expected"]
    assert out["p_greater"] <= 0.05
    assert out["interpretation"].startswith("clustered")


def test_morans_i_is_flat_for_scrambled_values() -> None:
    latitude, longitude, _ = grid()
    rng = np.random.default_rng(3)
    out = morans_i(rng.normal(size=20), latitude, longitude, permutations=199)
    assert abs(out["i"]) < 0.35


def test_morans_i_refuses_short_or_incomplete_input() -> None:
    assert morans_i(np.arange(3.0), np.arange(3.0), np.arange(3.0))["available"] is False
    latitude, longitude, _ = grid()
    values = np.linspace(0, 1, 20)
    values[4] = np.nan
    out = morans_i(values, latitude, longitude)
    assert out["available"] is False
    assert "missing" in out["reason"]


def test_variogram_rises_with_distance_on_a_gradient() -> None:
    latitude, longitude, gradient = grid()
    out = variogram(gradient * 10, latitude, longitude, bins=5)
    assert out["available"] is True
    assert out["trend"] == "increasing"
    assert out["bins"][0]["mean_km"] < out["bins"][-1]["mean_km"]


def test_gradient_response_and_its_refusals() -> None:
    _, _, gradient = grid()
    out = gradient_response(gradient * 4, gradient, permutations=199)
    assert out["available"] is True
    assert out["rho"] == pytest.approx(1.0, abs=1e-6)
    assert out["direction"] == "increasing"
    assert out["p"] <= 0.05
    assert gradient_response(np.arange(4.0), np.arange(3.0))["available"] is False
    assert gradient_response(np.arange(3.0), np.arange(3.0))["available"] is False
