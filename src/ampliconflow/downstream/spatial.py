"""Spatial structure beyond distance decay, from the legacy `diversity/geospatial.py`,
`microgeography.py` and `gradient_analysis.py`.

Kept the three questions those files asked: is a variable spatially autocorrelated (Moran's I),
how does community similarity decay with distance (the variogram beside the Mantel already in
`stats.py`), and does a community track an environmental gradient (a rank trend with a permutation
p). All from sample coordinates, so a study without them refuses rather than inventing a space.
"""

from __future__ import annotations

from typing import Any

import numpy as np

DEFAULT_PERMUTATIONS = 999
DEFAULT_SEED = 17


def haversine_matrix(latitude: np.ndarray, longitude: np.ndarray) -> np.ndarray:
    """Great-circle distance in kilometres between every pair of samples."""
    lat = np.radians(np.asarray(latitude, dtype=float))
    lon = np.radians(np.asarray(longitude, dtype=float))
    delta_lat = lat[:, None] - lat[None, :]
    delta_lon = lon[:, None] - lon[None, :]
    a = (
        np.sin(delta_lat / 2) ** 2
        + np.cos(lat[:, None]) * np.cos(lat[None, :]) * np.sin(delta_lon / 2) ** 2
    )
    return 6371.0 * 2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def _weights(distances: np.ndarray, k: int | None) -> np.ndarray:
    """Row-standardised spatial weights: inverse distance, or the k nearest neighbours."""
    n = distances.shape[0]
    weights = np.zeros((n, n))
    if k is None:
        with np.errstate(divide="ignore"):
            weights = 1.0 / np.where(distances > 0, distances, np.inf)
        weights[~np.isfinite(weights)] = 0.0
    else:
        for row in range(n):
            order = np.argsort(distances[row])[1 : k + 1]
            weights[row, order] = 1.0
    row_sums = weights.sum(axis=1, keepdims=True)
    return np.divide(weights, np.maximum(row_sums, 1e-12))


def morans_i(
    values: np.ndarray,
    latitude: np.ndarray,
    longitude: np.ndarray,
    *,
    k: int | None = None,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """Moran's I: whether neighbouring samples resemble each other more than chance."""
    trait = np.asarray(values, dtype=float)
    if trait.size < 5:
        return {"available": False, "reason": "spatial autocorrelation needs at least five samples"}
    if np.isnan(trait).any():
        return {"available": False, "reason": "the variable carries missing values"}
    distances = haversine_matrix(latitude, longitude)
    weights = _weights(distances, k)
    centred = trait - trait.mean()
    denominator = float((centred**2).sum())
    if denominator <= 0:
        return {"available": False, "reason": "the variable is constant"}

    def statistic(vector: np.ndarray) -> float:
        centred_vector = vector - vector.mean()
        return float(
            (centred_vector @ weights @ centred_vector) / (centred_vector @ centred_vector)
        )

    observed = statistic(trait)
    expectation = -1.0 / (trait.size - 1)
    rng = np.random.default_rng(seed)
    greater = 0
    two_sided = 0
    for _ in range(permutations):
        permuted = statistic(rng.permutation(trait))
        greater += permuted >= observed
        two_sided += abs(permuted) >= abs(observed)
    return {
        "available": True,
        "metric": "morans_i",
        "i": round(observed, 5),
        "expected": round(expectation, 5),
        "p_greater": round((greater + 1) / (permutations + 1), 4),
        "p_two_sided": round((two_sided + 1) / (permutations + 1), 4),
        "permutations": permutations,
        "weights": "k nearest neighbours" if k else "inverse distance",
        "mean_neighbour_km": round(float(distances[distances > 0].mean()), 1),
        "interpretation": (
            "clustered: neighbours resemble each other"
            if observed > expectation and (greater + 1) / (permutations + 1) <= 0.05
            else "dispersed"
            if observed < expectation
            else "no structure"
        ),
    }


def variogram(
    values: np.ndarray,
    latitude: np.ndarray,
    longitude: np.ndarray,
    *,
    bins: int = 8,
) -> dict[str, Any]:
    """Semivariance against distance, the companion to a Mantel test."""
    trait = np.asarray(values, dtype=float)
    if trait.size < 5:
        return {"available": False, "reason": "a variogram needs at least five samples"}
    distances = haversine_matrix(latitude, longitude)
    rows, cols = np.triu_indices(trait.size, k=1)
    d = distances[rows, cols]
    half = 0.5 * (trait[rows] - trait[cols]) ** 2
    edges = np.quantile(d, np.linspace(0, 1, bins + 1))
    edges = np.unique(edges)
    out = []
    for lower, upper in zip(edges[:-1], edges[1:], strict=True):
        mask = (d >= lower) & (d < upper)
        if mask.sum() < 3:
            continue
        out.append(
            {
                "mean_km": round(float(d[mask].mean()), 1),
                "semivariance": round(float(half[mask].mean()), 6),
                "pairs": int(mask.sum()),
            }
        )
    if len(out) < 2:
        return {"available": False, "reason": "too few distance bins with enough pairs"}
    return {
        "available": True,
        "bins": out,
        "trend": "increasing"
        if out[-1]["semivariance"] > out[0]["semivariance"]
        else "flat or falling",
    }


def gradient_response(
    values: np.ndarray,
    gradient: np.ndarray,
    *,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """Does a variable track an environmental gradient? A rank correlation with a permutation p."""
    trait = np.asarray(values, dtype=float)
    axis = np.asarray(gradient, dtype=float)
    if trait.size != axis.size:
        return {"available": False, "reason": "one gradient value per sample is required"}
    usable = np.isfinite(trait) & np.isfinite(axis)
    trait, axis = trait[usable], axis[usable]
    if trait.size < 5:
        return {
            "available": False,
            "reason": "a gradient response needs at least five complete samples",
        }

    def rho(a: np.ndarray, b: np.ndarray) -> float:
        ra = np.argsort(np.argsort(a)).astype(float)
        rb = np.argsort(np.argsort(b)).astype(float)
        return float(np.corrcoef(ra, rb)[0, 1])

    observed = rho(trait, axis)
    rng = np.random.default_rng(seed)
    hits = sum(
        1 for _ in range(permutations) if abs(rho(rng.permutation(trait), axis)) >= abs(observed)
    )
    return {
        "available": True,
        "metric": "gradient_response",
        "rho": round(observed, 4),
        "p": round((hits + 1) / (permutations + 1), 4),
        "n": int(trait.size),
        "permutations": permutations,
        "direction": "increasing" if observed > 0 else "decreasing",
    }
