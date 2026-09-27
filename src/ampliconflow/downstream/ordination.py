"""Constrained ordination and trajectories, adapted from the legacy `diversity/beta/ordination.py`.

The legacy `run_constrained_ordination` did RDA and CCA with scikit-bio and matplotlib, and
`run_trajectory_analysis` followed group centroids through an ordination. Both are computed here in
numpy: the chi-square weighted SVD gives the same canonical axes that the CCA generalised
eigenproblem does, so scipy is not needed for it, and the permutation test is the same idea as the
one already used for PERMANOVA.
"""

from __future__ import annotations

from typing import Any

import numpy as np

DEFAULT_PERMUTATIONS = 999
DEFAULT_SEED = 17


def hellinger(counts: np.ndarray) -> np.ndarray:
    """Hellinger transform, the standard scaling for RDA on community counts."""
    matrix = np.asarray(counts, dtype=float)
    totals = matrix.sum(axis=1, keepdims=True)
    return np.sqrt(np.divide(matrix, np.maximum(totals, 1.0)))


def _explanatory(values: Any) -> np.ndarray:
    matrix = np.asarray(values, dtype=float)
    if matrix.ndim == 1:
        matrix = matrix[:, None]
    return matrix - matrix.mean(axis=0)


def rda(
    counts: np.ndarray,
    explanatory: Any,
    *,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """Redundancy analysis: how much of the community structure do these variables explain?"""
    fitted_input = hellinger(counts)
    n = fitted_input.shape[0]
    response = fitted_input - fitted_input.mean(axis=0)
    design = _explanatory(explanatory)
    if design.shape[0] != n:
        return {"available": False, "reason": "explanatory values must have one row per sample"}
    if design.shape[1] >= n - 1:
        return {"available": False, "reason": "more explanatory columns than samples allow"}

    def constrained_inertia(matrix: np.ndarray) -> float:
        beta = np.linalg.pinv(matrix) @ response
        return float(((matrix @ beta) ** 2).sum())

    total = float((response**2).sum())
    constrained = constrained_inertia(design)
    residual = max(total - constrained, 0.0)
    predictors = design.shape[1]
    degrees = n - predictors - 1
    f_stat = (
        (constrained / predictors) / (residual / degrees)
        if residual > 0 and degrees > 0
        else float("nan")
    )

    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        if constrained_inertia(design[rng.permutation(n)]) >= constrained:
            hits += 1

    beta = np.linalg.pinv(design) @ response
    fitted = design @ beta
    singular = np.linalg.svd(fitted, compute_uv=False)
    eigenvalues = singular**2
    share = eigenvalues / eigenvalues.sum() if eigenvalues.sum() else eigenvalues
    return {
        "available": True,
        "method": "rda",
        "samples": n,
        "predictors": predictors,
        "constrained_inertia": round(constrained, 5),
        "total_inertia": round(total, 5),
        "r2": round(constrained / total, 5) if total else None,
        "adjusted_r2": round(1 - (1 - constrained / total) * (n - 1) / degrees, 5)
        if total and degrees > 0
        else None,
        "f": round(float(f_stat), 4) if np.isfinite(f_stat) else None,
        "p": round((hits + 1) / (permutations + 1), 4),
        "permutations": permutations,
        "axes": [round(float(v), 5) for v in share[:5]],
    }


def cca(
    counts: np.ndarray,
    explanatory: Any,
    *,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """Canonical correspondence analysis, by chi-square weighted SVD.

    Equal to the generalised eigenproblem the legacy solved, without scipy: the singular values of
    the weighted fitted chi-square standardised matrix are the canonical correlations.
    """
    matrix = np.asarray(counts, dtype=float)
    n = matrix.shape[0]
    design = _explanatory(explanatory)
    if design.shape[0] != n:
        return {"available": False, "reason": "explanatory values must have one row per sample"}
    grand = matrix.sum()
    if grand <= 0:
        return {"available": False, "reason": "empty community matrix"}
    row_weights = matrix.sum(axis=1) / grand
    column_weights = matrix.sum(axis=0) / grand
    if (column_weights == 0).any():
        matrix = matrix[:, column_weights > 0]
        column_weights = column_weights[column_weights > 0]
    expected = np.outer(row_weights, column_weights) * grand
    with np.errstate(divide="ignore", invalid="ignore"):
        standardised = (matrix - expected) / np.sqrt(np.outer(row_weights, column_weights) * grand)
    standardised = np.nan_to_num(standardised)

    def weighted_r2(values: np.ndarray) -> float:
        beta = np.linalg.pinv(values) @ standardised
        fitted = values @ beta
        weighted = np.sqrt(row_weights)[:, None] * fitted
        return float((weighted**2).sum())

    observed = weighted_r2(design)
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        if weighted_r2(design[rng.permutation(n)]) >= observed:
            hits += 1

    beta = np.linalg.pinv(design) @ standardised
    fitted = design @ beta
    weighted = np.sqrt(row_weights)[:, None] * fitted
    singular = np.linalg.svd(weighted, compute_uv=False)
    return {
        "available": True,
        "method": "cca",
        "samples": n,
        "predictors": design.shape[1],
        "constrained_inertia": round(observed, 5),
        "canonical_correlations": [round(float(min(v, 1.0)), 4) for v in singular[:5]],
        "p": round((hits + 1) / (permutations + 1), 4),
        "permutations": permutations,
    }


def trajectory(ordinates: np.ndarray, order_values: list[Any], *, ndim: int = 2) -> dict[str, Any]:
    """Follow group centroids through an ordination, in the order the levels come in.

    The legacy `run_trajectory_analysis` tracked how a community moved across a series; this returns
    the step lengths, the total path, the end-to-end displacement and the straightness of the walk,
    so a wandering series and a directed one are distinguishable.
    """
    coords = np.asarray(ordinates, dtype=float)
    if coords.ndim != 2:
        return {"available": False, "reason": "ordinates must be a samples by axes matrix"}
    if coords.shape[0] != len(order_values):
        return {"available": False, "reason": "one order value per sample is required"}
    levels = list(dict.fromkeys(order_values))  # first-seen order is the trajectory order
    if len(levels) < 3:
        return {"available": False, "reason": "a trajectory needs at least three steps"}
    axes = min(ndim, coords.shape[1])
    centroids = {
        str(level): coords[[i for i, v in enumerate(order_values) if v == level], :axes].mean(
            axis=0
        )
        for level in levels
    }
    steps: list[dict[str, Any]] = [
        {
            "from": str(levels[i]),
            "to": str(levels[i + 1]),
            "distance": round(
                float(np.linalg.norm(centroids[str(levels[i + 1])] - centroids[str(levels[i])])), 5
            ),
        }
        for i in range(len(levels) - 1)
    ]
    path = float(sum(step["distance"] for step in steps))
    displacement = float(np.linalg.norm(centroids[str(levels[-1])] - centroids[str(levels[0])]))
    return {
        "available": True,
        "levels": [str(level) for level in levels],
        "axis_count": axes,
        "centroids": {
            name: [round(float(v), 5) for v in point] for name, point in centroids.items()
        },
        "samples_per_level": {
            str(level): sum(1 for v in order_values if v == level) for level in levels
        },
        "steps": steps,
        "path_length": round(path, 5),
        "displacement": round(displacement, 5),
        "straightness": round(displacement / path, 4) if path > 0 else None,
    }
