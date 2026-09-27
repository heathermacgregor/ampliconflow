"""Phylogenetic signal: Pagel's lambda and Blomberg's K, from the legacy `pagels_lambda.py`
and `phylogenetic_signal.py`, which called R through phytools.

Both are generalised least squares on the phylogenetic covariance: lambda rescales the covariance
towards a star phylogeny, and K compares the trait's mean squared error under that covariance with
its error when the phylogeny is ignored. A permutation p is reported beside each, because the
asymptotic test for lambda assumes normality that a small trait vector rarely has.
"""

from __future__ import annotations

from typing import Any

import numpy as np

DEFAULT_PERMUTATIONS = 999
DEFAULT_SEED = 17


def _gls_loglik(values: np.ndarray, covariance: np.ndarray) -> float:
    n = values.size
    ones = np.ones((n, 1))
    try:
        inverse = np.linalg.inv(covariance)
    except np.linalg.LinAlgError:
        covariance = covariance + np.eye(n) * 1e-8
        inverse = np.linalg.inv(covariance)
    intercept = float(np.linalg.solve(ones.T @ inverse @ ones, ones.T @ inverse @ values)[0])
    residual = values - intercept
    quadratic = float(residual.T @ inverse @ residual)
    sign, logdet = np.linalg.slogdet(covariance)
    if sign <= 0 or quadratic <= 0:
        return float("-inf")
    return float(-0.5 * (n * np.log(quadratic / n) + logdet))


def _lambda_covariance(covariance: np.ndarray, lam: float) -> np.ndarray:
    diagonal = np.diag(np.diag(covariance))
    return lam * covariance + (1 - lam) * diagonal


def pagels_lambda(
    values: np.ndarray,
    covariance: np.ndarray,
    *,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
    grid: np.ndarray | None = None,
) -> dict[str, Any]:
    """Pagel's lambda: 1 keeps the phylogeny, 0 makes it a star, by maximum likelihood."""
    trait = np.asarray(values, dtype=float)
    cov = np.asarray(covariance, dtype=float)
    if trait.size != cov.shape[0] or trait.size < 3:
        return {
            "available": False,
            "reason": "one trait value per tip is required, and at least three",
        }
    if cov.shape[0] != cov.shape[1]:
        return {"available": False, "reason": "the covariance must be square"}
    grid = np.linspace(0.0, 1.0, 21) if grid is None else np.asarray(grid)
    scores = {float(lam): _gls_loglik(trait, _lambda_covariance(cov, float(lam))) for lam in grid}
    best = max(scores, key=lambda lam: scores[lam])
    null = scores[0.0]
    statistic = 2 * (scores[best] - null)
    from scipy.stats import chi2  # noqa: PLC0415 - the extra carries it

    p_asymptotic = float(chi2.sf(max(statistic, 0.0), 1)) / 2 if statistic > 0 else 1.0

    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        shuffled = rng.permutation(trait)
        perm_scores = {
            float(lam): _gls_loglik(shuffled, _lambda_covariance(cov, float(lam))) for lam in grid
        }
        perm_best = max(perm_scores, key=lambda lam: perm_scores[lam])
        if perm_best >= best:
            hits += 1
    return {
        "available": True,
        "metric": "pagels_lambda",
        "lambda": round(float(best), 3),
        "log_likelihood": round(float(scores[best]), 4),
        "log_likelihood_at_zero": round(float(null), 4),
        "likelihood_ratio": round(float(max(statistic, 0.0)), 4),
        "p_asymptotic": round(p_asymptotic, 4),
        "p_permutation": round((hits + 1) / (permutations + 1), 4),
        "permutations": permutations,
        "profile": {str(round(lam, 2)): round(scores[lam], 4) for lam in sorted(scores)},
        "note": (
            "lambda near 1 is phylogenetic signal and near 0 is none; the permutation p is safer"
        ),
    }


def blombergs_k(
    values: np.ndarray,
    covariance: np.ndarray,
    *,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """Blomberg's K: trait error under the phylogeny against error without it.

    K near 1 is what Brownian motion predicts, below 1 is less signal than that, above 1 is more.
    The expectation under Brownian motion depends on the tree's shape, so the value is reported with
    a permutation p rather than a bare verdict.
    """
    trait = np.asarray(values, dtype=float)
    cov = np.asarray(covariance, dtype=float)
    n = trait.size
    if trait.size != cov.shape[0] or n < 3:
        return {
            "available": False,
            "reason": "one trait value per tip is required, and at least three",
        }

    def ratio(vector: np.ndarray) -> float:
        centred = vector - vector.mean()
        mse_plain = float((centred**2).sum()) / (n - 1)
        try:
            inverse = np.linalg.inv(cov)
        except np.linalg.LinAlgError:
            inverse = np.linalg.inv(cov + np.eye(n) * 1e-8)
        mse_phylogenetic = float(centred.T @ inverse @ centred) / (n - 1)
        return mse_plain / mse_phylogenetic if mse_phylogenetic > 0 else float("nan")

    observed = ratio(trait)
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        if ratio(rng.permutation(trait)) >= observed:
            hits += 1
    return {
        "available": True,
        "metric": "blombergs_k",
        "k": round(float(observed), 4),
        "p": round((hits + 1) / (permutations + 1), 4),
        "permutations": permutations,
        "n_tips": int(n),
        "note": (
            "K near 1 matches Brownian motion; the p is one-sided for K above the permuted values"
        ),
    }
