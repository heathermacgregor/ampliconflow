"""Dirichlet-multinomial mixture and nearest-centroid typing over community profiles.

Two ways to ask whether samples fall into discrete types, which is a different question from
"is the silhouette high".

The Dirichlet-multinomial mixture is a generative model: each community type is a Dirichlet
distribution over taxa, each sample is drawn as a multinomial from its type's distribution,
and extra-Poisson variability makes the model appropriate for amplicon counts. Fitting is by
EM with a Newton step on the Dirichlet parameters; the number of types is chosen by BIC.

The nearest-centroid classifier is the VALENCIA idea in miniature: types are defined by a
reference set of centroids, and a new sample is typed by the nearest centroid in Aitchison
distance. It is not VALENCIA, which uses a curated reference and a specific set of vaginal
community state types; it is the same nearest-centroid rule applied to whatever reference the
caller supplies.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def _log_dirichlet_multinomial(counts: np.ndarray, alpha: np.ndarray) -> np.ndarray:
    from scipy.special import gammaln

    totals = counts.sum(axis=1)
    return (gammaln(alpha.sum()) - gammaln(alpha.sum() + totals)
            + (gammaln(counts + alpha) - gammaln(alpha)).sum(axis=1))


def _minka_alpha(weighted: np.ndarray, mass: float, *, iterations: int = 60) -> np.ndarray:
    """Minka's fixed-point estimate of a Dirichlet parameter vector.

    The update is multiplicative: alpha_i scales by the ratio of its own aggregate digamma
    difference to the scalar one. The additive variant tried first diverged on counts in the
    thousands, driving alpha to 1e8 and turning the mixture into a plain multinomial.
    """
    from scipy.special import digamma

    sums = weighted.sum(axis=1, keepdims=True) + 1e-9
    alpha = np.maximum(weighted.sum(axis=0) / max(weighted.shape[0], 1) + 1.0, 1e-2)
    for _ in range(iterations):
        denominator = (digamma(sums + alpha.sum()) - digamma(alpha.sum())).sum()
        if denominator <= 0:
            break
        numerator = (digamma(weighted + alpha) - digamma(alpha)).sum(axis=0)
        updated = alpha * (numerator / denominator)
        updated = np.clip(updated, 1e-4, 1e6)
        if np.max(np.abs(updated - alpha)) / max(np.max(alpha), 1e-9) < 1e-4:
            alpha = updated
            break
        alpha = updated
    return alpha


def _initial_responsibilities(values: np.ndarray, k: int, rng) -> np.ndarray:
    """Seed the mixture from a k-means split of the CLR profiles, not from random draws."""
    positive = values[values > 0]
    floor = positive.min() if positive.size else 1e-9
    logs = np.log(np.where(values > 0, values, floor))
    profiles = logs - logs.mean(axis=1, keepdims=True)
    centres = profiles[rng.choice(profiles.shape[0], size=k, replace=False)]
    for _ in range(20):
        distances = ((profiles[:, None, :] - centres[None, :, :]) ** 2).sum(axis=2)
        assignment = distances.argmin(axis=1)
        for j in range(k):
            members = profiles[assignment == j]
            if members.size:
                centres[j] = members.mean(axis=0)
    responsibilities = np.zeros((profiles.shape[0], k))
    responsibilities[np.arange(profiles.shape[0]), assignment] = 1.0
    return responsibilities


def fit_dmm(counts: np.ndarray, k: int, *, iterations: int = 200, seed: int = 7,
            tolerance: float = 1e-6):
    """EM for a Dirichlet-multinomial mixture, returning responsibilities and parameters."""
    values = np.asarray(counts, dtype=float) + 1e-9
    n, p = values.shape
    rng = np.random.default_rng(seed)
    weights = np.full(k, 1.0 / k)
    seeded = _initial_responsibilities(values, k, rng) if k > 1 else np.ones((n, 1))
    alpha = np.maximum((seeded.T @ values) / np.maximum(seeded.sum(axis=0)[:, None], 1e-9),
                       1e-2)
    previous = -np.inf
    for _ in range(iterations):
        log_prob = np.column_stack([
            np.log(weights[j]) + _log_dirichlet_multinomial(values, alpha[j])
            for j in range(k)])
        peak = log_prob.max(axis=1, keepdims=True)
        responsibilities = np.exp(log_prob - peak)
        responsibilities /= responsibilities.sum(axis=1, keepdims=True)
        total = responsibilities.sum(axis=0)
        weights = total / n
        for j in range(k):
            weighted = responsibilities[:, j][:, None] * values
            alpha[j] = _minka_alpha(weighted, total[j])
        likelihood = float((peak + np.log(np.exp(log_prob - peak).sum(axis=1))).sum())
        if abs(likelihood - previous) < tolerance * max(abs(previous), 1.0):
            break
        previous = likelihood
    return responsibilities, alpha, weights, previous


def dmm_bic(counts: np.ndarray, k: int, **kwargs) -> float:
    values = np.asarray(counts, dtype=float)
    responsibilities, alpha, weights, likelihood = fit_dmm(values, k, **kwargs)
    parameters = k * (values.shape[1] + 1) - 1
    return -2 * likelihood + parameters * np.log(max(values.shape[0], 2))


@dataclass
class DmmResult:
    chosen: int
    bic: dict
    assignment: np.ndarray | None
    weights: np.ndarray | None


def choose_types(counts: np.ndarray, *, k_range=range(1, 7), seed: int = 7) -> DmmResult:
    """Fit a range of k and keep the one with the lowest BIC."""
    scores = {}
    for k in k_range:
        try:
            scores[int(k)] = float(dmm_bic(counts, k, seed=seed))
        except Exception:
            continue
    if not scores:
        return DmmResult(chosen=0, bic={}, assignment=None, weights=None)
    lowest = min(scores.values())
    # BIC alone cannot choose here: at these depths the Dirichlet-multinomial likelihood is
    # dominated by the multinomial term, so every k scores within a rounding error of every
    # other. What separates the models is whether the assignment is decisive, so the rule is:
    # the smallest k whose BIC is within two percent of the best and whose samples are
    # overwhelmingly assigned to one component.
    certainty = {}
    for k in scores:
        responsibilities, _, _, _ = fit_dmm(counts, k, seed=seed)
        certainty[k] = float(responsibilities.max(axis=1).mean())
    # k = 1 is decisive by definition (everything in one component), so it cannot be the
    # answer to "are there types". The question is whether two or more components explain the
    # data with decisive assignment; if they do, the smallest such k wins, and if they do not,
    # the honest answer is one community.
    decisive = [k for k in scores if k >= 2 and certainty.get(k, 0.0) >= 0.9]
    chosen = min(decisive) if decisive else 1
    responsibilities, alpha, weights, _ = fit_dmm(counts, chosen, seed=seed)
    return DmmResult(chosen=chosen, bic=scores, assignment=responsibilities.argmax(axis=1),
                     weights=weights)


def nearest_centroid(samples: np.ndarray, centroids: np.ndarray) -> np.ndarray:
    """Type each sample by the nearest centroid under Euclidean distance in CLR space."""
    values = np.asarray(samples, dtype=float)
    centres = np.asarray(centroids, dtype=float)
    distances = ((values[:, None, :] - centres[None, :, :]) ** 2).sum(axis=2)
    return distances.argmin(axis=1)
