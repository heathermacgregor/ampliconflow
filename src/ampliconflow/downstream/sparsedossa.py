"""Synthetic microbial communities with a known truth, in the sparseDOSSA idiom.

sparseDOSSA generates community tables whose features are correlated in a controlled way and
whose sparsity, mean abundance and dispersion are set by the user, so a method can be scored
against the truth it was given. This is the same idea in numpy: a Gaussian copula in log
space, rank-transformed to counts, with planted feature-feature edges and planted group
effects.

Why it lives in the package: every network or differential-abundance method needs a way to be
tested, and testing on a real study gives no truth to score against. Without a generator the
methods can only be described, not validated.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class SyntheticCommunity:
    """A generated table plus the truth used to generate it."""

    counts: np.ndarray                 # samples x features, integers
    samples: list[str]
    features: list[str]
    groups: list[str]
    edges: set = field(default_factory=set)
    differential: dict = field(default_factory=dict)   # feature -> fold change
    precision: np.ndarray | None = None


def _precision_matrix(n_features: int, n_edges: int, *, rng: np.random.Generator,
                      partial: float = 0.35) -> np.ndarray:
    """A sparse positive-definite precision matrix with planted partial correlations."""
    omega = np.eye(n_features)
    planted = set()
    attempts = 0
    while len(planted) < n_edges and attempts < n_edges * 20:
        attempts += 1
        i, j = rng.choice(n_features, size=2, replace=False)
        key = (min(i, j), max(i, j))
        if key in planted:
            continue
        sign = 1.0 if rng.random() < 0.5 else -1.0
        omega[i, j] = omega[j, i] = sign * partial
        planted.add(key)
    # Diagonal dominance keeps it positive definite without a condition-number lottery.
    for index in range(n_features):
        omega[index, index] = 1.0 + np.abs(omega[index]).sum()
    return omega


def generate(*, n_samples: int = 120, n_features: int = 60, sparsity: float = 0.6,
             n_edges: int = 60, effect_fraction: float = 0.1, effect_size: float = 1.5,
             mean_abundance: float = 200.0, seed: int = 17,
             groups: tuple[str, str] = ("control", "treated")) -> SyntheticCommunity:
    """Generate a two-group community with planted edges and planted effects.

    ``sparsity`` is the target share of zeros, ``effect_fraction`` the share of features that
    differ between groups, and ``effect_size`` the log2 fold change applied to them.
    """
    rng = np.random.default_rng(seed)
    omega = _precision_matrix(n_features, n_edges, rng=rng)
    covariance = np.linalg.inv(omega)
    scale = np.sqrt(np.diag(covariance))
    correlation = covariance / np.outer(scale, scale)
    normal = rng.multivariate_normal(np.zeros(n_features), correlation, size=n_samples)

    # Zero inflation: the lowest quantile of each feature is set to zero, which reproduces the
    # sparsity structure of real amplicon tables without breaking the correlation pattern.
    for column in range(n_features):
        threshold = np.quantile(normal[:, column], sparsity)
        normal[normal[:, column] <= threshold, column] = np.nan

    # Normal-to-anything: rank the non-missing values into a log-normal abundance.
    counts = np.zeros((n_samples, n_features), dtype=int)
    for column in range(n_features):
        present = ~np.isnan(normal[:, column])
        ranks = np.argsort(np.argsort(normal[present, column]))
        values = rng.negative_binomial(2, 0.1, size=ranks.size) if ranks.size else np.array([])
        abundance = mean_abundance * (values / max(values.mean(), 1e-9))
        counts[np.where(present)[0], column] = np.maximum(1, np.rint(abundance)).astype(int)

    labels = np.array([groups[index % 2] for index in range(n_samples)])
    differential = {}
    n_effects = max(1, int(round(effect_fraction * n_features)))
    for column in rng.choice(n_features, size=n_effects, replace=False):
        fold = effect_size if rng.random() < 0.5 else 1.0 / effect_size
        counts[labels == groups[1], column] = np.maximum(
            1, np.rint(counts[labels == groups[1], column] * fold)).astype(int)
        differential[f"f{column:03d}"] = float(fold)

    edges = {(f"f{i:03d}", f"f{j:03d}") for i in range(n_features) for j in range(i + 1, n_features)
             if omega[i, j] != 0}
    return SyntheticCommunity(
        counts=counts,
        samples=[f"s{index:03d}" for index in range(n_samples)],
        features=[f"f{index:03d}" for index in range(n_features)],
        groups=list(labels),
        edges=edges,
        differential=differential,
        precision=omega,
    )
