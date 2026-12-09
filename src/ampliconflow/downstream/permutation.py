"""PERMANOVA with restricted permutations, and a geometry check for the distance itself.

Two things PERMANOVA quietly assumes, both of which fail in the designs this pipeline meets.

Exchangeability: with repeated measures, a mesocosm sampled six times is not six independent
samples, so permuting all labels invents designs the study never had. Restricted permutation
inside each subject keeps the repeated structure intact, which is the standard remedy and the
one `adonis` calls `strata`.

Euclidean geometry: the sum-of-squares partition is valid for any dissimilarity, because it is
computed from distances and not from coordinates. What is not valid is treating the result as
if it came from an Euclidean space: a non-Euclidean distance yields negative eigenvalues in the
ordination, and post-hoc or dispersion tests built on those axes inherit the distortion. The
geometry report states how much of the variation sits on negative axes so the reader can judge.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class PermanovaResult:
    pseudo_f: float
    p_value: float
    r_squared: float
    permutations: int
    strata: str | None


def _pseudo_f(distances: np.ndarray, labels: np.ndarray) -> tuple[float, float]:
    values = np.asarray(distances, dtype=float)
    labels = np.asarray(labels)
    n = len(labels)
    present = sorted(set(labels))
    total = (values ** 2).sum() / (2.0 * n)
    within = 0.0
    for level in present:
        index = np.where(labels == level)[0]
        if index.size < 2:
            continue
        within += (values[np.ix_(index, index)] ** 2).sum() / (2.0 * index.size)
    between = total - within
    k = len(present)
    if within <= 0 or k < 2 or n - k <= 0:
        return 0.0, 0.0
    return (between / (k - 1)) / (within / (n - k)), between / total


def permanova(distances: np.ndarray, labels, *, strata=None, permutations: int = 999,
              seed: int = 7) -> PermanovaResult:
    """PERMANOVA, permuting freely or within strata when a repeated-measures design is given."""
    labels = np.asarray(labels)
    observed, r_squared = _pseudo_f(distances, labels)
    generator = np.random.default_rng(seed)
    exceed = 0
    if strata is None:
        for _ in range(permutations):
            if _pseudo_f(distances, generator.permutation(labels))[0] >= observed:
                exceed += 1
        return PermanovaResult(observed, (exceed + 1) / (permutations + 1), r_squared,
                               permutations, None)

    strata = np.asarray(strata)
    blocks = [np.where(strata == level)[0] for level in sorted(set(strata))]
    for _ in range(permutations):
        shuffled = labels.copy()
        for block in blocks:
            shuffled[block] = labels[generator.permutation(block)]
        if _pseudo_f(distances, shuffled)[0] >= observed:
            exceed += 1
    return PermanovaResult(observed, (exceed + 1) / (permutations + 1), r_squared,
                           permutations, "within-subject")


@dataclass
class Geometry:
    negative_share: float
    largest_negative: float
    warning: str | None


def geometry_report(distances: np.ndarray) -> Geometry:
    """How much of a dissimilarity is not Euclidean.

    The Gower-centred matrix of a Euclidean distance is positive semi-definite; any negative
    eigenvalues are the amount by which the distance is not. A small share is ordinary and
    harmless. A large one means ordination axes and anything computed from them describe a
    space that does not exist.
    """
    values = np.asarray(distances, dtype=float)
    n = values.shape[0]
    centring = np.eye(n) - np.ones((n, n)) / n
    gower = -0.5 * centring @ (values ** 2) @ centring
    eigenvalues = np.linalg.eigvalsh(gower)
    negative = eigenvalues[eigenvalues < 0]
    total = np.abs(eigenvalues).sum() or 1.0
    share = float(np.abs(negative).sum() / total)
    worst = float(negative.min()) if negative.size else 0.0
    warning = None
    if share > 0.05:
        warning = (f"{share:.1%} of the variation sits on negative axes: the distance is not "
                   f"Euclidean, so ordination axes and dispersion tests inherit that distortion")
    return Geometry(share, worst, warning)
