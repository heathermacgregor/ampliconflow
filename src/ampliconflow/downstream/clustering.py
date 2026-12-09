"""Sample clustering over a distance matrix: PAM with a silhouette-based choice of k.

Communities are often described as falling into discrete types. Whether they do is a
question about the data, not about the method, so the number of types is chosen by silhouette
and the answer is allowed to be "one gradient": a curve with no clear peak means a discrete
typology would be an artefact of forcing k groups onto continuous variation.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def silhouette(distances: np.ndarray, labels: np.ndarray) -> float:
    """Mean silhouette for a precomputed distance matrix and a labelling."""
    matrix = np.asarray(distances, dtype=float)
    labels = np.asarray(labels)
    unique = np.unique(labels)
    if unique.size < 2:
        return -1.0
    scores = []
    for index in range(matrix.shape[0]):
        own = labels == labels[index]
        own[index] = False
        same = matrix[index, own]
        a = same.mean() if same.size else 0.0
        b = min(matrix[index, labels == other].mean() for other in unique if other != labels[index])
        denominator = max(a, b)
        scores.append(0.0 if denominator == 0 else (b - a) / denominator)
    return float(np.mean(scores))


def pam(distances: np.ndarray, k: int, *, seed: int = 7, iterations: int = 60):
    """Partitioning around medoids: k real samples act as the centres of their clusters."""
    matrix = np.asarray(distances, dtype=float)
    n = matrix.shape[0]
    rng = np.random.default_rng(seed)
    medoids = list(rng.choice(n, size=k, replace=False))
    labels = matrix[:, medoids].argmin(axis=1)
    for _ in range(iterations):
        labels = matrix[:, medoids].argmin(axis=1)
        updated = []
        for cluster in range(k):
            members = np.where(labels == cluster)[0]
            if members.size == 0:
                updated.append(int(rng.integers(0, n)))
                continue
            within = matrix[np.ix_(members, members)].sum(axis=1)
            updated.append(int(members[within.argmin()]))
        if sorted(updated) == sorted(medoids):
            break
        medoids = updated
    return np.asarray(medoids), labels


@dataclass
class ClusteringResult:
    silhouette: dict
    chosen: int
    score: float
    labels: np.ndarray | None
    medoids: np.ndarray | None


def choose_k(distances: np.ndarray, *, k_range=None, seed: int = 7) -> ClusteringResult:
    """Run PAM for every k in range and keep the one with the best silhouette."""
    matrix = np.asarray(distances, dtype=float)
    n = matrix.shape[0]
    if k_range is None:
        k_range = range(2, min(9, n))
    scores = {}
    best = (None, -2.0, None, None)
    for k in k_range:
        if k >= n:
            break
        medoids, labels = pam(matrix, k, seed=seed)
        if np.unique(labels).size < 2:
            continue
        score = silhouette(matrix, labels)
        scores[int(k)] = score
        if score > best[1]:
            best = (int(k), score, labels, medoids)
    return ClusteringResult(silhouette=scores, chosen=best[0] or 0, score=best[1],
                            labels=best[2], medoids=best[3])
