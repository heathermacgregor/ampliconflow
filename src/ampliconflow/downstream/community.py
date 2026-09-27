"""Community state typing and the batch-bias audit, from the legacy `diversity/clustering.py`.

The legacy `run_community_state_typing` took a centred log-ratio transform, clustered with k-means
(and k-medoids when scikit-learn-extra was present), scored every k with a silhouette coefficient
and subsampled when a study was large. `audit_batch_bias` in that file asked whether the resulting
states were really just the batch.

Both are kept and made cheaper: the silhouette is computed from one distance matrix instead of a
scikit-learn call per k, and the batch audit uses the adjusted Rand index with a permutation p, so a
state that merely tracks a batch is visible rather than implied.
"""

from __future__ import annotations

from typing import Any

import numpy as np

DEFAULT_MAX_K = 10
DEFAULT_PSEUDOCOUNT = 1.0
DEFAULT_SEED = 17
SILHOUETTE_SAMPLE = 2000


def clr(counts: np.ndarray, *, pseudocount: float = DEFAULT_PSEUDOCOUNT) -> np.ndarray:
    """Centred log-ratio of the counts, the transform the legacy applied before clustering."""
    matrix = np.asarray(counts, dtype=float) + pseudocount
    proportions = matrix / np.maximum(matrix.sum(axis=1, keepdims=True), 1e-12)
    logged = np.log(proportions)
    return logged - logged.mean(axis=1, keepdims=True)


def silhouette(labels: np.ndarray, points: np.ndarray) -> float:
    """Mean silhouette coefficient from one distance matrix, no scikit-learn."""
    labels = np.asarray(labels)
    unique = np.unique(labels)
    if unique.size < 2 or points.shape[0] < 3:
        return float("nan")
    diff = points[:, None, :] - points[None, :, :]
    distances = np.sqrt((diff**2).sum(axis=2))
    scores = np.zeros(points.shape[0])
    for index in range(points.shape[0]):
        own = labels == labels[index]
        own[index] = False
        if not own.any():
            continue
        a = distances[index, own].mean()
        b = min(
            distances[index, labels == other].mean()
            for other in unique
            if other != labels[index] and (labels == other).any()
        )
        scores[index] = (b - a) / max(a, b) if max(a, b) > 0 else 0.0
    return float(scores.mean())


def kmeans(
    points: np.ndarray, k: int, *, seed: int = DEFAULT_SEED, restarts: int = 10
) -> np.ndarray:
    """k-means with several restarts, keeping the tightest assignment."""
    rng = np.random.default_rng(seed)
    best_labels, best_inertia = None, np.inf
    for _ in range(restarts):
        centres = points[rng.choice(points.shape[0], size=k, replace=False)]
        labels = np.zeros(points.shape[0], dtype=int)
        for _ in range(100):
            distances = ((points[:, None, :] - centres[None, :, :]) ** 2).sum(axis=2)
            new_labels = distances.argmin(axis=1)
            if np.array_equal(new_labels, labels):
                break
            labels = new_labels
            for index in range(k):
                member = points[labels == index]
                if member.size:
                    centres[index] = member.mean(axis=0)
        inertia = float(((points - centres[labels]) ** 2).sum())
        if inertia < best_inertia:
            best_labels, best_inertia = labels, inertia
    return best_labels if best_labels is not None else np.zeros(points.shape[0], dtype=int)


def community_state_typing(
    counts: np.ndarray,
    *,
    max_k: int = DEFAULT_MAX_K,
    seed: int = DEFAULT_SEED,
    silhouette_sample: int = SILHOUETTE_SAMPLE,
) -> dict[str, Any]:
    """Cluster the samples into community states, choosing k by silhouette coefficient."""
    if counts.shape[0] < 6:
        return {"available": False, "reason": "state typing needs at least six samples"}
    points = clr(counts)
    sample = points
    if points.shape[0] > silhouette_sample:
        rng = np.random.default_rng(seed)
        sample = points[rng.choice(points.shape[0], size=silhouette_sample, replace=False)]
    profile: dict[int, float] = {}
    for k in range(2, min(max_k, sample.shape[0] - 1) + 1):
        labels = kmeans(sample, k, seed=seed)
        score = silhouette(labels, sample)
        if np.isfinite(score):
            profile[k] = round(score, 4)
    if not profile:
        return {"available": False, "reason": "no k produced a usable silhouette"}
    best_k = max(profile, key=lambda k: profile[k])
    labels = kmeans(points, best_k, seed=seed)
    sizes = {int(state): int((labels == state).sum()) for state in np.unique(labels)}
    return {
        "available": True,
        "transform": "clr",
        "k": int(best_k),
        "silhouette": profile[best_k],
        "silhouette_profile": {str(k): v for k, v in sorted(profile.items())},
        "labels": [int(value) for value in labels],
        "sizes": sizes,
        "samples": int(points.shape[0]),
    }


def adjusted_rand(labels: np.ndarray, other: np.ndarray) -> float:
    """Adjusted Rand index between two labellings, from their contingency table."""
    labels = np.asarray(labels)
    other = np.asarray(other)
    table = np.zeros((np.unique(labels).size, np.unique(other).size), dtype=float)
    left = {value: i for i, value in enumerate(np.unique(labels))}
    right = {value: i for i, value in enumerate(np.unique(other))}
    for a, b in zip(labels, other, strict=True):
        table[left[a], right[b]] += 1
    comb2 = lambda x: x * (x - 1) / 2  # noqa: E731 - the index formula reads better inline
    sum_ij = comb2(table).sum()
    sum_i = comb2(table.sum(axis=1)).sum()
    sum_j = comb2(table.sum(axis=0)).sum()
    total = comb2(len(labels))
    expected = sum_i * sum_j / total if total else 0.0
    maximum = (sum_i + sum_j) / 2
    return float((sum_ij - expected) / (maximum - expected)) if maximum != expected else 0.0


def batch_bias_audit(
    labels: list[int],
    batch: list[str],
    *,
    permutations: int = 999,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """Do the community states line up with the batch? A high ARI with a small p says yes."""
    states = np.asarray(labels)
    batches = np.asarray([str(value) for value in batch])
    if states.size != batches.size:
        return {"available": False, "reason": "one batch label per sample is required"}
    if np.unique(batches).size < 2 or np.unique(states).size < 2:
        return {"available": False, "reason": "needs at least two states and two batches"}
    observed = adjusted_rand(states, batches)
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        if adjusted_rand(states, rng.permutation(batches)) >= observed:
            hits += 1
    composition = {
        str(batch): {
            str(state): int(((batches == batch) & (states == state)).sum())
            for state in np.unique(states)
        }
        for batch in np.unique(batches)
    }
    return {
        "available": True,
        "samples": int(states.size),
        "states": int(np.unique(states).size),
        "batches": int(np.unique(batches).size),
        "adjusted_rand": round(observed, 4),
        "p": round((hits + 1) / (permutations + 1), 4),
        "permutations": permutations,
        "composition": composition,
        "verdict": (
            "states align with the batch; treat them as batch artefacts until shown otherwise"
            if observed > 0.3 and (hits + 1) / (permutations + 1) <= 0.05
            else "no strong evidence that the states are the batch"
        ),
    }
