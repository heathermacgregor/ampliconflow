"""SPIEC-EASI-style sparse network estimation, in numpy.

SPIEC-EASI estimates a sparse inverse covariance from CLR-transformed counts, using
neighbourhood selection (Meinshausen and Buhlmann) with a lasso path, and picks the penalty by
StARS: the largest penalty whose edge set is still stable under subsampling. This module
implements that pipeline directly, because the R package is not a dependency here and the
method is short enough to own.

Two things it does that a correlation network cannot: it estimates conditional dependence
(edges mean "associated given every other taxon"), and it chooses the penalty from stability
rather than from a p-value or a cut-off chosen to make a pretty picture.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def clr(counts: np.ndarray) -> np.ndarray:
    """Centred log-ratio with a multiplicative replacement for zeros."""
    values = np.asarray(counts, dtype=float)
    positive = values[values > 0]
    delta = 0.5 * positive.min() if positive.size else 0.5
    replaced = np.where(values <= 0, delta, values)
    logs = np.log(replaced)
    return logs - logs.mean(axis=1, keepdims=True)


def _standardise(matrix: np.ndarray) -> np.ndarray:
    centred = matrix - matrix.mean(axis=0)
    scale = centred.std(axis=0)
    scale[scale == 0] = 1.0
    return centred / scale


def _lasso_cd(X: np.ndarray, y: np.ndarray, lam: float, *, iterations: int = 200,
              tolerance: float = 1e-5) -> np.ndarray:
    """Coordinate-descent lasso, enough for neighbourhood selection on standardised data."""
    n, p = X.shape
    beta = np.zeros(p)
    residual = y.copy()
    norms = (X ** 2).sum(axis=0)
    norms[norms == 0] = 1.0
    for _ in range(iterations):
        largest_change = 0.0
        for j in range(p):
            if X[:, j].std() == 0:
                continue
            old = beta[j]
            rho = X[:, j] @ residual + old * norms[j]
            new = np.sign(rho) * max(abs(rho) - lam * n, 0.0) / norms[j]
            if new != old:
                residual -= X[:, j] * (new - old)
                beta[j] = new
                largest_change = max(largest_change, abs(new - old))
        if largest_change < tolerance:
            break
    return beta


def neighbourhood_edges(matrix: np.ndarray, lam: float) -> set:
    """Edges from the AND rule over both directions of neighbourhood selection."""
    standardised = _standardise(matrix)
    p = standardised.shape[1]
    selected = np.zeros((p, p), dtype=bool)
    for target in range(p):
        others = [index for index in range(p) if index != target]
        beta = _lasso_cd(standardised[:, others], standardised[:, target], lam)
        for position, index in enumerate(others):
            if beta[position] != 0:
                selected[target, index] = True
    edges = set()
    for i in range(p):
        for j in range(i + 1, p):
            if selected[i, j] and selected[j, i]:
                edges.add((i, j))
    return edges


def _stability(matrix: np.ndarray, lam: float, *, draws: int, subsample: float,
               rng: np.random.Generator) -> float:
    """Share of edges that disagree across subsamples; lower is more stable."""
    n = matrix.shape[0]
    size = max(10, int(n * subsample))
    counts = np.zeros((matrix.shape[1], matrix.shape[1]))
    for _ in range(draws):
        rows = rng.choice(n, size=size, replace=False)
        edges = neighbourhood_edges(matrix[rows], lam)
        for i, j in edges:
            counts[i, j] += 1
            counts[j, i] += 1
    probability = counts / max(draws, 1)
    # Instability as in StARS: twice the expected disagreement over the edge pairs.
    return float(2.0 * (probability * (1.0 - probability)).sum()
                 / max((probability > 0).sum(), 1))


@dataclass
class SparsenetResult:
    """One SPIEC-EASI fit."""

    edges: list
    penalty: float
    instability: float
    path: list
    features: list


def spieceasi(counts: np.ndarray, features: list[str], *, lambdas: int = 10,
              draws: int = 8, subsample: float = 0.8, threshold: float = 0.05,
              max_density: float = 0.15, seed: int = 17) -> SparsenetResult:
    """Fit a sparse network and choose the penalty by stability."""
    matrix = clr(counts)
    rng = np.random.default_rng(seed)
    p = matrix.shape[1]
    # The top of the path is a penalty at which nothing is selected: on standardised data that
    # is around one, because the largest possible inner product is the correlation and the
    # lasso threshold is compared against it. Starting from the observed maximum correlation
    # instead began the path already dense, which is how the first version returned a complete
    # graph for sixty features.
    path = list(np.geomspace(1.0, 0.005, lambdas))
    possible = p * (p - 1) / 2 or 1
    scored = []
    chosen = None
    for lam in path:
        edges = neighbourhood_edges(matrix, lam)
        count = len(edges)
        density = count / possible
        if count < 3:
            # A penalty that selects nothing has a perfectly stable empty graph: instability
            # is zero because there is nothing to disagree about. Skipping those penalties is
            # what stops the path from "converging" on an empty network.
            scored.append({"lambda": float(lam), "instability": 1.0, "edges": 0,
                           "density": density})
            continue
        instability = _stability(matrix, lam, draws=draws, subsample=subsample, rng=rng)
        scored.append({"lambda": float(lam), "instability": instability, "edges": count,
                       "density": density})
        if instability <= threshold and density <= max_density:
            chosen = scored[-1]
            break
    if chosen is None:
        usable = [item for item in scored if item["edges"] >= 3 and item["density"] <= max_density]
        chosen = (min(usable, key=lambda item: item["instability"]) if usable
                  else max(scored, key=lambda item: item["edges"]))
    edges = neighbourhood_edges(matrix, chosen["lambda"])
    return SparsenetResult(
        edges=[(features[i], features[j]) for i, j in sorted(edges)],
        penalty=chosen["lambda"],
        instability=chosen["instability"],
        path=scored,
        features=list(features),
    )


def score_against_truth(edges, truth) -> dict:
    """Precision, recall and F1 of an estimated edge set against a planted one."""
    estimated = {frozenset(edge) for edge in edges}
    planted = {frozenset(edge) for edge in truth}
    if not estimated and not planted:
        return {"precision": 1.0, "recall": 1.0, "f1": 1.0, "estimated": 0, "planted": 0}
    overlap = len(estimated & planted)
    precision = overlap / len(estimated) if estimated else 0.0
    recall = overlap / len(planted) if planted else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return {"precision": precision, "recall": recall, "f1": f1,
            "estimated": len(estimated), "planted": len(planted)}
