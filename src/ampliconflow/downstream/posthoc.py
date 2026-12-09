"""Pairwise PERMANOVA post-hoc with a false-discovery correction.

The omnibus test says a grouping matters; it does not say which levels differ. Running every
pair and reporting the raw p values is how a study ends up with fourteen "significant"
contrasts that do not survive correction, so the correction travels with the result rather
than being left to the reader.
"""

from __future__ import annotations

import itertools
from dataclasses import dataclass

import numpy as np

from .permutation import permanova


@dataclass
class PairResult:
    first: str
    second: str
    pseudo_f: float
    p_value: float
    r_squared: float
    q_value: float
    n_first: int
    n_second: int


def benjamini_hochberg(p_values) -> np.ndarray:
    values = np.asarray(p_values, dtype=float)
    order = np.argsort(values)
    adjusted = np.empty_like(values)
    running = 1.0
    for position in range(len(values) - 1, -1, -1):
        index = order[position]
        running = min(running, values[index] * len(values) / (position + 1))
        adjusted[index] = running
    return adjusted


def pairwise_permanova(distances: np.ndarray, labels, *, permutations: int = 499,
                       alpha: float = 0.05, seed: int = 7) -> list[PairResult]:
    """Every pair of levels, corrected together as one family."""
    values = np.asarray(distances, dtype=float)
    labels = np.asarray(labels)
    levels = sorted(set(labels))
    pairs = []
    for first, second in itertools.combinations(levels, 2):
        index = np.where((labels == first) | (labels == second))[0]
        if index.size < 6:
            continue
        result = permanova(values[np.ix_(index, index)], labels[index],
                           permutations=permutations, seed=seed)
        pairs.append(PairResult(first=first, second=second, pseudo_f=result.pseudo_f,
                                p_value=result.p_value, r_squared=result.r_squared,
                                q_value=1.0, n_first=int((labels == first).sum()),
                                n_second=int((labels == second).sum())))
    if pairs:
        adjusted = benjamini_hochberg([pair.p_value for pair in pairs])
        for pair, q_value in zip(pairs, adjusted):
            pair.q_value = float(q_value)
    return pairs


def summarise(pairs: list[PairResult], alpha: float = 0.05) -> dict:
    significant = [pair for pair in pairs if pair.q_value < alpha]
    return {
        "pairs": len(pairs),
        "significant_after_correction": len(significant),
        "strongest": max(({"pair": f"{pair.first} vs {pair.second}",
                           "r2": round(pair.r_squared, 3),
                           "q": round(pair.q_value, 3)} for pair in pairs),
                         key=lambda item: item["r2"], default=None),
        "correction": "benjamini-hochberg over all pairs",
    }
