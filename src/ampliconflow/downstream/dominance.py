"""L-infinity normalisation and the dominance partition it implies.

Dividing each sample by its own maximum keeps zeros, needs no parameter, and makes the largest
feature the reference. The partition that follows is descriptive rather than imposed: samples
are grouped by which taxon dominates them, and that grouping is a property of the data rather
than a model fitted to it.

It is deliberately not offered as a differential-abundance normalisation. In the benchmark it
kept a false discovery proportion of 0.95 in the compositional-bias regime, which is what a
scaling that preserves the dominant taxon's dominance should do and is useless for testing.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def linf(counts: np.ndarray) -> np.ndarray:
    values = np.asarray(counts, dtype=float)
    peak = values.max(axis=1, keepdims=True)
    return np.divide(values, np.maximum(peak, 1e-9))


@dataclass
class DominanceStructure:
    assignment: list[str]
    shares: dict
    ambiguous: list[int]


def dominance_sets(counts: np.ndarray, features: list[str], *,
                   minimum_share: float = 0.2) -> DominanceStructure:
    """Group samples by their dominant feature, and say which ones are not dominant at all.

    A sample whose largest taxon holds less than ``minimum_share`` of its reads has no
    dominant taxon; calling it a type would invent one.
    """
    values = np.asarray(counts, dtype=float)
    totals = np.maximum(values.sum(axis=1, keepdims=True), 1.0)
    proportions = values / totals
    best = proportions.argmax(axis=1)
    peak = proportions[np.arange(values.shape[0]), best]
    assignment = []
    ambiguous = []
    for row in range(values.shape[0]):
        if peak[row] < minimum_share:
            assignment.append("no dominant taxon")
            ambiguous.append(row)
        else:
            assignment.append(features[best[row]])
    counts_by_type = {}
    for name in assignment:
        counts_by_type[name] = counts_by_type.get(name, 0) + 1
    return DominanceStructure(assignment=assignment, shares=counts_by_type,
                              ambiguous=ambiguous)
