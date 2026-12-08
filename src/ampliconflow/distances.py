"""Distance metrics beyond Bray-Curtis and Jaccard.

Every metric here is arithmetic that can be worked out by hand on a small table, which is why
it is implemented rather than called out to `vegan::vegdist`. Each function takes a mapping
of sample to feature to count and returns a square matrix with a diagonal of zero.

Two kinds of metric live here, and the difference matters more than the formula:

- Abundance-weighted, on proportions: Bray-Curtis, Morisita-Horn, Kulczynski, Canberra.
  Rare taxa contribute little.
- Presence/absence: Jaccard, and the Gower variant on presence. A widespread rare taxon
  counts fully.

Manhattan, Euclidean and Canberra are reported on proportions, because on raw counts they
scale with sequencing depth and would put library size into every downstream test.
"""

from __future__ import annotations

import math
from typing import Callable, Iterable, Mapping

Counts = Mapping[str, Mapping[str, int]]


def _proportions(counts: Counts) -> tuple[list[str], list[str], list[dict[str, float]]]:
    samples = list(counts)
    features = sorted({feature for row in counts.values() for feature in row})
    rows: list[dict[str, float]] = []
    for sample in samples:
        total = sum(counts[sample].values()) or 1
        rows.append({feature: counts[sample].get(feature, 0) / total for feature in features})
    return samples, features, rows


def _matrix(samples: Iterable[str], pairs: Callable[[int, int], float]) -> list[list[float]]:
    samples = list(samples)
    size = len(samples)
    matrix = [[0.0] * size for _ in range(size)]
    for i in range(size):
        for j in range(i + 1, size):
            value = pairs(i, j)
            matrix[i][j] = matrix[j][i] = value
    return matrix


def bray_curtis(counts: Counts) -> list[list[float]]:
    """Sum of absolute differences over the summed abundance. Bounded in [0, 1]."""
    samples, features, rows = _proportions(counts)

    def pair(i: int, j: int) -> float:
        numerator = sum(abs(rows[i][f] - rows[j][f]) for f in features)
        denominator = sum(rows[i][f] + rows[j][f] for f in features)
        return 0.0 if denominator == 0 else numerator / denominator

    return _matrix(samples, pair)


def jaccard(counts: Counts) -> list[list[float]]:
    """Presence/absence: one minus the shared fraction of the union."""
    samples, features, _ = _proportions(counts)

    def pair(i: int, j: int) -> float:
        a = {f for f in features if counts[samples[i]].get(f, 0) > 0}
        b = {f for f in features if counts[samples[j]].get(f, 0) > 0}
        union = a | b
        return 0.0 if not union else 1 - len(a & b) / len(union)

    return _matrix(samples, pair)


def manhattan(counts: Counts) -> list[list[float]]:
    """Sum of absolute differences on proportions."""
    samples, features, rows = _proportions(counts)
    return _matrix(samples, lambda i, j: sum(abs(rows[i][f] - rows[j][f]) for f in features))


def euclidean(counts: Counts) -> list[list[float]]:
    """Euclidean distance on proportions."""
    samples, features, rows = _proportions(counts)
    return _matrix(samples, lambda i, j: math.sqrt(sum((rows[i][f] - rows[j][f]) ** 2
                                                      for f in features)))


def canberra(counts: Counts) -> list[list[float]]:
    """Sum of |x-y|/(x+y), which weights rare features as heavily as common ones."""
    samples, features, rows = _proportions(counts)

    def pair(i: int, j: int) -> float:
        total = 0.0
        for feature in features:
            a, b = rows[i][feature], rows[j][feature]
            if a + b:
                total += abs(a - b) / (a + b)
        return total

    return _matrix(samples, pair)


def morisita_horn(counts: Counts) -> list[list[float]]:
    """Morisita-Horn similarity as a distance. Dominated by the abundant taxa."""
    samples, features, rows = _proportions(counts)

    def pair(i: int, j: int) -> float:
        a, b = rows[i], rows[j]
        sum_a = sum(a.values())
        sum_b = sum(b.values())
        if sum_a == 0 or sum_b == 0:
            return 0.0
        cross = sum(a[f] * b[f] for f in features)
        simpson_a = sum(a[f] ** 2 for f in features) / sum_a ** 2
        simpson_b = sum(b[f] ** 2 for f in features) / sum_b ** 2
        denominator = simpson_a + simpson_b
        if denominator == 0:
            return 0.0
        similarity = 2 * cross / (denominator * sum_a * sum_b)
        return max(0.0, 1 - similarity)

    return _matrix(samples, pair)


def kulczynski(counts: Counts) -> list[list[float]]:
    """One minus the mean of the two shared fractions. Asymmetric metrics made symmetric."""
    samples, features, rows = _proportions(counts)

    def pair(i: int, j: int) -> float:
        a, b = rows[i], rows[j]
        sum_a, sum_b = sum(a.values()), sum(b.values())
        if sum_a == 0 or sum_b == 0:
            return 0.0
        shared = sum(min(a[f], b[f]) for f in features)
        return 1 - 0.5 * (shared / sum_a + shared / sum_b)

    return _matrix(samples, pair)


def gower(counts: Counts) -> list[list[float]]:
    """Mean absolute difference per feature, on presence/absence.

    Gower is defined for mixed data types; on a community table the only sensible columns are
    presence and absence, so that is what this computes. It answers a different question from
    Jaccard: whether two samples tend to hold the same taxa at all.
    """
    samples, features, _ = _proportions(counts)
    presence = [{f: 1.0 if counts[s].get(f, 0) > 0 else 0.0 for f in features} for s in samples]
    width = max(len(features), 1)
    return _matrix(samples, lambda i, j: sum(abs(presence[i][f] - presence[j][f])
                                             for f in features) / width)


METRICS: dict[str, Callable[[Counts], list[list[float]]]] = {
    "bray-curtis": bray_curtis,
    "jaccard": jaccard,
    "manhattan": manhattan,
    "euclidean": euclidean,
    "canberra": canberra,
    "morisita-horn": morisita_horn,
    "kulczynski": kulczynski,
    "gower": gower,
}


def distance(counts: Counts, metric: str) -> list[list[float]]:
    """Dispatch by name, failing loudly on an unknown one rather than defaulting."""
    if metric not in METRICS:
        raise KeyError(f"unknown distance {metric!r}; known: {', '.join(sorted(METRICS))}")
    return METRICS[metric](counts)


def _self_test() -> None:
    """Hand-computable cases, because a distance with a sign or scale error is invisible."""
    table = {"a": {"f1": 1, "f2": 0, "f3": 1}, "b": {"f1": 0, "f2": 1, "f3": 1}}
    # Proportions are a = (1/2, 0, 1/2), b = (0, 1/2, 1/2).
    assert abs(manhattan(table)[0][1] - 1.0) < 1e-12  # 0.5 + 0.5 + 0
    assert abs(euclidean(table)[0][1] - math.sqrt(0.5)) < 1e-12
    assert abs(canberra(table)[0][1] - 2.0) < 1e-12  # two features differ fully
    # a = {f1, f3}, b = {f2, f3}: one shared of a union of three.
    assert abs(jaccard(table)[0][1] - (1 - 1 / 3)) < 1e-12
    # Identical composition at different depth is distance zero for every abundance metric.
    same = {"a": {"f1": 1, "f2": 3}, "b": {"f1": 10, "f2": 30}}
    for name in ("bray-curtis", "manhattan", "euclidean", "canberra", "morisita-horn",
                 "kulczynski", "jaccard", "gower"):
        value = distance(same, name)[0][1]
        assert abs(value) < 1e-9, (name, value)
    print("distances self-test passed")


if __name__ == "__main__":
    _self_test()
