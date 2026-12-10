"""PERMANOVA on a distance matrix.

The statistic is Anderson's pseudo-F on the distances themselves, never on ordination coordinates:
two groups can look separate in a 2D PCoA and still overlap in the full distance matrix, and the
reverse happens too.

Permutation is label shuffling, which is valid for a one-factor design with no exchangeability
blocks. It is not valid for paired or nested designs, and this function says so rather than pretending.
"""

from __future__ import annotations

import numpy as np


def _ss_within(D: np.ndarray, labels: np.ndarray, groups: list[str]) -> float:
    n = D.shape[0]
    total = 0.0
    for g in groups:
        idx = np.where(labels == g)[0]
        m = len(idx)
        if m > 1:
            sub = D[np.ix_(idx, idx)]
            total += (sub[np.triu_indices(m, 1)] ** 2).sum() / m
    return total


def permanova(D: np.ndarray, labels: list[str], *, permutations: int = 999,
              seed: int = 7) -> dict:
    """Pseudo-F and permutation p for one factor."""
    labels = np.asarray(labels, dtype=object)
    groups = sorted({str(x) for x in labels})
    n = D.shape[0]
    if len(groups) < 2 or n <= len(groups):
        return {"status": "absent", "reason": "fewer than two groups, or no replication"}
    a = len(groups)
    ss_total = (D[np.triu_indices(n, 1)] ** 2).sum() / n

    def pseudo_f(lab: np.ndarray) -> float:
        ss_w = _ss_within(D, lab, groups)
        ss_b = ss_total - ss_w
        if ss_w <= 0:
            return float("nan")
        return (ss_b / (a - 1)) / (ss_w / (n - a))

    f_obs = pseudo_f(labels)
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        perm = rng.permutation(labels)
        f = pseudo_f(perm)
        if not np.isnan(f) and f >= f_obs:
            hits += 1
    return {"status": "computed", "test": "PERMANOVA", "groups": groups, "n": int(n),
            "permutations": permutations, "F": round(float(f_obs), 3),
            "p": round((hits + 1) / (permutations + 1), 4),
            "R2": round(float((ss_total - _ss_within(D, labels, groups)) / ss_total), 3),
            "note": "one-factor label permutation; not valid for paired or nested designs"}
