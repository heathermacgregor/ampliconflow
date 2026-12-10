"""Permutation statistics over a distance matrix, adapted from the legacy downstream package.

The legacy `diversity/beta/statistical_tests.py` and `dispersion.py` did this with scikit-bio and
joblib for parallelism; here the same tests are computed in numpy, because a study-sized distance
matrix is seconds of work and the parallelism bought little.

Implemented: PERMANOVA, PERMDISP, Mantel, and Benjamini-Hochberg with an optional stratum so
per-group tests can be corrected separately (`apply_stratified_fdr` in the legacy).
"""

from __future__ import annotations

from typing import Any

import numpy as np

DEFAULT_PERMUTATIONS = 999
DEFAULT_SEED = 17


def _as_matrix(distances: np.ndarray) -> np.ndarray:
    out = np.asarray(distances, dtype=float)
    if out.ndim != 2 or out.shape[0] != out.shape[1]:
        raise ValueError("expected a square distance matrix")
    return out


def groups_from_labels(labels: list[str]) -> np.ndarray:
    """Integer codes for a list of group labels, in first-seen order."""
    seen: dict[str, int] = {}
    for label in labels:
        if label not in seen:
            seen[label] = len(seen)
    return np.array([seen[label] for label in labels], dtype=int)


def permanova(
    distances: np.ndarray,
    labels: list[str],
    *,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """PERMANOVA: is the between-group distance larger than chance would give?"""
    dist = _as_matrix(distances)
    codes = groups_from_labels(labels)
    n = dist.shape[0]
    counts = np.bincount(codes)
    if n < 3 or len(counts) < 2 or (counts == 0).any():
        return {"test": "permanova", "available": False, "reason": "needs at least two groups"}

    def sums(coded: np.ndarray) -> tuple[float, float]:
        total = float((dist**2).sum()) / n
        within = 0.0
        for group in np.unique(coded):
            index = np.where(coded == group)[0]
            sub = dist[np.ix_(index, index)]
            within += float((sub**2).sum()) / len(index)
        return total, within

    def pseudo_f(coded: np.ndarray) -> float:
        total, within = sums(coded)
        groups = len(np.unique(coded))
        numerator = (total - within) / (groups - 1)
        denominator = within / (n - groups)
        return numerator / denominator if denominator > 0 else float("nan")

    total, within = sums(codes)
    observed = pseudo_f(codes)
    r2 = 1.0 - within / total if total > 0 else float("nan")
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        if pseudo_f(rng.permutation(codes)) >= observed:
            hits += 1
    return {
        "test": "permanova",
        "available": True,
        "groups": {
            label: int((codes == code).sum())
            for label, code in zip(sorted(set(labels)), np.unique(codes), strict=False)
        },
        "n": n,
        "pseudo_f": round(float(observed), 4),
        "r2": round(float(r2), 4),
        "p": round((hits + 1) / (permutations + 1), 4),
        "permutations": permutations,
    }


def permanova_covariate(
    distances: np.ndarray,
    values,
    *,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """Distance-based regression on one continuous predictor (McArdle and Anderson).

    PERMANOVA takes factors, so a metal concentration measured once per sample cannot be
    tested: six values are six levels of one sample. This fits the same Gower-centred
    geometry with a continuous x, reports the share of distance it explains, and permutes x
    to get a p-value. It is the test the metal studies needed and could not run.
    """
    dist = _as_matrix(distances)
    x = np.asarray([float(value) if value not in (None, "", "nan") else np.nan for value in values])
    keep = np.isfinite(x)
    n = int(keep.sum())
    if n < 6 or dist.shape[0] != len(x):
        return {"available": False, "reason": "needs six samples with a numeric value"}
    x = x[keep]
    if np.unique(x).size < 4:
        return {"available": False, "reason": "needs four distinct values"}
    d = dist[np.ix_(keep, keep)]
    centring = np.eye(n) - np.ones((n, n)) / n
    gower = -0.5 * centring @ (d**2) @ centring
    total = float(np.trace(gower))

    def fit(predictor: np.ndarray) -> tuple[float, float]:
        centred = predictor - predictor.mean()
        denominator = float(centred @ centred)
        if denominator <= 0 or total <= 0:
            return 0.0, float("nan")
        fitted = np.outer(centred, centred) / denominator
        model = float(np.trace(fitted @ gower))
        residual = total - model
        if residual <= total * 1e-12:
            return 1.0, float("inf")  # the covariate explains the geometry exactly
        f = (model / 1) / (residual / (n - 2)) if n > 2 else float("nan")
        return model / total, f

    r2, observed = fit(x)
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        if fit(rng.permutation(x))[1] >= observed:
            hits += 1
    return {
        "test": "permanova_covariate",
        "available": True,
        "n": n,
        "r2": round(float(r2), 4),
        "pseudo_f": round(float(observed), 4),
        "p": round((hits + 1) / (permutations + 1), 4),
        "permutations": permutations,
    }


def permdisp(
    distances: np.ndarray,
    labels: list[str],
    *,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """PERMDISP: is within-group dispersion different between groups?

    PERMANOVA can be significant because a group is more variable rather than because its centre
    moved, and the legacy shipped `check_permanova_validity` for exactly that reason.
    """
    dist = _as_matrix(distances)
    codes = groups_from_labels(labels)
    n = dist.shape[0]
    if n < 3 or len(np.unique(codes)) < 2:
        return {"test": "permdisp", "available": False, "reason": "needs at least two groups"}

    def statistic(coded: np.ndarray) -> float:
        deviations = np.zeros(n)
        for group in np.unique(coded):
            index = np.where(coded == group)[0]
            sub = dist[np.ix_(index, index)]
            deviations[index] = sub.mean(axis=1)
        grand = deviations.mean()
        counts = np.array([(coded == group).sum() for group in np.unique(coded)], dtype=float)
        means = np.array([deviations[coded == group].mean() for group in np.unique(coded)])
        between = float((counts * (means - grand) ** 2).sum()) / (len(means) - 1)
        expected = np.concatenate([[m] * int(c) for m, c in zip(means, counts, strict=True)])
        within = float(((deviations - expected) ** 2).sum()) / (n - len(means))
        return between / within if within > 0 else float("nan")

    observed = statistic(codes)
    if not np.isfinite(observed):
        return {
            "test": "permdisp",
            "available": False,
            "reason": "every within-group distance is identical, so there is no spread",
        }
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        candidate = statistic(rng.permutation(codes))
        if np.isfinite(candidate) and candidate >= observed:
            hits += 1
    return {
        "test": "permdisp",
        "available": True,
        "n": n,
        "f": round(float(observed), 4),
        "p": round((hits + 1) / (permutations + 1), 4),
        "permutations": permutations,
    }


def mantel(
    left: np.ndarray,
    right: np.ndarray,
    *,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
    method: str = "spearman",
) -> dict[str, Any]:
    """Mantel test between two distance matrices of the same samples."""
    a, b = _as_matrix(left), _as_matrix(right)
    if a.shape != b.shape:
        return {"test": "mantel", "available": False, "reason": "matrices differ in shape"}
    n = a.shape[0]
    rows, cols = np.triu_indices(n, k=1)
    x, y = a[rows, cols], b[rows, cols]
    if x.size < 5:
        return {"test": "mantel", "available": False, "reason": "needs at least five sample pairs"}

    def correlate(u: np.ndarray, v: np.ndarray) -> float:
        if method == "pearson":
            return float(np.corrcoef(u, v)[0, 1])
        ru = np.argsort(np.argsort(u)).astype(float)
        rv = np.argsort(np.argsort(v)).astype(float)
        return float(np.corrcoef(ru, rv)[0, 1])

    observed = correlate(x, y)
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(permutations):
        order = rng.permutation(n)
        shuffled = b[np.ix_(order, order)]
        if abs(correlate(x, shuffled[rows, cols])) >= abs(observed):
            hits += 1
    return {
        "test": "mantel",
        "available": True,
        "n": n,
        "method": method,
        "r": round(float(observed), 4),
        "p": round((hits + 1) / (permutations + 1), 4),
        "permutations": permutations,
    }


def bh_fdr(p_values: list[float]) -> list[float]:
    """Benjamini-Hochberg q values. False when the input is empty."""
    n = len(p_values)
    if n == 0:
        return []
    p = np.asarray(p_values, dtype=float)
    order = np.argsort(p)
    scaled = p[order] * n / np.arange(1, n + 1)
    q = np.empty(n, dtype=float)
    q[order] = np.minimum(np.minimum.accumulate(scaled[::-1])[::-1], 1.0)
    return [round(float(v), 5) for v in q]


def stratified_fdr(p_values: list[float], strata: list[str]) -> list[float]:
    """BH within each stratum, then the strata concatenated in the input order."""
    out = [1.0] * len(p_values)
    for stratum in dict.fromkeys(strata or [""]):
        index = (
            [i for i, s in enumerate(strata) if s == stratum]
            if strata
            else list(range(len(p_values)))
        )
        if not index:
            continue
        corrected = bh_fdr([p_values[i] for i in index])
        for i, q in zip(index, corrected, strict=True):
            out[i] = q
    return out


def distance_decay(
    community: np.ndarray,
    latitude: np.ndarray,
    longitude: np.ndarray,
    *,
    permutations: int = DEFAULT_PERMUTATIONS,
    seed: int = DEFAULT_SEED,
) -> dict[str, Any]:
    """Distance-decay: community dissimilarity against geographic distance (Mantel)."""
    lat = np.asarray(latitude, dtype=float)
    lon = np.asarray(longitude, dtype=float)
    if np.isnan(lat).any() or np.isnan(lon).any():
        return {"available": False, "reason": "samples without coordinates cannot be used"}
    if lat.size < 5:
        return {"available": False, "reason": "needs at least five located samples"}
    radians = np.radians(np.c_[lat, lon])
    delta = radians[:, None, :] - radians[None, :, :]
    a = (
        np.sin(delta[..., 0] / 2) ** 2
        + np.cos(radians[:, None, 0]) * np.cos(radians[None, :, 0]) * np.sin(delta[..., 1] / 2) ** 2
    )
    geo = 6371.0 * 2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))
    test = mantel(community, geo, permutations=permutations, seed=seed)
    rows, cols = np.triu_indices(geo.shape[0], k=1)
    x, y = geo[rows, cols], community[rows, cols]
    slope = float(np.polyfit(x, y, 1)[0]) if x.size > 1 else None
    return {
        "available": test.get("available", False),
        "reason": test.get("reason"),
        "mantel_r": test.get("r"),
        "mantel_p": test.get("p"),
        "slope_per_km": round(slope, 8) if slope is not None else None,
        "mean_km": round(float(x.mean()), 1) if x.size else None,
        "max_km": round(float(x.max()), 1) if x.size else None,
    }


def holm(p_values: list[float]) -> list[float]:
    """Holm step-down correction, which controls the family-wise error rate."""
    n = len(p_values)
    if n == 0:
        return []
    p = np.asarray(p_values, dtype=float)
    order = np.argsort(p)
    scaled = np.minimum(1.0, p[order] * (n - np.arange(n)))
    out = np.empty(n, dtype=float)
    out[order] = np.maximum.accumulate(scaled)
    return [round(float(v), 5) for v in out]


def benjamini_yekutieli(p_values: list[float]) -> list[float]:
    """Benjamini-Yekutieli, BH scaled by the harmonic number, for dependent tests."""
    n = len(p_values)
    if n == 0:
        return []
    harmonic = float(np.sum(1.0 / np.arange(1, n + 1)))
    return bh_fdr([min(1.0, value * harmonic) for value in p_values])


def multiple_testing(p_values: list[float], *, method: str = "bh") -> list[float]:
    """One door to the corrections the legacy kept in `stats/multiple_testing.py`."""
    chosen = method.lower()
    if chosen in ("bh", "fdr_bh", "benjamini-hochberg"):
        return bh_fdr(p_values)
    if chosen in ("by", "fdr_by", "benjamini-yekutieli"):
        return benjamini_yekutieli(p_values)
    if chosen == "holm":
        return holm(p_values)
    if chosen == "none":
        return [round(float(value), 5) for value in p_values]
    raise ValueError(f"unknown correction: {method}")
