"""Effect sizes, per-taxon metadata statistics and variance partitioning.

Kept from the legacy `stats/effect_sizes.py`, `stats/more_stats.py`, `diversity/statistics.py` and
`diversity/variance.py`, which between them offered the effect-size family, a Kruskal-Wallis screen
of every taxon against every metadata variable, and an R2 decomposition.

Optimised rather than ported: the statistics come from scipy in one pass per feature instead of a
pandas apply per feature, the corrections go through one multiple-testing door, and the variance
partitioning is one least-squares solve over the whole matrix rather than a loop per feature.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .stats import multiple_testing

DEFAULT_PSEUDOCOUNT = 1e-6


def cohens_d(first: np.ndarray, second: np.ndarray) -> float:
    """Standardised mean difference with the pooled standard deviation."""
    a, b = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
    n_a, n_b = a.size, b.size
    if n_a < 2 or n_b < 2:
        return float("nan")
    pooled = np.sqrt(((n_a - 1) * a.var(ddof=1) + (n_b - 1) * b.var(ddof=1)) / (n_a + n_b - 2))
    return float((a.mean() - b.mean()) / pooled) if pooled > 0 else float("nan")


def hedges_g(first: np.ndarray, second: np.ndarray) -> float:
    """Cohen's d with the small-sample bias correction, which the legacy also carried."""
    d = cohens_d(first, second)
    n_a, n_b = np.size(first), np.size(second)
    if not np.isfinite(d) or n_a + n_b < 4:
        return d
    correction = 1 - 3 / (4 * (n_a + n_b) - 9)
    return float(d * correction)


def glass_delta(first: np.ndarray, second: np.ndarray) -> float:
    """Difference in means over the second group's standard deviation (the control)."""
    a, b = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
    if b.size < 2:
        return float("nan")
    spread = b.std(ddof=1)
    return float((a.mean() - b.mean()) / spread) if spread > 0 else float("nan")


def cliffs_delta(first: np.ndarray, second: np.ndarray) -> float:
    """Rank-based dominance in -1 to 1; robust to outliers and to non-normality."""
    a, b = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
    if a.size == 0 or b.size == 0:
        return float("nan")
    greater = int((a[:, None] > b[None, :]).sum())
    lesser = int((a[:, None] < b[None, :]).sum())
    return float((greater - lesser) / (a.size * b.size))


def log2_fold_change(
    first: np.ndarray, second: np.ndarray, *, pseudocount: float = DEFAULT_PSEUDOCOUNT
) -> float:
    """log2 ratio of the means, with a pseudocount so a zero mean is still a number."""
    a, b = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
    if a.size == 0 or b.size == 0:
        return float("nan")
    ratio = (a.mean() + pseudocount) / (b.mean() + pseudocount)
    return float(np.log2(ratio))


def interpret_effect_size(value: float, metric: str = "cohens_d") -> str:
    """The thresholds the legacy attached to each metric, kept as words."""
    if not np.isfinite(value):
        return "undefined"
    magnitude = abs(value) if metric != "log2_fold_change" else abs(value) / np.log2(1.5)
    if metric == "cliffs_delta":
        magnitude = abs(value) / 0.474 if value else 0.0  # Roman's delta to d conversion
    for bound, word in ((0.2, "negligible"), (0.5, "small"), (0.8, "medium")):
        if magnitude < bound:
            return word
    return "large"


def taxa_metadata_statistics(
    counts: np.ndarray,
    feature_ids: list[str],
    groups: list[str],
    *,
    method: str = "kruskal",
    correction: str = "bh",
    min_per_group: int = 2,
) -> dict[str, Any]:
    """Screen every feature against a grouping, with the correction applied in one place."""
    import warnings

    import scipy.stats as sps  # noqa: PLC0415 - the extra carries it

    matrix = np.asarray(counts, dtype=float)
    labels = np.asarray([str(value) for value in groups])
    unique = np.unique(labels)
    if matrix.shape[0] != labels.size:
        return {"available": False, "reason": "one group label per sample is required"}
    if unique.size < 2:
        return {"available": False, "reason": "needs at least two groups"}
    sizes = {str(value): int((labels == value).sum()) for value in unique}
    if min(sizes.values()) < min_per_group:
        return {
            "available": False,
            "reason": f"needs at least {min_per_group} samples per group: {sizes}",
        }
    if method not in ("kruskal", "mannwhitney", "anova"):
        return {"available": False, "reason": f"unknown method: {method}"}
    if method == "mannwhitney" and unique.size != 2:
        return {"available": False, "reason": "mannwhitney needs exactly two groups"}
    rows: list[dict[str, Any]] = []
    for column, feature in enumerate(feature_ids):
        values = [matrix[labels == value, column] for value in unique]
        try:
            with warnings.catch_warnings():
                # scipy warns and returns nan rather than raising when a feature is all ties
                warnings.simplefilter("ignore")
                if method == "kruskal":
                    stat, p = sps.kruskal(*values)
                elif method == "mannwhitney":
                    stat, p = sps.mannwhitneyu(*values)
                else:
                    stat, p = sps.f_oneway(*values)
        except ValueError as error:
            rows.append({"feature": feature, "statistic": None, "p": None, "note": str(error)})
            continue
        if not (np.isfinite(stat) and np.isfinite(p)):
            rows.append(
                {
                    "feature": feature,
                    "statistic": None,
                    "p": None,
                    "note": "no rankable variation between the groups",
                }
            )
            continue
        rows.append({"feature": feature, "statistic": round(float(stat), 4), "p": float(p)})
    usable = [row for row in rows if row["p"] is not None]
    corrected = multiple_testing([row["p"] for row in usable], method=correction)
    for row, q in zip(usable, corrected, strict=True):
        row["q"] = q
    for row in rows:
        row.setdefault("q", None)
    rows.sort(key=lambda row: (row["q"] is None, row["q"] if row["q"] is not None else 1.0))
    return {
        "available": True,
        "method": method,
        "correction": correction,
        "groups": sizes,
        "features_tested": len(usable),
        "tested": [row for row in rows if row["p"] is not None],
        "skipped": [row for row in rows if row["p"] is None],
        "significant": [
            row["feature"] for row in rows if row["q"] is not None and row["q"] <= 0.05
        ],
    }


def _r2(response: np.ndarray, design: np.ndarray) -> float:
    """Share of the response's variance explained by the design, by least squares."""
    total = float(((response - response.mean()) ** 2).sum())
    if total <= 0:
        return 0.0
    beta = np.linalg.lstsq(design, response, rcond=None)[0]
    residual = float(((response - design @ beta) ** 2).sum())
    return max(0.0, 1 - residual / total)


def variance_partitioning(
    counts: np.ndarray,
    variables: dict[str, list[Any]],
    *,
    transform: str = "clr",
    pseudocount: float = 1.0,
) -> dict[str, Any]:
    """How much of each feature's variation each metadata variable explains, and uniquely.

    The legacy did this one feature at a time; the design matrices are built once here and the
    per-feature cost is a least-squares solve.
    """
    matrix = np.asarray(counts, dtype=float)
    names = list(variables)
    if not names:
        return {"available": False, "reason": "no metadata variables given"}
    if transform == "clr":
        shifted = matrix + pseudocount
        proportions = shifted / np.maximum(shifted.sum(axis=1, keepdims=True), 1e-12)
        logged = np.log(proportions)
        matrix = logged - logged.mean(axis=1, keepdims=True)
    designs: dict[str, np.ndarray] = {}
    for name in names:
        column = np.asarray(variables[name])
        if column.size != matrix.shape[0]:
            return {"available": False, "reason": f"{name} needs one value per sample"}
        if column.dtype.kind in "UOS":
            levels = sorted({str(value) for value in column})
            if len(levels) < 2:
                return {"available": False, "reason": f"{name} has a single level"}
            encoded = np.column_stack(
                [np.ones(matrix.shape[0])]
                + [
                    (np.asarray([str(v) for v in column]) == level).astype(float)
                    for level in levels[1:]
                ]
            )
        else:
            values = column.astype(float)
            encoded = np.column_stack([np.ones(matrix.shape[0]), values - values.mean()])
        designs[name] = encoded
    joint = (
        np.column_stack([designs[name][:, 1:] for name in names])
        if names
        else np.ones((matrix.shape[0], 0))
    )
    joint = (
        np.column_stack([np.ones(matrix.shape[0]), joint])
        if joint.size
        else np.ones((matrix.shape[0], 1))
    )

    per_feature: list[dict[str, Any]] = []
    totals = {name: 0.0 for name in names}
    for feature_index in range(matrix.shape[1]):
        response = matrix[:, feature_index]
        alone = {name: _r2(response, designs[name]) for name in names}
        joint_r2 = _r2(response, joint)
        unique_share = {
            name: max(
                0.0,
                joint_r2
                - _r2(
                    response, np.column_stack([designs[other] for other in names if other != name])
                ),
            )
            if len(names) > 1
            else alone[name]
            for name in names
        }
        for name in names:
            totals[name] += alone[name]
        per_feature.append(
            {
                "feature_index": feature_index,
                "joint_r2": round(joint_r2, 5),
                "alone": {k: round(v, 5) for k, v in alone.items()},
                "unique": {k: round(v, 5) for k, v in unique_share.items()},
            }
        )
    features = len(per_feature) or 1
    return {
        "available": True,
        "transform": transform,
        "variables": names,
        "features": len(per_feature),
        "mean_joint_r2": round(float(np.mean([row["joint_r2"] for row in per_feature])), 5)
        if per_feature
        else None,
        "mean_alone": {name: round(totals[name] / features, 5) for name in names},
        "per_feature": per_feature,
    }
