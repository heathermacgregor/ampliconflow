"""Differential abundance and feature ranking, from the legacy `stats/` package.

Kept: `run_wilcoxon` (a rank test per feature with a correction) and `top_features` (ranking
features by mean, prevalence or variance). A centred-log-ratio Welch test is added beside the rank
test, because the legacy's other methods, ANCOM-BC, DESeq2, ALDEx2, LinDA and corncob, are all
R packages driven through a subprocess, and pretending otherwise here would be the more damaging
choice. Those five are named as external, with the reason, so a reader cannot mistake a missing
method for a negative result.
"""

from __future__ import annotations

from typing import Any

import numpy as np

from .stats import multiple_testing

R_BACKED = ("ancombc", "deseq2", "aldex2", "linda", "corncob")


def differential_abundance(
    counts: np.ndarray,
    feature_ids: list[str],
    groups: list[str],
    *,
    method: str = "wilcoxon",
    correction: str = "bh",
    min_per_group: int = 3,
) -> dict[str, Any]:
    """Per-feature difference between two groups, rank-based or on centred log ratios."""
    import scipy.stats as sps  # noqa: PLC0415 - the extra carries it

    matrix = np.asarray(counts, dtype=float)
    labels = np.asarray([str(value) for value in groups])
    levels = np.unique(labels)
    if method in R_BACKED:
        return {
            "available": False,
            "reason": (
                f"{method} is one of the R-backed methods the legacy called through subprocesses; "
                "it is not implemented here, so this is a gap rather than a negative result"
            ),
        }
    if method not in ("wilcoxon", "clr_ttest"):
        return {"available": False, "reason": f"unknown method: {method}"}
    if matrix.shape[0] != labels.size:
        return {"available": False, "reason": "one group label per sample is required"}
    if levels.size != 2:
        return {"available": False, "reason": "these methods compare exactly two groups"}
    counts_per_level = {str(level): int((labels == level).sum()) for level in levels}
    if min(counts_per_level.values()) < min_per_group:
        return {
            "available": False,
            "reason": f"needs at least {min_per_group} samples per group: {counts_per_level}",
        }

    first = matrix[labels == levels[0]]
    second = matrix[labels == levels[1]]
    if method == "clr_ttest":
        pseudocount = 0.5
        transformed = np.log(matrix + pseudocount)
        transformed = transformed - transformed.mean(axis=1, keepdims=True)
        first, second = transformed[labels == levels[0]], transformed[labels == levels[1]]

    rows: list[dict[str, Any]] = []
    for column, feature in enumerate(feature_ids):
        a, b = first[:, column], second[:, column]
        if np.allclose(a, a[0]) and np.allclose(b, b[0]) and a[0] == b[0]:
            rows.append(
                {
                    "feature": feature,
                    "statistic": None,
                    "p": None,
                    "note": "identical across groups",
                }
            )
            continue
        try:
            statistic, p = (
                sps.mannwhitneyu(a, b)
                if method == "wilcoxon"
                else sps.ttest_ind(a, b, equal_var=False)
            )
        except ValueError as error:
            rows.append({"feature": feature, "statistic": None, "p": None, "note": str(error)})
            continue
        if not (np.isfinite(statistic) and np.isfinite(p)):
            rows.append(
                {"feature": feature, "statistic": None, "p": None, "note": "no rankable variation"}
            )
            continue
        rows.append(
            {
                "feature": feature,
                "statistic": round(float(statistic), 4),
                "p": float(p),
                "effect": round(float(np.log2((a.mean() + 1) / (b.mean() + 1))), 4),
                "mean_first": round(float(a.mean()), 4),
                "mean_second": round(float(b.mean()), 4),
            }
        )
    usable = [row for row in rows if row["p"] is not None]
    for row, q in zip(
        usable, multiple_testing([row["p"] for row in usable], method=correction), strict=True
    ):
        row["q"] = q
    for row in rows:
        row.setdefault("q", None)
    rows.sort(key=lambda row: (row["q"] is None, row["q"] if row["q"] is not None else 1.0))
    return {
        "available": True,
        "method": method,
        "correction": correction,
        "groups": counts_per_level,
        "direction": f"{levels[0]} against {levels[1]}",
        "features_tested": len(usable),
        "significant_count": sum(1 for row in rows if row["q"] is not None and row["q"] <= 0.05),
        "table": rows,
        "external_methods": list(R_BACKED),
    }


def top_features(
    counts: np.ndarray,
    feature_ids: list[str],
    *,
    by: str = "mean",
    n: int = 20,
) -> dict[str, Any]:
    """Rank features by mean abundance, prevalence or variance, the legacy's `top_features`."""
    matrix = np.asarray(counts, dtype=float)
    if matrix.size == 0:
        return {"available": False, "reason": "empty count table"}
    if by == "mean":
        score = matrix.mean(axis=0)
    elif by == "prevalence":
        score = (matrix > 0).mean(axis=0)
    elif by == "variance":
        score = matrix.var(axis=0)
    else:
        return {"available": False, "reason": f"unknown ranking: {by}"}
    order = np.argsort(-score)[:n]
    return {
        "available": True,
        "by": by,
        "features": [
            {"feature": feature_ids[i], "score": round(float(score[i]), 5), "rank": rank + 1}
            for rank, i in enumerate(order.tolist())
        ],
    }


def power_analysis(
    *,
    effect: float,
    n: int | None = None,
    power: float | None = None,
    alpha: float = 0.05,
) -> dict[str, Any]:
    """Power or sample size for a two-sample comparison, by the normal approximation.

    The legacy's `stats/power_analysis.py` went through statsmodels; the closed forms are short
    enough to keep here, and the approximation is stated rather than implied.
    """
    from scipy.stats import norm  # noqa: PLC0415 - the extra carries it

    if effect <= 0:
        return {"available": False, "reason": "the effect size must be positive"}
    z_alpha = norm.ppf(1 - alpha / 2)
    if n is not None:
        z_power = effect * np.sqrt(n / 2) - z_alpha
        return {
            "available": True,
            "n_per_group": int(n),
            "effect": effect,
            "alpha": alpha,
            "power": round(float(norm.cdf(z_power)), 4),
            "method": "normal approximation for a two-sample comparison",
        }
    if power is not None:
        z_beta = norm.ppf(power)
        required = 2 * ((z_alpha + z_beta) / effect) ** 2
        return {
            "available": True,
            "n_per_group": int(np.ceil(required)),
            "effect": effect,
            "alpha": alpha,
            "target_power": power,
            "method": "normal approximation for a two-sample comparison",
        }
    return {"available": False, "reason": "give either n or the target power"}
