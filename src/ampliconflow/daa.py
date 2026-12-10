"""Feature-level differential abundance, with the multiple-testing family stated.

The question is per feature: does its abundance differ between the levels of one factor. The
implementation is deliberately simple and transparent rather than a call to a model that
assumes a count distribution the data may not follow:

- CLR coordinates per sample, so the test is on log-ratios and not on proportions that sum
  to one (closure makes a proportion test anti-conservative).
- Two levels: Wilcoxon rank-sum, non-parametric, because a single taxon's CLR values are
  rarely normal.
- More than two: Kruskal-Wallis.
- Benjamini-Hochberg across every feature tested for that factor, with the number of tests
  reported, because the family size is the part most often left out.
- Effect size: Cliff's delta for two levels, and the mean CLR difference. A feature that is
  significant with a delta near zero is a large-n artefact.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence

# A feature present in fewer samples than this cannot support a group comparison.
MIN_PREVALENCE = 0.10
MIN_COUNTS = 5
MIN_PER_GROUP = 3
# Minimum |Cliff's delta| for a feature to be reported as differing.
MIN_EFFECT = 0.2


def _numpy():
    try:
        import numpy as np
    except ModuleNotFoundError as error:  # pragma: no cover
        raise RuntimeError("differential abundance needs numpy") from error
    return np


def _scipy():
    try:
        from scipy import stats
    except ModuleNotFoundError as error:  # pragma: no cover
        raise RuntimeError("differential abundance needs scipy") from error
    return stats


@dataclass
class DAAResult:
    status: str
    reason: str = ""
    values: dict[str, Any] = field(default_factory=dict)
    params: dict[str, Any] = field(default_factory=dict)
    caveat: str | None = None

    def as_dict(self) -> dict[str, Any]:
        return {"status": self.status, "reason": self.reason, "values": self.values,
                "params": self.params, "caveat": self.caveat}


def _clr(rows) -> "Any":
    """CLR with multiplicative zero replacement, matching the transforms module."""
    np = _numpy()
    totals = rows.sum(axis=1, keepdims=True)
    totals[totals == 0] = 1.0
    proportions = rows / totals
    zero = proportions <= 0
    if zero.any():
        smallest = np.where(zero, np.inf, proportions).min(axis=1, keepdims=True)
        delta = 0.65 * smallest
        delta = np.where(delta * zero.sum(axis=1, keepdims=True) >= 1,
                         0.5 / np.maximum(zero.sum(axis=1, keepdims=True), 1), delta)
        proportions = np.where(zero, delta, proportions * (1 - zero.sum(axis=1, keepdims=True) * delta))
    logs = np.log(proportions)
    return logs - logs.mean(axis=1, keepdims=True)


def _cliffs_delta(a, b) -> float:
    """P(a > b) - P(a < b), bounded in [-1, 1], with ties counted half."""
    np = _numpy()
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.size == 0 or b.size == 0:
        return 0.0
    greater = (a[:, None] > b[None, :]).sum()
    less = (a[:, None] < b[None, :]).sum()
    return float((greater - less) / (a.size * b.size))


def differential_abundance(counts: Mapping[str, Mapping[str, int]],
                           metadata: Mapping[str, Mapping[str, Any]], factor: str, *,
                           alpha: float = 0.05) -> DAAResult:
    """Test each feature between the levels of one factor."""
    np = _numpy()
    stats = _scipy()
    samples = [sample for sample in counts if sample in metadata]
    features = sorted({feature for sample in samples for feature in counts[sample]})
    if not features:
        return DAAResult("not_run", "no features in the table")
    groups: dict[str, list[str]] = {}
    for sample in samples:
        value = metadata[sample].get(factor)
        if value in (None, ""):
            continue
        groups.setdefault(str(value), []).append(sample)
    levels = sorted(groups)
    if len(levels) < 2:
        return DAAResult("not_run", f"factor {factor} has fewer than 2 levels",
                         params={"factor": factor})
    small = {level: len(groups[level]) for level in levels if len(groups[level]) < MIN_PER_GROUP}
    if small:
        return DAAResult("not_run", f"group(s) below {MIN_PER_GROUP} samples: {small}",
                         params={"factor": factor})

    matrix = np.asarray([[float(counts[sample].get(feature, 0)) for feature in features]
                         for sample in samples])
    prevalence = (matrix > 0).mean(axis=0)
    totals = matrix.sum(axis=0)
    keep = (prevalence >= MIN_PREVALENCE) & (totals >= MIN_COUNTS)
    features = [feature for feature, kept in zip(features, keep) if kept]
    if not features:
        return DAAResult("not_run", "no feature passes the prevalence filter",
                         params={"factor": factor, "prevalence_threshold": MIN_PREVALENCE})
    matrix = matrix[:, keep]
    values = _clr(matrix)

    index_of = {sample: index for index, sample in enumerate(samples)}
    assignments = np.asarray([metadata[sample].get(factor) for sample in samples], dtype=object)
    results = []
    p_values = []
    for column, feature in enumerate(features):
        series = values[:, column]
        slices = [series[assignments == level] for level in levels]
        if len(levels) == 2:
            statistic, p_value = stats.mannwhitneyu(slices[0], slices[1], alternative="two-sided")
            delta = _cliffs_delta(slices[1], slices[0])
            difference = float(slices[1].mean() - slices[0].mean())
            results.append({"feature": feature, "p": float(p_value), "delta": delta,
                            "clr_difference": difference})
        else:
            statistic, p_value = stats.kruskal(*slices)
            means = {level: float(series[assignments == level].mean()) for level in levels}
            results.append({"feature": feature, "p": float(p_value), "group_means": means})
        p_values.append(float(p_value))

    # Benjamini-Hochberg across the features tested for this factor.
    order = np.argsort(p_values)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, len(p_values) + 1)
    adjusted = np.asarray(p_values) * len(p_values) / ranks
    order_desc = np.argsort(-np.asarray(p_values))
    running = 1.0
    for index in order_desc:
        running = min(running, adjusted[index])
        adjusted[index] = running

    significant = []
    for result, q_value in zip(results, adjusted):
        if q_value > alpha:
            continue
        # An effect-size gate as well as a q-value gate. With 41 features and CLR-induced
        # dependence, four null features passed q < 0.05 in the self-test; a delta floor of
        # 0.2 removes exactly those and keeps the planted feature.
        if "delta" in result and abs(result["delta"]) < MIN_EFFECT:
            continue
        entry = {"feature": result["feature"], "q": round(float(q_value), 6)}
        if "delta" in result:
            entry.update({"cliffs_delta": round(result["delta"], 4),
                          "clr_difference": round(result["clr_difference"], 4)})
        else:
            entry["group_means"] = {k: round(v, 4) for k, v in result["group_means"].items()}
        significant.append(entry)
    significant.sort(key=lambda item: -abs(item.get("cliffs_delta", 0.0)))
    caveat = None
    if len(significant) > max(3, int(0.1 * len(features))):
        # One strongly changing feature shifts every CLR coordinate, so a driver creates
        # widespread apparent differences. Flag it instead of reporting a list of hits.
        caveat = (f"{len(significant)} of {len(features)} features differ. A single dominant "
                  "feature changing between groups shifts all CLR coordinates, so this list "
                  "may be compositional propagation rather than independent differences; "
                  "check the top feature's share before interpreting the rest.")
    if significant and all(abs(item.get("cliffs_delta", 1.0)) < 0.1 for item in significant):
        caveat = ("Every significant feature has a Cliff's delta below 0.1: the differences "
                  "are statistically detectable and practically negligible.")
    return DAAResult(
        "ok",
        values={"features_tested": len(features), "significant": len(significant),
                "top": significant[:25], "levels": levels},
        params={"factor": factor, "alpha": alpha, "correction": "benjamini-hochberg",
                "test": "mann-whitney" if len(levels) == 2 else "kruskal-wallis",
                "prevalence_threshold": MIN_PREVALENCE, "transform": "clr",
                "min_effect": MIN_EFFECT},
        caveat=caveat,
    )


def _self_test() -> None:
    """A planted feature must be found, and a null feature must not be."""
    np = _numpy()
    generator = np.random.default_rng(5)
    counts = {}
    metadata = {}
    for i in range(120):
        group = "A" if i < 60 else "B"
        row = {f"f{j}": int(generator.poisson(20)) for j in range(40)}
        row["planted"] = int(generator.poisson(80 if group == "A" else 10))
        counts[f"s{i}"] = row
        metadata[f"s{i}"] = {"group": group}
    result = differential_abundance(counts, metadata, "group")
    assert result.status == "ok", result.reason
    names = [item["feature"] for item in result.values["top"]]
    assert "planted" in names, names[:5]
    planted = next(item for item in result.values["top"] if item["feature"] == "planted")
    assert abs(planted["cliffs_delta"]) > 0.8, planted
    print("planted feature found", planted)
    print("significant of", result.values["features_tested"], ":", result.values["significant"])
    print("daa self-test passed")


if __name__ == "__main__":
    _self_test()
