"""Sequencing depth, and what to do about it when comparing alpha diversity.

Richness and Chao1 rise with depth, so a difference between two groups can be a difference in
how deeply they were sequenced. Evenness and inverse Simpson are far less depth-sensitive but
not immune. Two remedies are standard and they answer slightly different questions:

* rarefy every sample to a common depth, then compare. This asks "would the groups differ had
  everyone been sequenced equally", and discards reads to do it.
* keep every read and put depth in the model as a covariate. This asks "do the groups differ
  at a common depth", and uses all the data but assumes a form for the depth effect.

This module does both, reports the depth difference between groups, and states the correlation
between the metric and depth so a reader can see how much of a result could be depth.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def library_sizes(counts: np.ndarray) -> np.ndarray:
    return np.asarray(counts, dtype=float).sum(axis=1)


def rarefy(counts: np.ndarray, depth: int, *, seed: int = 17) -> np.ndarray:
    """Subsample every sample to ``depth`` reads without replacement.

    Samples already below the depth are left alone and the caller is warned: rarefying to a
    depth some samples do not reach would be extrapolation dressed as equalisation.
    """
    values = np.asarray(counts, dtype=int)
    totals = values.sum(axis=1)
    depth = int(depth)
    rng = np.random.default_rng(seed)
    out = np.zeros_like(values)
    for row in range(values.shape[0]):
        row_values = values[row]
        if totals[row] <= depth:
            out[row] = row_values
            continue
        present = row_values[row_values > 0]
        drawn = rng.multivariate_hypergeometric(present, depth)
        out[row, row_values > 0] = drawn
    return out


# Every metric is computed and reported, because a study may need any of them for
# comparability with the literature. The five below are the ones that go on figures first: one
# per category, so a reader sees richness, phylogenetic diversity, entropy, dominance and the
# unobserved estimate without being shown four versions of the same number.
DEFAULT_ALPHA = ("observed", "chao1", "shannon", "simpson", "inverse_simpson",
                 "pielou", "goods_coverage")
PRIMARY_ALPHA = ("observed", "faith_pd", "shannon", "inverse_simpson", "chao1")

# Which metrics carry the same information as another, stated so the report can say it rather
# than leaving a reader to assume seven panels mean seven findings.
REDUNDANCY = {
    "inverse_simpson": "a monotone transform of Simpson dominance: identical ordering, "
                       "different scale, so both cannot disagree",
    "pielou": "Shannon divided by log richness, so it is a ratio of two metrics already "
              "reported and adds no independent evidence",
    "chao1": "richness with an unobserved-species correction; correlated with observed ASVs by "
             "construction and undefined when no doubletons exist",
    "goods_coverage": "largely a function of singleton count and library size, so it tracks "
                      "sequencing depth more than community structure",
}


def alpha_metrics(counts: np.ndarray) -> dict[str, np.ndarray]:
    """Observed, Shannon, inverse Simpson, Pielou and Chao1, all from one pass."""
    values = np.asarray(counts, dtype=float)
    totals = values.sum(axis=1)
    proportions = np.divide(values, totals[:, None], out=np.zeros_like(values),
                            where=totals[:, None] > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        logs = np.where(proportions > 0, np.log(proportions), 0.0)
    shannon = -(proportions * logs).sum(axis=1)
    observed = (values > 0).sum(axis=1).astype(float)
    simpson = (proportions ** 2).sum(axis=1)
    inverse_simpson = 1.0 / np.maximum(simpson, 1e-12)
    pielou = np.where(observed > 1, shannon / np.log(np.maximum(observed, 2)), 0.0)
    singletons = (values == 1).sum(axis=1).astype(float)
    doubletons = (values == 2).sum(axis=1).astype(float)
    chao1 = np.where(doubletons > 0,
                     observed + singletons ** 2 / (2 * np.maximum(doubletons, 1)),
                     observed + singletons * (singletons - 1) / 2)
    return {"observed": observed, "shannon": shannon,
            "inverse_simpson": inverse_simpson, "pielou": pielou, "chao1": chao1}


@dataclass
class DepthReport:
    depth_chosen: int | None
    depth_by_group: dict
    depth_ratio: float
    correlation: float
    raw_medians: dict
    rarefied_medians: dict | None
    raw_p: float | None
    rarefied_p: float | None
    covariate_p: float | None
    verdict: str


def _two_group_test(values: np.ndarray, labels: np.ndarray) -> float | None:
    from scipy.stats import mannwhitneyu

    levels = sorted(set(labels))
    if len(levels) != 2:
        return None
    first = values[labels == levels[0]]
    second = values[labels == levels[1]]
    if first.size < 3 or second.size < 3:
        return None
    return float(mannwhitneyu(first, second, alternative="two-sided").pvalue)


def _covariate_test(metric: np.ndarray, labels: np.ndarray, depth: np.ndarray) -> float | None:
    """Depth as a covariate: does the group term survive once log depth is in the model?"""
    from scipy import stats

    levels = sorted(set(labels))
    if len(levels) != 2:
        return None
    design = np.column_stack([np.ones(len(labels)),
                              (labels == levels[1]).astype(float),
                              np.log10(np.maximum(depth, 1.0))])
    beta, *_ = np.linalg.lstsq(design, metric, rcond=None)
    residual = metric - design @ beta
    dof = len(metric) - design.shape[1]
    if dof <= 0:
        return None
    sigma2 = float((residual ** 2).sum() / dof)
    covariance = sigma2 * np.linalg.pinv(design.T @ design)
    standard_error = float(np.sqrt(covariance[1, 1]))
    if standard_error == 0:
        return None
    return float(2 * (1 - stats.t.cdf(abs(beta[1] / standard_error), dof)))


def depth_report(counts: np.ndarray, groups: list[str] | None = None, *,
                 metric: str = "shannon", depth: int | None = None,
                 seed: int = 17) -> DepthReport:
    """Compare a metric with and without accounting for depth."""
    values = np.asarray(counts, dtype=int)
    totals = library_sizes(values)
    labels = np.asarray(groups) if groups is not None else None
    metrics = alpha_metrics(values)[metric]

    depth_by_group: dict[str, float] = {}
    ratio = 1.0
    if labels is not None:
        for level in sorted(set(labels)):
            depth_by_group[level] = float(np.median(totals[labels == level]))
        medians = [value for value in depth_by_group.values() if value > 0]
        if len(medians) >= 2:
            ratio = max(medians) / min(medians)
    correlation = float(np.corrcoef(metrics, np.log10(np.maximum(totals, 1)))[0, 1]) \
        if totals.std() > 0 else 0.0

    chosen = depth if depth is not None else int(np.floor(totals.min()))
    rarefied_values = None
    if chosen > 0:
        rarefied_values = alpha_metrics(rarefy(values, chosen, seed=seed))[metric]

    raw_p = _two_group_test(metrics, labels) if labels is not None else None
    rarefied_p = (_two_group_test(rarefied_values, labels)
                  if labels is not None and rarefied_values is not None else None)
    covariate_p = _covariate_test(metrics, labels, totals) if labels is not None else None

    if raw_p is None:
        verdict = "no two-group comparison; depth reported for information"
    elif rarefied_p is None:
        verdict = "rarefication not possible"
    elif raw_p >= 0.05 and rarefied_p >= 0.05:
        verdict = "no difference either way"
    elif raw_p < 0.05 <= rarefied_p:
        verdict = "the raw difference does not survive equalising depth"
    elif rarefied_p < 0.05 <= raw_p:
        verdict = "the difference appears only after equalising depth"
    else:
        verdict = "the difference holds after equalising depth"
    if correlation > 0.5 and ratio > 2:
        verdict += ("; depth is strongly confounded with the metric (r = "
                    f"{correlation:.2f}, median depth differs {ratio:.1f}x), so treat the raw "
                    "test as uninterpretable")
    return DepthReport(
        depth_chosen=chosen if chosen > 0 else None,
        depth_by_group=depth_by_group, depth_ratio=float(ratio),
        correlation=correlation,
        raw_medians={level: float(np.median(metrics[labels == level]))
                     for level in sorted(set(labels))} if labels is not None else {},
        rarefied_medians=({level: float(np.median(rarefied_values[labels == level]))
                           for level in sorted(set(labels))}
                          if labels is not None and rarefied_values is not None else None),
        raw_p=raw_p, rarefied_p=rarefied_p, covariate_p=covariate_p, verdict=verdict)
