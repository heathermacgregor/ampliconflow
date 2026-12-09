"""Differential abundance, stated for what it is.

This module does not pretend to be ANCOM-BC or DESeq2. It takes a count matrix, filters rare
features, applies a centred log-ratio transform, compares two groups per feature with Welch's t on
the CLR values, and reports an effect size, a p-value and a Benjamini-Hochberg q-value.

That is a defensible screen for a two-group contrast on compositional data. It is not a negative
binomial model, it does not estimate size factors, and it does not handle covariates. Anything that
needs those must say so, which is why the output carries the method string and the limitations in the
same object as the numbers.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats


@dataclass(frozen=True)
class FeatureResult:
    feature: str
    mean_a: float
    mean_b: float
    log2_ratio: float
    effect_size: float
    p: float
    q: float
    prevalence: float


def _bh(pvals: list[float]) -> list[float]:
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [1.0] * n
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        value = min(prev, pvals[i] * n / (n - rank + 1))
        q[i] = value
        prev = value
    return q


def clr(counts: np.ndarray) -> np.ndarray:
    """Centred log-ratio with a pseudocount, per sample."""
    x = np.asarray(counts, dtype=float) + 0.5
    logs = np.log(x)
    return logs - logs.mean(axis=1, keepdims=True)


def differential(counts: np.ndarray, features: list[str], groups: list[str], *,
                 contrast: tuple[str, str], min_prevalence: float = 0.2) -> dict:
    """Two-group screen. counts is samples x features, groups is per sample."""
    counts = np.asarray(counts, dtype=float)
    groups = np.asarray(groups, dtype=object)
    a, b = contrast
    mask_a, mask_b = groups == a, groups == b
    if mask_a.sum() < 3 or mask_b.sum() < 3:
        return {"status": "absent", "reason": "fewer than three samples in a group"}

    prevalent = (counts > 0).mean(axis=0) >= min_prevalence
    idx = np.where(prevalent)[0]
    if len(idx) < 2:
        return {"status": "absent", "reason": "fewer than two features pass the prevalence filter"}

    sub = counts[:, idx]
    totals = sub.sum(axis=1, keepdims=True)
    rel = np.divide(sub, np.clip(totals, 1, None), out=np.zeros_like(sub))
    transformed = clr(rel)

    rows: list[FeatureResult] = []
    for j, fi in enumerate(idx):
        xa, xb = transformed[mask_a, j], transformed[mask_b, j]
        t, p = stats.ttest_ind(xa, xb, equal_var=False)
        pooled = np.sqrt(((len(xa) - 1) * xa.var(ddof=1) + (len(xb) - 1) * xb.var(ddof=1))
                         / max(len(xa) + len(xb) - 2, 1))
        d = (xb.mean() - xa.mean()) / pooled if pooled > 0 else 0.0
        # fold change on relative abundance is the readable number; the CLR means above carry the test
        ra = float(rel[mask_a, j].mean()) + 1e-6
        rb = float(rel[mask_b, j].mean()) + 1e-6
        rows.append(FeatureResult(features[fi], float(ra), float(rb),
                                  float(np.log2(rb / ra)),
                                  float(d), float(p), 1.0, float((sub[:, j] > 0).mean())))
    qs = _bh([r.p for r in rows])
    table = [{"feature": r.feature, "mean_a": round(r.mean_a, 3), "mean_b": round(r.mean_b, 3),
              "log2_ratio": round(r.log2_ratio, 3), "effect_size": round(r.effect_size, 3),
              "p": r.p, "q": round(q, 5), "prevalence": round(r.prevalence, 3)}
             for r, q in zip(rows, qs)]
    table.sort(key=lambda r: r["q"])
    return {"status": "computed",
            "method": "CLR + Welch t on CLR values (inference); log2 fold change on mean relative abundance (effect)",
            "contrast": [a, b], "n_a": int(mask_a.sum()), "n_b": int(mask_b.sum()),
            "features_tested": len(table), "min_prevalence": min_prevalence,
            "limitations": ("compositional screen, not a negative binomial model; no size factors, "
                            "no covariates, no interaction terms"),
            "table": table}
