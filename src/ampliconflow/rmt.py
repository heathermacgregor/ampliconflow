"""Random matrix theory as a null model for a cross-sectional community matrix.

The question RMT answers: how many eigenvalues of a correlation matrix are larger than the
noise would produce? For a matrix with n samples and p features whose entries are independent
with finite variance, the eigenvalues of the sample correlation matrix fall inside the
Marchenko-Pastur bulk,

    lambda_pm = (1 +/- sqrt(p/n))^2 * sigma^2

so an eigenvalue above lambda_plus is a candidate signal. The method is only honest when n and
p are both large, which is why it is gated here: with p/n near 1 the bulk is wide and the test
cannot separate anything, and with n below a few hundred the Tracy-Widom fluctuations are not
what the asymptotic bound assumes.

Three decisions matter more than the formula.

**CLR first.** A proportion matrix has closure: if one taxon rises, the others must fall, so
raw correlations are negative by construction and the bulk widens for a reason that has
nothing to do with ecology. CLR removes the constant-sum constraint; the cost is that zeros
need replacement, and the replacement is recorded.

**Permutation null beside the asymptotic bound.** The Marchenko-Pastur bound assumes
independent entries with the same variance. Amplicon counts are sparse, over-dispersed and
zero-inflated, so a matrix with no ecological signal can still exceed the bound. The empirical
null — shuffle each feature across samples, keeping its marginal distribution — gives a
signal count that the data's own marginals produce. Both are reported; the permutation p-value
is the one to quote.

**Signal is not structure.** An eigenvalue above the bound says the matrix is not pure noise.
It does not say which taxa form the signal, and it does not survive as a claim about ecology
without a second, independent line of evidence.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping

# The asymptotics need both dimensions large; below these the bound is not a test.
MIN_SAMPLES = 200
MIN_FEATURES = 500
# A correlation matrix is p x p; 38,000 features would be 1.4 billion entries and an
# eigendecomposition nobody can afford. The highest-variance features are kept, and the cut
# is recorded, because a spectrum depends on which features entered it.
MAX_FEATURES = 2000


def _numpy():
    try:
        import numpy as np
    except ModuleNotFoundError as error:  # pragma: no cover - environment dependent
        raise RuntimeError("RMT needs numpy") from error
    return np


def marchenko_pastur(n: int, p: int, sigma: float = 1.0) -> tuple[float, float]:
    """The bulk edges for an n x p matrix with unit-variance independent entries."""
    ratio = p / n
    root = math.sqrt(ratio)
    return sigma ** 2 * (1 - root) ** 2, sigma ** 2 * (1 + root) ** 2


@dataclass
class RMTResult:
    """One RMT null-model test."""

    status: str
    reason: str = ""
    values: dict[str, Any] = field(default_factory=dict)
    params: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return {"status": self.status, "reason": self.reason, "values": self.values,
                "params": self.params}


def _clr_matrix(counts: Mapping[str, Mapping[str, int]], delta_multiplier: float):
    """CLR coordinates, samples as rows, after multiplicative zero replacement."""
    np = _numpy()
    samples = list(counts)
    features = sorted({f for row in counts.values() for f in row})
    matrix = np.zeros((len(samples), len(features)))
    for i, sample in enumerate(samples):
        row = counts[sample]
        values = np.asarray([float(row.get(f, 0)) for f in features])
        total = values.sum()
        if total <= 0:
            values = np.ones(len(features))
            total = values.sum()
        proportions = values / total
        zeros = proportions <= 0
        if zeros.any():
            positives = proportions[~zeros]
            if positives.size == 0:
                proportions = np.ones(len(features)) / len(features)
            else:
                delta = delta_multiplier * positives.min()
                if delta * zeros.sum() >= 1:
                    delta = 0.5 / zeros.sum()
                scale = 1 - zeros.sum() * delta
                proportions = np.where(zeros, delta, proportions * scale)
        logs = np.log(proportions)
        matrix[i] = logs - logs.mean()
    return matrix, samples, features


def _top_eigenvalue(np, matrix, *, iterations: int = 60, seed: int = 0) -> float:
    """Largest eigenvalue by power iteration.

    The permutation null only needs the top of the spectrum, and a full eigendecomposition
    of a 2,000 x 2,000 correlation matrix per permutation costs minutes. Power iteration is
    O(p^2) per step and lands within a percent of the true maximum, which is enough for a
    permutation p-value.
    """
    generator = np.random.default_rng(seed)
    vector = generator.normal(size=matrix.shape[0])
    vector /= np.linalg.norm(vector) or 1.0
    eigenvalue = 0.0
    for _ in range(iterations):
        product = matrix @ vector
        norm = float(np.linalg.norm(product))
        if norm == 0:
            return 0.0
        vector = product / norm
        updated = float(vector @ (matrix @ vector))
        if abs(updated - eigenvalue) < 1e-6:
            eigenvalue = updated
            break
        eigenvalue = updated
    return eigenvalue


def _signal_count(eigenvalues, upper: float) -> int:
    return int((eigenvalues > upper).sum())


def rmt_test(counts: Mapping[str, Mapping[str, int]], *, permutations: int = 199,
             seed: int = 1, delta_multiplier: float = 0.65,
             keep_spectrum: bool = False) -> RMTResult:
    """Compare the correlation spectrum against the MP bulk and a permutation null."""
    np = _numpy()
    matrix, samples, features = _clr_matrix(counts, delta_multiplier)
    kept = list(features)
    if matrix.shape[1] > MAX_FEATURES:
        variances = matrix.var(axis=0)
        keep_index = np.argsort(variances)[::-1][:MAX_FEATURES]
        keep_index.sort()
        matrix = matrix[:, keep_index]
        kept = [features[i] for i in keep_index]
    n, p = matrix.shape
    if n < MIN_SAMPLES or p < MIN_FEATURES:
        return RMTResult(
            "not_run",
            f"n={n}, p={p}: RMT needs at least {MIN_SAMPLES} samples and {MIN_FEATURES} features",
            params={"samples": n, "features": p},
        )
    # Standardise columns so the correlation matrix is the object of study.
    centred = matrix - matrix.mean(axis=0)
    scale = centred.std(axis=0, ddof=1)
    scale[scale == 0] = 1.0
    standardised = centred / scale
    correlation = (standardised.T @ standardised) / (n - 1)
    eigenvalues = np.sort(np.linalg.eigvalsh(correlation))[::-1]
    lower, upper = marchenko_pastur(n, p)
    observed = _signal_count(eigenvalues, upper)

    generator = np.random.default_rng(seed)
    null_counts = []
    null_top = []
    for _ in range(permutations):
        shuffled = standardised.copy()
        for column in range(p):
            shuffled[:, column] = generator.permutation(shuffled[:, column])
        null_correlation = (shuffled.T @ shuffled) / (n - 1)
        null_top.append(_top_eigenvalue(np, null_correlation, seed=int(generator.integers(1e9))))
        if len(null_counts) < 50:
            # The count needs the whole spectrum, so it is computed for a subset of the
            # permutations; the top eigenvalue carries the p-value and is cheap.
            null_counts.append(_signal_count(np.linalg.eigvalsh(null_correlation), upper))
    null_counts = np.asarray(null_counts)
    null_top = np.asarray(null_top)
    exceed = int((null_counts >= observed).sum())
    p_value = (exceed + 1) / (permutations + 1)
    # The count above the bound saturates at 1 when a single dominant factor exists, so the
    # largest eigenvalue carries the significance. Both are reported: the count says how much
    # of the spectrum is outside the bulk, the top eigenvalue says how far outside.
    top = float(eigenvalues[0])
    exceed_top = int((null_top >= top).sum())
    p_top = (exceed_top + 1) / (permutations + 1)

    return RMTResult(
        "ok",
        values={
            "samples": n,
            "features_used": p,
            "features_available": len(features),
            "lambda_plus": round(float(upper), 4),
            "lambda_minus": round(float(lower), 4),
            "eigenvalues_top": [round(float(v), 4) for v in eigenvalues[:10]],
            **({"eigenvalues": [round(float(v), 6) for v in eigenvalues]} if keep_spectrum else {}),
            "signal_eigenvalues": observed,
            "null_mean": round(float(null_counts.mean()), 3),
            "null_p95": round(float(np.percentile(null_counts, 95)), 3),
            "top_eigenvalue": round(top, 4),
            "null_top_mean": round(float(null_top.mean()), 4),
            "permutation_p": round(p_value, 4),
            "permutation_p_top": round(p_top, 4),
        },
        params={"permutations": permutations, "seed": seed,
                "features_used": p, "features_available": len(features),
                "feature_selection": "top variance" if len(features) > MAX_FEATURES else "all",
                "zero_handling": "multiplicative_replacement",
                "delta_multiplier": delta_multiplier,
                "transform": "clr", "null_model": "feature-wise permutation"},
    )


def _self_test() -> None:
    """Noise must not look like signal, and a planted block must."""
    np = _numpy()
    generator = np.random.default_rng(7)
    n, p = 260, 700
    noise = {f"s{i}": {f"f{j}": int(v) for j, v in
                       enumerate(generator.poisson(5, size=p))} for i in range(n)}
    result = rmt_test(noise, permutations=19, seed=3)
    assert result.status == "ok", result.reason
    values = result.values
    # Pure noise should sit inside the bulk, or just at its edge.
    assert values["signal_eigenvalues"] <= 3, values
    assert values["permutation_p"] > 0.05, values
    print("noise ok", values["signal_eigenvalues"], values["permutation_p"])

    # Planted structure: two groups with opposite blocks.
    structured = {}
    for i in range(n):
        group = i < n // 2
        row = {}
        for j in range(p):
            mean = 12 if (j < 100) == group else 3
            row[f"f{j}"] = int(generator.poisson(mean))
        structured[f"s{i}"] = row
    planted = rmt_test(structured, permutations=19, seed=3)
    assert planted.status == "ok"
    # One dominant factor is the expected shape: a single eigenvalue far above the bulk.
    assert planted.values["signal_eigenvalues"] >= 1, planted.values
    assert planted.values["permutation_p_top"] <= 0.05, planted.values
    print("planted ok", planted.values["signal_eigenvalues"],
          planted.values["permutation_p_top"])
    print("rmt self-test passed")


if __name__ == "__main__":
    _self_test()

def marchenko_pastur_density(value: float, n: int, p: int, sigma: float = 1.0) -> float:
    """The MP density at one eigenvalue, zero outside the bulk."""
    ratio = p / n
    lower, upper = marchenko_pastur(n, p, sigma)
    if value <= lower or value >= upper:
        return 0.0
    return math.sqrt((upper - value) * (value - lower)) / (2 * math.pi * sigma ** 2 * ratio * value)


def plot_spectrum(values: Mapping[str, Any], path: str | Path, *, bins: int = 60) -> Path:
    """Histogram of the eigenvalue spectrum with the MP bulk drawn over it.

    Drawn as SVG by hand so the figure needs no plotting library and renders identically in
    a browser, a PDF and the release. The MP curve is scaled to the histogram area, which is
    the only way the two are comparable on the same axes.
    """
    eigenvalues = values.get("eigenvalues") or []
    if not eigenvalues:
        raise ValueError("no spectrum in the result; call rmt_test(keep_spectrum=True)")
    n = int(values["samples"])
    p = int(values["features_used"])
    upper = float(values["lambda_plus"])
    lower = float(values["lambda_minus"])
    # The spectrum is that of a correlation matrix, so the entry variance is 1 by
    # construction; estimating it from the eigenvalues gives p/n instead.
    sigma = 1.0
    top_raw = max(eigenvalues)
    # One dominant eigenvalue would squash the bulk into a single pixel. The axis is cut at
    # three times the upper edge and anything beyond is drawn as an overflow bar.
    top = min(top_raw, 3 * upper)

    width, height = 900, 480
    left, right, bottom, top_margin = 78, 24, 58, 28
    plot_w = width - left - right
    plot_h = height - bottom - top_margin

    def x_of(value: float) -> float:
        return left + (value / top) * plot_w if top else left

    counts = [0] * bins
    overflow = 0
    for value in eigenvalues:
        if value > top:
            overflow += 1
            continue
        index = min(bins - 1, int(value / top * bins)) if top else 0
        counts[index] += 1
    peak = max(counts) or 1

    # Density scaled so the MP curve sits on the same vertical scale as the histogram.
    bin_width = top / bins
    density = [marchenko_pastur_density((i + 0.5) * bin_width, n, p, sigma) for i in range(bins)]
    density_peak = max(density) or 1.0

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="DejaVu Sans, Helvetica, Arial, sans-serif">',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="{left}" y="20" font-size="16" font-weight="600" fill="#1d2b32">'
        "Eigenvalue spectrum against the Marchenko-Pastur bulk</text>",
    ]
    # Axes.
    parts.append(f'<line x1="{left}" y1="{top_margin + plot_h}" x2="{left + plot_w}" '
                 f'y2="{top_margin + plot_h}" stroke="#333" stroke-width="1"/>')
    parts.append(f'<line x1="{left}" y1="{top_margin}" x2="{left}" '
                 f'y2="{top_margin + plot_h}" stroke="#333" stroke-width="1"/>')
    # Bulk region shading between the MP edges.
    parts.append(
        f'<rect x="{x_of(lower):.1f}" y="{top_margin}" width="{max(x_of(upper) - x_of(lower), 0):.1f}" '
        f'height="{plot_h}" fill="#eef2f6"/>'
    )
    # Histogram.
    for index, count in enumerate(counts):
        if not count:
            continue
        bar_h = count / peak * plot_h
        x0 = x_of(index * bin_width)
        x1 = x_of((index + 1) * bin_width)
        parts.append(f'<rect x="{x0:.1f}" y="{top_margin + plot_h - bar_h:.1f}" '
                     f'width="{max(x1 - x0 - 0.6, 0.6):.1f}" height="{bar_h:.1f}" '
                     'fill="#7f9aa6" opacity="0.85"/>')
    # MP density curve.
    points = []
    for index, value in enumerate(density):
        x = x_of((index + 0.5) * bin_width)
        y = top_margin + plot_h - (value / density_peak) * plot_h * 0.9
        points.append(f"{x:.1f},{y:.1f}")
    if points:
        parts.append(f'<polyline points="{" ".join(points)}" fill="none" stroke="#c0392b" '
                     'stroke-width="2.2"/>')
    # Cutoff.
    parts.append(f'<line x1="{x_of(upper):.1f}" y1="{top_margin}" x2="{x_of(upper):.1f}" '
                 f'y2="{top_margin + plot_h}" stroke="#1f6f5c" stroke-width="2" '
                 'stroke-dasharray="6 4"/>')
    parts.append(
        f'<text x="{min(x_of(upper) + 6, left + plot_w - 120):.1f}" y="{top_margin + 16}" '
        f'font-size="11" fill="#1f6f5c">cutoff lambda+ = {upper:.2f}</text>'
    )
    # Annotations the reader needs to check the fit.
    q = p / n
    annotation = [
        f"n = {n} samples, p = {p} features",
        f"Q = p/n = {q:.3f}",
        f"sigma^2 = {sigma:.2f} (correlation)",
        f"lambda- = {lower:.2f}, lambda+ = {upper:.2f}",
        f"max eigenvalue = {top_raw:.2f}" + (" (off scale)" if top_raw > top else ""),
        f"above bulk: {values.get('signal_eigenvalues', '?')}",
    ]
    for index, line in enumerate(annotation):
        parts.append(f'<text x="{left + plot_w - 232}" y="{top_margin + 44 + index * 15}" '
                     f'font-size="11" fill="#1d2b32">{line}</text>')
    # Axis labels.
    parts.append(f'<text x="{left + plot_w / 2}" y="{height - 22}" font-size="12" '
                 f'text-anchor="middle" fill="#333">eigenvalue</text>')
    parts.append(f'<text x="18" y="{top_margin + plot_h / 2}" font-size="12" fill="#333" '
                 f'transform="rotate(-90 18 {top_margin + plot_h / 2})">count</text>')
    for tick in range(0, 5):
        value = top * tick / 4
        parts.append(f'<text x="{x_of(value):.1f}" y="{top_margin + plot_h + 16}" '
                     f'font-size="10" text-anchor="middle" fill="#555">{value:.1f}</text>')
    parts.append("</svg>")
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("\n".join(parts), encoding="utf-8")
    return target

def rmt_from_matrix(matrix, *, permutations: int = 199, seed: int = 1,
                    keep_spectrum: bool = False,
                    min_features: int = MIN_FEATURES) -> RMTResult:
    """The same test from an already-prepared sample x feature count matrix.

    Exists so the heavy part can run anywhere the matrix can be copied to: the slow step on
    the cluster was reading the sparse release table row by row in Python, not the maths.
    """
    np = _numpy()
    data = np.asarray(matrix, dtype=float)
    n, p = data.shape
    if n < MIN_SAMPLES or p < min_features:
        return RMTResult("not_run",
                         f"n={n}, p={p}: RMT needs at least {MIN_SAMPLES} samples and "
                         f"{min_features} features", params={"samples": n, "features": p})
    totals = data.sum(axis=1, keepdims=True)
    totals[totals == 0] = 1.0
    proportions = data / totals
    zero = proportions <= 0
    if zero.any():
        smallest = np.where(zero, np.inf, proportions).min(axis=1, keepdims=True)
        delta = 0.65 * smallest
        delta = np.where(delta * zero.sum(axis=1, keepdims=True) >= 1,
                         0.5 / np.maximum(zero.sum(axis=1, keepdims=True), 1), delta)
        scale = 1 - zero.sum(axis=1, keepdims=True) * delta
        proportions = np.where(zero, delta, proportions * scale)
    logs = np.log(proportions)
    centred = logs - logs.mean(axis=1, keepdims=True)
    centred = centred - centred.mean(axis=0, keepdims=True)
    scale_column = centred.std(axis=0, ddof=1)
    scale_column[scale_column == 0] = 1.0
    standardised = centred / scale_column
    correlation = (standardised.T @ standardised) / (n - 1)
    eigenvalues = np.sort(np.linalg.eigvalsh(correlation))[::-1]
    lower, upper = marchenko_pastur(n, p)
    observed = _signal_count(eigenvalues, upper)
    generator = np.random.default_rng(seed)
    null_counts, null_top = [], []
    for _ in range(permutations):
        shuffled = standardised.copy()
        for column in range(p):
            shuffled[:, column] = generator.permutation(shuffled[:, column])
        null_correlation = (shuffled.T @ shuffled) / (n - 1)
        null_top.append(_top_eigenvalue(np, null_correlation, seed=int(generator.integers(1e9))))
        # The count above the bulk is not computed for the null: a full eigendecomposition
        # per permutation costs O(p^3) and made the test unusable at p=2000. The top
        # eigenvalue decides the p-value and power iteration gives it in O(p^2) per step.
    null_top = np.asarray(null_top)
    exceed_top = int((null_top >= eigenvalues[0]).sum())
    return RMTResult(
        "ok",
        values={
            "samples": n,
            "features_used": p,
            "lambda_plus": round(float(upper), 4),
            "lambda_minus": round(float(lower), 4),
            "eigenvalues_top": [round(float(v), 4) for v in eigenvalues[:10]],
            **({"eigenvalues": [round(float(v), 6) for v in eigenvalues]}
               if keep_spectrum else {}),
            "signal_eigenvalues": observed,
            "top_eigenvalue": round(float(eigenvalues[0]), 4),
            "null_top_mean": round(float(null_top.mean()), 4),
            "permutation_p_top": round((exceed_top + 1) / (permutations + 1), 4),
        },
        params={"permutations": permutations, "seed": seed, "transform": "clr",
                "null_model": "feature-wise permutation", "q": round(p / n, 4)},
    )

def rmt_from_counts_matrix(matrix, *, permutations: int = 199, seed: int = 1,
                           min_features: int = MIN_FEATURES,
                           keep_spectrum: bool = False) -> RMTResult:
    """RMT with a null that permutes counts, not CLR coordinates.

    Permuting CLR columns preserves each feature's marginal but breaks the composition in a
    way that is not a null for compositional data: on a real genus table it produced a null
    top eigenvalue of 535 against an MP bound of 2.39, which is a broken null rather than a
    signal. The correct null permutes the raw counts within each feature and re-derives the
    CLR and the correlation from the permuted table, so the composition constraint is
    rebuilt every time.
    """
    np = _numpy()
    data = np.asarray(matrix, dtype=float)
    n, p = data.shape
    if n < MIN_SAMPLES or p < min_features:
        return RMTResult("not_run",
                         f"n={n}, p={p}: needs at least {MIN_SAMPLES} samples and "
                         f"{min_features} features", params={"samples": n, "features": p})

    def prepare(counts):
        totals = counts.sum(axis=1, keepdims=True)
        totals[totals == 0] = 1.0
        proportions = counts / totals
        zero = proportions <= 0
        if zero.any():
            smallest = np.where(zero, np.inf, proportions).min(axis=1, keepdims=True)
            delta = 0.65 * smallest
            delta = np.where(delta * zero.sum(axis=1, keepdims=True) >= 1,
                             0.5 / np.maximum(zero.sum(axis=1, keepdims=True), 1), delta)
            scale = 1 - zero.sum(axis=1, keepdims=True) * delta
            proportions = np.where(zero, delta, proportions * scale)
        logs = np.log(proportions)
        # CLR removes the row mean, but a correlation matrix needs each *column* centred:
        # without subtracting the column mean the diagonal is not 1 and the trace exceeds p,
        # which is how a 133-genera matrix produced a "correlation" eigenvalue of 288.9.
        centred = logs - logs.mean(axis=1, keepdims=True)
        centred = centred - centred.mean(axis=0, keepdims=True)
        spread = centred.std(axis=0, ddof=1)
        spread[spread == 0] = 1.0
        return centred / spread

    standardised = prepare(data)
    correlation = (standardised.T @ standardised) / (n - 1)
    eigenvalues = np.sort(np.linalg.eigvalsh(correlation))[::-1]
    lower, upper = marchenko_pastur(n, p)
    generator = np.random.default_rng(seed)
    null_top = []
    for _ in range(permutations):
        permuted = np.empty_like(data)
        for column in range(p):
            permuted[:, column] = generator.permutation(data[:, column])
        shuffled = prepare(permuted)
        null_top.append(_top_eigenvalue(np, (shuffled.T @ shuffled) / (n - 1),
                                        seed=int(generator.integers(1e9))))
    null_top = np.asarray(null_top)
    exceed = int((null_top >= eigenvalues[0]).sum())
    return RMTResult(
        "ok",
        values={
            "samples": n, "features_used": p,
            "lambda_plus": round(float(upper), 4),
            "lambda_minus": round(float(lower), 4),
            "top_eigenvalue": round(float(eigenvalues[0]), 4),
            "eigenvalues_top": [round(float(v), 4) for v in eigenvalues[:10]],
            **({"eigenvalues": [round(float(v), 6) for v in eigenvalues]}
               if keep_spectrum else {}),
            "signal_eigenvalues": _signal_count(eigenvalues, upper),
            "null_top_mean": round(float(null_top.mean()), 4),
            "null_top_p95": round(float(np.percentile(null_top, 95)), 4),
            "permutation_p_top": round((exceed + 1) / (permutations + 1), 4),
        },
        params={"permutations": permutations, "seed": seed, "transform": "clr",
                "null_model": "count permutation then CLR", "q": round(p / n, 4)},
    )
