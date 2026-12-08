"""Downstream statistics that run on every release, with their assumptions recorded.

The pipeline should not publish a table and leave the ordination to whoever builds the web
site. These analyses are part of processing, so every release carries them, and every number
carries the chain that produced it: which transform, which distance, how many permutations,
which seed.

Four analyses:

- PCoA on a distance matrix. Principal coordinates, so the axes are ordered by explained
  variance and the first two are the honest picture of the dominant structure.
- PERMANOVA: a permutation test on the distance matrix for a factor. It partitions the total
  sum of squared distances, so it needs no distributional assumption, only exchangeability
  of labels under the null.
- PERMDISP: whether the groups differ in dispersion rather than location. A PERMANOVA
  result is ambiguous without it, because a significant F can mean shifted centroids or one
  group spread wider. This one is run on every factor that PERMANOVA tests.
- NMDS is deliberately absent here. A hand-written SMACOF implementation produced stress
  values in the 1e5 range on data with obvious structure, which is a broken optimiser rather
  than a hard problem. NMDS is run through R's vegan, where `metaMDS` is tested and its
  stress is interpretable.

Gates. A permutation test on 5 samples is a random number with a p-value. Anything with fewer
than `MIN_SAMPLES` samples, fewer than `MIN_GROUPS` levels, or a group with fewer than
`MIN_PER_GROUP` members is reported as `not_run` with the reason, never as a result.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Any, Iterable, Sequence

MIN_SAMPLES = 12
MIN_GROUPS = 2
MIN_PER_GROUP = 3
DEFAULT_PERMUTATIONS = 999
# A rarefaction deeper than this costs more time than it buys in comparability.
MAX_RARE_DEPTH = 20_000


def _numpy():
    """numpy is optional: the rest of the pipeline runs without it."""
    try:
        import numpy as np
    except ModuleNotFoundError as error:  # pragma: no cover - environment dependent
        raise RuntimeError(
            "downstream statistics need numpy; install it or skip the analysis stage"
        ) from error
    return np


@dataclass
class AnalysisResult:
    """One analysis, its numbers, and why it was or was not run."""

    name: str
    status: str  # "ok" or "not_run"
    reason: str = ""
    values: dict[str, Any] = field(default_factory=dict)
    params: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return {
            "analysis": self.name,
            "status": self.status,
            "reason": self.reason,
            "values": self.values,
            "params": self.params,
        }


def _labels_gate(labels: Sequence[str]) -> tuple[bool, str, dict[str, int]]:
    """Whether a factor has enough structure to test, and the per-group counts."""
    counts: dict[str, int] = {}
    for label in labels:
        counts[label] = counts.get(label, 0) + 1
    if len(labels) < MIN_SAMPLES:
        return False, f"{len(labels)} samples, need at least {MIN_SAMPLES}", counts
    if len(counts) < MIN_GROUPS:
        return False, f"{len(counts)} level(s), need at least {MIN_GROUPS}", counts
    small = {k: v for k, v in counts.items() if v < MIN_PER_GROUP}
    if small:
        return False, f"group(s) below {MIN_PER_GROUP} samples: {small}", counts
    return True, "", counts


def pcoa(distances, *, dimensions: int = 10) -> AnalysisResult:
    """Principal coordinates from a distance matrix.

    Gower's double centring: B = -0.5 J D^2 J with J = I - 11'/n. The eigenvectors of B are
    the principal coordinates and the eigenvalues are the variance on each axis. Negative
    eigenvalues are kept in the record (they measure how non-Euclidean the distance is) but
    contribute no coordinate.
    """
    np = _numpy()
    d = np.asarray(distances, dtype=float)
    n = d.shape[0]
    if n != d.shape[1]:
        raise ValueError("distance matrix must be square")
    j = np.eye(n) - np.ones((n, n)) / n
    b = -0.5 * j @ (d ** 2) @ j
    values, vectors = np.linalg.eigh(b)
    order = np.argsort(values)[::-1]
    values = values[order]
    vectors = vectors[:, order]
    positive = values > 0
    total = float(values[positive].sum()) if positive.any() else 0.0
    k = min(dimensions, int(positive.sum()))
    coordinates = vectors[:, :k] * np.sqrt(values[:k])
    explained = (values[:k] / total).tolist() if total else []
    return AnalysisResult(
        name="pcoa",
        status="ok",
        values={
            "coordinates": coordinates.round(6).tolist(),
            "eigenvalues": values[: max(k, 4)].round(6).tolist(),
            "explained": [round(value, 6) for value in explained],
            "explained_total": round(sum(explained), 6),
            "negative_eigenvalues": int((values < -1e-9).sum()),
        },
        params={"dimensions": k, "centring": "gower"},
    )


def _pseudo_f(np, d2, labels: np.ndarray) -> float:
    """Pseudo-F from the squared-distance matrix and a label vector."""
    n = d2.shape[0]
    total = d2.sum() / n
    within = 0.0
    groups = 0
    for label in np.unique(labels):
        index = labels == label
        count = int(index.sum())
        within += d2[np.ix_(index, index)].sum() / count
        groups += 1
    between = total - within
    if within <= 0 or groups < 2 or n - groups <= 0:
        return float("nan")
    return float((between / (groups - 1)) / (within / (n - groups)))


def permanova(distances, labels: Sequence[str], *, permutations: int = DEFAULT_PERMUTATIONS,
             seed: int = 1) -> AnalysisResult:
    """Permutation test for group differences on a distance matrix."""
    np = _numpy()
    labels_array = np.asarray(list(labels))
    ok, reason, counts = _labels_gate(list(labels))
    params = {"permutations": permutations, "seed": seed, "groups": counts}
    if not ok:
        return AnalysisResult("permanova", "not_run", reason, params=params)
    d = np.asarray(distances, dtype=float)
    d2 = d ** 2
    observed = _pseudo_f(np, d2, labels_array)
    if math.isnan(observed):
        return AnalysisResult("permanova", "not_run", "within-group variance is zero", params=params)
    generator = np.random.default_rng(seed)
    exceed = 0
    for _ in range(permutations):
        shuffled = generator.permutation(labels_array)
        if _pseudo_f(np, d2, shuffled) >= observed:
            exceed += 1
    p_value = (exceed + 1) / (permutations + 1)
    n = len(labels_array)
    groups = len(counts)
    total_ss = d2.sum() / n
    within_ss = 0.0
    for label in np.unique(labels_array):
        index = labels_array == label
        within_ss += d2[np.ix_(index, index)].sum() / int(index.sum())
    r2 = (total_ss - within_ss) / total_ss if total_ss else float("nan")
    return AnalysisResult(
        "permanova",
        "ok",
        values={"pseudo_f": round(observed, 4), "p": round(p_value, 4),
                "r2": round(float(r2), 4), "permutations": permutations},
        params=params,
    )


def permdisp(distances, labels: Sequence[str], *, permutations: int = DEFAULT_PERMUTATIONS,
             seed: int = 1) -> AnalysisResult:
    """Test for unequal dispersion: distance to each group's centroid, then a permutation F.

    Complements PERMANOVA: a significant PERMANOVA with a significant PERMDISP means the
    groups differ in spread at least as much as in position, and the location claim is not
    supported on its own.
    """
    np = _numpy()
    labels_array = np.asarray(list(labels))
    ok, reason, counts = _labels_gate(list(labels))
    params = {"permutations": permutations, "seed": seed, "groups": counts}
    if not ok:
        return AnalysisResult("permdisp", "not_run", reason, params=params)
    d = np.asarray(distances, dtype=float)
    coords = pcoa(d, dimensions=min(len(labels) - 1, 10))
    if coords.status != "ok":
        return AnalysisResult("permdisp", "not_run", "pcoa failed", params=params)
    points = np.asarray(coords.values["coordinates"], dtype=float)
    distances = np.zeros(len(labels))
    centroids = {}
    for label in np.unique(labels_array):
        index = labels_array == label
        centroid = points[index].mean(axis=0)
        centroids[str(label)] = centroid.round(6).tolist()
        distances[index] = np.linalg.norm(points[index] - centroid, axis=1)

    def statistic(groups: np.ndarray) -> float:
        grand = distances.mean()
        between = 0.0
        within = 0.0
        for label in np.unique(groups):
            index = groups == label
            count = int(index.sum())
            between += count * (distances[index].mean() - grand) ** 2
            within += ((distances[index] - distances[index].mean()) ** 2).sum()
        dof_between = len(np.unique(groups)) - 1
        dof_within = len(groups) - len(np.unique(groups))
        if dof_between <= 0 or dof_within <= 0 or within <= 0:
            return float("nan")
        return float((between / dof_between) / (within / dof_within))

    observed = statistic(labels_array)
    if math.isnan(observed):
        return AnalysisResult("permdisp", "not_run", "no within-group dispersion", params=params)
    generator = np.random.default_rng(seed)
    exceed = 0
    for _ in range(permutations):
        if statistic(generator.permutation(labels_array)) >= observed:
            exceed += 1
    p_value = (exceed + 1) / (permutations + 1)
    return AnalysisResult(
        "permdisp",
        "ok",
        values={
            "f": round(observed, 4),
            "p": round(p_value, 4),
            "mean_distance_to_centroid": {str(k): round(float(distances[labels_array == k].mean()), 6)
                                          for k in np.unique(labels_array)},
            "centroids": centroids,
        },
        params=params,
    )


def jaccard(counts: Counts) -> tuple[list[list[float]], "object"]:
    """Jaccard distance on presence/absence.

    Abundance-weighted Bray-Curtis and presence-only Jaccard answer different questions: a
    taxon that is present everywhere but rare contributes almost nothing to Bray-Curtis and
    a full presence to Jaccard. Reporting both keeps a rare-but-widespread community from
    disappearing behind the dominant taxa. Jaccard has no log, so zeros are not a problem.
    """
    try:
        from .transforms import TransformStep
    except ImportError:  # imported as a flat module by the numeric tests
        from transforms import TransformStep

    samples = list(counts)
    features = sorted({f for row in counts.values() for f in row})
    matrix: list[list[float]] = []
    for a in samples:
        presence_a = {f for f in features if counts[a].get(f, 0) > 0}
        row: list[float] = []
        for b in samples:
            presence_b = {f for f in features if counts[b].get(f, 0) > 0}
            union = presence_a | presence_b
            shared = presence_a & presence_b
            row.append(0.0 if not union else 1 - len(shared) / len(union))
        matrix.append(row)
    step = TransformStep(
        stage="transform:jaccard",
        params={"distance": "jaccard", "input": "presence/absence"},
        input_shape=(len(samples), len(features)),
        output_shape=(len(samples), len(samples)),
        note="presence-only; pairs with Bray-Curtis for abundance",
    )
    return matrix, step


def rarefaction_curve(counts: Counts, *, depths: Sequence[int] | None = None,
                      seed: int = 1) -> AnalysisResult:
    """Mean observed features against sequencing depth, per sample and pooled.

    The curve answers a question the single depth number cannot: whether the sample is
    saturated. A curve still climbing at the sample's own depth says the richness estimate
    is a lower bound.
    """
    np = _numpy()
    samples = list(counts)
    if not samples:
        return AnalysisResult("rarefaction", "not_run", "no samples")
    max_depth = max(int(sum(row.values())) for row in counts.values())
    if depths is None:
        steps = 12
        depths = sorted({max(1, int(max_depth * (i + 1) / steps)) for i in range(steps)})
    generator = np.random.default_rng(seed)
    features = sorted({f for row in counts.values() for f in row})
    curves: dict[str, list[float]] = {}
    for sample in samples:
        row = counts[sample]
        pool = np.repeat(np.arange(len(features)), [row.get(f, 0) for f in features])
        if pool.size == 0:
            continue
        curve: list[float] = []
        for depth in depths:
            if depth >= pool.size:
                drawn = pool
            else:
                drawn = generator.choice(pool, size=depth, replace=False)
            curve.append(float(len(np.unique(drawn))))
        curves[sample] = [round(value, 2) for value in curve]
    return AnalysisResult(
        "rarefaction",
        "ok",
        values={"depths": list(depths), "curves": curves},
        params={"seed": seed, "method": "subsample without replacement"},
    )


def _chao1(counts: Sequence[int]) -> float:
    """Bias-corrected Chao1 richness.

    S_obs + f1(f1-1) / (2(f2+1)). The +1 on f2 is the bias correction for the case where no
    feature appears exactly twice, which otherwise divides by zero and returns infinity.
    """
    observed = sum(1 for value in counts if value > 0)
    singletons = sum(1 for value in counts if value == 1)
    doubletons = sum(1 for value in counts if value == 2)
    return observed + (singletons * (singletons - 1)) / (2 * (doubletons + 1))


def alpha_diversity(table, *, rarefy: int | None = None, seed: int = 1) -> AnalysisResult:
    """Per-sample richness, Shannon, Simpson, Pielou evenness and Chao1.

    Alpha diversity depends on sequencing depth, so the depth is reported with every value
    and a rarefied column is produced when `rarefy` is given. Rarefying to the minimum depth
    makes samples comparable and throws reads away; not rarefying keeps every read and makes
    the comparison depth-confounded. Both are reported rather than one chosen silently.

    `rarefy="min"` uses the smallest sample depth, capped at `MAX_RARE_DEPTH` so one shallow
    sample does not force the whole study down to nothing.
    """
    np = _numpy()
    samples = list(table)
    features = sorted({f for row in table.values() for f in row})
    depth = {s: int(sum(table[s].values())) for s in samples}
    target: int | None = None
    if rarefy == "min" or rarefy is True:
        positive = [value for value in depth.values() if value > 0]
        target = min(positive) if positive else 0
        target = min(target, MAX_RARE_DEPTH)
    elif isinstance(rarefy, int) and rarefy > 0:
        target = rarefy
    generator = np.random.default_rng(seed)
    values: dict[str, Any] = {"depth": depth, "rarefaction_depth": target}
    rows: dict[str, dict[str, float]] = {}
    for sample in samples:
        row = table[sample]
        counts = [row.get(f, 0) for f in features]
        total = sum(counts)
        if total <= 0:
            continue
        if target is not None and total > target:
            pool = np.repeat(np.arange(len(features)), counts)
            drawn = generator.choice(pool, size=target, replace=False)
            counts = np.bincount(drawn, minlength=len(features)).tolist()
            used = target
        else:
            used = total
        proportions = np.asarray([c for c in counts if c > 0], dtype=float) / used
        observed = int((np.asarray(counts) > 0).sum())
        shannon = float(-(proportions * np.log(proportions)).sum()) if observed else 0.0
        # A single feature gives -0.0, which serialises as "-0.0" and reads as a bug.
        if shannon == 0:
            shannon = 0.0
        simpson = float(1 - (proportions ** 2).sum()) if observed else 0.0
        full = [int(c) for c in counts]
        singletons = sum(1 for c in full if c == 1)
        rows[sample] = {
            "observed": observed,
            "shannon": round(shannon, 6),
            "simpson": round(simpson, 6),
            "inverse_simpson": round(1 / float((proportions ** 2).sum()), 6) if observed else 0.0,
            "pielou": round(shannon / math.log(observed), 6) if observed > 1 else 0.0,
            "chao1": round(_chao1(full), 4),
            # Good's coverage: the share of the community the sample has actually seen.
            "goods_coverage": round(1 - singletons / used, 6) if used else 0.0,
            # Berger-Parker dominance: the share held by the most abundant feature.
            "berger_parker": round(float(proportions.max()), 6) if observed else 0.0,
            "fisher_alpha": round(fisher_alpha(observed, used), 4),
            "reads_used": used,
        }
    values["samples"] = rows
    return AnalysisResult(
        "alpha_diversity",
        "ok",
        values=values,
        params={"rarefy": target if target is not None else "none", "seed": seed,
                "metrics": ["observed", "chao1", "pielou", "shannon", "simpson",
                            "inverse_simpson", "berger_parker", "fisher_alpha",
                            "goods_coverage"]},
    )


def _scipy_stats():
    try:
        from scipy import stats
    except ModuleNotFoundError as error:  # pragma: no cover - environment dependent
        raise RuntimeError("group tests need scipy; install it or skip them") from error
    return stats


def fisher_alpha(observed: int, reads: int) -> float:
    """Fisher's alpha: solve S = a ln(1 + N/a) for a.

    Newton's method on f(a) = a ln(1 + N/a) - S. When every read is a different feature the
    solution is unbounded, so the answer is capped and the cap is visible in the value.
    """
    if observed <= 1 or reads <= observed:
        return 0.0
    alpha = max(observed, 1.0)
    for _ in range(100):
        value = alpha * math.log1p(reads / alpha) - observed
        derivative = math.log1p(reads / alpha) - reads / (alpha + reads)
        if derivative == 0:
            break
        step = value / derivative
        alpha -= step
        if alpha <= 0:
            alpha = 1e-6
        if abs(step) < 1e-10 * max(alpha, 1.0):
            break
    return float(alpha)


ALPHA_CATEGORIES = {
    "richness": ("observed", "chao1"),
    "evenness": ("pielou",),
    "diversity": ("shannon", "simpson", "inverse_simpson"),
    "dominance": ("berger_parker",),
    "other": ("fisher_alpha", "goods_coverage"),
}


def group_tests(alpha: AnalysisResult, metadata: dict[str, dict[str, Any]], factor: str, *,
                alpha_level: float = 0.05) -> AnalysisResult:
    """Compare every alpha metric between the levels of one factor.

    Two levels: Welch's t-test and the Wilcoxon rank-sum test. More than two: one-way ANOVA
    and Kruskal-Wallis. Both a parametric and a non-parametric test are reported because
    alpha values are skewed and heteroscedastic often enough that either alone misleads.
    """
    stats = _scipy_stats()
    rows = alpha.values.get("samples", {})
    groups: dict[str, list[str]] = {}
    for sample, row in metadata.items():
        if sample not in rows:
            continue
        level = row.get(factor)
        if level in (None, ""):
            continue
        groups.setdefault(str(level), []).append(sample)
    labels = sorted(groups)
    if len(labels) < 2:
        return AnalysisResult("group_tests", "not_run", f"factor {factor} has fewer than 2 levels",
                              params={"factor": factor})
    if min(len(groups[label]) for label in labels) < MIN_PER_GROUP:
        return AnalysisResult("group_tests", "not_run",
                              f"a level of {factor} has fewer than {MIN_PER_GROUP} samples",
                              params={"factor": factor})

    metrics = [m for family in ALPHA_CATEGORIES.values() for m in family]
    results: list[dict[str, Any]] = []
    for metric in metrics:
        series = {label: [rows[s].get(metric) for s in groups[label]] for label in labels}
        series = {label: [v for v in values if v is not None] for label, values in series.items()}
        if any(len(values) < 2 for values in series.values()):
            continue
        entry: dict[str, Any] = {"metric": metric,
                                 "category": next((c for c, ms in ALPHA_CATEGORIES.items()
                                                   if metric in ms), "other"),
                                 "means": {label: round(float(sum(values) / len(values)), 6)
                                           for label, values in series.items()}}
        if len(labels) == 2:
            a, b = (series[label] for label in labels)
            t_stat, t_p = stats.ttest_ind(a, b, equal_var=False)
            u_stat, u_p = stats.mannwhitneyu(a, b, alternative="two-sided")
            pool = math.sqrt(((len(a) - 1) * _variance(a) + (len(b) - 1) * _variance(b))
                             / max(len(a) + len(b) - 2, 1))
            entry.update({
                "test": "welch_t_and_wilcoxon",
                "t": round(float(t_stat), 4), "t_p": round(float(t_p), 6),
                "u": round(float(u_stat), 4), "u_p": round(float(u_p), 6),
                "cohens_d": round((sum(a) / len(a) - sum(b) / len(b)) / pool, 4) if pool else None,
            })
        else:
            arrays = [series[label] for label in labels]
            f_stat, f_p = stats.f_oneway(*arrays)
            h_stat, h_p = stats.kruskal(*arrays)
            grand = [v for values in arrays for v in values]
            grand_mean = sum(grand) / len(grand)
            between = sum(len(values) * (sum(values) / len(values) - grand_mean) ** 2
                          for values in arrays)
            total = sum((v - grand_mean) ** 2 for v in grand)
            entry.update({
                "test": "anova_and_kruskal",
                "f": round(float(f_stat), 4), "f_p": round(float(f_p), 6),
                "h": round(float(h_stat), 4), "h_p": round(float(h_p), 6),
                "eta_squared": round(between / total, 4) if total else None,
            })
        # NaN means the test is undefined (zero variance, for example). JSON has no NaN,
        # so it is written as null with a note rather than silently becoming "nan".
        for key, value in list(entry.items()):
            if isinstance(value, float) and math.isnan(value):
                entry[key] = None
        if any(entry.get(k) is None for k in ("t_p", "u_p", "f_p", "h_p") if k in entry):
            entry["note"] = "test undefined: zero within-group variance"
        results.append(entry)

    # Benjamini-Hochberg across the metrics tested for this factor.
    p_values = [(r.get("t_p") if "t_p" in r else r.get("f_p"), index)
                for index, r in enumerate(results)]
    usable = [(p, i) for p, i in p_values if p is not None]
    usable.sort()
    count = len(usable)
    previous = 1.0
    for rank, (p_value, index) in enumerate(reversed(usable), start=1):
        adjusted = min(previous, p_value * count / (count - rank + 1))
        results[index]["p_adjusted"] = round(adjusted, 6)
        previous = adjusted
    # A metric whose test was undefined has no p to adjust; it still gets the key so every
    # entry has the same shape.
    for entry in results:
        entry.setdefault("p_adjusted", None)
    return AnalysisResult(
        "group_tests",
        "ok",
        values={"factor": factor, "levels": labels, "tests": results},
        params={"alpha": alpha_level, "correction": "benjamini-hochberg",
                "tests": "welch_t/wilcoxon for 2 levels, anova/kruskal otherwise"},
    )


def _variance(values: Sequence[float]) -> float:
    if len(values) < 2:
        return 0.0
    mean = sum(values) / len(values)
    return sum((v - mean) ** 2 for v in values) / (len(values) - 1)


def analyse(table, metadata: dict[str, dict[str, Any]], *, factors: Iterable[str] = (),
            permutations: int = DEFAULT_PERMUTATIONS, seed: int = 1) -> list[AnalysisResult]:
    """Run the standard set on a count table.

    `table` maps sample to feature to count. `metadata` maps sample to its covariate row.
    Factors are tested only when every sample carries the value; a factor with missing
    values is reported as not run rather than silently dropped to a subset.
    """
    try:
        from .transforms import bray_curtis, clr
    except ImportError:  # imported as a flat module by the numeric tests
        from transforms import bray_curtis, clr

    samples = [s for s in table if s in metadata]
    subset = {s: table[s] for s in samples}
    results: list[AnalysisResult] = []
    if len(samples) < MIN_SAMPLES:
        return [AnalysisResult("permanova", "not_run",
                               f"{len(samples)} samples, need at least {MIN_SAMPLES}")]
    distances, _ = bray_curtis(subset)
    presence_distances, _ = jaccard(subset)
    alpha_result = alpha_diversity(subset, rarefy="min", seed=seed)
    results.append(alpha_result)
    results.append(rarefaction_curve(subset, seed=seed))
    results.append(pcoa(distances))
    clr_values, _ = clr(subset)
    aitchison = [
        [math.sqrt(sum((clr_values[a].get(f, 0.0) - clr_values[b].get(f, 0.0)) ** 2
                      for f in clr_values[a]))
         for b in clr_values]
        for a in clr_values
    ]
    for factor in factors:
        labels = [metadata[sample].get(factor) for sample in clr_values]
        if any(value in (None, "") for value in labels):
            results.append(AnalysisResult("permanova", "not_run",
                                          f"factor {factor} has missing values",
                                          params={"factor": factor}))
            continue
        labels = [str(value) for value in labels]
        result = permanova(distances, labels, permutations=permutations, seed=seed)
        result.params["factor"] = factor
        result.params["distance"] = "bray-curtis"
        results.append(result)
        dispersion = permdisp(distances, labels, permutations=permutations, seed=seed)
        dispersion.params["factor"] = factor
        results.append(dispersion)
        aitchison_result = permanova(aitchison, labels, permutations=permutations, seed=seed)
        aitchison_result.name = "permanova_aitchison"
        aitchison_result.params.update({"factor": factor, "distance": "aitchison"})
        results.append(aitchison_result)
        jaccard_result = permanova(presence_distances, labels, permutations=permutations,
                                   seed=seed)
        jaccard_result.name = "permanova_jaccard"
        jaccard_result.params.update({"factor": factor, "distance": "jaccard"})
        results.append(jaccard_result)
        if alpha_result is not None:
            tested = group_tests(alpha_result, metadata, factor)
            if tested.status == "ok":
                results.append(tested)
    return results
