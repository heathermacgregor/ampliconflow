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
# Mirrors transforms.ZERO_REPLACEMENT; kept local so this module imports without the
# transform module at import time.
ZERO_REPLACEMENT = 0.65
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


def _tree_edges(newick: str):
    """Tip paths and, inverted, the tips under each edge. Both are needed for PD and UniFrac."""
    try:
        from .tree import _edges_to_root, parse_newick
    except ImportError:  # imported as a flat module by the numeric tests
        from tree_src import _edges_to_root, parse_newick
    root = parse_newick(newick)
    paths = _edges_to_root(root)
    below: dict[str, set[str]] = {}
    lengths: dict[str, float] = {}
    for tip, path in paths.items():
        for key, length in path:
            below.setdefault(key, set()).add(tip)
            lengths[key] = length
    return paths, below, lengths


def faith_pd_table(table, newick: str) -> AnalysisResult:
    """Faith's PD per sample, as a branch length and as a share of the tree."""
    try:
        from .tree import faith_pd, tree_length
    except ImportError:
        from tree_src import faith_pd, tree_length
    total = tree_length(newick)
    rows = {sample: {"faith_pd": faith_pd(newick, row),
                     "faith_pd_fraction": round(faith_pd(newick, row) / total, 6) if total else None}
            for sample, row in table.items()}
    return AnalysisResult(
        "faith_pd",
        "ok",
        values={"samples": rows, "tree_length": total},
        params={"tree_length": total, "presence_only": True},
    )


def unifrac(table, newick: str, *, weighted: bool = False) -> tuple[list[list[float]], AnalysisResult]:
    """UniFrac distance: shared branch length, unweighted by presence or weighted by abundance.

    Unweighted UniFrac is a Jaccard on branch sets: it asks whether two samples reach the same
    branches at all, so one read of a taxon counts as much as a thousand. Weighted UniFrac
    multiplies each branch by the difference in the share of reads below it, so a rare
    lineage contributes little. They answer different questions and a study can pass one and
    fail the other.
    """
    paths, below, lengths = _tree_edges(newick)
    # Every sample is kept, not only those whose tips are in the tree. Dropping the others
    # returned an empty matrix for a release whose identifiers did not match the tree, and
    # the caller then indexed a 1-D array. A sample with no tips shares no branches, which
    # is a distance of 1, not a sample that disappears.
    samples = list(table)
    totals = {sample: sum(value for tip, value in table[sample].items() if tip in paths) or 1
              for sample in samples}
    if weighted:
        clade_share: dict[str, dict[str, float]] = {}
        for sample in samples:
            shares: dict[str, float] = {}
            for tip, value in table[sample].items():
                if tip not in paths:
                    continue
                for key, _ in paths[tip]:
                    shares[key] = shares.get(key, 0.0) + value / totals[sample]
            clade_share[sample] = shares
        matrix: list[list[float]] = []
        for a in samples:
            row: list[float] = []
            for b in samples:
                numerator = 0.0
                denominator = 0.0
                for key, length in lengths.items():
                    pa = clade_share[a].get(key, 0.0)
                    pb = clade_share[b].get(key, 0.0)
                    numerator += length * abs(pa - pb)
                    denominator += length * (pa + pb)
                row.append(0.0 if denominator == 0 else numerator / denominator)
            matrix.append(row)
    else:
        sets = {sample: {key for tip in table[sample] if tip in paths for key, _ in paths[tip]}
                for sample in samples}
        matrix = []
        for a in samples:
            row = []
            for b in samples:
                union = sets[a] | sets[b]
                shared = sets[a] & sets[b]
                total = sum(lengths[key] for key in union)
                row.append(0.0 if total == 0 else 1 - sum(lengths[key] for key in shared) / total)
            matrix.append(row)
    step = AnalysisResult(
        "unifrac_weighted" if weighted else "unifrac_unweighted",
        "ok",
        values={"samples": samples, "distances": [[round(v, 6) for v in row] for row in matrix]},
        params={"weighted": weighted, "tree_length": round(sum(lengths.values()), 6)},
    )
    return matrix, step


def permanova_model(distances, design: dict[str, Sequence[Any]], *, term: str | None = None,
                    permutations: int = DEFAULT_PERMUTATIONS, seed: int = 1) -> AnalysisResult:
    """Distance-based linear model with one F test per term, marginal to the others.

    The Gower-centred matrix is the response. Each term's sum of squares is the difference
    between the fit with and without that term, which is what "marginal" means and is the
    question a reader actually wants answered: does this factor explain anything the others
    do not. Permuting rows of the design gives the null; the seed is recorded.
    """
    np = _numpy()
    names = [name for name in design if name != term]
    rows = len(next(iter(design.values())))
    d = np.asarray(distances, dtype=float)
    n = d.shape[0]
    if n != rows:
        raise ValueError("design rows do not match the distance matrix")
    j = np.eye(n) - np.ones((n, n)) / n
    g = -0.5 * j @ (d ** 2) @ j

    def matrix_for(terms: Sequence[str], values: dict[str, Sequence[Any]] | None = None):
        columns = [np.ones((n, 1))]
        for name in terms:
            labels = (values or design)[name]
            levels = sorted({str(v) for v in labels})
            for level in levels[1:]:
                columns.append(np.asarray([1.0 if str(v) == level else 0.0 for v in labels])[:, None])
        return np.hstack(columns)

    def ss(x) -> float:
        projection = x @ np.linalg.pinv(x.T @ x) @ x.T
        return float((projection * g).sum())

    full_terms = names
    full = ss(matrix_for(full_terms))
    total_ss = float(g.trace())
    residual_df = n - matrix_for(full_terms).shape[1]
    results = []
    generator = np.random.default_rng(seed)
    for name in full_terms:
        reduced = ss(matrix_for([t for t in full_terms if t != name]))
        term_ss = full - reduced
        df_term = matrix_for(full_terms).shape[1] - matrix_for([t for t in full_terms if t != name]).shape[1]
        if residual_df <= 0:
            results.append(AnalysisResult(name, "not_run", "no residual degrees of freedom",
                                          params={"factor": name}))
            continue
        if term_ss <= 0:
            # The term adds nothing beyond the others. That is a real answer, not a failure:
            # the factor is not confounded, it is empty given the rest of the model.
            results.append(AnalysisResult(name, "ok",
                                          values={"pseudo_f": 0.0, "p": 1.0, "ss": 0.0,
                                                  "r2": 0.0, "df": 0},
                                          params={"factor": name, "model": "marginal",
                                                  "permutations": permutations, "seed": seed,
                                                  "terms": full_terms}))
            continue
        observed = (term_ss / df_term) / ((total_ss - full) / residual_df)
        exceed = 0
        for _ in range(permutations):
            shuffled = {k: list(generator.permutation(v)) for k, v in design.items()}
            perm_full = ss(matrix_for(full_terms, shuffled))
            perm_reduced = ss(matrix_for([t for t in full_terms if t != name], shuffled))
            perm_stat = ((perm_full - perm_reduced) / df_term) / ((total_ss - perm_full) / residual_df)
            if perm_stat >= observed:
                exceed += 1
        results.append(AnalysisResult(
            name, "ok",
            values={"pseudo_f": round(float(observed), 4),
                    "p": round((exceed + 1) / (permutations + 1), 4),
                    "ss": round(term_ss, 6),
                    "r2": round(term_ss / total_ss, 4) if total_ss else None,
                    "df": int(df_term)},
            params={"factor": name, "model": "marginal", "permutations": permutations,
                    "seed": seed, "terms": full_terms},
        ))
    return AnalysisResult("permanova_model", "ok",
                          values={"terms": [r.as_dict() for r in results],
                                  "r2_total": round(full / total_ss, 4) if total_ss else None},
                          params={"permutations": permutations, "seed": seed})


def pca(table, *, transform: str = "clr", dimensions: int = 10,
        delta_multiplier: float = ZERO_REPLACEMENT) -> AnalysisResult:
    """Principal components of the transformed table.

    PCA on raw counts is dominated by library size, so the table is transformed first: CLR,
    which is the Aitchison geometry, or Hellinger, which is the standard for constrained
    ordination. The default is CLR because the coordinates are log-ratios and a component is
    then a contrast between groups of taxa rather than a contrast in depth.
    """
    np = _numpy()
    try:
        from .transforms import clr, hellinger
    except ImportError:  # imported flat by the numeric tests
        from transforms import clr, hellinger

    if transform == "clr":
        values, _ = clr(table, delta_multiplier=delta_multiplier)
    elif transform == "hellinger":
        values, _ = hellinger(table)
    else:
        raise ValueError(f"unknown transform {transform!r} for PCA")
    samples = list(values)
    features = sorted({f for row in values.values() for f in row})
    matrix = np.asarray([[values[s].get(f, 0.0) for f in features] for s in samples])
    centred = matrix - matrix.mean(axis=0)
    # SVD on the centred matrix is numerically better than forming a covariance matrix.
    _, singular, right = np.linalg.svd(centred, full_matrices=False)
    total = float((singular ** 2).sum())
    keep = min(dimensions, len(singular))
    variance = (singular[:keep] ** 2 / total).tolist() if total else []
    scores = (centred @ right[:keep].T).round(6).tolist()
    return AnalysisResult(
        "pca",
        "ok",
        values={"scores": scores, "explained": [round(v, 6) for v in variance],
                "samples": samples},
        params={"transform": transform, "dimensions": keep,
                "delta_multiplier": delta_multiplier if transform == "clr" else None},
    )


def levins_niche_breadth(table) -> AnalysisResult:
    """Levins' niche breadth per feature, and its standardised form.

    B = 1 / sum(p^2) over the proportion of that feature found in each sample. B is 1 when a
    feature is confined to one sample and n when it is spread evenly across all n. The
    standardised form (B-1)/(n-1) puts studies with different sample counts on one scale,
    which is the only version that can be compared between studies.
    """
    samples = list(table)
    if not samples:
        return AnalysisResult("niche_breadth", "not_run", "no samples")
    features = sorted({f for row in table.values() for f in row})
    breadth: dict[str, float] = {}
    standardised: dict[str, float] = {}
    denominator = max(len(samples) - 1, 1)
    for feature in features:
        counts = [table[s].get(feature, 0) for s in samples]
        total = sum(counts)
        if total <= 0:
            continue
        proportions = [c / total for c in counts]
        value = 1.0 / sum(p ** 2 for p in proportions if p > 0)
        breadth[feature] = round(value, 4)
        standardised[feature] = round((value - 1) / denominator, 4)
    return AnalysisResult(
        "niche_breadth",
        "ok",
        values={"levins_B": breadth, "levins_standardised": standardised,
                "samples": len(samples)},
        params={"standardisation": "(B-1)/(n-1)", "features": len(breadth)},
    )


def beta_rarefaction(counts, *, metric: str = "bray-curtis", depth: int | None = None,
                     replicates: int = 10, seed: int = 1) -> AnalysisResult:
    """Average distance matrix over rarefied replicates.

    Beta diversity also depends on depth: two samples rarefied to different depths look more
    different than they are, and a single deep sample can dominate a PCoA. Rarefying each
    replicate to a common depth and averaging the distance matrices gives a result that does
    not move with sequencing effort, at the cost of discarding reads and adding noise, which
    the replicate count makes visible.
    """
    np = _numpy()
    try:
        from .distances import METRICS
    except ImportError:  # imported flat by the numeric tests
        from distances import METRICS

    samples = list(counts)
    depths = {s: int(sum(counts[s].values())) for s in samples}
    positive = [d for d in depths.values() if d > 0]
    if not positive:
        return AnalysisResult("beta_rarefaction", "not_run", "no reads")
    target = depth or min(min(positive), MAX_RARE_DEPTH)
    if target < 1:
        return AnalysisResult("beta_rarefaction", "not_run", "rarefaction depth is zero")
    features = sorted({f for row in counts.values() for f in row})
    generator = np.random.default_rng(seed)
    accumulated = np.zeros((len(samples), len(samples)))
    used = 0
    for _ in range(replicates):
        rarefied: dict[str, dict[str, int]] = {}
        for sample in samples:
            row = counts[sample]
            pool = np.repeat(np.arange(len(features)), [row.get(f, 0) for f in features])
            if pool.size == 0:
                continue
            drawn = pool if pool.size <= target else generator.choice(pool, size=target,
                                                                     replace=False)
            rarefied[sample] = {features[i]: int(c) for i, c in
                                zip(*np.unique(drawn, return_counts=True))}
        if len(rarefied) < 2:
            continue
        matrix = METRICS[metric](rarefied)
        accumulated += np.asarray(matrix)
        used += 1
    if not used:
        return AnalysisResult("beta_rarefaction", "not_run", "no replicate produced a matrix")
    averaged = (accumulated / used).round(6).tolist()
    return AnalysisResult(
        "beta_rarefaction",
        "ok",
        values={"samples": samples, "distances": averaged},
        params={"metric": metric, "depth": target, "replicates": used, "seed": seed},
    )


def niche_overlap(counts) -> AnalysisResult:
    """Pianka's niche overlap between features, plus Levins' breadth already reported.

    Overlap is computed on each feature's proportional use of samples. Pianka's index is 1
    for two features that occur in the same proportions across samples and near 0 for two
    that never co-occur, which separates habitat generalists sharing a niche from taxa that
    merely co-occur once.
    """
    samples = list(counts)
    features = sorted({f for row in counts.values() for f in row})
    proportions: dict[str, list[float]] = {}
    for feature in features:
        values = [counts[s].get(feature, 0) for s in samples]
        total = sum(values)
        if total > 0:
            proportions[feature] = [v / total for v in values]
    pairs = []
    names = sorted(proportions)
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = proportions[names[i]], proportions[names[j]]
            numerator = sum(x * y for x, y in zip(a, b))
            denominator = math.sqrt(sum(x * x for x in a) * sum(y * y for y in b))
            if denominator:
                pairs.append({"a": names[i], "b": names[j],
                              "pianka": round(numerator / denominator, 4)})
    pairs.sort(key=lambda item: -item["pianka"])
    return AnalysisResult(
        "niche_overlap",
        "ok",
        values={"pairs": pairs[:50], "count": len(pairs)},
        params={"index": "pianka", "features": len(names)},
    )


def analyse(table, metadata: dict[str, dict[str, Any]], *, factors: Iterable[str] = (),
            permutations: int = DEFAULT_PERMUTATIONS, seed: int = 1,
            newick: str | None = None) -> list[AnalysisResult]:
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
    # R-backed ordination, when R and vegan are available. A missing R is reported once and
    # does not stop the analyses that run here.
    bridge = None
    try:
        try:
            from . import rbridge as bridge
        except ImportError:  # imported flat by the numeric tests
            import rbridge as bridge  # type: ignore[no-redef]
    except Exception:  # noqa: BLE001 - optional dependency
        bridge = None
    if bridge is not None:
        names = list(subset)
        nmds_result = bridge.nmds(distances, names, seed=seed)
        results.append(nmds_result)
    unifrac_weighted = None
    if newick:
        # Phylogenetic metrics need the tree, so they are reported only when one exists and
        # its absence is not an error: the rest of the analysis stands without it.
        results.append(faith_pd_table(subset, newick))
        _, weighted_step = unifrac(subset, newick, weighted=True)
        results.append(weighted_step)
        unifrac_weighted = weighted_step.values["distances"]
    results.append(rarefaction_curve(subset, seed=seed))
    results.append(pcoa(distances))
    results.append(pca(subset))
    results.append(levins_niche_breadth(subset))
    results.append(niche_overlap(subset))
    results.append(beta_rarefaction(subset, seed=seed))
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
        if bridge is not None and len(labels) >= MIN_SAMPLES:
            try:
                indval_result = bridge.indval(subset, list(subset), labels, seed=seed,
                                              permutations=permutations)
                indval_result.params["factor"] = factor
                results.append(indval_result)
            except Exception as error:  # noqa: BLE001 - optional, and never fatal
                results.append(AnalysisResult(
                    "indval", "not_run", f"{type(error).__name__}: {error}",
                    params={"factor": factor}))
        if bridge is not None:
            # ANOSIM is reported beside PERMANOVA because reviewers ask for it; where the
            # two disagree, dispersion is usually the reason and PERMDISP says so.
            anosim_result = bridge.anosim(distances, list(subset), labels, seed=seed,
                                          permutations=permutations)
            # Record the skip too: a factor with one sample per level cannot be tested, and
            # the reason is worth more than the silence.
            anosim_result.params["factor"] = factor
            results.append(anosim_result)
        if unifrac_weighted is not None and len(unifrac_weighted) == len(labels):
            unifrac_result = permanova(unifrac_weighted, labels, permutations=permutations,
                                       seed=seed)
            unifrac_result.name = "permanova_unifrac_weighted"
            unifrac_result.params.update({"factor": factor, "distance": "unifrac-weighted"})
            results.append(unifrac_result)
        # Feature-level differences for this factor, with the compositional caveat carried
        # through into the release rather than left in a log.
        try:
            try:
                from .daa import differential_abundance
            except ImportError:
                from daa import differential_abundance
            daa = differential_abundance(subset, metadata, factor)
            results.append(AnalysisResult(
                "differential_abundance", daa.status, daa.reason,
                values={**daa.values, "caveat": daa.caveat},
                params=daa.params))
        except Exception as error:  # noqa: BLE001 - never fatal for a release
            results.append(AnalysisResult("differential_abundance", "not_run",
                                          f"{type(error).__name__}: {error}",
                                          params={"factor": factor}))
        if alpha_result is not None:
            tested = group_tests(alpha_result, metadata, factor)
            if tested.status == "ok":
                results.append(tested)
    factor_list = [f for f in factors]
    if len(factor_list) >= 2:
        design = {}
        for name in factor_list:
            values = [metadata[sample].get(name) for sample in clr_values]
            if all(value not in (None, "") for value in values):
                design[name] = [str(value) for value in values]
        if len(design) >= 2:
            model = permanova_model(distances, design, permutations=permutations, seed=seed)
            # Benjamini-Hochberg across the terms of one model.
            terms = model.values["terms"]
            p_values = [(t["values"].get("p"), i) for i, t in enumerate(terms)
                        if isinstance(t, dict) and t.get("values")]
            usable = sorted((p, i) for p, i in p_values if p is not None)
            previous = 1.0
            count = len(usable)
            for rank, (p_value, index) in enumerate(reversed(usable), start=1):
                adjusted = min(previous, p_value * count / (count - rank + 1))
                terms[index]["values"]["p_adjusted"] = round(adjusted, 4)
                previous = adjusted
            results.append(model)
            if bridge is not None:
                rda = bridge.db_rda(distances, list(subset), design, seed=seed)
                results.append(rda)
    return results
