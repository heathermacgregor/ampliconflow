"""A registry of downstream analyses, each with the conditions under which it applies.

Every analysis declares what it needs (a tree, coordinates that actually vary, a
grouping column with enough samples, a time column), the runner checks those conditions
against the release, and anything that does not apply is skipped with a reason rather than
silently omitted or run on data that cannot support it.

    ampflow analyse <release> --list              what could run, and what cannot
    ampflow analyse <release> --analysis alpha    one analysis
    ampflow analyse <release> --all               everything that applies
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from pathlib import Path
from typing import Any, Callable

import numpy as np
import pandas as pd


GROUP_SUFFIX = "_group"
# A measurement needs at least this many distinct values to be worth cutting into bands.
GROUP_MIN_DISTINCT = 4


def derive_group_columns(samples: Any, *, min_distinct: int = GROUP_MIN_DISTINCT) -> dict[str, Any]:
    """Add a banded copy of every numeric metadata column, so a measurement can be a factor.

    The grouped tests take factors. A metal concentration with one value per sample is six
    levels of one sample, which the gate refuses, so no test can ask whether the community
    changes with it. Each numeric column gains `<name>_group` with two bands below 12 samples
    and three above, labelled low/high or low/middle/high. The original column is untouched
    and the band edges travel back to the caller for the report.
    """
    added: dict[str, Any] = {}
    for name in list(samples.columns):
        if name.endswith(GROUP_SUFFIX) or name in ("feature_id", "sample_accession"):
            continue
        values = pd.to_numeric(samples[name], errors="coerce")
        finite = values.dropna()
        if finite.nunique() < min_distinct or len(finite) < 4:
            continue
        bands = 2 if len(finite) < 12 else 3
        if bands == 2:
            edge = float(finite.median())
            labels = ("low", "high")
            banded = np.where(values <= edge, labels[0], labels[1])
            edges: Any = {"median": edge}
        else:
            lower, upper = (float(value) for value in np.quantile(finite, [1 / 3, 2 / 3]))
            labels = ("low", "middle", "high")
            banded = np.where(
                values <= lower, labels[0], np.where(values <= upper, labels[1], labels[2])
            )
            edges = {"tertile_low": lower, "tertile_high": upper}
        banded = [None if pd.isna(value) else str(band) for value, band in zip(values, banded, strict=True)]
        column = f"{name}{GROUP_SUFFIX}"
        samples[column] = banded
        added[column] = {"source": name, "bands": list(labels), "edges": edges}
    return added


@dataclass
class Context:
    """What the runner knows about a release."""

    release: Path
    samples: Any                      # pandas DataFrame
    counts: np.ndarray                # samples x features
    features: list[str]
    taxonomy: dict[str, dict[str, str]]
    tree_path: Path | None = None
    metadata: dict[str, Any] = field(default_factory=dict)

    @property
    def n_samples(self) -> int:
        return int(self.counts.shape[0])

    @property
    def n_features(self) -> int:
        return int(self.counts.shape[1])

    def at_level(self, level: str) -> "Context | None":
        """The same release seen at another taxonomic level, or None when it cannot be built.

        ASVs answer whether an exact sequence changed. A genus table answers whether a group
        changed, which is the level most readers compare across studies. Both are offered, and
        the report states which level each result belongs to.
        """
        if level in ("asv", "feature", ""):
            return self
        if level != "genus":
            return None
        rank_of = {}
        for name in self.features:
            ranks = self.taxonomy.get(name) or {}
            genus = str(ranks.get("genus") or "").strip()
            rank_of[name] = genus or "unassigned"
        names = sorted(set(rank_of.values()))
        index = {name: position for position, name in enumerate(names)}
        matrix = np.zeros((self.counts.shape[0], len(names)), dtype=self.counts.dtype)
        for column, name in enumerate(self.features):
            matrix[:, index[rank_of[name]]] += self.counts[:, column]
        keep = [position for position, name in enumerate(names) if name != "unassigned"]
        if not keep:
            return None
        matrix = matrix[:, keep]
        names = [names[position] for position in keep]
        taxonomy = {name: {"genus": name} for name in names}
        return replace(self, counts=matrix, features=names, taxonomy=taxonomy)

    def column(self, name: str) -> list | None:
        if name not in self.samples.columns:
            return None
        values = self.samples[name].tolist()
        return values

    def categorical(self, minimum: int = 2, per_level: int = 5) -> dict[str, int]:
        """Columns usable as a grouping factor, with their level counts."""
        usable = {}
        for name in self.samples.columns:
            values = [str(value) for value in self.samples[name].tolist()
                      if value is not None and str(value) not in ("", "nan", "None")]
            if not values:
                continue
            unique, counts = np.unique(values, return_counts=True)
            if len(unique) < minimum or len(unique) > 30:
                continue
            if counts.min() < per_level:
                continue
            usable[name] = len(unique)
        return usable

    def coordinate_spread(self) -> float:
        """Extent of the coordinates, in degrees, across both axes."""
        best = 0.0
        for lat, lon in (("latitude", "longitude"), ("latitude_deg", "longitude_deg")):
            if lat in self.samples.columns and lon in self.samples.columns:
                la = np.asarray([float(value) if value not in (None, "", "nan") else np.nan
                                 for value in self.samples[lat].tolist()], dtype=float)
                lo = np.asarray([float(value) if value not in (None, "", "nan") else np.nan
                                 for value in self.samples[lon].tolist()], dtype=float)
                if np.isfinite(la).sum() > 1:
                    best = max(best, float(np.nanmax(la) - np.nanmin(la)),
                               float(np.nanmax(lo) - np.nanmin(lo)))
        return best


@dataclass
class Analysis:
    name: str
    question: str
    requires: dict
    run: Callable[[Context], dict]
    figures: tuple = ()


def _relabelled(context: Context) -> dict[str, list]:
    return {}


def _alpha(context: Context) -> dict:
    counts = context.counts
    observed = (counts > 0).sum(axis=1)
    totals = counts.sum(axis=1)
    proportions = np.divide(counts, totals[:, None], out=np.zeros_like(counts, dtype=float),
                            where=totals[:, None] > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        logs = np.where(proportions > 0, np.log(proportions), 0.0)
    shannon = -(proportions * logs).sum(axis=1)
    singletons = (counts == 1).sum(axis=1).astype(float)
    doubletons = (counts == 2).sum(axis=1).astype(float)
    chao1 = np.where(doubletons > 0, observed + singletons ** 2 / (2 * np.maximum(doubletons, 1)),
                     observed + singletons * (singletons - 1) / 2)
    with np.errstate(divide="ignore", invalid="ignore"):
        evenness = np.divide(shannon, np.log(np.maximum(observed, 2)))
    by_factor = _alpha_by_factor(context, observed, shannon, evenness)
    return {
        "observed_median": float(np.median(observed)),
        "shannon_median": float(np.median(shannon)),
        "evenness_median": float(np.median(evenness)),
        "chao1_median": float(np.median(chao1)),
        "by_factor": by_factor,
        "chao1_caveat": ("Chao1 uses singletons; on DADA2-denoised ASVs singletons are removed, "
                         "so Chao1 is a floor, not an estimate"),
    }


def _alpha_by_factor(context: Context, observed: np.ndarray, shannon: np.ndarray,
                     evenness: np.ndarray) -> dict[str, Any]:
    """Each metric against each grouping factor, corrected across the three metrics.

    A reader wants to know whether the groups differ, not only what the median is. Three tests
    per factor share one correction, because three metrics ask three questions of the same
    samples.
    """
    import warnings

    import scipy.stats as sps  # noqa: PLC0415 - the extra carries it

    factors = grouping_factors(context)
    if not factors:
        return {}
    out: dict[str, Any] = {}
    for name, labels in factors:
        values = np.asarray([str(value) for value in labels])
        unique = np.unique(values)
        groups = [values == level for level in unique]
        metrics = {"observed": observed, "shannon": shannon, "evenness": evenness}
        raw: dict[str, Any] = {}
        for metric, array in metrics.items():
            samples = [array[mask] for mask in groups]
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    if unique.size == 2:
                        stat, p = sps.mannwhitneyu(*samples)
                        # rank-biserial correlation: 0 means the two groups overlap completely
                        effect = abs(1.0 - 2.0 * float(stat) / (len(samples[0]) * len(samples[1])))
                    else:
                        stat, p = sps.kruskal(*samples)
                        effect = float((stat - unique.size + 1)
                                       / max(len(values) - unique.size, 1))
            except ValueError:
                continue
            if not np.isfinite(p):
                continue
            raw[metric] = {"p": round(float(p), 4),
                           "effect": round(max(0.0, min(float(effect), 1.0)), 4)}
        if not raw:
            continue
        # Benjamini-Hochberg over the metrics tested for this factor.
        ordered = sorted(raw.items(), key=lambda item: item[1]["p"])
        total = len(ordered)
        for position, (metric, cell) in enumerate(ordered, start=1):
            cell["q"] = round(min(1.0, cell["p"] * total / position), 4)
        medians = {
            metric: {str(level): round(float(np.median(array[mask])), 3)
                     for level, mask in zip(unique, groups, strict=True)}
            for metric, array in metrics.items()
        }
        out[name] = {"levels": int(unique.size),
                     "n": {str(level): int(mask.sum()) for level, mask in zip(unique, groups, strict=True)},
                     "medians": medians, "tests": raw}
    return out


def _rarefaction(context: Context) -> dict:
    counts = context.counts
    totals = counts.sum(axis=1)
    depth = int(min(totals.min(), 20000))
    if depth <= 0:
        return {"skipped": "no reads"}
    rng = np.random.default_rng(17)
    observed = []
    for row in range(counts.shape[0]):
        values = counts[row][counts[row] > 0].astype(int)
        if values.sum() < depth:
            observed.append(float((values > 0).sum()))
            continue
        drawn = rng.multivariate_hypergeometric(values, depth)
        observed.append(float((drawn > 0).sum()))
    # Does the curve flatten? Richness at half the depth against richness at the full depth:
    # a sample that gains little from doubling was already saturated. This is the question a
    # reader asks of a rarefaction panel, answered per sample rather than guessed from a shape.
    flat: list[str] = []
    rising: list[str] = []
    gains: list[float] = []
    half = max(depth // 2, 1)
    for row in range(counts.shape[0]):
        values = counts[row][counts[row] > 0].astype(int)
        total = int(values.sum())
        name = str(context.samples["sample_accession"].iloc[row]) \
            if "sample_accession" in context.samples.columns else f"sample {row + 1}"
        if total <= half:
            rising.append(name)
            continue
        drawn = rng.multivariate_hypergeometric(values, half)
        low = float((drawn > 0).sum())
        high = float(observed[row])
        gain = (high - low) / max(low, 1.0)
        gains.append(gain)
        (flat if gain < 0.10 else rising).append(name)
    return {"depth": depth, "mean_observed": float(np.mean(observed)),
            "flattened": flat, "rising": rising,
            "median_gain_from_doubling": float(np.median(gains)) if gains else None,
            "flat_threshold": 0.10}


def _beta_distances(counts: np.ndarray, metric: str = "aitchison") -> np.ndarray:
    """A sample-by-sample distance matrix for the beta analyses.

    Aitchison is the default because it is the distance a compositional table actually admits:
    Bray-Curtis on relative abundance is dominated by the depth-composition artefact and by the
    double zeros that an amplicon table is full of. Bray-Curtis stays available for comparison.
    """
    from .spieceasi import clr

    matrix = np.asarray(counts, dtype=float)
    n = matrix.shape[0]
    distances = np.zeros((n, n))
    if metric == "aitchison":
        transformed = clr(matrix)
        for i in range(n):
            distances[i] = np.linalg.norm(transformed - transformed[i], axis=1)
        return distances
    if metric == "jaccard":
        present = (matrix > 0).astype(float)
        for i in range(n):
            shared = present @ present[i]
            union = present[i].sum() + present.sum(axis=1) - shared
            with np.errstate(divide="ignore", invalid="ignore"):
                distances[i] = np.where(union > 0, 1.0 - shared / union, 0.0)
        return distances
    totals = matrix.sum(axis=1)
    relative = np.divide(matrix, totals[:, None], out=np.zeros_like(matrix),
                         where=totals[:, None] > 0)
    for i in range(n):
        for j in range(i + 1, n):
            denominator = np.abs(relative[i] + relative[j]).sum() or 1.0
            distances[i, j] = distances[j, i] = (np.abs(relative[i] - relative[j]).sum()
                                                 / denominator)
    return distances


def _beta_pcoa(context: Context, metric: str = "aitchison") -> dict:
    counts = context.counts.astype(float)
    distances = _beta_distances(counts, metric)
    n = distances.shape[0]
    centring = np.eye(n) - np.ones((n, n)) / n
    gower = -0.5 * centring @ (distances ** 2) @ centring
    values = np.linalg.eigvalsh(gower)[::-1]
    positive = values[values > 0]
    return {"metric": metric, "method": "pcoa",
            "pc1_explained": float(positive[0] / positive.sum()) if positive.size else 0.0,
            "pc2_explained": float(positive[1] / positive.sum()) if positive.size > 1 else 0.0}


BETA_METRICS = ("aitchison", "bray-curtis", "jaccard")


def _partition_codes(values: list[str]) -> tuple[int, ...]:
    """The split a column describes, independent of what its levels are called."""
    order: dict[str, int] = {}
    return tuple(order.setdefault(value, len(order)) for value in values)


def grouping_factors(context: Context, *, minimum_per_level: int = 3,
                     maximum_levels: int = 8) -> list[tuple[str, list[str]]]:
    """Columns usable as a grouping factor, with their values.

    A level with three samples can carry a centroid, so three is the floor and the caller is
    told when a level is below five: the test runs, and the result says it is unstable. A factor
    with forty levels is a sample index, not a grouping.
    """
    factors: list[tuple[str, list[str]]] = []
    seen: list[tuple[int, ...]] = []
    for name in context.samples.columns:
        values = [str(value) for value in context.samples[name].tolist()
                  if str(value) not in ("", "nan", "None")]
        if len(values) != len(context.samples):
            continue
        levels = sorted(set(values))
        if not 2 <= len(levels) <= maximum_levels:
            continue
        counts = {level: values.count(level) for level in levels}
        if min(counts.values()) < minimum_per_level:
            continue
        code = _partition_codes(values)
        if code in seen:
            # the same split under another name, e.g. qc_primer_state and qc_identity_method
            continue
        seen.append(code)
        factors.append((name, values))
    return factors


def _batch_column(factors: list[tuple[str, list[str]]], *, exclude: str) -> tuple[str, list[str]] | None:
    """The preparation batch, if the release records one.

    A sequencing or preparation batch is not a study factor: permuting labels freely across it
    lets batch structure be read as biology. When a batch column exists, labels are permuted
    within it, so the test asks whether the factor separates samples that were prepared alike.
    """
    for name in ("qc_identity_method", "qc_primer_state", "qc_sequence_batch", "qc_batch"):
        if name == exclude:
            continue
        for factor_name, values in factors:
            if factor_name == name:
                return factor_name, values
    return None


DIAGNOSTIC_PREFIXES = ("qc_", "run_", "instrument_", "center_")


def permanova_effects(context: Context, *, permutations: int = 199) -> dict:
    """PERMANOVA R2 for every usable factor against every beta metric.

    Significance without an effect size is the common failure at large n, so the effect size is
    the number reported and the p value travels beside it. Metrics disagreeing is the signal
    that the distance choice, not the biology, is carrying the result.

    Where the release records a preparation batch, each factor is also tested with labels
    permuted within that batch. A factor that survives stratification is a factor that is not
    just a restatement of how the samples were prepared.
    """
    from .permutation import permanova

    from .stats import permanova_covariate

    counts = context.counts.astype(float)
    distances = {metric: _beta_distances(counts, metric) for metric in BETA_METRICS}
    factors = grouping_factors(context)
    continuous = []
    for name in context.samples.columns:
        text = str(name)
        if text.startswith(DIAGNOSTIC_PREFIXES) or text.endswith(GROUP_SUFFIX):
            continue
        series = pd.to_numeric(context.samples[name], errors="coerce")
        if series.notna().sum() < 6 or series.dropna().nunique() < 4:
            continue
        continuous.append((text, series.tolist()))
    if not factors and not continuous:
        return {"available": False, "reason": "no grouping column with five samples per level"}
    rows = []
    for name, values in factors:
        batch = _batch_column(factors, exclude=name)
        sizes = {level: values.count(level) for level in set(values)}
        smallest = min(sizes.values()) if sizes else 0
        row = {"factor": name, "type": "factor", "levels": len(set(values)),
               "smallest_level": smallest,
               "diagnostic": str(name).startswith(DIAGNOSTIC_PREFIXES), "metrics": {}}
        if smallest < 5:
            row["warning"] = (
                f"smallest level has {smallest} samples; a centroid and its p value are "
                "unstable at this size, so read the effect size rather than the p"
            )
        for metric in BETA_METRICS:
            result = permanova(distances[metric], values, permutations=permutations)
            cell = {"r2": round(float(result.r_squared), 4),
                    "p": round(float(result.p_value), 4),
                    "pseudo_f": round(float(result.pseudo_f), 4)}
            if batch is not None:
                stratified = permanova(distances[metric], values, strata=batch[1],
                                      permutations=permutations)
                cell["p_within_batch"] = round(float(stratified.p_value), 4)
            row["metrics"][metric] = cell
        rows.append(row)
    # A measurement is not a factor, and six concentrations are six levels of one sample. The
    # covariate fit answers the question PERMANOVA cannot: how much of the distance follows the
    # measurement.
    for name, values in continuous:
        row = {"factor": name, "type": "continuous", "levels": None, "diagnostic": False,
               "metrics": {}}
        for metric in BETA_METRICS:
            fitted = permanova_covariate(distances[metric], values, permutations=permutations)
            if not fitted.get("available"):
                continue
            row["metrics"][metric] = {"r2": fitted["r2"], "p": fitted["p"],
                                      "pseudo_f": fitted["pseudo_f"]}
        if row["metrics"]:
            rows.append(row)
    result = {"available": True, "metrics": list(BETA_METRICS), "rows": rows,
              "permutations": permutations}
    batch = _batch_column(factors, exclude="")
    if batch is not None:
        result["stratified_by"] = batch[0]
        result["note"] = (f"p values were also permuted within {batch[0]}: p_within_batch holds "
                          f"the result after removing the preparation batch")
    def best(row):
        return max(float(cell.get("r2") or 0.0) for cell in row["metrics"].values())
    bookkeeping = [row for row in rows if row["diagnostic"]]
    biology = [row for row in rows if not row["diagnostic"]]
    if bookkeeping and biology:
        worst = max(bookkeeping, key=best)
        strongest = max(biology, key=best)
        if best(worst) > best(strongest):
            result["confounding_note"] = (
                f"{worst['factor']} explains more of the dissimilarity than "
                f"{strongest['factor']} ({best(worst):.3f} against {best(strongest):.3f} R2). "
                f"{worst['factor']} is a diagnostic, not a study factor: read it as a batch or "
                f"quality signature, and read the biological factor against p_within_batch")
    return result


def _permanova(context: Context) -> dict:
    return permanova_effects(context)


def _composition(context: Context) -> dict:
    ranks = {}
    for rank in ("phylum", "class", "order", "family", "genus"):
        names = {context.taxonomy.get(feature, {}).get(rank) for feature in context.features}
        ranks[rank] = len({name for name in names if name and name != "Unassigned"})
    return ranks


def _phylogeny(context: Context) -> dict:
    from .phylogenetic import faith_pd, load_tree, prune_to_tips, tree_tips

    tree = load_tree(context.tree_path)
    present = {feature for feature in context.features}
    tips = tree_tips(tree) & present
    if not tips:
        return {"skipped": "no tree tips match the feature table"}
    pruned = prune_to_tips(tree, tips)
    values = []
    observed = []
    for row in range(context.counts.shape[0]):
        seen = {context.features[index] for index in np.where(context.counts[row] > 0)[0]}
        seen &= tips
        observed.append(len(seen))
        values.append(faith_pd(pruned, seen) if seen else 0.0)
    return {"tips_matched": len(tips), "pd_median": float(np.median(values)),
            "observed_median": float(np.median(observed))}



def _reduced(context: Context, limit: int = 400):
    """Counts and names for the most variable features only.

    A correlation matrix over 22,000 features is 4 GB and, in practice, one unrelated
    gradient. The network analyses cap at the most variable features, which is where structure
    can be estimated and where a threshold can be defended at all.
    """
    variance = context.counts.var(axis=0)
    keep = np.argsort(variance)[::-1][: min(limit, len(context.features))]
    keep.sort()
    return context.counts[:, keep], [context.features[index] for index in keep]

def _network_note(result: dict) -> str | None:
    """The estimator's note, plus the fact that decides how to read Q.

    A graph in 47 pieces has a high modularity for the obvious reason: each piece can be its
    own community. PRJEB52689 reported Q 0.958 on 100 nodes and 47 components, which is a
    statement about fragmentation, not about modules.
    """
    note = result.get("note")
    components = result.get("components")
    modules = result.get("community_count")
    if not components or components < 2 or not modules:
        return note
    if modules >= components:
        extra = (
            f"{components} disconnected components and {modules} communities: Q is computed "
            "over the components, so read it beside the component count and not as evidence "
            "of modular structure"
        )
        return f"{note}; {extra}" if note else extra
    return note


def _network(context: Context) -> dict:
    from .network import cooccurrence_network

    counts, names = _reduced(context, 300)
    result = cooccurrence_network(counts, names)
    if not result.get("available", True):
        return {"skipped": result.get("reason", "network not estimable")}
    return {"edges": result.get("edges", 0), "nodes": result.get("nodes", 0),
            "density": result.get("density"), "components": result.get("components"),
            # `modules` is a count; `modularity` is Q. The old key reported the count under
            # the name modularity, so a release could show "modularity: 10" for a graph whose
            # Q was 0.3. Caught on PRJEB52689, 10 December 2026.
            "modules": result.get("community_count"),
            "modularity": result.get("modularity"),
            "min_abs_r": result.get("min_abs_r"), "fdr": result.get("fdr"),
            "note": _network_note(result)}


def _spieceasi(context: Context) -> dict:
    from .spieceasi import score_against_truth, spieceasi

    # Neighbourhood selection costs O(features^2) lasso fits per stability draw, so 200
    # features with six penalties and four draws is thousands of fits and ran for hours.
    # Sixty features on a shorter path finishes in minutes and still answers whether the
    # network is estimable at all.
    counts, names = _reduced(context, 60)
    result = spieceasi(counts, names, lambdas=8, draws=3)
    warning = None
    if result.instability > 0.05:
        warning = ("no penalty within the density cap gave a stable edge set: the network is "
                   "not estimable at this sample size, and the edges are a description of one "
                   "fit rather than a reproducible structure")
    return {"edges": len(result.edges), "penalty": result.penalty,
            "instability": result.instability, "warning": warning}


def _spectrum(context: Context) -> dict:
    from .spieceasi import clr
    from .spectrum import correlation_spectrum

    counts, _ = _reduced(context, 400)
    spectrum = correlation_spectrum(clr(counts))
    return {"signal": spectrum.signal, "upper": spectrum.upper,
            "dominant": spectrum.dominant, "warning": spectrum.warning}


def _clustering(context: Context) -> dict:
    from .clustering import choose_k
    from .spieceasi import clr

    counts, _ = _reduced(context, 400)
    matrix = clr(counts)
    n = matrix.shape[0]
    distances = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            distances[i, j] = distances[j, i] = np.linalg.norm(matrix[i] - matrix[j])
    result = choose_k(distances)
    return {"chosen_k": result.chosen, "silhouette": {str(k): round(v, 3)
                                                      for k, v in result.silhouette.items()}}


def _alpha_depth(context: Context) -> dict:
    from .depth import depth_report

    usable = {}
    for name in context.samples.columns:
        values = [str(value) for value in context.samples[name].tolist()]
        levels = sorted(set(values))
        if len(levels) != 2:
            continue
        counts = [values.count(level) for level in levels]
        if min(counts) >= 8:
            usable[name] = values
    if not usable:
        return {"skipped": "no two-level column with at least eight samples per level"}
    name, values = next(iter(usable.items()))
    out = {"factor": name}
    for metric in ("observed", "shannon", "inverse_simpson", "pielou"):
        report = depth_report(context.counts, values, metric=metric)
        out[metric] = {
            "raw_p": None if report.raw_p is None else round(report.raw_p, 4),
            "rarefied_p": None if report.rarefied_p is None else round(report.rarefied_p, 4),
            "covariate_p": None if report.covariate_p is None else round(report.covariate_p, 4),
            "depth_ratio": round(report.depth_ratio, 2),
            "metric_vs_depth_r": round(report.correlation, 2),
            "verdict": report.verdict,
        }
    return out


def _pairwise_posthoc(context: Context) -> dict:
    from .posthoc import pairwise_permanova, summarise
    from .spieceasi import clr

    usable = {}
    for name in context.samples.columns:
        values = [str(value) for value in context.samples[name].tolist()]
        levels = sorted(set(values))
        if 2 < len(levels) <= 8 and min(values.count(level) for level in levels) >= 6:
            usable[name] = values
    if not usable:
        return {"skipped": "no grouping column with three or more levels of six or more"}
    name, values = next(iter(usable.items()))
    counts, _ = _reduced(context, 400)
    matrix = clr(counts)
    n = matrix.shape[0]
    distances = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            distances[i, j] = distances[j, i] = np.linalg.norm(matrix[i] - matrix[j])
    pairs = pairwise_permanova(distances, values, permutations=199)
    summary = summarise(pairs)
    summary["factor"] = name
    return summary


def _clustering_dmm(context: Context) -> dict:
    from .dmm import choose_types

    counts, _ = _reduced(context, 150)
    result = choose_types(counts, k_range=range(1, 6))
    return {"chosen_k": result.chosen, "bic": {str(k): round(v, 1) for k, v in result.bic.items()}}


def _dominance(context: Context) -> dict:
    from .dominance import dominance_sets

    # A dominance threshold of 0.2 is a choice, and on a community with no single dominant
    # taxon it reports every sample as untyped. The share of the largest taxon is reported
    # with it so the choice is visible rather than implied.
    proportions = context.counts / np.maximum(context.counts.sum(axis=1, keepdims=True), 1)
    peak = proportions.max(axis=1)
    structure = dominance_sets(context.counts, context.features, minimum_share=0.2)
    names = {}
    for index, value in enumerate(peak):
        if index in structure.ambiguous:
            continue
        label = structure.assignment[index].split(":")[-1]
        names[label] = names.get(label, 0) + 1
    typed = sum(names.values())
    verdict = None
    if typed < max(2, int(0.05 * len(peak))):
        verdict = ("no dominance structure: in a typical sample the largest taxon holds "
                   f"{float(np.median(peak)):.1%} of the reads, so no sample is dominated by "
                   "anything at the 20 percent threshold")
    return {"types": len(names) if verdict is None else 0,
            "largest": [{"dominant": name, "samples": count}
                        for name, count in sorted(names.items(), key=lambda item: -item[1])[:5]],
            "no_dominant_taxon": len(structure.ambiguous),
            "median_largest_share": round(float(np.median(peak)), 3),
            "threshold": 0.2, "verdict": verdict}


def _dynamics(context: Context) -> dict:
    from .dynamics import fit_ou
    from .longitudinal import assess

    # A subject column is only useful if it repeats: a column where every value is unique
    # describes samples, not subjects, and fitting a return rate to it is meaningless.
    subject_column = None
    for candidate in ("subject", "mesocosm", "plot", "sample_alias", "replicate"):
        if candidate not in context.samples.columns:
            continue
        values = context.samples[candidate].astype(str)
        if values.value_counts().max() >= 3:
            subject_column = candidate
            break
    time_column = next((name for name in ("day", "time", "months", "collection_date")
                        if name in context.samples.columns), None)
    if subject_column is None:
        return {"skipped": "no column identifies repeated subjects: every candidate is unique "
                           "per sample, so a return rate cannot be estimated"}
    if time_column is None:
        return {"skipped": "no time column in the metadata"}
    # Time must be numeric for a rate. `day` labels like D0 or T1 and ISO dates are converted;
    # without this the readiness check counts zero time points for every subject and reports a
    # study as unsequenceable when it is merely unparsed.
    frame = context.samples.copy()
    values = frame[time_column].astype(str).tolist()
    parsed = []
    for value in values:
        cleaned = value.strip()
        if cleaned.upper().startswith("D") and cleaned[1:].isdigit():
            parsed.append(float(cleaned[1:]))
            continue
        if cleaned.upper().startswith("T") and cleaned[1:].isdigit():
            parsed.append(float(cleaned[1:]) * 30.0)
            continue
        try:
            parsed.append(float(cleaned))
        except ValueError:
            parsed.append(None)
    if all(value is None for value in parsed):
        from datetime import date as _date

        def _ordinal(value: str):
            try:
                year, month, day = (int(part) for part in value.split("-")[:3])
                return float(_date(year, month, day).toordinal())
            except (ValueError, TypeError):
                return None
        parsed = [_ordinal(str(value)) for value in values]
    frame[time_column] = parsed
    readiness = assess(frame, subject_column, time_column)
    if not readiness.adequate_for_dynamics:
        return {"skipped": f"{readiness.verdict}: " + "; ".join(readiness.reasons)}
    totals = context.counts.sum(axis=1)
    profiles = np.log(np.divide(context.counts, np.maximum(totals, 1)[:, None],
                                out=np.zeros_like(context.counts, dtype=float),
                                where=totals[:, None] > 0) + 1e-6)
    subjects = context.samples[subject_column].astype(str).tolist()
    moments = context.samples[time_column].tolist()
    fits = []
    for subject in sorted(set(subjects)):
        index = [row for row, name in enumerate(subjects) if name == subject]
        series = profiles[index].mean(axis=0)
        try:
            numeric = [float(value) for value in (moments[row] for row in index)]
        except (TypeError, ValueError):
            continue
        fit = fit_ou(series, numeric)
        if fit:
            fits.append(fit)
    if not fits:
        return {"skipped": "no subject series was long enough for a return rate"}
    return {"subjects_fitted": len(fits),
            "median_half_life": float(np.median([fit.half_life for fit in fits])),
            "median_r2": float(np.median([fit.r_squared for fit in fits]))}


def _differential(context: Context) -> dict:
    from scipy.stats import mannwhitneyu

    groups = context.categorical(minimum=2, per_level=8)
    if not groups:
        return {"skipped": "no grouping column with at least eight samples per level"}
    name = next(iter(groups))
    values = np.asarray([str(value) for value in context.samples[name].tolist()])
    levels = sorted(set(values))
    if len(levels) != 2:
        return {"skipped": f"{name} has {len(levels)} levels; two are required"}
    counts = context.counts.astype(float)
    totals = counts.sum(axis=1)
    relative = np.divide(counts, totals[:, None], out=np.zeros_like(counts),
                         where=totals[:, None] > 0)
    first = relative[values == levels[0]]
    second = relative[values == levels[1]]

    def bh(p_values):
        p_values = np.asarray(p_values, dtype=float)
        order = np.argsort(p_values)
        adjusted = np.empty_like(p_values)
        running = 1.0
        for position in range(len(p_values) - 1, -1, -1):
            index = order[position]
            running = min(running, p_values[index] * len(p_values) / (position + 1))
            adjusted[index] = running
        return adjusted

    tested, p_values = [], []
    for column in range(relative.shape[1]):
        a, b = first[:, column], second[:, column]
        if a.std() == 0 and b.std() == 0:
            continue
        try:
            p_values.append(float(mannwhitneyu(a, b, alternative="two-sided").pvalue))
        except ValueError:
            continue
        tested.append(column)
    if not p_values:
        return {"skipped": "no testable features"}
    adjusted = bh(p_values)
    significant = adjusted < 0.05

    # A bare count of significant features is not interpretable: a habitat contrast can
    # legitimately move half the community, and an uncalibrated test produces the same number
    # from noise. These companions make the count readable.
    presence_first = (first > 0).mean(axis=0)
    presence_second = (second > 0).mean(axis=0)
    exclusive = ((presence_first == 0) & (presence_second > 0)) | \
                ((presence_second == 0) & (presence_first > 0))
    fold = np.log2((second.mean(axis=0) + 1e-6) / (first.mean(axis=0) + 1e-6))
    significant_columns = np.asarray(tested)[significant]

    # Calibration on a null split of the larger group: a well-behaved test reports almost
    # nothing there, and the rate is the evidence that a large count is signal, not arithmetic.
    larger = levels[0] if (values == levels[0]).sum() >= (values == levels[1]).sum() else levels[1]
    indices = np.where(values == larger)[0]
    generator = np.random.default_rng(17)
    generator.shuffle(indices)
    half = len(indices) // 2
    left, right = indices[:half], indices[half:]
    null_p = []
    for column in tested:
        a, b = relative[left, column], relative[right, column]
        if a.std() == 0 and b.std() == 0:
            continue
        try:
            null_p.append(float(mannwhitneyu(a, b, alternative="two-sided").pvalue))
        except ValueError:
            continue
    calibration = round(float((bh(null_p) < 0.05).mean()), 4) if null_p else None

    return {
        "method": "wilcoxon",
        "correction": "benjamini-hochberg",
        "factor": name,
        "tested": len(tested),
        "significant": int(significant.sum()),
        "share_significant": round(float(significant.mean()), 3),
        "absent_from_one_group": int(exclusive[significant_columns].sum()),
        "median_abs_log2_fold": round(float(np.median(np.abs(fold[significant_columns]))), 2),
        "null_calibration_rate": calibration,
        "note": ("null_calibration_rate is the share of features a test between two random "
                 "halves of one group flags; near zero means the count reflects the data"),
    }


ANALYSES = [
    Analysis("alpha", "how rich and how even is each sample",
             {"min_samples": 1, "min_features": 1}, _alpha),
    Analysis("rarefaction", "does richness depend on sequencing depth",
             {"min_samples": 2, "min_features": 2}, _rarefaction),
    Analysis("permanova", "how much of the difference does each factor explain",
             {"min_samples": 6, "min_features": 2}, _permanova),
    Analysis("beta_pcoa", "how do samples differ in composition",
             {"min_samples": 3, "min_features": 2}, _beta_pcoa),
    Analysis("composition", "which taxa are present and at what rank",
             {"min_samples": 1, "min_features": 1, "taxonomy": True}, _composition),
    Analysis("phylogeny", "how much evolutionary diversity does each sample hold",
             {"tree": True, "min_samples": 1}, _phylogeny),
    Analysis("network", "which taxa co-occur beyond chance",
             {"min_samples": 30, "min_features": 20}, _network),
    Analysis("network_spieceasi", "which taxa are conditionally dependent",
             {"min_samples": 40, "min_features": 15}, _spieceasi),
    Analysis("rmt_spectrum", "is a network threshold defensible",
             {"min_samples": 30, "min_features": 15}, _spectrum),
    Analysis("clustering", "do samples fall into discrete types",
             {"min_samples": 12, "min_features": 10}, _clustering),
    Analysis("clustering_dmm", "do samples fall into discrete types, by generative model",
             {"min_samples": 20, "min_features": 10}, _clustering_dmm),
    Analysis("dominance", "which taxon dominates each sample, if any",
             {"min_samples": 5, "min_features": 5}, _dominance),
    Analysis("pairwise_posthoc", "which pairs of levels differ, after correction",
             {"min_samples": 18, "min_features": 10}, _pairwise_posthoc),
    Analysis("dynamics", "how fast do taxa return to equilibrium",
             {"min_samples": 20, "min_features": 5}, _dynamics),
    Analysis("alpha_depth", "does diversity differ once sequencing depth is equalised",
             {"min_samples": 16, "min_features": 10, "groups": True}, _alpha_depth),
    Analysis("differential_abundance", "which taxa differ between two groups",
             {"min_samples": 16, "min_features": 10, "groups": True}, _differential),
]


def check(analysis: Analysis, context: Context) -> tuple[bool, str]:
    """Whether an analysis applies, and the reason when it does not."""
    needs = analysis.requires
    if context.n_samples < needs.get("min_samples", 1):
        return False, f"{context.n_samples} samples, {needs['min_samples']} required"
    if context.n_features < needs.get("min_features", 1):
        return False, f"{context.n_features} features, {needs['min_features']} required"
    if needs.get("taxonomy"):
        if not any(value.get("genus") for value in context.taxonomy.values()):
            return False, "no taxonomy in the release"
    if needs.get("tree"):
        if context.tree_path is None or not Path(context.tree_path).exists():
            return False, "no phylogenetic tree in the release"
    if needs.get("groups"):
        if not context.categorical(minimum=2, per_level=8):
            return False, "no grouping column with two levels of eight or more"
    return True, ""


def run_one(name: str, context: Context) -> dict:
    for analysis in ANALYSES:
        if analysis.name == name:
            ok, reason = check(analysis, context)
            if not ok:
                return {"analysis": name, "status": "skipped", "reason": reason}
            try:
                return {"analysis": name, "status": "ran", "result": analysis.run(context)}
            except Exception as error:  # a failed analysis must not stop the others
                return {"analysis": name, "status": "failed", "error": f"{type(error).__name__}: {error}"}
    raise KeyError(f"unknown analysis {name!r}; known: {', '.join(a.name for a in ANALYSES)}")


def run_all(context: Context) -> list[dict]:
    return [run_one(analysis.name, context) for analysis in ANALYSES]


def catalogue(context: Context | None = None) -> list[dict]:
    rows = []
    for analysis in ANALYSES:
        row = {"name": analysis.name, "question": analysis.question,
               "requires": analysis.requires}
        if context is not None:
            ok, reason = check(analysis, context)
            row["applicable"] = ok
            row["reason"] = reason
        rows.append(row)
    return rows
