"""Render the panels for a release from its own counts and metadata.

The figures and the report are produced from the same context, so a release cannot end up with
numbers describing one thing and panels describing another. Each panel states the depth it used
and the grouping it shows, and a panel that cannot be drawn from the release is listed as
skipped rather than silently omitted.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .depth import alpha_metrics, rarefy
from .figstyle import Style
from .plots import (
    alpha_panel,
    composition_panel,
    effect_panel,
    pcoa_panel,
    rarefaction_panel,
    write_panels,
)

METRIC_LABELS = {
    "observed": "Observed features",
    "shannon": "Shannon diversity",
    "inverse_simpson": "Inverse Simpson diversity",
    "pielou": "Pielou evenness",
    "chao1": "Chao1 richness",
    "faith_pd": "Faith phylogenetic diversity",
}


def _factor_label(name: str) -> str:
    return name.replace("_", " ")


@dataclass
class Rendered:
    written: dict
    skipped: dict


# Columns that mean something biologically beat bookkeeping columns when both fit the data.
PREFERRED = ("environment_term", "compartment", "env_broad_scale", "env_medium",
             "environmental_medium", "habitat", "treatment", "site", "depth", "season",
             "collection_date", "timepoint", "host", "disease_state", "condition")
BOOKKEEPING = ("qc_", "run_", "instrument", "center_name", "sample_title", "sample_description")


def _levels_for(context, minimum_per_level: int = 5, maximum_levels: int = 8):
    """The most useful grouping column.

    Preference goes to a column that names a biological grouping over one that records
    pipeline bookkeeping, then to fewer levels, then to the more balanced split. A factor that
    exists but splits the data ten to one is worse than a coarser one that does not.
    """
    best = None
    for name in context.samples.columns:
        values = [str(value) for value in context.samples[name].tolist()
                  if str(value) not in ("", "nan", "None")]
        levels = sorted(set(values))
        if not 2 <= len(levels) <= maximum_levels or len(values) < len(context.samples):
            continue
        counts = {level: values.count(level) for level in levels}
        if min(counts.values()) < minimum_per_level:
            continue
        balance = min(counts.values()) / max(counts.values())
        bookkeeping = 1 if any(str(name).startswith(prefix) for prefix in BOOKKEEPING) else 0
        preferred = 0 if str(name) in PREFERRED else 1
        score = (bookkeeping, preferred, len(levels), -balance)
        if best is None or score < best[0]:
            best = (score, name, values, levels)
    return (None, None, None) if best is None else (best[1], best[2], best[3])


def _slug(name: str) -> str:
    return "".join(ch if ch.isalnum() else "_" for ch in str(name)).strip("_")


def _all_factors(context, *, limit: int | None = None, minimum_per_level: int = 3,
                 maximum_levels: int = 8) -> list[tuple[str, list[str], list[str]]]:
    """Every metadata column usable as a factor, best first, capped so the figure set stays
    readable."""
    out = []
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
        if str(name).startswith(("qc_", "run_")):
            continue
        out.append((str(name), values, levels))
    out.sort(key=lambda item: (0 if item[0] in PREFERRED else 1, len(item[2])))
    # Every column gets panels. A cap meant the ninth column and beyond fell back to the
    # shared panel, so their elements showed another column's groups.
    return out if limit is None else out[:limit]


def render_panels(context, out_dir, *, style: Style | None = None,
                  metrics=("observed", "shannon", "inverse_simpson", "pielou")) -> Rendered:
    style = style or Style()
    panels, skipped = {}, {}
    counts = context.counts
    depth = int(counts.sum(axis=1).min())
    rarefied = rarefy(counts, depth) if depth > 0 else counts
    note = f"rarefied to {depth:,} reads" if depth > 0 else "raw counts"

    factor, values, levels = _levels_for(context)
    computed = alpha_metrics(rarefied)
    for metric in metrics:
        if metric not in computed:
            continue
        series = computed[metric]
        if factor is None:
            panels[f"alpha_{metric}"] = alpha_panel(
                {"all samples": [float(value) for value in series]}, metric, style=style,
                title_text=f"{METRIC_LABELS.get(metric, metric)} across samples",
                depth_note=note)
        else:
            groups = {level: [float(series[index]) for index, label in enumerate(values)
                              if label == level] for level in levels}
            panels[f"alpha_{metric}"] = alpha_panel(
                groups, metric, style=style, depth_note=note,
                title_text=f"{METRIC_LABELS.get(metric, metric)} by {_factor_label(factor)}")

    # One alpha figure per metadata column, so a reader looking at a column's element sees
    # that column's groups rather than one shared picture repeated everywhere.
    for name, values_f, levels_f in _all_factors(context):
        slug = _slug(name)
        for metric in metrics:
            if metric not in computed:
                continue
            series = computed[metric]
            groups = {level: [float(series[index]) for index, label in enumerate(values_f)
                              if label == level] for level in levels_f}
            panels[f"alpha_{metric}__{slug}"] = alpha_panel(
                groups, metric, style=style, depth_note=note,
                title_text=f"{METRIC_LABELS.get(metric, metric)} by {_factor_label(name)}")

    # Ordination: one square panel per metric, every metric on the same samples. A blended
    # figure would hide which distance produced the separation.
    from .registry import BETA_METRICS, _beta_distances, permanova_effects

    for metric in BETA_METRICS:
        distances = _beta_distances(counts, metric)
        n = distances.shape[0]
        centring = np.eye(n) - np.ones((n, n)) / n
        gower = -0.5 * centring @ (distances ** 2) @ centring
        eigenvalues, eigenvectors = np.linalg.eigh(gower)
        order = np.argsort(eigenvalues)[::-1]
        coordinates = (eigenvectors[:, order][:, :2]
                       * np.sqrt(np.clip(eigenvalues[order][:2], 0, None)))
        positive = np.sort(eigenvalues[eigenvalues > 0])[::-1]
        explained = positive[:2] / positive.sum() if positive.size else None
        name = "beta_pcoa" if metric == "aitchison" else f"beta_pcoa_{metric}"
        if factor is None:
            skipped[name] = "no grouping column with at least five samples per level"
            continue
        panels[name] = pcoa_panel(coordinates, values, explained=explained, style=style,
                                  title_text=f"PCoA of {metric} distance by "
                                             f"{_factor_label(factor)}")

    # A PCoA per metadata column, coloured by that column, for the same reason as the alpha
    # panels: the element for a column must show that column.
    for name, values_f, levels_f in _all_factors(context):
        slug = _slug(name)
        for metric in BETA_METRICS:
            distances = _beta_distances(counts, metric)
            n = distances.shape[0]
            centring = np.eye(n) - np.ones((n, n)) / n
            gower = -0.5 * centring @ (distances ** 2) @ centring
            eigenvalues, eigenvectors = np.linalg.eigh(gower)
            order = np.argsort(eigenvalues)[::-1]
            coordinates = (eigenvectors[:, order][:, :2]
                           * np.sqrt(np.clip(eigenvalues[order][:2], 0, None)))
            positive = np.sort(eigenvalues[eigenvalues > 0])[::-1]
            explained = positive[:2] / positive.sum() if positive.size else None
            key = f"beta_pcoa__{slug}" + ("" if metric == "aitchison" else f"__{metric}")
            panels[key] = pcoa_panel(
                coordinates, values_f, explained=explained, style=style,
                title_text=f"PCoA of {metric.replace('-', ' ')} distance by "
                           f"{_factor_label(name)}")

    effects = permanova_effects(context)
    if effects.get("available"):
        panels["beta_effect"] = effect_panel(
            effects["rows"], effects["metrics"], style=style, note=effects.get("note"),
            title_text="PERMANOVA effect size by metric")
    else:
        skipped["beta_effect"] = effects.get("reason", "unavailable")

    # Composition at phylum, with the top taxa and everything else pooled.
    rank = "phylum"
    names = []
    for feature in context.features:
        record = context.taxonomy.get(feature, {})
        names.append(record.get(rank) or "Unassigned")
    unique, inverse = np.unique(np.array(names, dtype=object), return_inverse=True)
    totals = counts.sum(axis=1)
    relative = counts / np.maximum(totals[:, None], 1)
    aggregated = np.zeros((relative.shape[0], unique.size))
    np.add.at(aggregated.T, inverse, relative.T)
    means = aggregated.mean(axis=0)
    order_by_mean = np.argsort(means)[::-1]
    keep_taxa = [int(index) for index in order_by_mean[:12]]
    compositions = {}
    for row, sample in enumerate(context.samples["sample_accession"].astype(str).tolist()):
        bucket = {str(unique[index]): float(aggregated[row, index]) for index in keep_taxa}
        remainder = 1.0 - sum(bucket.values())
        if remainder > 1e-6:
            bucket["Other"] = remainder
        compositions[sample] = bucket
    taxon_order = [str(unique[index]) for index in keep_taxa] + ["Other"]
    panels["composition_phylum"] = composition_panel(
        compositions, taxon_order, samples=list(compositions), style=style,
        title_text="Community composition at phylum level")

    # Rarefaction curves for a readable subset.
    subset = list(compositions)[:24]
    depths = np.linspace(max(1, depth // 10), depth, 12).astype(int)
    curves = {}
    accessions = context.samples["sample_accession"].astype(str).tolist()
    for sample in subset:
        if sample not in accessions:
            continue
        values_row = np.rint(counts[accessions.index(sample)]).astype("int64")
        present = values_row[values_row > 0]
        curve = []
        for target in depths:
            if values_row.sum() <= target or present.size == 0:
                curve.append(float(present.size))
            else:
                drawn = np.random.default_rng(17).multivariate_hypergeometric(present, int(target))
                curve.append(float((drawn > 0).sum()))
        curves[sample] = curve
    if curves:
        panels["rarefaction"] = rarefaction_panel(curves, list(depths), style=style,
                                                  title_text="Rarefaction curves")

    written = write_panels(out_dir, panels)
    return Rendered(written=written, skipped=skipped)
