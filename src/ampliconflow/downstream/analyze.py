"""Downstream analysis: a released count table to diversity, ordination and figures.

Adapted from the legacy ``workflow_16s/downstream_pipeline.py``, which read an AnnData h5ad and
called scikit-bio for alpha diversity, rarefaction and beta ordination. Here the input is the
count table ampliconflow already publishes, the metrics are computed in numpy, and the figures are
written as SVG, so the analysis needs neither anndata, scikit-bio nor a plotting stack.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

from ..table import Feature, FeatureTable, read_count_table, split_taxonomy

DEFAULT_DEPTHS: tuple[int, ...] = (2_000, 5_000, 10_000, 20_000, 50_000, 100_000, 200_000)
DEFAULT_DRAWS = 24
DEFAULT_SEED = 17
DEFAULT_RANK = "phylum"


@dataclass
class Analysis:
    """Everything the analysis produced for one table."""

    samples: list[str]
    per_sample: list[dict[str, Any]]
    rarefaction: dict[int, dict[str, float]]
    ordination: dict[str, Any]
    composition: dict[str, Any]
    total_reads: int
    features: int
    depths: tuple[int, ...] = DEFAULT_DEPTHS
    draws: int = DEFAULT_DRAWS

    @property
    def report(self) -> dict[str, Any]:
        obs = [row["observed"] for row in self.per_sample]
        shan = [row["shannon"] for row in self.per_sample]
        return {
            "samples": len(self.samples),
            "features": self.features,
            "reads": self.total_reads,
            "per_sample": self.per_sample,
            "rarefaction": {str(k): v for k, v in self.rarefaction.items()},
            "ordination": self.ordination,
            "composition": self.composition,
            "parameters": {"depths": list(self.depths), "draws": self.draws, "seed": DEFAULT_SEED},
            "richness": {
                "min": min(obs) if obs else 0,
                "median": float(np.median(obs)) if obs else 0.0,
                "max": max(obs) if obs else 0,
            },
            "shannon_median": float(np.median(shan)) if shan else 0.0,
        }


def matrix(table: FeatureTable) -> tuple[np.ndarray, list[str], list[str]]:
    """The count table as a samples x features matrix, with its row and column labels."""
    fids = [feature.id for feature in table.features]
    index = {fid: column for column, fid in enumerate(fids)}
    samples = list(table.samples)
    out = np.zeros((len(samples), len(fids)), dtype=np.int64)
    for row, sample in enumerate(samples):
        for fid, count in (table.counts.get(sample) or {}).items():
            column = index.get(fid)
            if column is not None and count:
                out[row, column] = int(count)
    return out, samples, fids


def alpha_counts(counts: np.ndarray) -> dict[str, Any]:
    """Observed richness, Shannon, Simpson, Pielou evenness and Chao1 for one sample's counts."""
    total = int(counts.sum())
    present = counts[counts > 0]
    if total == 0 or present.size == 0:
        return {
            "reads": 0,
            "observed": 0,
            "shannon": 0.0,
            "simpson": 0.0,
            "evenness": None,
            "chao1": 0.0,
        }
    p = present / total
    shannon = float(-(p * np.log(p)).sum())
    simpson = float(1.0 - (p**2).sum())
    observed = int(present.size)
    singletons = int((present == 1).sum())
    doubletons = int((present == 2).sum())
    chao1 = float(observed + (singletons * (singletons - 1)) / (2 * (doubletons + 1)))
    return {
        "reads": total,
        "observed": observed,
        "shannon": round(shannon, 4),
        "simpson": round(simpson, 4),
        "evenness": round(shannon / math.log(observed), 4) if observed > 1 else None,
        "chao1": round(chao1, 2),
    }


def rarefaction(
    counts: np.ndarray,
    *,
    depths: tuple[int, ...] = DEFAULT_DEPTHS,
    draws: int = DEFAULT_DRAWS,
    seed: int = DEFAULT_SEED,
) -> dict[int, dict[str, float]]:
    """Expected richness at a common depth, by subsampling each sample's own counts.

    The legacy curve took five evenly spaced depths and reported the mean of the samples that
    were deep enough. This keeps the depths but reports the spread as well, because two samples
    that differ by an order of magnitude in depth do not share a curve.
    """
    rng = np.random.default_rng(seed)
    deepest = int(counts.sum(axis=1).max()) if counts.size else 0
    out: dict[int, dict[str, float]] = {}
    for depth in depths:
        if depth <= 0 or depth > deepest:
            continue
        observed: list[int] = []
        for row in counts:
            total = int(row.sum())
            if total < depth:
                continue
            drawn = rng.multinomial(depth, row / total)
            observed.append(int((drawn > 0).sum()))
        if not observed:
            continue
        values = np.array(observed, dtype=float)
        out[int(depth)] = {
            "samples": len(observed),
            "mean": round(float(values.mean()), 1),
            "median": round(float(np.median(values)), 1),
            "p10": round(float(np.percentile(values, 10)), 1),
            "p90": round(float(np.percentile(values, 90)), 1),
        }
    return out


def bray_curtis(counts: np.ndarray) -> np.ndarray:
    """Bray-Curtis dissimilarity between rows."""
    n = counts.shape[0]
    distances = np.zeros((n, n), dtype=float)
    totals = counts.sum(axis=1)
    for i in range(n):
        for j in range(i + 1, n):
            denominator = totals[i] + totals[j]
            value = float(np.abs(counts[i] - counts[j]).sum() / denominator) if denominator else 0.0
            distances[i, j] = distances[j, i] = value
    return distances


def pcoa(distances: np.ndarray) -> tuple[np.ndarray, list[float]]:
    """Classical multidimensional scaling of a distance matrix (the legacy beta ordination)."""
    n = distances.shape[0]
    if n < 2:
        return np.zeros((n, 0)), []
    centred = -0.5 * distances**2
    centring = np.eye(n) - np.ones((n, n)) / n
    gram = centring @ centred @ centring
    values, vectors = np.linalg.eigh(gram)
    order = np.argsort(values)[::-1]
    values, vectors = values[order], vectors[:, order]
    keep = values > 1e-12
    if not keep.any():
        return np.zeros((n, 0)), []
    coords = vectors[:, keep] * np.sqrt(values[keep])
    explained = (values[keep] / values[keep].sum()).tolist()
    return coords, explained


def composition(
    table: FeatureTable, counts: np.ndarray, *, rank: str = DEFAULT_RANK, top: int = 10
) -> dict[str, Any]:
    """Read share by one taxonomy rank, largest first, with the unclassified share kept."""
    totals = counts.sum(axis=0)
    grand = float(totals.sum())
    aggregated: dict[str, int] = {}
    for column, feature in enumerate(table.features):
        ranks = split_taxonomy(table.taxonomy.get(feature.id, "") or "")
        name = ranks.get(rank) or "Unclassified"
        aggregated[name] = aggregated.get(name, 0) + int(totals[column])
    ordered = sorted(aggregated.items(), key=lambda item: item[1], reverse=True)
    return {
        "rank": rank,
        "total_reads": int(grand),
        "top": [
            {"name": name, "reads": reads, "share": round(reads / grand, 4) if grand else 0.0}
            for name, reads in ordered[:top]
        ],
        "distinct": len(ordered),
        "unclassified_share": round(aggregated.get("Unclassified", 0) / grand, 4) if grand else 0.0,
    }


def _release_table(path: Path) -> FeatureTable:
    """A released sparse count table (``sample_index``, ``feature_index``, ``count``).

    The run directory holds the wide table; a published release holds the sparse one alongside
    ``features.parquet`` and ``samples.parquet``. Reading both means the same command works on a
    working run and on a release that has already been published.
    """
    import pyarrow.parquet as pq  # noqa: PLC0415

    parent = path.parent.parent if path.parent.name == "tables" else path.parent
    features = pq.read_table(parent / "features.parquet").to_pydict()
    samples = list(
        pq.read_table(parent / "samples.parquet").to_pydict().get("sample_accession") or []
    )
    long = pq.read_table(path).to_pydict()
    ids = [str(value) for value in features["feature_id"]]
    ranks = (
        ("d", "domain"),
        ("p", "phylum"),
        ("c", "class"),
        ("o", "order"),
        ("f", "family"),
        ("g", "genus"),
        ("s", "species"),
    )
    taxonomy: dict[str, str] = {}
    for row, fid in enumerate(ids):
        parts = []
        for letter, rank in ranks:
            column = features.get(rank) or []
            value = column[row] if row < len(column) else None
            if value and str(value).strip().lower() not in ("", "unclassified", "none"):
                parts.append(f"{letter}:{str(value).strip()}")
        taxonomy[fid] = ",".join(parts)
    counts: dict[str, dict[str, int]] = {}
    for sample_index, feature_index, count in zip(
        long.get("sample_index", []),
        long.get("feature_index", []),
        long.get("count", []),
        strict=False,
    ):
        if sample_index is None or feature_index is None or not count:
            continue
        if int(sample_index) >= len(samples):
            continue
        sample = samples[int(sample_index)]
        counts.setdefault(sample, {})[ids[int(feature_index)]] = int(count)
    return FeatureTable(
        features=[Feature(id=fid, sequence="") for fid in ids],
        samples=sorted(counts),
        counts=counts,
        taxonomy=taxonomy,
    )


def load_table(path: str | Path) -> FeatureTable:
    """Read a count table in either layout: the wide run table, or a released sparse table."""
    source = Path(path)
    try:
        return read_count_table(source)
    except KeyError:
        return _release_table(source)


def analysis_for(
    table: FeatureTable,
    *,
    depths: tuple[int, ...] = DEFAULT_DEPTHS,
    draws: int = DEFAULT_DRAWS,
    rank: str = DEFAULT_RANK,
) -> Analysis:
    """Run every metric over one table."""
    counts, samples, _ = matrix(table)
    per_sample = [
        dict(sample=sample, **alpha_counts(counts[row])) for row, sample in enumerate(samples)
    ]
    coords, explained = (
        pcoa(bray_curtis(counts)) if counts.shape[0] > 1 else (np.zeros((len(samples), 0)), [])
    )
    ordination = {
        "method": "pcoa",
        "distance": "bray-curtis",
        "coordinates": [
            {
                "sample": sample,
                **{f"pc{i + 1}": round(float(value), 5) for i, value in enumerate(coords[row])},
            }
            for row, sample in enumerate(samples)
        ],
        "explained": [round(value, 5) for value in explained],
    }
    return Analysis(
        samples=samples,
        per_sample=per_sample,
        rarefaction=rarefaction(counts, depths=depths, draws=draws),
        ordination=ordination,
        composition=composition(table, counts, rank=rank),
        total_reads=int(counts.sum()),
        features=len(table.features),
        depths=depths,
        draws=draws,
    )


def _line_svg(series, *, title: str, out: Path) -> Path:
    """A minimal SVG line chart, so the analysis needs no plotting library."""
    width, height, pad = 620, 220, 40
    xs = [point[0] for point in series]
    ys = [point[1] for point in series]
    if not xs:
        out.write_text(
            f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}"></svg>'
        )
        return out
    max_x = max(xs) or 1.0  # a flat series is a line, not a division by zero
    max_y = max(ys) or 1.0
    def place(x: float, y: float) -> str:
        left = pad + (x / max_x) * (width - 2 * pad)
        top = height - pad - (y / max_y) * (height - 2 * pad)
        return f"{left:.1f},{top:.1f}"

    points = " ".join(place(x, y) for x, y in series)
    out.write_text(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" role="img" '
        f'aria-label="{title}"><rect width="{width}" height="{height}" fill="none"/>'
        f'<polyline points="{points}" fill="none" stroke="#2b6ca3" stroke-width="2"/>'
        f'<text x="{pad}" y="18" font-size="12">{title}</text></svg>'
    )
    return out


def write_report(
    report: dict[str, Any], out_dir: str | Path, *, figures: bool = True
) -> dict[str, Path]:
    """Write ``analysis.json`` plus the flat tables (and two SVGs) beside the count table."""
    target = Path(out_dir)
    target.mkdir(parents=True, exist_ok=True)
    written: dict[str, Path] = {}

    json_path = target / "analysis.json"
    json_path.write_text(json.dumps(report, indent=1), encoding="utf-8")
    written["analysis"] = json_path

    alpha = target / "alpha_diversity.tsv"
    columns = ["sample", "reads", "observed", "shannon", "simpson", "evenness", "chao1"]
    alpha.write_text(
        "\t".join(columns)
        + "\n"
        + "\n".join(
            "\t".join(str(row.get(name, "")) for name in columns) for row in report["per_sample"]
        )
        + "\n",
        encoding="utf-8",
    )
    written["alpha"] = alpha

    rare = target / "rarefaction.tsv"
    rare.write_text(
        "depth\tsamples\tmean\tmedian\tp10\tp90\n"
        + "\n".join(
            f"{depth}\t{value['samples']}\t{value['mean']}\t{value['median']}\t{value['p10']}\t{value['p90']}"
            for depth, value in sorted(report["rarefaction"].items(), key=lambda item: int(item[0]))
        )
        + "\n",
        encoding="utf-8",
    )
    written["rarefaction"] = rare

    ordination = target / "ordination.tsv"
    coords = report["ordination"]["coordinates"]
    headers = list(coords[0].keys()) if coords else ["sample"]
    ordination.write_text(
        "\t".join(headers)
        + "\n"
        + "\n".join("\t".join(str(row.get(name, "")) for name in headers) for row in coords)
        + "\n",
        encoding="utf-8",
    )
    written["ordination"] = ordination

    if figures:
        curve = [
            (int(depth), value["median"])
            for depth, value in sorted(report["rarefaction"].items(), key=lambda item: int(item[0]))
        ]
        written["rarefaction_svg"] = _line_svg(
            curve, title="rarefaction: median observed features", out=target / "rarefaction.svg"
        )
        if coords and "pc1" in coords[0]:
            scatter = [
                (float(row["pc1"]), float(row["pc2"]) if "pc2" in row else 0.0) for row in coords
            ]
            shifted = [
                (x - min(x for x, _ in scatter), y - min(y for _, y in scatter)) for x, y in scatter
            ]
            written["ordination_svg"] = _line_svg(
                shifted, title="pcoa: bray-curtis", out=target / "ordination.svg"
            )
    return written


def analyze_path(
    table_path: str | Path,
    out_dir: str | Path | None = None,
    *,
    depths: tuple[int, ...] = DEFAULT_DEPTHS,
    draws: int = DEFAULT_DRAWS,
    rank: str = DEFAULT_RANK,
    figures: bool = True,
) -> tuple[dict[str, Any], dict[str, Path]]:
    """Read a count table, analyse it, and write the report next to it by default."""
    source = Path(table_path)
    table = load_table(source)
    result = analysis_for(table, depths=depths, draws=draws, rank=rank)
    report = result.report
    target = Path(out_dir) if out_dir is not None else source.parent
    written = write_report(report, target, figures=figures)
    return report, written
