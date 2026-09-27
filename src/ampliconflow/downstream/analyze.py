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
    phylogenetic: dict[str, Any]
    beta_distance: dict[str, Any]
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
            "phylogenetic": self.phylogenetic,
            "beta_distance": self.beta_distance,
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
    tree_path: Path | None = None,
) -> Analysis:
    """Run every metric over one table."""
    counts, samples, _ = matrix(table)
    per_sample = [
        dict(sample=sample, **alpha_counts(counts[row])) for row, sample in enumerate(samples)
    ]
    coords, explained = (
        pcoa(bray_curtis(counts)) if counts.shape[0] > 1 else (np.zeros((len(samples), 0)), [])
    )
    distances = (
        bray_curtis(counts) if counts.shape[0] > 1 else np.zeros((len(samples), len(samples)))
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
    beta_distance = {
        "metric": "bray-curtis",
        "samples": samples,
        "matrix": [[round(float(value), 5) for value in row] for row in distances],
    }
    return Analysis(
        samples=samples,
        per_sample=per_sample,
        rarefaction=rarefaction(counts, depths=depths, draws=draws),
        ordination=ordination,
        composition=composition(table, counts, rank=rank),
        phylogenetic=phylogenetic(table, counts, tree_path),
        beta_distance=beta_distance,
        total_reads=int(counts.sum()),
        features=len(table.features),
        depths=depths,
        draws=draws,
    )


def _line_svg(
    series, *, title: str, out: Path, xlabel: str = "", ylabel: str = "", band: tuple | None = None
) -> Path:
    """A minimal SVG line chart with axes, so the analysis needs no plotting library."""
    width, height, pad = 640, 260, 46
    hp, wp = height - pad, width - pad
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
    band_poly = ""
    if band is not None:
        lower, upper = band
        high_points = " ".join(
            f"{pad + (x / max_x) * (width - 2 * pad):.1f},"
            f"{height - pad - (y / max_y) * (height - 2 * pad):.1f}"
            for x, y in upper
        )
        low_points = " ".join(
            f"{pad + (x / max_x) * (width - 2 * pad):.1f},"
            f"{height - pad - (y / max_y) * (height - 2 * pad):.1f}"
            for x, y in reversed(lower)
        )
        band_poly = f'<polygon points="{high_points} {low_points}" fill="#7dd3fc" opacity="0.18"/>'
    out.write_text(
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" role="img" '
        f'aria-label="{title}"><rect width="{width}" height="{height}" fill="none"/>'
        f'<line x1="{pad}" y1="{hp}" x2="{wp}" y2="{hp}" stroke="#334155"/>'
        f'<line x1="{pad}" y1="{pad}" x2="{pad}" y2="{hp}" stroke="#334155"/>'
        f"{band_poly}"
        f'<polyline points="{points}" fill="none" stroke="#2b6ca3" stroke-width="2"/>'
        f'<text x="{pad}" y="18" font-size="12">{title}</text>'
        f'<text x="{width / 2:.0f}" y="{height - 4}" font-size="10" '
        f'text-anchor="middle">{xlabel}</text>'
        f'<text x="12" y="{height / 2:.0f}" font-size="10" text-anchor="middle" '
        f'transform="rotate(-90 12 {height / 2:.0f})">{ylabel}</text></svg>'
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

    distances = report.get("beta_distance")
    if distances:
        matrix_path = target / "beta_distance.tsv"
        labels = distances["samples"]
        rows = ["sample\t" + "\t".join(labels)]
        for row, label in enumerate(labels):
            rows.append(label + "\t" + "\t".join(f"{v:.4f}" for v in distances["matrix"][row]))
        matrix_path.write_text("\n".join(rows) + "\n", encoding="utf-8")
        written["beta_distance"] = matrix_path

    if report.get("phylogenetic", {}).get("available"):
        faith = target / "faith_pd.tsv"
        faith.write_text(
            "sample\tfaith_pd\n"
            + "\n".join(
                f"{entry['sample']}\t{entry['faith_pd']}"
                for entry in report["phylogenetic"]["per_sample"]
            )
            + "\n",
            encoding="utf-8",
        )
        written["faith_pd"] = faith

    if figures:
        order = sorted(report["rarefaction"], key=int)
        curve = [(int(depth), report["rarefaction"][depth]["median"]) for depth in order]
        low = [(int(depth), report["rarefaction"][depth]["p10"]) for depth in order]
        high = [(int(depth), report["rarefaction"][depth]["p90"]) for depth in order]
        written["rarefaction_svg"] = _line_svg(
            curve,
            title="rarefaction: observed features at a common depth",
            xlabel="reads per sample",
            ylabel="observed features",
            out=target / "rarefaction.svg",
            band=(low, high),
        )
        if coords and "pc1" in coords[0]:
            explained = report["ordination"].get("explained") or [0.0, 0.0]
            points = [
                (float(row["pc1"]), float(row.get("pc2", 0.0)), str(row["sample"]))
                for row in coords
            ]
            written["ordination_svg"] = _scatter_svg(
                points,
                title="pcoa: bray-curtis",
                xlabel=f"pc1 ({explained[0]:.1%})",
                ylabel=f"pc2 ({explained[1]:.1%})" if len(explained) > 1 else "pc2",
                out=target / "ordination.svg",
            )
        for metric in ("shannon", "chao1", "observed"):
            values = [(row["sample"], float(row[metric] or 0.0)) for row in report["per_sample"]]
            written[f"alpha_{metric}_svg"] = _bars_svg(
                values,
                title=f"alpha diversity: {metric}",
                xlabel="sample",
                ylabel=metric,
                out=target / f"alpha_{metric}.svg",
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
    tree: str | Path | None = None,
) -> tuple[dict[str, Any], dict[str, Path]]:
    """Read a count table, analyse it, and write the report next to it by default."""
    source = Path(table_path)
    table = load_table(source)
    tree_path = Path(tree) if tree is not None else find_tree(source)
    result = analysis_for(table, depths=depths, draws=draws, rank=rank, tree_path=tree_path)
    report = result.report
    target = Path(out_dir) if out_dir is not None else source.parent
    written = write_report(report, target, figures=figures)
    return report, written


# ---------------------------------------------------------------------------
# Phylogenetic diversity (legacy `run_phylogenetic`), which the first cut dropped.


def parse_newick(text: str) -> dict:
    """A minimal Newick parser: enough for Faith's PD, no dependency."""

    def parse_node(state: dict) -> dict:
        node: dict = {"name": "", "length": 0.0, "children": []}
        if state["i"] < state["n"] and text[state["i"]] == "(":
            state["i"] += 1
            while True:
                node["children"].append(parse_node(state))
                if text[state["i"]] == ",":
                    state["i"] += 1
                    continue
                if text[state["i"]] == ")":
                    state["i"] += 1
                    break
        start = state["i"]
        while state["i"] < state["n"] and text[state["i"]] not in ",():;":
            state["i"] += 1
        node["name"] = text[start : state["i"]].strip()
        if state["i"] < state["n"] and text[state["i"]] == ":":
            state["i"] += 1
            start = state["i"]
            while state["i"] < state["n"] and text[state["i"]] not in ",():;":
                state["i"] += 1
            try:
                node["length"] = float(text[start : state["i"]])
            except ValueError:
                node["length"] = 0.0
        return node

    cleaned = " ".join(text.split()).rstrip(";")
    root = parse_node({"i": 0, "n": len(cleaned)})
    return root


def faith_pd(tree: dict, observed: set[str]) -> float:
    """Faith's phylogenetic diversity: branch length of the subtree spanning `observed` tips."""
    if not observed:
        return 0.0
    total = 0.0

    def walk(node: dict) -> bool:
        nonlocal total
        if not node["children"]:
            return node["name"] in observed
        present = False
        for child in node["children"]:
            if walk(child):
                total += float(child["length"])
                present = True
        return present

    walk(tree)
    return round(total, 4)


def find_tree(path: Path) -> Path | None:
    """A Newick tree beside the table, when the tree stage ran. The legacy read it from h5ad."""
    for candidate in (
        path.parent / "tree" / "tree.nwk",
        path.parent / "tree" / "features.nwk",
        path.parent / "sequences" / "tree.nwk",
    ):
        if candidate.exists():
            return candidate
    matches = sorted(path.parent.glob("*.nwk")) + sorted(path.parent.glob("tree/*.nwk"))
    return matches[0] if matches else None


def phylogenetic(table: FeatureTable, counts: np.ndarray, tree_path: Path | None) -> dict:
    """Faith's PD per sample when a tree is available, otherwise why it is not."""
    if tree_path is None or not Path(tree_path).exists():
        return {
            "available": False,
            "reason": "no Newick tree beside the table; run the tree stage, then re-run analyze",
        }
    tree = parse_newick(Path(tree_path).read_text(encoding="utf-8"))
    ids = [feature.id for feature in table.features]
    per_sample: list[dict[str, Any]] = []
    for row, sample in enumerate(table.samples):
        observed = {ids[column] for column in np.nonzero(counts[row])[0]}
        per_sample.append({"sample": sample, "faith_pd": faith_pd(tree, observed)})
    values = [float(entry["faith_pd"]) for entry in per_sample]
    return {
        "available": True,
        "tree": Path(tree_path).name,
        "per_sample": per_sample,
        "median": round(float(np.median(values)), 4) if values else None,
        "range": [round(min(values), 4), round(max(values), 4)] if values else None,
    }


def _svg_frame(width: int, height: int, title: str, xlabel: str, ylabel: str) -> list[str]:
    """The parts every figure shares: a title and labelled axes."""
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'role="img" aria-label="{title}">',
        f'<text x="{width / 2:.0f}" y="16" font-size="12" text-anchor="middle">{title}</text>',
        f'<text x="{width / 2:.0f}" y="{height - 4}" font-size="10" '
        f'text-anchor="middle">{xlabel}</text>',
        f'<text x="12" y="{height / 2:.0f}" font-size="10" text-anchor="middle" '
        f'transform="rotate(-90 12 {height / 2:.0f})">{ylabel}</text>',
    ]


def _scatter_svg(
    points: list[tuple[float, float, str]],
    *,
    title: str,
    xlabel: str,
    ylabel: str,
    out: Path,
    width: int = 640,
    height: int = 340,
) -> Path:
    """A labelled scatter, so a reader can see which sample sits where."""
    left, right, top, bottom = 54, 16, 28, 34
    xs = [p[0] for p in points] or [0.0]
    ys = [p[1] for p in points] or [0.0]
    span_x = (max(xs) - min(xs)) or 1.0
    span_y = (max(ys) - min(ys)) or 1.0

    def px(x: float) -> float:
        return left + (x - min(xs)) / span_x * (width - left - right)

    def py(y: float) -> float:
        return bottom + (y - min(ys)) / span_y * (height - top - bottom)

    parts = _svg_frame(width, height, title, xlabel, ylabel)
    parts.append(
        f'<rect x="{left}" y="{top}" width="{width - left - right}" '
        f'height="{height - top - bottom}" fill="none" stroke="#334155"/>'
    )
    parts.append(
        f'<line x1="{left}" y1="{py(0):.1f}" x2="{width - right}" y2="{py(0):.1f}" '
        f'stroke="#475569" stroke-dasharray="3 3"/>'
    )
    parts.append(
        f'<line x1="{px(0):.1f}" y1="{top}" x2="{px(0):.1f}" y2="{height - bottom}" '
        f'stroke="#475569" stroke-dasharray="3 3"/>'
    )
    for x, y, label in points:
        parts.append(f'<circle cx="{px(x):.1f}" cy="{py(y):.1f}" r="3.5" fill="#38bdf8"/>')
        if label:
            parts.append(
                f'<text x="{px(x) + 5:.1f}" y="{py(y) + 3:.1f}" font-size="7">{label}</text>'
            )
    parts.append("</svg>")
    out.write_text("\n".join(parts), encoding="utf-8")
    return out


def _bars_svg(
    rows: list[tuple[str, float]],
    *,
    title: str,
    xlabel: str,
    ylabel: str,
    out: Path,
    width: int = 640,
    height: int = 260,
) -> Path:
    """One bar per sample, labelled, which is how the legacy alpha panel read."""
    left, right, top, bottom = 54, 16, 28, 60
    top_value = max((value for _, value in rows), default=1.0) or 1.0
    slot = (width - left - right) / max(len(rows), 1)
    parts = _svg_frame(width, height, title, xlabel, ylabel)
    for index, (label, value) in enumerate(rows):
        bar_h = value / top_value * (height - top - bottom)
        x = left + index * slot + slot * 0.15
        parts.append(
            f'<rect x="{x:.1f}" y="{height - bottom - bar_h:.1f}" '
            f'width="{slot * 0.7:.1f}" height="{bar_h:.1f}" fill="#38bdf8" opacity="0.85"/>'
        )
        if len(rows) <= 40:
            cx = x + slot * 0.35
            cy = height - bottom + 9
            parts.append(
                f'<text x="{cx:.1f}" y="{cy:.1f}" font-size="5" text-anchor="end" '
                f'transform="rotate(-90 {cx:.1f} {cy:.1f})">{label}</text>'
            )
    parts.append(
        f'<text x="{left - 6}" y="{top + 8}" font-size="9" text-anchor="end">{top_value:.0f}</text>'
    )
    parts.append("</svg>")
    out.write_text("\n".join(parts), encoding="utf-8")
    return out
