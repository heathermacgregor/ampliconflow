"""Co-occurrence networks, adapted from the legacy `diversity/network.py`.

The legacy `run_network_analysis` normalised each sample to 10,000 counts, took log1p, kept the
hundred most abundant features, correlated them with Spearman, corrected the p values with
Benjamini-Hochberg, and kept the edges that were both significant and strong, signing each one
positive or negative. It then handed the graph to networkx and plotly.

This keeps that pipeline and those thresholds, and reports the graph's structure, which is the part
a reader can act on: the size, the sign split, density, components, communities and the hubs. The
figure belongs to whoever draws it, so the module writes the graph as GML and the edges as a table
and leaves plotting alone.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from .stats import bh_fdr

DEFAULT_MIN_SAMPLES = 10
DEFAULT_TOP_FEATURES = 100
DEFAULT_MIN_ABS_R = 0.5
DEFAULT_FDR = 0.05
DEFAULT_TARGET_SUM = 10_000


def normalise(counts: np.ndarray, *, target_sum: int = DEFAULT_TARGET_SUM) -> np.ndarray:
    """Counts to log1p of the per-sample proportions, the scaling the legacy applied."""
    matrix = np.asarray(counts, dtype=float)
    totals = matrix.sum(axis=1, keepdims=True)
    scaled = np.divide(matrix, np.maximum(totals, 1.0)) * target_sum
    return np.log1p(scaled)


def cooccurrence_network(
    counts: np.ndarray,
    feature_ids: list[str] | None = None,
    *,
    min_samples: int = DEFAULT_MIN_SAMPLES,
    top_features: int = DEFAULT_TOP_FEATURES,
    min_abs_r: float = DEFAULT_MIN_ABS_R,
    fdr: float = DEFAULT_FDR,
    target_sum: int = DEFAULT_TARGET_SUM,
) -> dict[str, Any]:
    """A signed co-occurrence network from rank correlations, with the graph's structure."""
    import scipy.stats as sps  # noqa: PLC0415 - the extra carries it, the core does not need it

    matrix = normalise(counts, target_sum=target_sum)
    samples, columns = matrix.shape
    if samples < min_samples:
        return {
            "available": False,
            "reason": (
                f"needs at least {min_samples} samples for a stable correlation, got {samples}"
            ),
        }
    ids = list(feature_ids) if feature_ids is not None else [f"feature_{i}" for i in range(columns)]
    if len(ids) != columns:
        return {"available": False, "reason": "one feature id per column is required"}
    abundance = matrix.mean(axis=0)
    if columns > top_features:
        keep = np.argsort(abundance)[-top_features:]
        matrix = matrix[:, keep]
        ids = [ids[i] for i in keep]
        abundance = abundance[keep]
    if len(ids) < 2:
        return {"available": False, "reason": "fewer than two features to correlate"}

    result = sps.spearmanr(matrix, axis=0)
    r = np.atleast_2d(np.asarray(getattr(result, "statistic", result.correlation), dtype=float))
    p = np.atleast_2d(np.asarray(result.pvalue, dtype=float))
    np.fill_diagonal(r, 0.0)
    np.fill_diagonal(p, 1.0)
    upper = np.triu_indices(len(ids), k=1)
    q = np.ones_like(p)
    q[upper] = bh_fdr(list(p[upper]))
    q = np.minimum(q, q.T)

    import networkx as nx  # noqa: PLC0415 - only the graph metrics need it

    graph = nx.Graph()
    for index, name in enumerate(ids):
        graph.add_node(name, abundance=float(abundance[index]))
    rows, cols = np.where(
        np.triu(np.ones_like(r, dtype=bool), k=1) & (q < fdr) & (np.abs(r) > min_abs_r)
    )
    edges: list[dict[str, Any]] = []
    for i, j in zip(rows.tolist(), cols.tolist(), strict=True):
        value = float(r[i, j])
        sign = "positive" if value > 0 else "negative"
        graph.add_edge(ids[i], ids[j], weight=abs(value), sign=sign)
        edges.append(
            {
                "source": ids[i],
                "target": ids[j],
                "r": round(value, 4),
                "p": round(float(p[i, j]), 5),
                "q": round(float(q[i, j]), 5),
                "sign": sign,
            }
        )
    edges.sort(key=lambda edge: -abs(edge["r"]))
    communities = (
        sorted(
            sorted(community)
            for community in nx.community.greedy_modularity_communities(graph, weight="weight")
        )
        if graph.number_of_edges()
        else []
    )
    modularity = (
        round(
            float(
                nx.community.modularity(
                    graph, [set(community) for community in communities], weight="weight"
                )
            ),
            4,
        )
        if len(communities) > 1
        else 0.0
    )
    degrees = dict(graph.degree())
    hubs = sorted(degrees.items(), key=lambda item: (-item[1], item[0]))[:10]
    return {
        "available": True,
        "features_correlated": len(ids),
        "top_features": top_features,
        "min_abs_r": min_abs_r,
        "fdr": fdr,
        "nodes": graph.number_of_nodes(),
        "edges": graph.number_of_edges(),
        "positive": sum(1 for edge in edges if edge["sign"] == "positive"),
        "negative": sum(1 for edge in edges if edge["sign"] == "negative"),
        "density": round(float(nx.density(graph)), 5) if graph.number_of_nodes() > 1 else 0.0,
        "components": nx.number_connected_components(graph),
        "mean_degree": round(float(np.mean(list(degrees.values()))), 3) if degrees else 0.0,
        "communities": communities[:10],
        "community_count": len(communities),
        "modularity": modularity,
        "hubs": [{"feature": name, "degree": degree} for name, degree in hubs],
        "edges_table": edges,
        "graph_gml": "\n".join(nx.generate_gml(graph)) if graph.number_of_nodes() else "",
        "note": "Spearman on log1p proportions, Benjamini-Hochberg across the feature pairs",
    }


def write_network(
    result: dict[str, Any], directory: str | Path, *, level: str = "network"
) -> dict[str, Path]:
    """Write the graph as GML and the edges as a table, beside the analysis."""
    target = Path(directory)
    target.mkdir(parents=True, exist_ok=True)
    written: dict[str, Path] = {}
    if not result.get("available"):
        return written
    gml = target / f"{level}.gml"
    gml.write_text(result["graph_gml"], encoding="utf-8")
    written["network_gml"] = gml
    table = target / f"{level}_edges.tsv"
    lines = ["source\ttarget\tr\tp\tq\tsign"]
    lines += [
        f"{edge['source']}\t{edge['target']}\t{edge['r']}\t{edge['p']}\t{edge['q']}\t{edge['sign']}"
        for edge in result["edges_table"]
    ]
    table.write_text("\n".join(lines) + "\n", encoding="utf-8")
    written["network_edges"] = table
    return written
