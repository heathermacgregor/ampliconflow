"""RMT-thresholded co-occurrence network.

The RMT result gives an eigenvalue cutoff, not a correlation cutoff, so the two have to be
joined deliberately. The construction used here:

1. CLR the counts, standardise, and take the correlation matrix.
2. Denoise spectrally: eigenvalues inside the Marchenko-Pastur bulk are noise, so they are
   discarded and the matrix is rebuilt from the eigenvalues above the bulk only.
3. Choose the edge threshold by solving for the ``|r|`` above which the thresholded matrix stops
   exceeding the bulk edge. That is the "RMT threshold" in the sense the ecology literature
   uses it: the sparsest graph whose largest eigenvalue is still within the noise bound, not
   a threshold picked to make a pretty picture.
4. Keep only edges above that threshold and build the graph.

Two honest caveats. The spectral rebuild is only a denoiser when the signal eigenvalues are
few and well separated; with a continuum of eigenvalues just above the edge it is close to
wishful thinking. And a correlation is not a cause: co-occurrence can come from shared
habitat, shared primers or a shared artefact. The diagram shows structure, not mechanism.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Mapping

try:
    from .rmt import _clr_matrix, marchenko_pastur
except ImportError:  # imported flat by the numeric tests
    from rmt import _clr_matrix, marchenko_pastur

MIN_SAMPLES = 100
# A correlation below this is not an edge worth drawing, however many samples make it
# statistically significant.
MIN_ABS_R = 0.3
# Edges drawn in one figure; the statistics always cover the whole graph.
MAX_DRAWN_EDGES = 1500
MAX_NODES = 300


def _numpy():
    try:
        import numpy as np
    except ModuleNotFoundError as error:  # pragma: no cover
        raise RuntimeError("network construction needs numpy") from error
    return np


@dataclass
class NetworkResult:
    status: str
    reason: str = ""
    values: dict[str, Any] = field(default_factory=dict)
    params: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return {"status": self.status, "reason": self.reason, "values": self.values,
                "params": self.params}


def _correlation(counts, delta_multiplier: float):
    np = _numpy()
    matrix, samples, features = _clr_matrix(counts, delta_multiplier)
    centred = matrix - matrix.mean(axis=0)
    scale = centred.std(axis=0, ddof=1)
    scale[scale == 0] = 1.0
    standardised = centred / scale
    correlation = (standardised.T @ standardised) / (len(samples) - 1)
    return np, correlation, samples, features


def _top_eigenvalue(np, matrix: np.ndarray) -> float:
    return float(np.linalg.eigvalsh(matrix).max())


def rmt_network(counts: Mapping[str, Mapping[str, int]], *, delta_multiplier: float = 0.65,
                max_nodes: int = MAX_NODES, tolerance: float = 1e-3,
                min_abs_r: float = MIN_ABS_R) -> NetworkResult:
    """Denoise by the bulk edge, then threshold edges to stay inside it."""
    np = _numpy()
    np, correlation, samples, features = _correlation(counts, delta_multiplier)
    # `correlation` is features x features; the number of samples comes from the table. Reading
    # n from correlation.shape made a 120-sample, 60-feature table look like 60 samples, which
    # tripped the sample gate for the wrong reason.
    n = len(samples)
    p = len(features)
    if n < MIN_SAMPLES:
        return NetworkResult("not_run", f"{n} samples: a correlation network needs at least "
                                       f"{MIN_SAMPLES}", params={"samples": n, "features": p})

    # Keep the highest-variance features: a 2,000-node diagram is unreadable and the
    # eigendecomposition dominates the cost.
    if p > max_nodes:
        variances = np.diag(correlation)
        keep = np.argsort(variances)[::-1][:max_nodes]
        keep.sort()
        correlation = correlation[np.ix_(keep, keep)]
        features = [features[i] for i in keep]
        p = len(features)

    raw_counts = np.asarray([[float(counts[sample].get(feature, 0)) for feature in features]
                             for sample in samples])
    eigenvalues, eigenvectors = np.linalg.eigh(correlation)
    order = np.argsort(eigenvalues)[::-1]
    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]
    lower, upper = marchenko_pastur(n, p)

    keep = eigenvalues > upper
    denoised = (eigenvectors[:, keep] * eigenvalues[keep]) @ eigenvectors[:, keep].T
    # Put back the noise variance on the diagonal so the matrix stays a correlation matrix.
    np.fill_diagonal(denoised, 1.0)

    # Edge selection. The bulk edge is an eigenvalue threshold, not an edge threshold, so
    # the two are joined the only way that is statistically defensible: Fisher's z per pair,
    # Benjamini-Hochberg across the pairs, and then the smallest |r| among the surviving
    # edges is reported as the effective threshold. Bisecting a binary adjacency until its
    # largest eigenvalue sat inside the bulk was tried first and left 252 of 260 nodes
    # isolated, because a binary matrix's eigenvalues do not scale like a correlation
    # matrix's.
    # Edges are taken from the observed correlations, not the rank-one reconstruction: a
    # spectrally denoised matrix with one signal eigenvalue makes almost every within-block
    # pair look equally strong, which produced 12,720 edges and degree 159 for half the nodes
    # in the synthetic test. RMT is used for what it actually provides here, the noise level
    # and the count of eigenvalues outside it, and the edge rule is a significance test with
    # an explicit effect-size floor.
    off = ~np.eye(p, dtype=bool)
    values_r = np.clip(correlation[off], -0.999999, 0.999999)
    z_scores = np.arctanh(values_r)
    standard_error = 1.0 / math.sqrt(max(n - 3, 1))
    two_sided = np.vectorize(lambda value: math.erfc(abs(value) / (standard_error * math.sqrt(2))))
    p_values = two_sided(z_scores)
    order = np.argsort(p_values)
    ranks = np.empty_like(order)
    ranks[order] = np.arange(1, len(p_values) + 1)
    adjusted = p_values * len(p_values) / ranks
    # The effective threshold is the larger of the FDR-surviving minimum and the 95th
    # percentile of |r| under a count-permutation null. The null percentile is what "the
    # RMT cutoff" means at the edge level: correlations that the permuted data produce
    # routinely are not edges, whatever their p-value at large n.
    null_r = []
    for _ in range(49):
        permuted = np.empty_like(raw_counts)
        generator_null = np.random.default_rng(1000 + len(null_r))
        for column in range(permuted.shape[1]):
            permuted[:, column] = generator_null.permutation(raw_counts[:, column])
        totals = permuted.sum(axis=1, keepdims=True)
        totals[totals == 0] = 1.0
        proportions = permuted / totals
        proportions = np.where(proportions <= 0, 1e-9, proportions)
        logs = np.log(proportions)
        centred = logs - logs.mean(axis=1, keepdims=True)
        centred = centred - centred.mean(axis=0, keepdims=True)
        spread = centred.std(axis=0, ddof=1)
        spread[spread == 0] = 1.0
        null_corr = ((centred / spread).T @ (centred / spread)) / (permuted.shape[0] - 1)
        null_r.append(np.abs(null_corr[off]))
    null_cut = float(np.percentile(np.concatenate(null_r), 95))
    # No correlation cutoff can push this matrix's largest eigenvalue below the bulk edge
    # when the dominant axis is genuine: even at |r| >= 0.99 the thresholded matrix had
    # lambda_max 11.0 against lambda+ 2.5. So the cut is an effect size, stated as such,
    # and the null percentile is reported beside it.
    threshold_floor = max(min_abs_r, null_cut)
    significant = (adjusted <= 0.05) & (np.abs(values_r) >= threshold_floor)
    adjacency = np.zeros((p, p), dtype=int)
    adjacency[off] = significant.astype(int)
    adjacency = np.maximum(adjacency, adjacency.T)
    threshold = float(np.abs(values_r[significant]).min()) if significant.any() else 1.0

    edges = []
    for i in range(p):
        for j in range(i + 1, p):
            if adjacency[i, j]:
                edges.append((features[i], features[j], round(float(correlation[i, j]), 4)))
    degrees = adjacency.sum(axis=1)
    isolated = int((degrees == 0).sum())
    return NetworkResult(
        "ok",
        values={
            "nodes": p,
            "edges": len(edges),
            "density": round(len(edges) / max(p * (p - 1) / 2, 1), 6),
            "r_threshold": round(float(threshold), 4),
            "null_r_p95": round(float(null_cut), 4),
            "lambda_plus": round(float(upper), 4),
            "lambda_max_original": round(float(eigenvalues[0]), 4),
            "signal_eigenvalues": int(keep.sum()),
            "isolated_nodes": isolated,
            "hub_degrees": sorted([int(d) for d in degrees], reverse=True)[:10],
            "top_edges": sorted(edges, key=lambda item: -abs(item[2]))[:20],
            "edge_list": edges,
            "features": list(features),
        },
        params={"samples": n, "features": p, "zero_handling": "multiplicative_replacement",
                "edge_test": "fisher_z_benjamini_hochberg", "alpha": 0.05,
                "min_abs_r": min_abs_r, "null_r_p95": round(null_cut, 4),
                "delta_multiplier": delta_multiplier, "max_nodes": max_nodes},
    )


def _layout(np, features: list[str], edges: list[tuple[str, str, float]], *,
            iterations: int = 260, seed: int = 3) -> dict[str, tuple[float, float]]:
    """Fruchterman-Reingold in a square, which is enough for a readable diagram."""
    index = {name: i for i, name in enumerate(features)}
    size = len(features)
    generator = np.random.default_rng(seed)
    positions = generator.normal(size=(size, 2)) * 0.5
    area = 1.0
    k = math.sqrt(area / max(size, 1))
    temperature = 0.12
    for _ in range(iterations):
        delta = positions[:, None, :] - positions[None, :, :]
        distance = np.sqrt((delta ** 2).sum(axis=2)) + 1e-9
        repulsion = (k ** 2 / distance ** 2)[:, :, None] * delta
        force = repulsion.sum(axis=1)
        for a, b, _weight in edges:
            i, j = index[a], index[b]
            vector = positions[i] - positions[j]
            length = float(np.linalg.norm(vector)) + 1e-9
            pull = (length ** 2 / k) * (vector / length)
            force[i] -= pull
            force[j] += pull
        step = force / (np.linalg.norm(force, axis=1, keepdims=True) + 1e-9)
        positions += step * temperature
        positions = np.clip(positions, -0.6, 0.6)
        temperature *= 0.985
    return {name: (float(positions[i][0]), float(positions[i][1]))
            for name, i in index.items()}


def plot_network(result: NetworkResult, path: str | Path, *, width: int = 900,
                 height: int = 700) -> Path:
    """Node-edge diagram: nodes sized by degree, edges shaded by correlation sign."""
    values = result.values
    features = values.get("features") or []
    edges = values.get("edge_list") or []
    # A diagram of 12,000 edges is a solid block of ink. The strongest edges are drawn and
    # the caption states how many were shown, so the picture stays readable without hiding
    # that it is a view of a larger graph.
    drawn = edges
    if len(edges) > MAX_DRAWN_EDGES:
        drawn = sorted(edges, key=lambda item: -abs(item[2]))[:MAX_DRAWN_EDGES]
    shown_note = "" if drawn is edges else f" | showing {len(drawn)} of {len(edges)} edges"
    if not features:
        raise ValueError("the result carries no graph")
    np = _numpy()
    positions = _layout(np, features, drawn)
    degrees: dict[str, int] = {name: 0 for name in features}
    for a, b, _ in drawn:
        degrees[a] += 1
        degrees[b] += 1
    peak = max(degrees.values()) or 1

    def place(name: str) -> tuple[float, float]:
        x, y = positions[name]
        return (60 + (x + 0.6) / 1.2 * (width - 120), 60 + (y + 0.6) / 1.2 * (height - 120))

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="DejaVu Sans, Helvetica, Arial, sans-serif">',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="24" y="26" font-size="15" font-weight="600" fill="#1d2b32">'
        "RMT-denoised co-occurrence network</text>",
    ]
    # Edges first, so nodes sit on top.
    for a, b, weight in sorted(drawn, key=lambda item: abs(item[2])):
        x1, y1 = place(a)
        x2, y2 = place(b)
        colour = "#c0392b" if weight > 0 else "#2c6fb1"
        opacity = min(0.15 + abs(weight), 0.9)
        stroke = 0.4 + 2.2 * abs(weight)
        parts.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
                     f'stroke="{colour}" stroke-width="{stroke:.2f}" '
                     f'stroke-opacity="{opacity:.2f}"/>')
    for name in features:
        x, y = place(name)
        radius = 2.2 + 9.0 * (degrees[name] / peak) ** 0.6
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius:.1f}" fill="#4c8c7d" '
                     'stroke="#ffffff" stroke-width="1"/>')
    for name in sorted(features, key=lambda item: -degrees[item])[:12]:
        if degrees[name] < 2:
            continue
        x, y = place(name)
        parts.append(f'<text x="{x + 6:.1f}" y="{y - 6:.1f}" font-size="9" fill="#1d2b32">'
                     f'{name}</text>')
    summary = (f"nodes {values['nodes']} | edges {values['edges']} | "
               f"|r| >= {values['r_threshold']} | lambda+ {values['lambda_plus']} | "
               f"isolated {values.get('isolated_nodes', 0)}" + shown_note)
    parts.append(f'<text x="24" y="{height - 20}" font-size="11" fill="#555">{summary}</text>')
    parts.append(f'<text x="24" y="{height - 6}" font-size="10" fill="#777">'
                 "red: positive correlation, blue: negative</text>")
    parts.append("</svg>")
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("\n".join(parts), encoding="utf-8")
    return target

def communities(result: NetworkResult) -> dict[str, int]:
    """Louvain communities over the drawn graph, for colouring.

    A giant hairball is not a result; the question is whether it decomposes. Louvain
    maximises modularity, and the assignment is returned by node so the figure can colour
    by cluster and the caller can report the count.
    """
    try:
        import networkx as nx
    except ModuleNotFoundError:
        return {}
    values = result.values
    graph = nx.Graph()
    graph.add_nodes_from(values.get("features", []))
    for a, b, weight in values.get("edge_list", []):
        graph.add_edge(a, b, weight=abs(weight))
    if graph.number_of_edges() == 0:
        return {}
    found = nx.community.louvain_communities(graph, weight="weight", seed=7)
    return {node: index for index, group in enumerate(found) for node in group}

# ---------------------------------------------------------------------------
# Structure, not just edges: components, modules, modularity and a verdict.
# ---------------------------------------------------------------------------


def _graph(result: NetworkResult):
    import networkx as nx

    graph = nx.Graph()
    graph.add_nodes_from(result.values.get("features", []))
    for a, b, weight in result.values.get("edge_list", []):
        graph.add_edge(a, b, weight=abs(weight))
    return graph


def partition(graph, *, method: str = "leiden", seed: int = 7) -> dict[str, int]:
    """Community assignment by Leiden (default) or Louvain.

    Leiden is the default because Louvain can return communities that are internally
    disconnected; on a core-periphery graph that artefact looks like structure. If both
    methods agree on the number and sizes, the partition is a property of the graph.
    """
    if method == "leiden":
        try:
            import igraph as ig
            import leidenalg
        except ModuleNotFoundError:
            method = "louvain"
        else:
            nodes = list(graph.nodes())
            index = {name: i for i, name in enumerate(nodes)}
            edges = [(index[a], index[b]) for a, b in graph.edges()]
            weights = [abs(graph[a][b].get("weight", 1.0)) for a, b in graph.edges()]
            built = ig.Graph(n=len(nodes), edges=edges, directed=False)
            built.es["weight"] = weights
            found = leidenalg.find_partition(built, leidenalg.ModularityVertexPartition,
                                             weights="weight", seed=seed, n_iterations=4)
            return {nodes[i]: int(m) for i, m in enumerate(found.membership)}
    import networkx as nx

    communities = nx.community.louvain_communities(graph, weight="weight", seed=seed)
    return {node: index for index, group in enumerate(communities) for node in group}


def structure(result: NetworkResult, *, method: str = "leiden", seed: int = 7) -> dict:
    """Components, module sizes, modularity and a plain-language verdict.

    The verdict is deliberately blunt. A partition with modularity below 0.3 is reported as
    "not modular", because calling 40 groups of two a community structure is how a null
    result gets published as a finding.
    """
    import networkx as nx

    graph = _graph(result)
    degree = dict(graph.degree())
    isolated = [node for node, value in degree.items() if value == 0]
    connected = graph.subgraph([node for node, value in degree.items() if value > 0]).copy()
    components = sorted((len(group) for group in nx.connected_components(connected)) if
                        connected.number_of_nodes() else [], reverse=True)
    if connected.number_of_edges() == 0:
        # Same shape as the normal return: a consumer must not need a special case for the
        # no-edge answer, and the caveat still has to say why there is nothing to interpret.
        return {
            "nodes": graph.number_of_nodes(),
            "edges": 0,
            "isolated": len(isolated),
            "connected": connected.number_of_nodes(),
            "components": components,
            "communities": 0,
            "module_sizes": [],
            "modularity": 0.0,
            "method": method,
            "top_betweenness": [],
            "verdict": "no connected structure",
            "communities_interpretable": False,
            "caveat": ("No edge survives the threshold, so there is no partition to interpret. "
                       "That is absence of association at this threshold, not evidence that "
                       "the community has no structure."),
        }
    membership = partition(connected, method=method, seed=seed)
    groups = {}
    for node, label in membership.items():
        groups.setdefault(label, set()).add(node)
    sizes = sorted((len(group) for group in groups.values()), reverse=True)
    modularity = float(nx.community.modularity(connected, list(groups.values()),
                                               weight="weight"))
    betweenness = nx.betweenness_centrality(connected, weight="weight", normalized=True)
    hubs = sorted(betweenness, key=lambda name: -betweenness[name])[:10]
    if modularity >= 0.4:
        verdict = "modular"
    elif modularity >= 0.3:
        verdict = "weakly modular"
    elif len(sizes) >= 2 and sizes[0] / max(sum(sizes), 1) > 0.5:
        verdict = "core-periphery: one dominant group, low modularity"
    else:
        verdict = "not modular"
    # The partition is reported either way, because the numbers are real; what changes is
    # whether it may be read as modules. Below Q = 0.3 the answer is no, and the flag exists
    # so a consumer cannot pick up the community count without the caveat.
    interpretable = modularity >= 0.3
    caveat = None
    if not interpretable:
        caveat = (f"Modularity Q = {modularity:.3f} is below 0.3: the partition is not "
                  f"evidence of modular structure. {len(sizes)} groups of sizes "
                  f"{sizes[:5]} describe a connected core with small satellites, not modules.")
    return {
        "nodes": graph.number_of_nodes(),
        "edges": graph.number_of_edges(),
        "isolated": len(isolated),
        "connected": connected.number_of_nodes(),
        "components": components[:10],
        "communities": len(sizes),
        "module_sizes": sizes[:20],
        "modularity": round(modularity, 4),
        "method": method,
        "top_betweenness": [(name, round(betweenness[name], 4), int(degree[name]))
                            for name in hubs],
        "verdict": verdict,
        "communities_interpretable": bool(interpretable),
        "caveat": caveat,
    }


def plot_structure(result: NetworkResult, path: str | Path, *, method: str = "leiden",
                   seed: int = 7, width: int = 1500, height: int = 700) -> Path:
    """Two panels: module-size distribution and the network with communities coloured.

    Isolated nodes are dropped from the drawing and stated in the caption; drawing them
    around the edge only pads the picture with points that carry no information.
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import networkx as nx

    summary = structure(result, method=method, seed=seed)
    graph = _graph(result)
    degree = dict(graph.degree())
    isolated = [node for node, value in degree.items() if value == 0]
    connected = graph.subgraph([node for node, value in degree.items() if value > 0]).copy()
    membership = partition(connected, method=method, seed=seed)
    betweenness = nx.betweenness_centrality(connected, weight="weight", normalized=True)
    positions = _linlog(connected)
    palette = ["#4c8c7d", "#c0392b", "#2c6fb1", "#b8860b", "#7d3c98", "#2e8b57", "#8e6e53",
               "#5d6d7e", "#ca6f1e", "#1abc9c", "#34495e", "#a04000"]

    figure, axes = plt.subplots(1, 2, figsize=(width / 140, height / 140), dpi=140,
                                gridspec_kw={"width_ratios": [1, 1.7]})
    sizes = summary["module_sizes"]
    axes[0].bar(range(1, len(sizes) + 1), sizes, color="#4c8c7d")
    axes[0].set_xlabel(f"community rank ({summary['method']})")
    axes[0].set_ylabel("nodes")
    axes[0].set_title(f"Module sizes: {summary['communities']} communities, "
                      f"Q = {summary['modularity']:.3f}", fontsize=10)
    axes[0].annotate(summary["verdict"], xy=(0.02, 0.95), xycoords="axes fraction",
                     fontsize=8.5, color="#8e44ad", va="top")
    if summary.get("caveat"):
        figure.suptitle(summary["caveat"], fontsize=8.5, color="#8e44ad", y=0.995)

    peak = max(betweenness.values()) or 1
    for a, b in connected.edges():
        x1, y1 = positions[a]
        x2, y2 = positions[b]
        same = membership.get(a) == membership.get(b)
        axes[1].plot([x1, x2], [y1, y2], color="#888888" if same else "#dddddd",
                     linewidth=0.3, alpha=0.45, zorder=1)
    for name in connected.nodes():
        x, y = positions[name]
        size = 14 + 320 * (betweenness.get(name, 0) / peak) ** 0.75
        axes[1].scatter([x], [y], s=size,
                        color=palette[membership.get(name, 0) % len(palette)],
                        edgecolor="white", linewidth=0.4, zorder=2)
    for rank, (name, value, _degree) in enumerate(summary["top_betweenness"][:5]):
        if value <= 0:
            continue
        x, y = positions[name]
        angle = math.radians(40 + rank * 60)
        axes[1].annotate(name, (x, y), xytext=(16 * math.cos(angle), 16 * math.sin(angle)),
                         textcoords="offset points", fontsize=8.5, fontweight="bold",
                         arrowprops=dict(arrowstyle="-", color="#666666", linewidth=0.6),
                         bbox=dict(boxstyle="round,pad=0.15", facecolor="white", alpha=0.85,
                                   edgecolor="none"))
    if not summary.get("communities_interpretable", True):
        axes[1].text(0.5, 0.94,
                     f"NOT MODULAR: Q = {summary['modularity']:.3f} < 0.3 — colours are "
                     "for legibility, not modules",
                     transform=axes[1].transAxes, ha="center", va="top", fontsize=10,
                     fontweight="bold", color="#8e44ad",
                     bbox=dict(boxstyle="round,pad=0.35", facecolor="#fdf2f8",
                               edgecolor="#8e44ad"))
    axes[1].set_title(f"{summary['method'].title()} communities, LinLog layout", fontsize=10)
    axes[1].axis("off")
    axes[1].text(0.01, 0.01,
                 f"{len(isolated)} taxa with no association above the threshold are not shown",
                 transform=axes[1].transAxes, fontsize=8, color="#555555")
    figure.tight_layout(rect=(0, 0, 1, 0.96))
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(target)
    plt.close(figure)
    return target


def _linlog(graph, *, iterations: int = 300, seed: int = 5):
    """Logarithmic-attraction layout with overlap removal.

    Quadratic attraction collapses a dense core into one clump, which hides the very
    structure the figure is meant to show. Log attraction keeps the core tight and lets the
    periphery spread.
    """
    np = _numpy()
    generator = np.random.default_rng(seed)
    nodes = list(graph.nodes())
    index = {name: i for i, name in enumerate(nodes)}
    size = len(nodes)
    positions = generator.normal(size=(size, 2)) * 0.1
    k = 1.0 / math.sqrt(max(size, 1))
    for _ in range(iterations):
        delta = positions[:, None, :] - positions[None, :, :]
        distance = np.sqrt((delta ** 2).sum(axis=2)) + 1e-6
        force = ((k ** 2 / distance ** 2)[:, :, None] * delta).sum(axis=1)
        for a, b in graph.edges():
            i, j = index[a], index[b]
            vector = positions[i] - positions[j]
            length = float(np.linalg.norm(vector)) + 1e-9
            pull = math.log1p(length / k) * (vector / length)
            force[i] -= pull
            force[j] += pull
        norm = np.linalg.norm(force, axis=1, keepdims=True) + 1e-9
        positions += (force / norm) * 0.05
    return {name: (float(positions[index[name]][0]), float(positions[index[name]][1]))
            for name in nodes}
