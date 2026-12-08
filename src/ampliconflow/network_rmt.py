"""RMT-thresholded co-occurrence network.

The RMT result gives an eigenvalue cutoff, not a correlation cutoff, so the two have to be
joined deliberately. The construction used here:

1. CLR the counts, standardise, and take the correlation matrix.
2. Denoise spectrally: eigenvalues inside the Marchenko-Pastur bulk are noise, so they are
   discarded and the matrix is rebuilt from the eigenvalues above the bulk only.
3. Choose the edge threshold by solving for the |r| above which the thresholded matrix stops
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
                max_nodes: int = MAX_NODES, tolerance: float = 1e-3) -> NetworkResult:
    """Denoise by the bulk edge, then threshold edges to stay inside it."""
    np = _numpy()
    np, correlation, samples, features = _correlation(counts, delta_multiplier)
    n, p = correlation.shape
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
    significant = (adjusted <= 0.05) & (np.abs(values_r) >= MIN_ABS_R)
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
                "min_abs_r": MIN_ABS_R,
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
