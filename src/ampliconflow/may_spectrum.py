"""Eigenvalues in the complex plane, with the circular law boundary.

The circular law applies to **non-symmetric** matrices. A correlation matrix is symmetric, so
its eigenvalues are real and live on the line, which is why the Marchenko-Pastur figure and
this one answer different questions:

- Marchenko-Pastur: the spectrum of a symmetric covariance/correlation matrix, on the real
  axis, bulk = noise.
- Circular law: the spectrum of a random matrix with independent entries, in the complex
  plane, disc = noise. This is May's stability analysis: a community matrix whose rightmost
  eigenvalue has a positive real part is unstable, and the boundary is the circle of radius
  gamma = sigma * sqrt(n * C), where sigma is the interaction strength and C the connectance.

The critical eigenvalue the stability question turns on is the rightmost one in the complex
plane, not a fixed -1. A diagonal of -1 is self-regulation; the system is stable when the
disc stays left of the imaginary axis, that is when d > gamma. With weak self-regulation the
-1 eigenvalue can itself be the rightmost point, which is where the folklore "-1 is the
critical eigenvalue" comes from, but it is a special case and the code reports the actual
rightmost eigenvalue rather than assuming it.
"""

from __future__ import annotations

import cmath
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence


def _numpy():
    try:
        import numpy as np
    except ModuleNotFoundError as error:  # pragma: no cover
        raise RuntimeError("complex spectra need numpy") from error
    return np


@dataclass
class StabilityResult:
    status: str
    reason: str = ""
    values: dict[str, Any] = field(default_factory=dict)
    params: dict[str, Any] = field(default_factory=dict)

    def as_dict(self) -> dict[str, Any]:
        return {"status": self.status, "reason": self.reason, "values": self.values,
                "params": self.params}


def circular_law_radius(n: int, sigma: float, connectance: float = 1.0) -> float:
    """gamma = sigma * sqrt(n * C): the radius containing almost all eigenvalues."""
    return sigma * math.sqrt(max(n, 1) * max(connectance, 0.0))


def random_community_matrix(n: int, *, sigma: float = 1.0, connectance: float = 0.3,
                            self_regulation: float = -1.0, seed: int = 1):
    """A May-style random community matrix: sparse signed interactions, negative diagonal."""
    np = _numpy()
    generator = np.random.default_rng(seed)
    matrix = generator.normal(0.0, sigma, size=(n, n))
    mask = generator.random(size=(n, n)) < connectance
    np.fill_diagonal(mask, False)
    matrix = np.where(mask, matrix, 0.0)
    # Interaction strengths are rescaled so sigma means the same thing at any connectance.
    if connectance > 0:
        matrix = matrix / math.sqrt(connectance)
    np.fill_diagonal(matrix, self_regulation)
    return matrix


def spectrum(matrix) -> StabilityResult:
    """Eigenvalues, the circular-law radius implied by the entries, and the stability verdict."""
    np = _numpy()
    values = np.linalg.eigvals(np.asarray(matrix, dtype=float))
    n = values.size
    off = np.asarray(matrix, dtype=float).copy()
    np.fill_diagonal(off, 0.0)
    present = off[off != 0]
    connectance = present.size / max(n * (n - 1), 1)
    sigma = float(present.std()) if present.size else 0.0
    radius = circular_law_radius(n, sigma, connectance) * math.sqrt(connectance) if connectance else 0.0
    # For a matrix scaled by 1/sqrt(C), the effective radius is sigma * sqrt(n * C); the
    # entry standard deviation already carries the scaling, so use it directly.
    radius = sigma * math.sqrt(n * connectance)
    rightmost = float(values.real.max())
    return StabilityResult(
        "ok",
        values={
            "eigenvalues": [[round(float(v.real), 6), round(float(v.imag), 6)] for v in values],
            "radius": round(float(radius), 4),
            "rightmost_real": round(rightmost, 4),
            "stable": bool(rightmost < 0),
            "margin": round(-rightmost, 4),
            "max_imaginary": round(float(np.abs(values.imag).max()), 4),
            "n": int(n),
            "sigma": round(float(sigma), 4),
            "connectance": round(float(connectance), 4),
        },
        params={"theory": "circular law, May stability", "radius": "sigma*sqrt(n*C)"},
    )


def plot_complex_spectrum(result: StabilityResult, path: str | Path, *, width: int = 760,
                          height: int = 760) -> Path:
    """Scatter of eigenvalues in the complex plane with the circular-law boundary."""
    values = result.values
    points = values["eigenvalues"]
    radius = values["radius"]
    rightmost = values["rightmost_real"]
    extent_real = max(abs(p[0]) for p in points + [[radius, 0], [-radius, 0]]) * 1.1 or 1.0
    extent_imag = max(abs(p[1]) for p in points + [[0, radius], [0, -radius]]) * 1.1 or 1.0
    extent = max(extent_real, extent_imag)

    left, right, top, bottom = 60, 30, 50, 60
    plot_w = width - left - right
    plot_h = height - top - bottom
    scale = min(plot_w, plot_h) / (2 * extent)
    cx, cy = left + plot_w / 2, top + plot_h / 2

    def screen(real: float, imag: float) -> tuple[float, float]:
        return cx + real * scale, cy - imag * scale

    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="DejaVu Sans, Helvetica, Arial, sans-serif">',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="{left}" y="26" font-size="15" font-weight="600" fill="#1d2b32">'
        "Eigenvalues in the complex plane, with the circular-law boundary</text>",
        f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{radius * scale:.1f}" fill="#eef2f6" '
        'stroke="#c0392b" stroke-width="2" stroke-dasharray="7 5"/>',
    ]
    # Axes.
    parts.append(f'<line x1="{left}" y1="{cy:.1f}" x2="{left + plot_w}" y2="{cy:.1f}" '
                 'stroke="#999" stroke-width="1"/>')
    parts.append(f'<line x1="{cx:.1f}" y1="{top}" x2="{cx:.1f}" y2="{top + plot_h}" '
                 'stroke="#999" stroke-width="1"/>')
    # Eigenvalues.
    for real, imag in points:
        x, y = screen(real, imag)
        outside = math.hypot(real, imag) > radius * 1.02
        colour = "#1f6f5c" if outside else "#33586b"
        radius_point = 3.4 if outside else 2.2
        parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{radius_point}" fill="{colour}" '
                     f'fill-opacity="{0.95 if outside else 0.7}"/>')
    # Rightmost eigenvalue marker.
    rightmost_point = max(points, key=lambda p: p[0])
    x, y = screen(rightmost_point[0], rightmost_point[1])
    parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="6" fill="none" stroke="#8e44ad" '
                 'stroke-width="2"/>')
    parts.append(f'<text x="{x + 9:.1f}" y="{y - 8:.1f}" font-size="10" fill="#8e44ad">'
                 f"rightmost {rightmost:.2f}</text>")
    annotation = [
        f"n = {values['n']}",
        f"sigma = {values['sigma']:.3f}",
        f"C = {values['connectance']:.3f}",
        f"gamma = {radius:.2f}",
        f"rightmost real = {rightmost:.2f}",
        f"{'stable' if values['stable'] else 'UNSTABLE'} (margin {values['margin']:.2f})",
    ]
    for index, line in enumerate(annotation):
        parts.append(f'<text x="{left + plot_w - 190}" y="{top + 18 + index * 15}" '
                     f'font-size="11" fill="#1d2b32">{line}</text>')
    parts.append(f'<text x="{left + plot_w / 2}" y="{height - 22}" font-size="11" '
                 'text-anchor="middle" fill="#333">Re(lambda)</text>')
    parts.append(f'<text x="20" y="{top + plot_h / 2}" font-size="11" fill="#333" '
                 f'transform="rotate(-90 20 {top + plot_h / 2})">Im(lambda)</text>')
    parts.append("</svg>")
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("\n".join(parts), encoding="utf-8")
    return target


def _self_test() -> None:
    """A random matrix must fill the circle, and a strong diagonal must stabilise it."""
    np = _numpy()
    weak = spectrum(random_community_matrix(200, sigma=1.0, connectance=0.3,
                                            self_regulation=-1.0, seed=2))
    assert weak.values["radius"] > 0
    inside = sum(1 for real, imag in weak.values["eigenvalues"]
                 if math.hypot(real, imag) <= weak.values["radius"] * 1.1)
    assert inside / len(weak.values["eigenvalues"]) > 0.95, (inside, len(weak.values["eigenvalues"]))
    print("circular law ok", weak.values["radius"], inside)

    stable = spectrum(random_community_matrix(200, sigma=1.0, connectance=0.3,
                                              self_regulation=-40.0, seed=2))
    assert stable.values["stable"], stable.values["rightmost_real"]
    unstable = spectrum(random_community_matrix(200, sigma=4.0, connectance=1.0,
                                                self_regulation=-1.0, seed=2))
    assert not unstable.values["stable"], unstable.values["rightmost_real"]
    print("stability ok", stable.values["rightmost_real"], unstable.values["rightmost_real"])
    print("complex spectrum self-test passed")


if __name__ == "__main__":
    _self_test()
