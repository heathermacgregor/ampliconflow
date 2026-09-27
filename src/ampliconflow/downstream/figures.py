"""The plotting set, from the legacy `visualization/plotting.py`.

The legacy drew a stacked bar, a metadata pairplot, a correlation heatmap and sample maps with
matplotlib and plotly. These are the same four figures as plain SVG strings, so a release stays
readable as files and the package needs no plotting stack. The coordinate plot has no basemap:
drawing one would mean fetching tiles, and a figure that silently depends on a network call is
worse than one that says it is a coordinate plot.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

PALETTE = (
    "#38bdf8",
    "#0ea5e9",
    "#0284c7",
    "#0369a1",
    "#075985",
    "#0c4a6e",
    "#475569",
    "#334155",
)


def _header(width: int, height: int, title: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" role="img" '
        f'aria-label="{title}">',
        f'<text x="{width / 2:.0f}" y="16" font-size="12" text-anchor="middle">{title}</text>',
    ]


def stacked_bar_svg(
    groups: dict[str, dict[str, float]],
    *,
    title: str = "composition",
    width: int = 640,
    height: int = 240,
    top: int = 8,
) -> dict[str, Any]:
    """One 100 per cent stacked bar per group, with an 'other' segment that closes the bar."""
    groups = {name: dict(values) for name, values in groups.items() if values}
    if not groups:
        return {"available": False, "reason": "no groups to draw"}
    taxa = sorted(
        {name for values in groups.values() for name in values},
        key=lambda name: -sum(values.get(name, 0.0) for values in groups.values()),
    )[:top]
    colours = {name: PALETTE[index % len(PALETTE)] for index, name in enumerate(taxa)}
    left, right, top_pad, bottom = 130, 16, 28, 30
    slot: float = (height - top_pad - bottom) / len(groups)
    parts = _header(width, height, title)
    for index, (group, values) in enumerate(groups.items()):
        total = float(sum(values.values())) or 1.0
        offset = left
        for name in taxa:
            share = values.get(name, 0.0) / total
            if share <= 0:
                continue
            bar = share * (width - left - right)
            parts.append(
                f'<rect x="{offset:.1f}" y="{top_pad + index * slot + 4:.1f}" width="{bar:.1f}" '
                f'height="{slot - 10:.1f}" fill="{colours[name]}"/>'
            )
            offset += bar
        remainder = max(0.0, 1.0 - sum(values.get(name, 0.0) for name in taxa) / total)
        if remainder > 0:
            parts.append(
                f'<rect x="{offset:.1f}" y="{top_pad + index * slot + 4:.1f}" '
                f'width="{remainder * (width - left - right):.1f}" height="{slot - 10:.1f}" fill="#1e293b"/>'  # noqa: E501 - one SVG markup string, split would hide the attribute order
            )
        parts.append(
            f'<text x="{left - 8}" y="{top_pad + index * slot + slot / 2:.0f}" font-size="9" '
            f'text-anchor="end" font-family="ui-monospace, monospace">{group}</text>'
        )
    parts.append("</svg>")
    return {"available": True, "svg": "\n".join(parts), "taxa": taxa, "colours": colours}


def correlation_heatmap_svg(
    matrix: Any, labels: list[str], *, title: str = "correlation", cell: int = 12
) -> dict[str, Any]:
    """A square heatmap of a correlation or distance matrix, darker where the value is larger."""
    import numpy as np  # noqa: PLC0415

    values = np.asarray(matrix, dtype=float)
    if values.ndim != 2 or values.shape[0] != values.shape[1]:
        return {"available": False, "reason": "expected a square matrix"}
    if values.shape[0] < 2:
        return {"available": False, "reason": "a heatmap needs at least two rows"}
    size = values.shape[0] * cell
    width = height = size + 90
    parts = _header(width, height, title)
    scale = float(np.nanmax(np.abs(values))) or 1.0
    for row in range(values.shape[0]):
        for column in range(values.shape[0]):
            strength = min(1.0, abs(values[row, column]) / scale)
            parts.append(
                f'<rect x="{60 + column * cell}" y="{24 + row * cell}" width="{cell}" height="{cell}" '  # noqa: E501 - one SVG markup string, split would hide the attribute order
                f'fill="rgba(56,189,248,{strength:.3f})"/>'
            )
    if len(labels) == values.shape[0] and values.shape[0] <= 40:
        for index, label in enumerate(labels):
            parts.append(
                f'<text x="{56}" y="{24 + index * cell + cell * 0.8}" font-size="6" text-anchor="end" '  # noqa: E501 - one SVG markup string, split would hide the attribute order
                f'transform="rotate(0 56 {24 + index * cell})">{label}</text>'
            )
    parts.append("</svg>")
    return {"available": True, "svg": "\n".join(parts), "size": int(values.shape[0])}


def pairplot_svg(
    variables: dict[str, list[float]],
    *,
    title: str = "metadata pairplot",
    panel: int = 120,
    max_variables: int = 4,
) -> dict[str, Any]:
    """Scatter panels for every pair of metadata variables, which the legacy drew for a screen."""
    names = [name for name, values in variables.items() if len(values) > 1][:max_variables]
    if len(names) < 2:
        return {"available": False, "reason": "a pairplot needs at least two variables with values"}
    width = panel * (len(names) - 1) + 80
    height = panel * (len(names) - 1) + 60
    parts = _header(width, height, title)
    panels = 0
    for row in range(1, len(names)):
        y_name = names[row]
        for column in range(row):
            x_name = names[column]
            xs = [float(value) for value in variables[x_name]]
            ys = [float(value) for value in variables[y_name]]
            count = min(len(xs), len(ys))
            if count < 2:
                continue
            x_min, x_max = min(xs[:count]), max(xs[:count])
            y_min, y_max = min(ys[:count]), max(ys[:count])
            span_x = (x_max - x_min) or 1.0
            span_y = (y_max - y_min) or 1.0
            x0 = 60 + column * panel
            y0 = 30 + (row - 1) * panel
            for index in range(count):
                px = x0 + (xs[index] - x_min) / span_x * panel * 0.9
                py = y0 + panel * 0.9 - (ys[index] - y_min) / span_y * panel * 0.9
                parts.append(
                    f'<circle cx="{px:.1f}" cy="{py:.1f}" r="2.4" fill="#38bdf8" opacity="0.8"/>'
                )
            parts.append(
                f'<rect x="{x0}" y="{y0}" width="{panel * 0.9:.0f}" height="{panel * 0.9:.0f}" '
                f'fill="none" stroke="#334155"/>'
            )
            parts.append(
                f'<text x="{x0 + panel * 0.45:.0f}" y="{y0 + panel * 0.9 + 12:.0f}" font-size="8" '
                f'text-anchor="middle">{x_name}</text>'
            )
            parts.append(
                f'<text x="{x0 - 6}" y="{y0 + panel * 0.45:.0f}" font-size="8" text-anchor="end" '
                f'transform="rotate(-90 {x0 - 6} {y0 + panel * 0.45:.0f})">{y_name}</text>'
            )
            panels += 1
    parts.append("</svg>")
    return {"available": True, "svg": "\n".join(parts), "variables": names, "panels": panels}


def coordinate_plot_svg(
    latitude: Any,
    longitude: Any,
    values: Any | None = None,
    *,
    title: str = "sample coordinates",
    width: int = 640,
    height: int = 380,
) -> dict[str, Any]:
    """Sample positions in degrees, coloured by a value. No basemap, and it says so."""
    import numpy as np  # noqa: PLC0415

    lat = np.asarray(latitude, dtype=float)
    lon = np.asarray(longitude, dtype=float)
    if lat.size != lon.size or lat.size < 2:
        return {"available": False, "reason": "one latitude and longitude per sample is required"}
    if np.isnan(lat).any() or np.isnan(lon).any():
        return {"available": False, "reason": "some samples have no coordinates"}
    trait = None if values is None else np.asarray(values, dtype=float)
    if trait is not None and trait.size != lat.size:
        return {"available": False, "reason": "one value per sample is required"}
    left, right, top_pad, bottom = 56, 16, 30, 40
    span_lon = (lon.max() - lon.min()) or 1.0
    span_lat = (lat.max() - lat.min()) or 1.0
    parts = _header(width, height, title)
    parts.append(
        f'<rect x="{left}" y="{top_pad}" width="{width - left - right}" height="{height - top_pad - bottom}" '  # noqa: E501 - one SVG markup string, split would hide the attribute order
        f'fill="none" stroke="#334155"/>'
    )
    scale = None if trait is None else (float(np.nanmax(np.abs(trait))) or 1.0)
    for index in range(lat.size):
        px = left + (lon[index] - lon.min()) / span_lon * (width - left - right)
        py = top_pad + (lat.max() - lat[index]) / span_lat * (height - top_pad - bottom)
        if trait is None:
            parts.append(f'<circle cx="{px:.1f}" cy="{py:.1f}" r="3.5" fill="#38bdf8"/>')
        else:
            strength = min(1.0, abs(trait[index]) / scale)
            parts.append(
                f'<circle cx="{px:.1f}" cy="{py:.1f}" r="4.2" fill="rgba(56,189,248,{strength:.2f})" '  # noqa: E501 - one SVG markup string, split would hide the attribute order
                f'stroke="#0f172a" stroke-width="1"/>'
            )
    parts.append(
        f'<text x="{left - 6}" y="{top_pad + 10}" font-size="9" text-anchor="end">'
        f"{lat.max():.2f} N</text>"
    )
    parts.append(
        f'<text x="{left - 6}" y="{height - bottom}" font-size="9" text-anchor="end">'
        f"{lat.min():.2f} N</text>"
    )
    parts.append(
        f'<text x="{left}" y="{height - bottom + 16}" font-size="9">{lon.min():.2f} E</text>'
    )
    parts.append(
        f'<text x="{width - right}" y="{height - bottom + 16}" font-size="9" text-anchor="end">'
        f"{lon.max():.2f} E</text>"
    )
    parts.append(
        f'<text x="{width / 2:.0f}" y="{height - 4}" font-size="9" text-anchor="middle">'
        f"longitude, degrees (no basemap)</text>"
    )
    parts.append("</svg>")
    return {"available": True, "svg": "\n".join(parts), "points": int(lat.size)}


def write_figures(out_dir: str | Path, figures: dict[str, dict[str, Any]]) -> dict[str, Path]:
    """Save every figure that rendered, and report what was written."""
    target = Path(out_dir)
    target.mkdir(parents=True, exist_ok=True)
    written: dict[str, Path] = {}
    for name, figure in figures.items():
        if not figure.get("available"):
            continue
        path = target / f"{name}.svg"
        path.write_text(figure["svg"], encoding="utf-8")
        written[name] = path
    return written
