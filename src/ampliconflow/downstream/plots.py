"""The figure set, drawn as SVG in the house style.

These are the panels the analysis produces, built from `figstyle` primitives so a release can
render its own figures without a plotting stack. The style rules are the ones the figure set
has followed since the beginning: black ink, a full panel box, a title centred over the plot
area, the key outside with a heading, and every statistic readable without a caption.
"""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from .figstyle import Canvas, Style, colour_for, key, key_layout, panel, text, title, wrap

METRIC_AXIS = {
    "observed": "Observed features",
    "shannon": "Shannon diversity",
    "inverse_simpson": "Inverse Simpson",
    "pielou": "Pielou evenness",
    "chao1": "Chao1 richness",
    "faith_pd": "Faith PD",
}

__all__ = ["alpha_panel", "pcoa_panel", "composition_panel", "rarefaction_panel",
           "effect_panel", "histogram_panel", "bars_panel", "write_panels"]


def _kde(values: np.ndarray, *, points: int = 128, bandwidth: float | None = None):
    values = np.asarray(values, dtype=float)
    if values.size < 2:
        return np.array([]), np.array([])
    spread = values.std(ddof=1)
    if spread == 0:
        return np.array([]), np.array([])
    bandwidth = bandwidth or 1.06 * spread * values.size ** (-1 / 5)
    grid = np.linspace(values.min() - 2 * bandwidth, values.max() + 2 * bandwidth, points)
    density = np.exp(-0.5 * ((grid[:, None] - values[None, :]) / bandwidth) ** 2).sum(axis=1)
    return grid, density / (density.max() or 1.0)


def _axis(style: Style, *, left: float, top: float, width: float, height: float,
          ticks: list[tuple[float, str]], axis: str = "x", tick_size: float | None = None,
          rotate: float | None = None) -> list[str]:
    parts = []
    size = tick_size or style.tick
    for position, label in ticks:
        if axis == "x":
            parts += text(position, top + height + size * 1.5, label, size=size, style=style,
                          anchor="middle", rotate=rotate)
        else:
            parts += text(left - 8, position + size * 0.35, label, size=size, style=style,
                          anchor="end")
    return parts


def alpha_panel(groups: dict, metric: str, *, style: Style | None = None,
                mode: str = "violin", depth_note: str | None = None,
                title_text: str | None = None) -> str:
    """Distribution per level, as a violin with a white box, or as jittered points."""
    style = style or Style()
    levels = list(groups)
    values = {level: np.asarray(groups[level], dtype=float) for level in levels}
    floor = float(min(value.min() for value in values.values()))
    ceiling = float(max(value.max() for value in values.values()))
    span = (ceiling - floor) or 1.0
    axis_bottom = floor - 0.10 * span
    axis_top = ceiling + 0.22 * span

    panel_width = max(340, 140 * len(levels))
    panel_height = 420
    left = style.margin_left
    heading = wrap(title_text or f"{metric} by group", panel_width, style.title)
    top = style.margin_top + 18 + (len(heading) - 1) * style.title * 1.25
    legend = key_layout(levels, style=style, height=panel_height)
    canvas = Canvas(left + panel_width + 26 + legend.width + style.margin_right,
                    top + panel_height + style.margin_bottom, style,
                    label=title_text or metric)

    def to_y(value: float) -> float:
        return top + panel_height * (1 - (value - axis_bottom) / (axis_top - axis_bottom))

    canvas.add(title(heading, centre_x=left + panel_width / 2, top=top, size=style.title,
                     style=style))
    canvas.add(panel(left, top, panel_width, panel_height, style))
    ticks = [(left + panel_width * (index + 0.5) / len(levels), level) for index, level in
             enumerate(levels)]
    canvas.add(_axis(style, left=left, top=top, width=panel_width, height=panel_height,
                     ticks=ticks, axis="x",
                     rotate=-35 if any(len(level) > 10 for level in levels) else None))
    canvas.add(text(left - style.label * 2.1, top + panel_height / 2,
                    METRIC_AXIS.get(metric, metric.replace("_", " ").capitalize()),
                    size=style.label, style=style, anchor="middle", rotate=-90))
    value_ticks = np.linspace(floor, ceiling, 4)
    canvas.add(_axis(style, left=left, top=top, width=panel_width, height=panel_height,
                     ticks=[(to_y(value), f"{value:.2f}") for value in value_ticks], axis="y"))

    for index, level in enumerate(levels):
        colour = colour_for(level, levels)
        centre = left + panel_width * (index + 0.5) / len(levels)
        data = values[level]
        if mode == "violin":
            grid, density = _kde(data)
            if grid.size:
                half = panel_width / len(levels) * 0.34
                points = " ".join(
                    f"{centre + half * d:.1f},{to_y(g):.1f}"
                    for g, d in zip(grid, density, strict=True))
                left_side = " ".join(
                    f"{centre - half * d:.1f},{to_y(g):.1f}"
                    for g, d in zip(grid[::-1], density[::-1], strict=True))
                canvas.add([f'<polygon points="{left_side} {points}" fill="{colour}" '
                            f'fill-opacity="0.42" stroke="{colour}" stroke-width="1.2"/>'])
            q1, median, q3 = np.percentile(data, [25, 50, 75])
            box_half = panel_width / len(levels) * 0.09
            canvas.add([f'<rect x="{centre - box_half:.1f}" y="{to_y(q3):.1f}" '
                        f'width="{2 * box_half:.1f}" height="{to_y(q1) - to_y(q3):.1f}" '
                        f'fill="#ffffff" stroke="{style.ink}" stroke-width="1.1"/>',
                        f'<line x1="{centre - box_half:.1f}" y1="{to_y(median):.1f}" '
                        f'x2="{centre + box_half:.1f}" y2="{to_y(median):.1f}" '
                        f'stroke="{style.ink}" stroke-width="2.2"/>'])
        else:
            jitter = np.random.default_rng(11).normal(0, 0.055, data.size) + centre
            for x, value in zip(jitter, data, strict=True):
                canvas.add([f'<circle cx="{x:.1f}" cy="{to_y(value):.1f}" r="2.6" '
                            f'fill="{colour}" fill-opacity="0.85"/>'])
            q1, median, q3 = np.percentile(data, [25, 50, 75])
            box_half = panel_width / len(levels) * 0.09
            canvas.add([f'<rect x="{centre - box_half:.1f}" y="{to_y(q3):.1f}" '
                        f'width="{2 * box_half:.1f}" height="{to_y(q1) - to_y(q3):.1f}" '
                        f'fill="#ffffff" fill-opacity="0.85" stroke="{style.ink}" '
                        f'stroke-width="1.1"/>'])

    canvas.add(key(levels, x=left + panel_width + 26, top=top, style=style, heading="Group",
                   rows=legend.rows))
    if depth_note:
        canvas.add(text(left, top + panel_height + style.margin_bottom - 12, depth_note,
                        size=style.note, style=style))
    return canvas.document()


def pcoa_panel(coordinates: np.ndarray, labels, *, explained=None, style: Style | None = None,
               title_text: str | None = None, ellipses: bool = True,
               axis_note: bool = True) -> str:
    """A square PCoA panel: equal scales, full box, key outside.

    The panel is square and the axes share a scale, because a PCoA drawn in a rectangle
    misleads the eye about the distances it is showing.
    """
    style = style or Style()
    labels = list(labels)
    levels = sorted(set(labels))
    points = np.asarray(coordinates, dtype=float)
    span = float(np.abs(points).max()) or 1.0
    extent = span * 1.12
    size = 700
    left = style.margin_left
    heading = wrap(title_text or "PCoA", size, style.title)
    top = style.margin_top + 18 + (len(heading) - 1) * style.title * 1.25
    legend = key_layout(levels, style=style, height=size)
    canvas = Canvas(left + size + 26 + legend.width + style.margin_right,
                    top + size + style.margin_bottom, style, label=title_text or "PCoA")
    canvas.add(title(heading, centre_x=left + size / 2, top=top, size=style.title, style=style))
    canvas.add(panel(left, top, size, size, style))

    def project(value: float) -> float:
        return left + size * (value + extent) / (2 * extent)

    def project_y(value: float) -> float:
        return top + size * (1 - (value + extent) / (2 * extent))

    for level in levels:
        mask = np.asarray([label == level for label in labels])
        colour = colour_for(level, levels)
        for x, y in points[mask]:
            canvas.add([f'<circle cx="{project(x):.1f}" cy="{project_y(y):.1f}" r="4.2" '
                        f'fill="{colour}" fill-opacity="0.9"/>'])
        if ellipses and mask.sum() >= 3:
            block = points[mask]
            centre = block.mean(axis=0)
            covariance = np.cov(block.T)
            values, vectors = np.linalg.eigh(covariance)
            values = np.clip(values, 0, None)
            radius = math.sqrt(-2 * math.log(0.05))
            angles = np.linspace(0, 2 * math.pi, 80)
            circle = np.vstack([np.cos(angles), np.sin(angles)])
            boundary = (vectors @ (np.sqrt(values)[:, None] * radius * circle)).T + centre
            path = " ".join(f"{project(x):.1f},{project_y(y):.1f}" for x, y in boundary)
            canvas.add([f'<polyline points="{path} {project(boundary[0][0]):.1f},'
                        f'{project_y(boundary[0][1]):.1f}" fill="none" stroke="{colour}" '
                        f'stroke-width="1.4"/>'])

    axis_one = "PCoA1" + (f" ({explained[0]:.1%})" if explained is not None else "")
    axis_two = "PCoA2" + (f" ({explained[1]:.1%})" if explained is not None and len(explained) > 1
                          else "")
    canvas.add(text(left + size / 2, top + size + style.label * 1.9, axis_one,
                    size=style.label, style=style, anchor="middle"))
    canvas.add(text(left - style.label * 1.6, top + size / 2, axis_two, size=style.label,
                    style=style, anchor="middle", rotate=-90))
    canvas.add(key(levels, x=left + size + 26, top=top, style=style, heading="Group",
                   rows=legend.rows))
    if axis_note and explained is not None and sum(explained[:2]) < 0.25:
        note = (f"PCoA1 and PCoA2 together explain {sum(explained[:2]):.0%} of the variance; "
                f"the plot shows a minority of it")
        canvas.add(text(left, top + size + style.label * 1.9 + style.note * 1.6, note,
                        size=style.note, style=style))
    return canvas.document()


def composition_panel(compositions: dict, order, *, samples=None, style: Style | None = None,
                      title_text: str | None = None) -> str:
    """Stacked relative abundance, one bar per sample, every bar summing to one."""
    style = style or Style()
    order = list(order)
    names = list(samples) if samples is not None else list(compositions)
    slot = max(3.0, min(16.0, 1400.0 / max(len(names), 1)))
    panel_width = max(360.0, slot * len(names))
    panel_height = 420
    left = style.margin_left
    heading = wrap(title_text or "Community composition", panel_width, style.title)
    top = style.margin_top + 18 + (len(heading) - 1) * style.title * 1.25
    legend = key_layout(order, style=style, height=panel_height,
                        column_width=max(190.0, max((len(n) for n in order), default=6)
                                         * 0.58 * style.note + 34))
    canvas = Canvas(left + panel_width + 26 + legend.width + style.margin_right,
                    top + panel_height + style.margin_bottom, style,
                    label=title_text or "composition")
    canvas.add(title(heading, centre_x=left + panel_width / 2, top=top, size=style.title,
                     style=style))
    canvas.add(panel(left, top, panel_width, panel_height, style))

    slot = panel_width / max(len(names), 1)
    for column, sample in enumerate(names):
        cursor = 0.0
        x = left + column * slot
        for name in order:
            value = float(compositions[sample].get(name, 0.0))
            if value <= 0:
                continue
            height = panel_height * value
            fill = "#b8b8b8" if name in ("Other", "Unassigned") else colour_for(name, order)
            canvas.add([f'<rect x="{x:.1f}" y="{top + panel_height - cursor - height:.1f}" '
                        f'width="{slot + 0.4:.1f}" height="{height + 0.4:.1f}" fill="{fill}"/>'])
            cursor += height

    for fraction in (0, 0.25, 0.5, 0.75, 1.0):
        y = top + panel_height * (1 - fraction)
        canvas.add(text(left - 8, y + style.tick * 0.35, f"{fraction:.0%}", size=style.tick,
                        style=style, anchor="end"))
    canvas.add(text(left - style.label * 1.9, top + panel_height / 2, "Relative abundance",
                    size=style.label, style=style, anchor="middle", rotate=-90))
    canvas.add(key(order, x=left + panel_width + 26, top=top, style=style, heading="Taxon",
                   rows=legend.rows, column_width=legend.column_width))
    return canvas.document()


def rarefaction_panel(curves: dict, depths, *, style: Style | None = None,
                      title_text: str | None = None) -> str:
    """Richness against depth, one line per sample, with the shallowest depth marked."""
    style = style or Style()
    names = list(curves)
    depths = list(depths)
    panel_width, panel_height = 620, 400
    left = style.margin_left
    ceiling = max(max(values) for values in curves.values()) or 1.0
    ceiling_depth = max(depths) or 1.0
    heading = wrap(title_text or "Rarefaction", panel_width, style.title)
    top = style.margin_top + 18 + (len(heading) - 1) * style.title * 1.25
    legend = key_layout(names, style=style, height=panel_height)
    canvas = Canvas(left + panel_width + 26 + legend.width + style.margin_right,
                    top + panel_height + style.margin_bottom, style,
                    label=title_text or "rarefaction")
    canvas.add(title(heading, centre_x=left + panel_width / 2, top=top, size=style.title,
                     style=style))
    canvas.add(panel(left, top, panel_width, panel_height, style))
    for name in names:
        points = " ".join(
            f"{left + panel_width * depth / ceiling_depth:.1f},"
            f"{top + panel_height * (1 - value / ceiling):.1f}"
            for depth, value in zip(depths, curves[name], strict=True))
        canvas.add([f'<polyline points="{points}" fill="none" '
                    f'stroke="{colour_for(name, names)}" stroke-width="1.4" '
                    f'stroke-opacity="0.75"/>'])
    canvas.add(text(left + panel_width / 2, top + panel_height + style.label * 1.9,
                    "Sequencing depth", size=style.label, style=style, anchor="middle"))
    canvas.add(text(left - style.label * 1.9, top + panel_height / 2, "Observed features",
                    size=style.label, style=style, anchor="middle", rotate=-90))
    canvas.add(key(names, x=left + panel_width + 26, top=top, style=style, heading="Sample",
                   rows=legend.rows))
    return canvas.document()


def write_panels(out_dir: str | Path, panels: dict) -> dict:
    """Write every panel as `.svg` and return the paths."""
    target = Path(out_dir)
    target.mkdir(parents=True, exist_ok=True)
    written = {}
    for name, document in panels.items():
        path = target / f"{name}.svg"
        path.write_text(document + "\n", encoding="utf-8")
        written[name] = path
    return written


def effect_panel(rows, metrics, *, style: Style | None = None,
                 title_text: str | None = None, note: str | None = None) -> str:
    """PERMANOVA effect sizes: one row per factor, one marker per metric.

    Anderson's thresholds are drawn because an R2 of 0.05 is a small effect however small the
    p value, and a reader comparing two significant rows needs the scale to say which matters.
    A hollow marker is a result that did not clear 0.05.
    """
    style = style or Style()
    metrics = list(metrics)
    rows = list(rows)
    row_height = 74
    panel_width = 620
    panel_height = max(160, row_height * len(rows))
    def label_text(row) -> str:
        return f"{row['factor']} (diagnostic)" if row.get("diagnostic") else str(row["factor"])

    label_width = max((len(label_text(row)) for row in rows), default=8) * 0.56 * style.tick
    left = style.margin_left + label_width
    heading = wrap(title_text or "PERMANOVA effect size by metric", panel_width, style.title)
    top = style.margin_top + 18 + (len(heading) - 1) * style.title * 1.25
    legend = key_layout(metrics, style=style, height=panel_height)
    canvas = Canvas(left + panel_width + 26 + legend.width + style.margin_right,
                    top + panel_height + style.margin_bottom + 54, style,
                    label=title_text or "effect size")

    canvas.add(title(heading, centre_x=left + panel_width / 2, top=top, size=style.title,
                     style=style))
    canvas.add(panel(left, top, panel_width, panel_height, style))
    ceiling = max([0.16] + [float(cell["r2"] or 0) for row in rows
                            for cell in row["metrics"].values()])
    ceiling = min(1.0, ceiling * 1.08)

    def to_x(value: float) -> float:
        return left + panel_width * value / ceiling

    for threshold, word in ((0.01, "small"), (0.06, "medium"), (0.14, "large")):
        x = to_x(threshold)
        canvas.add([f'<line x1="{x:.1f}" y1="{top:.1f}" x2="{x:.1f}" '
                    f'y2="{top + panel_height:.1f}" stroke="{style.ink}" stroke-width="0.8" '
                    f'stroke-dasharray="4 4" stroke-opacity="0.55"/>'])
        canvas.add(text(x, top + panel_height + style.note * 0.2, word, size=style.note,
                        style=style, anchor="middle"))
    for tick in np.linspace(0, ceiling, 4):
        canvas.add(text(to_x(tick), top + panel_height + style.tick * 1.8, f"{tick:.2f}",
                        size=style.tick, style=style, anchor="middle"))
    canvas.add(text(left + panel_width / 2, top + panel_height + style.label * 2.9,
                    "R² (share of dissimilarity explained)", size=style.label, style=style,
                    anchor="middle"))

    offsets = np.linspace(-0.26, 0.26, len(metrics))
    for row_index, row in enumerate(rows):
        centre = top + row_height * (row_index + 0.5)
        canvas.add(text(left - 12, centre + style.tick * 0.35, label_text(row),
                        size=style.tick, style=style, anchor="end",
                        colour="#666666" if row.get("diagnostic") else None))
        for offset, metric in zip(offsets, metrics, strict=True):
            cell = row["metrics"].get(metric) or {}
            value = float(cell.get("r2") or 0.0)
            p = cell.get("p")
            colour = colour_for(metric, metrics)
            y = centre + offset * row_height * 0.55
            if p is not None and p < 0.05:
                canvas.add([f'<circle cx="{to_x(value):.1f}" cy="{y:.1f}" r="6.4" '
                            f'fill="{colour}"/>'])
            else:
                canvas.add([f'<circle cx="{to_x(value):.1f}" cy="{y:.1f}" r="6.2" '
                            f'fill="none" stroke="{colour}" stroke-width="2"/>'])

    canvas.add(key(metrics, x=left + panel_width + 26, top=top, style=style, heading="Metric",
                   rows=legend.rows))
    canvas.add(text(left, top + panel_height + style.label * 2.9 + style.note * 2.4,
                    note or "hollow markers: p ≥ 0.05 after 199 permutations",
                    size=style.note, style=style))
    return canvas.document()


def histogram_panel(values, *, style: Style | None = None, title_text: str | None = None,
                    x_label: str = "value", bins: int = 24,
                    threshold: float | None = None,
                    threshold_label: str | None = None) -> str:
    """A distribution with an optional reference line, for the QC report."""
    style = style or Style()
    values = np.asarray([float(value) for value in values if value == value], dtype=float)
    panel_width, panel_height = 620, 360
    left = style.margin_left
    heading = wrap(title_text or "distribution", panel_width, style.title)
    top = style.margin_top + 18 + (len(heading) - 1) * style.title * 1.25
    canvas = Canvas(left + panel_width + style.margin_right,
                    top + panel_height + style.margin_bottom, style,
                    label=title_text or "distribution")
    canvas.add(title(heading, centre_x=left + panel_width / 2, top=top, size=style.title,
                     style=style))
    canvas.add(panel(left, top, panel_width, panel_height, style))
    if not values.size:
        canvas.add(text(left + panel_width / 2, top + panel_height / 2, "no values",
                        size=style.label, style=style, anchor="middle"))
        return canvas.document()
    counts, edges = np.histogram(values, bins=bins)
    ceiling = float(max(counts.max(), 1))
    width = panel_width / max(len(counts), 1)
    for index, count in enumerate(counts):
        height = panel_height * float(count) / ceiling
        canvas.add([f'<rect x="{left + index * width + 0.5:.1f}" '
                    f'y="{top + panel_height - height:.1f}" width="{max(width - 1.0, 0.6):.1f}" '
                    f'height="{height:.1f}" fill="#4c8c7d" fill-opacity="0.75"/>'])
    if threshold is not None and edges[0] <= threshold <= edges[-1]:
        x = left + panel_width * (threshold - edges[0]) / (edges[-1] - edges[0])
        canvas.add([f'<line x1="{x:.1f}" y1="{top:.1f}" x2="{x:.1f}" '
                    f'y2="{top + panel_height:.1f}" stroke="{style.ink}" stroke-width="1.2" '
                    f'stroke-dasharray="5 4"/>'])
        if threshold_label:
            canvas.add(text(x + 6, top + style.note * 1.2, threshold_label, size=style.note,
                            style=style))
    for index in range(5):
        x = left + panel_width * index / 4
        value = edges[0] + (edges[-1] - edges[0]) * index / 4
        canvas.add(text(x, top + panel_height + style.tick * 1.6, f"{value:,.0f}",
                        size=style.tick, style=style, anchor="middle"))
    canvas.add(text(left + panel_width / 2, top + panel_height + style.label * 2.6, x_label,
                    size=style.label, style=style, anchor="middle"))
    canvas.add(text(left - style.label * 1.9, top + panel_height / 2, "Samples",
                    size=style.label, style=style, anchor="middle", rotate=-90))
    return canvas.document()


def bars_panel(labels, values, *, style: Style | None = None, title_text: str | None = None,
               x_label: str = "value", threshold: float | None = None,
               highlight: set[str] | None = None) -> str:
    """Horizontal bars with a threshold, for candidate effect sizes."""
    style = style or Style()
    labels = [str(label) for label in labels]
    values = [float(value) for value in values]
    row_height = 34
    panel_height = max(120, row_height * len(labels))
    panel_width = 560
    label_width = max((len(label) for label in labels), default=8) * 0.56 * style.tick
    left = style.margin_left + label_width
    heading = wrap(title_text or "candidates", panel_width, style.title)
    top = style.margin_top + 18 + (len(heading) - 1) * style.title * 1.25
    canvas = Canvas(left + panel_width + style.margin_right,
                    top + panel_height + style.margin_bottom, style,
                    label=title_text or "candidates")
    canvas.add(title(heading, centre_x=left + panel_width / 2, top=top, size=style.title,
                     style=style))
    canvas.add(panel(left, top, panel_width, panel_height, style))
    ceiling = max([max(values), threshold or 0.0, 0.01]) * 1.1
    highlight = highlight or set()
    for index, (label, value) in enumerate(zip(labels, values, strict=True)):
        y = top + row_height * index + row_height * 0.15
        bar = panel_width * (value / ceiling)
        fill = "#c0392b" if label in highlight else "#4c8c7d"
        canvas.add([f'<rect x="{left:.1f}" y="{y:.1f}" width="{max(bar, 1):.1f}" '
                    f'height="{row_height * 0.7:.1f}" fill="{fill}" fill-opacity="0.8"/>'])
        canvas.add(text(left - 10, y + row_height * 0.5, label, size=style.tick, style=style,
                        anchor="end"))
    if threshold is not None:
        x = left + panel_width * threshold / ceiling
        canvas.add([f'<line x1="{x:.1f}" y1="{top:.1f}" x2="{x:.1f}" '
                    f'y2="{top + panel_height:.1f}" stroke="{style.ink}" stroke-width="1.2" '
                    f'stroke-dasharray="5 4"/>'])
    canvas.add(text(left + panel_width / 2, top + panel_height + style.label * 2.4, x_label,
                    size=style.label, style=style, anchor="middle"))
    return canvas.document()
