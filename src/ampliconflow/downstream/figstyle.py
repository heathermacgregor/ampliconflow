"""The house figure style, as plain SVG.

The figures this project ships have a shape: black ink on a white page, IBM Plex Sans at four
sizes, a title centred over the plotting area rather than over the canvas, a full box around
the panel, the key outside the panel with a heading, and statistics printed at a readable size
with a white halo so they survive crossing a line.

None of that needs a plotting library, and a release that cannot render its own figures is not
self-contained. This module holds the style tokens and the primitives the figure modules build
from: text with a halo, a panel box, a centred title, and a key that wraps into columns.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field

# A qualitative palette in the family used across the figure set: distinguishable in greyscale,
# no pair so close that two groups read as one.
PALETTE = (
    "#4c8c7d", "#c0392b", "#33586b", "#b8860b", "#7d3c98", "#2e8b57",
    "#a0522d", "#2f4f6f", "#8b4513", "#556b2f", "#6a5acd", "#8f6f4e",
)

HALO_OFFSETS = ((-1, 0), (1, 0), (0, -1), (0, 1), (-1, -1), (-1, 1), (1, -1), (1, 1))


def colour_for(name: str, order) -> str:
    order = list(order)
    index = order.index(name) if name in order else abs(hash(name))
    return PALETTE[index % len(PALETTE)]


@dataclass
class Style:
    ink: str = "#000000"
    paper: str = "#ffffff"
    family: str = "IBM Plex Sans, Helvetica, Arial, sans-serif"
    title_size: int = 23
    label_size: int = 18
    tick_size: int = 16
    note_size: int = 15
    scale: float = 1.25
    transparency: str = "none"    # none | all | background
    margin_left: int = 82
    margin_right: int = 34
    margin_top: int = 70
    margin_bottom: int = 78

    @property
    def title(self) -> float:
        return self.title_size * self.scale

    @property
    def label(self) -> float:
        return self.label_size * self.scale

    @property
    def tick(self) -> float:
        return self.tick_size * self.scale

    @property
    def note(self) -> float:
        return self.note_size * self.scale

    @property
    def paper_fill(self) -> str:
        return "none" if self.transparency in ("all", "background") else self.paper

    @property
    def panel_fill(self) -> str:
        return "none" if self.transparency == "all" else self.paper


def escape(text: str) -> str:
    return (str(text).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))


def open_svg(width: float, height: float, style: Style, label: str) -> list[str]:
    return [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width:.0f}" height="{height:.0f}" '
        f'viewBox="0 0 {width:.0f} {height:.0f}" role="img" aria-label="{escape(label)}">',
        f'<rect width="{width:.0f}" height="{height:.0f}" fill="{style.paper_fill}"/>',
    ]


def text(x: float, y: float, value: str, *, size: float, style: Style, anchor: str = "start",
         weight: str = "normal", colour: str | None = None, halo: bool = False,
         rotate: float | None = None) -> list[str]:
    """A text element, optionally with the white halo the house style uses over marks."""
    colour = colour or style.ink
    transform = ""
    if rotate is not None:
        transform = f' transform="rotate({rotate} {x:.1f} {y:.1f})"'
    parts = []
    if halo:
        for dx, dy in HALO_OFFSETS:
            parts.append(
                f'<text x="{x + dx:.1f}" y="{y + dy:.1f}" font-family="{style.family}" '
                f'font-size="{size:.1f}" fill="#ffffff" text-anchor="{anchor}"{transform}>'
                f'{escape(value)}</text>')
    parts.append(
        f'<text x="{x:.1f}" y="{y:.1f}" font-family="{style.family}" font-size="{size:.1f}" '
        f'fill="{colour}" text-anchor="{anchor}" font-weight="{weight}"{transform}>'
        f'{escape(value)}</text>')
    return parts


def panel(x: float, y: float, width: float, height: float, style: Style) -> list[str]:
    """The plotting area: a filled rectangle with a full black outline."""
    return [f'<rect x="{x:.1f}" y="{y:.1f}" width="{width:.1f}" height="{height:.1f}" '
            f'fill="{style.panel_fill}" stroke="{style.ink}" stroke-width="1.2"/>']


def wrap(text_value: str, width: float, size: float) -> list[str]:
    """Greedy word wrap at a measured width, so a title never overruns its panel."""
    max_chars = max(8, int(width / (0.52 * size)))
    words, lines, current = str(text_value).split(), [], ""
    for word in words:
        candidate = (current + " " + word).strip()
        if len(candidate) <= max_chars or not current:
            current = candidate
        else:
            lines.append(current)
            current = word
    if current:
        lines.append(current)
    return lines


def title(lines: list[str], *, centre_x: float, top: float, size: float, style: Style) -> list[str]:
    """Title lines centred over the panel, stacked upwards from the panel top."""
    parts = []
    for index, line in enumerate(reversed(lines)):
        y = top - 12 - index * size * 1.25
        parts += text(centre_x, y, line, size=size, style=style, anchor="middle", weight="bold")
    return parts


@dataclass
class KeyLayout:
    rows: int
    columns: int
    column_width: float
    width: float
    height: float


def key_layout(entries, *, style: Style, height: float, rows: int | None = None,
               column_width: float | None = None) -> KeyLayout:
    """Work out the key's columns before drawing, so the canvas can be wide enough.

    The key sits beside the panel and wraps down the available height. Measuring first is the
    only way the canvas can be sized to fit it; a key that runs off the page is not a key.
    """
    entries = list(entries)
    row_height = style.note * 1.85
    rows = rows or max(3, int(height // row_height))
    columns = max(1, math.ceil(len(entries) / rows))
    column_width = column_width or (max((len(str(name)) for name in entries), default=6)
                                    * 0.58 * style.note + 34)
    return KeyLayout(rows=rows, columns=columns, column_width=column_width,
                     width=columns * column_width,
                     height=rows * row_height)


def key(entries, *, x: float, top: float, style: Style, heading: str | None = None,
        rows: int | None = None, column_width: float | None = None,
        height: float = 380) -> list[str]:
    """The key, outside the panel, with a heading and wrapping into columns.

    A reader should never have to guess which colour is which group, and a key that runs off
    the page is the same as no key. Entries are spaced by row height and start a new column
    when the rows run out.
    """
    entries = list(entries)
    row_height = style.note * 1.85
    layout = key_layout(entries, style=style, height=height, rows=rows,
                        column_width=column_width)
    parts = []
    y = top + style.note
    if heading:
        parts += text(x, y, heading, size=style.note, style=style, weight="bold")
        y += row_height
    for index, name in enumerate(entries):
        column, row = divmod(index, layout.rows)
        left = x + column * layout.column_width
        baseline = y + row * row_height
        parts.append(f'<circle cx="{left + 5:.1f}" cy="{baseline - style.note * 0.32:.1f}" '
                     f'r="{style.note * 0.28:.1f}" fill="{colour_for(str(name), entries)}"/>')
        parts += text(left + style.note * 0.95, baseline, str(name), size=style.note, style=style)
    return parts


@dataclass
class Canvas:
    """Collects figure parts and serialises them once."""

    width: float
    height: float
    style: Style = field(default_factory=Style)
    label: str = "figure"
    parts: list = field(default_factory=list)

    def add(self, lines) -> Canvas:
        self.parts.extend(lines)
        return self

    def document(self) -> str:
        return "\n".join(open_svg(self.width, self.height, self.style, self.label)
                         + self.parts + ["</svg>"])
