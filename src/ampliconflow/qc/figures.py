"""QC figures, written as SVG with no plotting dependency.

A figure is the fastest way for a person to see whether trimming did what the pipeline says
it did, and the release is meant to be readable by someone who was not here. But matplotlib
is not installed on either machine and would be a heavy dependency for two histograms, so the
figures are written directly as SVG: a few kilobytes of text, viewable in any browser, and
diffable.

The figure this module writes is the read-length distribution before and after trimming, with
the truncation length the pipeline chose marked on it. A tail cut short shows as a wall at the
mark; a run that lost most of its reads shows as a collapsed after-curve.
"""

from __future__ import annotations

from xml.sax.saxutils import escape

from .reads import ReadStats

WIDTH = 720
HEIGHT = 260
PAD_LEFT = 52
PAD_RIGHT = 16
PAD_TOP = 34
PAD_BOTTOM = 34
BACKGROUND = "#ffffff"
BEFORE = "#c8d4e8"
AFTER = "#2b5d8a"
MARK = "#b3402f"
INK = "#222222"
MUTED = "#666666"


def _curve(stats: ReadStats, *, width: float, height: float, maximum: float) -> str:
    """A step outline of the length distribution, as an SVG path."""
    if not stats.length_histogram or maximum <= 0:
        return ""
    total = sum(count for _, count in stats.length_histogram) or 1
    tallest = max(count for _, count in stats.length_histogram) or 1
    commands = [f"M 0 {height:.1f}"]
    for centre, count in stats.length_histogram:
        x = min(max(centre / maximum, 0.0), 1.0) * width
        y = height - (count / tallest) * height
        commands.append(f"L {x:.1f} {y:.1f}")
    commands.append(f"L {width:.1f} {height:.1f}")
    commands.append("Z")
    return " ".join(commands)


def trimming_svg(
    before: ReadStats,
    after: ReadStats,
    *,
    title: str,
    trunc_len: int | None = None,
    footer: str = "",
) -> str:
    """The read-length distribution before and after trimming, plus the truncation length.

    `before` is the run as downloaded, `after` is what the feature stages were handed. Both
    are drawn on the same axis so the change is visible rather than described.
    """
    width = WIDTH - PAD_LEFT - PAD_RIGHT
    height = HEIGHT - PAD_TOP - PAD_BOTTOM
    maximum = max(
        [centre for centre, _ in before.length_histogram]
        + [centre for centre, _ in after.length_histogram]
        + [0.0]
    )
    maximum = maximum * 1.05 or 1.0
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{WIDTH}" height="{HEIGHT}" '
        f'viewBox="0 0 {WIDTH} {HEIGHT}" role="img">',
        f'<rect width="{WIDTH}" height="{HEIGHT}" fill="{BACKGROUND}"/>',
        f'<text x="{PAD_LEFT}" y="20" font-family="system-ui,sans-serif" font-size="14" '
        f'fill="{INK}">{escape(title)}</text>',
        f'<g transform="translate({PAD_LEFT},{PAD_TOP})">',
    ]
    # the frame and the three y gridlines, so a reader can judge proportions
    for fraction in (0.0, 0.5, 1.0):
        y = height * (1 - fraction)
        parts.append(
            f'<line x1="0" y1="{y:.1f}" x2="{width}" y2="{y:.1f}" stroke="{MUTED}" '
            f'stroke-width="0.5" opacity="0.4"/>'
        )
    before_path = _curve(before, width=width, height=height, maximum=maximum)
    after_path = _curve(after, width=width, height=height, maximum=maximum)
    if before_path:
        parts.append(f'<path d="{before_path}" fill="{BEFORE}" opacity="0.85"/>')
    if after_path:
        parts.append(f'<path d="{after_path}" fill="{AFTER}" opacity="0.85"/>')
    if trunc_len:
        x = min(max(trunc_len / maximum, 0.0), 1.0) * width
        parts.append(
            f'<line x1="{x:.1f}" y1="0" x2="{x:.1f}" y2="{height}" stroke="{MARK}" '
            f'stroke-width="1.5" stroke-dasharray="5 3"/>'
        )
        parts.append(
            f'<text x="{x + 4:.1f}" y="12" font-family="system-ui,sans-serif" font-size="11" '
            f'fill="{MARK}">truncLen {trunc_len}</text>'
        )
    parts.append("</g>")
    labels = (
        f"before: {before.reads_examined} reads, median {before.length_median:.0f} bp"
        f" | after: {after.reads_examined} reads, median {after.length_median:.0f} bp"
    )
    parts.append(
        f'<text x="{PAD_LEFT}" y="{HEIGHT - 18}" font-family="system-ui,sans-serif" '
        f'font-size="11" fill="{INK}">{escape(labels)}</text>'
    )
    if footer:
        parts.append(
            f'<text x="{PAD_LEFT}" y="{HEIGHT - 4}" font-family="system-ui,sans-serif" '
            f'font-size="11" fill="{MUTED}">{escape(footer)}</text>'
        )
    parts.append(
        f'<text x="{WIDTH - PAD_RIGHT}" y="{HEIGHT - 4}" text-anchor="end" '
        f'font-family="system-ui,sans-serif" font-size="11" fill="{MUTED}">'
        f"read length (bp), each curve scaled to its own maximum</text>"
    )
    parts.append("</svg>")
    return "\n".join(parts)
