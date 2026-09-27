"""Assemble one HTML report, from the legacy `report/generate_report.py`.

The legacy wrote a report per study with a template; this writes a single self-contained page with
no external assets, so it opens offline and can be archived beside the release. It is the thing that
makes "the analysis ran" legible to a reader who is not going to open a dozen TSVs.
"""

from __future__ import annotations

import html
from pathlib import Path
from typing import Any

STYLE = """
body { background:#070b14; color:#e2e8f0; font:14px/1.5 -apple-system,Segoe UI,Roboto,sans-serif;
       margin:0 auto; max-width:60rem; padding:2rem; }
h1,h2 { font-weight:600; } h1 { font-size:1.6rem; } h2 { font-size:1.05rem; margin-top:2rem; }
.muted { color:#94a3b8; } code,.mono { font-family:ui-monospace,SFMono-Regular,Menlo,monospace; }
table { border-collapse:collapse; width:100%; margin-top:.5rem; }
th,td { text-align:left; padding:.35rem .5rem; border-bottom:1px solid #1e293b; font-size:.85rem; }
th { color:#94a3b8; font-weight:500; }
.card { border:1px solid #1e293b; border-radius:.5rem; padding:1rem; margin-top:.75rem; }
.grid { display:grid; gap:.75rem; grid-template-columns:repeat(auto-fit,minmax(12rem,1fr)); }
.value { font-size:1.25rem; } .label { color:#94a3b8; font-size:.75rem; text-transform:uppercase; }
"""


def _row(label: str, value: Any) -> str:
    return f"<tr><td>{html.escape(str(label))}</td><td class='mono'>{html.escape(str(value))}</td></tr>"  # noqa: E501 - one HTML fragment per line reads better than a split


def write_html_report(
    report: dict[str, Any],
    out_dir: str | Path,
    *,
    title: str | None = None,
    files: dict[str, Path] | None = None,
) -> Path:
    """Write `report.html` beside the analysis, and return its path."""
    target = Path(out_dir)
    target.mkdir(parents=True, exist_ok=True)
    name = title or str(report.get("study") or report.get("study_accession") or "analysis")
    parts: list[str] = [
        "<!doctype html>",
        f"<html lang='en'><head><meta charset='utf-8'><title>{html.escape(name)} report</title>",
        f"<style>{STYLE}</style></head><body>",
        f"<h1>{html.escape(name)}</h1>",
        "<p class='muted'>Downstream analysis. Every number here comes from the released tables.</p>",  # noqa: E501 - one HTML fragment per line reads better than a split
    ]

    headline = [
        ("Samples", report.get("samples")),
        ("Features", report.get("features")),
        ("Reads", report.get("reads")),
        ("Richness median", (report.get("richness") or {}).get("median")),
        ("Shannon median", report.get("shannon_median")),
    ]
    body = "".join(
        f"<div class='card'><div class='label'>{html.escape(str(label))}</div>"
        f"<div class='value mono'>{html.escape(str(value))}</div></div>"
        for label, value in headline
        if value is not None
    )
    if body:
        parts.append(f"<h2>Overview</h2><div class='grid'>{body}</div>")

    rarefaction = report.get("rarefaction") or {}
    if rarefaction:
        rows = "".join(
            _row(f"{depth} reads", f"median {value.get('median')} ({value.get('samples')} samples)")
            for depth, value in sorted(rarefaction.items(), key=lambda item: int(item[0]))
        )
        parts.append(f"<h2>Rarefaction</h2><table>{rows}</table>")

    ordination = report.get("ordination") or {}
    if ordination.get("explained"):
        explained = ordination["explained"]
        rows = "".join(
            _row(f"axis {index + 1}", f"{value:.1%}") for index, value in enumerate(explained[:5])
        )
        parts.append(
            f"<h2>Ordination</h2><p class='muted'>{html.escape(str(ordination.get('method')))}, "
            f"{html.escape(str(ordination.get('distance') or ordination.get('metric')))}</p>"
            f"<table>{rows}</table>"
        )

    composition = report.get("composition") or {}
    if composition.get("top"):
        rows = "".join(
            _row(item.get("name"), f"{item.get('share')} ({item.get('reads')} reads)")
            for item in composition["top"]
        )
        parts.append(
            f"<h2>Composition by {html.escape(str(composition.get('rank')))}</h2><table>{rows}</table>"  # noqa: E501 - one HTML fragment per line reads better than a split
        )

    statistics = report.get("statistics") or {}
    if statistics:
        rows = "".join(_row(key, value) for key, value in statistics.items())
        parts.append(f"<h2>Statistics</h2><table>{rows}</table>")

    phylogenetic = report.get("phylogenetic") or {}
    parts.append(
        "<h2>Phylogenetic diversity</h2><p class='mono'>"
        + (
            html.escape(
                f"Faith's PD median {phylogenetic.get('median')} from {phylogenetic.get('tree')}"
            )
            if phylogenetic.get("available")
            else html.escape(str(phylogenetic.get("reason") or "not available"))
        )
        + "</p>"
    )

    if files:
        rows = "".join(_row(key, path.name) for key, path in files.items())
        parts.append(f"<h2>Files written</h2><table>{rows}</table>")

    parts.append("</body></html>")
    path = target / "report.html"
    path.write_text("\n".join(parts), encoding="utf-8")
    return path
