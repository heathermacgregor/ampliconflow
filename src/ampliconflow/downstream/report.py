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


def _preparation(context) -> dict:
    """What the release can say about how its reads were prepared.

    This is the block that would have caught 109 untrimmed runs: a release that records trim
    status can state it, and one that does not says so instead of implying everything was
    trimmed.
    """
    columns = getattr(context, "samples", None)
    if columns is None:
        return {}
    out: dict = {}
    for column, key in (("qc_read_source", "read_source"), ("qc_trim_status", "trim_status")):
        if column not in columns.columns:
            continue
        values = [str(value) for value in columns[column].tolist()
                  if str(value) not in ("", "nan", "None")]
        if not values:
            continue
        counts: dict[str, int] = {}
        for value in values:
            counts[value] = counts.get(value, 0) + 1
        out[key] = counts
    statuses = out.get("trim_status") or {}
    untrimmed = sum(count for status, count in statuses.items()
                    if status.startswith("skipped") or status == "not_needed")
    if untrimmed:
        out["warning"] = (
            f"{untrimmed} sample(s) were not primer-trimmed ({', '.join(sorted(statuses))}); "
            f"a preparation batch that tracks this can dominate the ordination")
    if not out:
        out["warning"] = ("the release does not record trim status or read source, so nothing "
                          "can be said about primer trimming without the run directory")
    return out


def _markdown_value(key, value, indent: str = "") -> list[str]:
    """A result value as markdown a person can read.

    A nested dict or a list of rows written with `str()` is technically complete and useless:
    the PERMANOVA table became one 900-character line. Structure is expanded, scalars stay on
    one line, and a flat list joins rather than becoming a Python repr.
    """
    compact = {"r2", "p", "pseudo_f", "q", "p_within_batch"}
    if isinstance(value, dict) and value and set(value) <= compact:
        parts = []
        if "r2" in value:
            parts.append(f"R2 {value['r2']}")
        if "q" in value:
            parts.append(f"q {value['q']}")
        if "p" in value:
            parts.append(f"p {value['p']}")
        if "p_within_batch" in value:
            parts.append(f"p within batch {value['p_within_batch']}")
        if "pseudo_f" in value:
            parts.append(f"F {value['pseudo_f']}")
        return [f"{indent}- {key}: " + ", ".join(parts)]
    if isinstance(value, dict) and value:
        out = [f"{indent}- {key}:"]
        for name, inner in value.items():
            out.extend(_markdown_value(name, inner, indent + "  "))
        return out
    if isinstance(value, list) and value and isinstance(value[0], dict):
        out = [f"{indent}- {key}:"]
        for record in value:
            label = record.get("factor") or record.get("metric") or record.get("pair")
            if label and record.get("type") == "continuous":
                label = f"{label} (continuous)"
            elif label and "levels" in record:
                label = f"{label} ({record['levels']} levels)"
            if label and record.get("diagnostic"):
                label = f"{label} [diagnostic]"
            out.append(f"{indent}  - {label or 'entry'}")
            for name, inner in record.items():
                if name in ("factor", "levels", "diagnostic"):
                    continue
                out.extend(_markdown_value(name, inner, indent + "    "))
        return out
    if isinstance(value, (list, tuple)):
        return [f"{indent}- {key}: " + ", ".join(str(item) for item in value)]
    return [f"{indent}- {key}: {value}"]


def write_analysis_report(results: list[dict], context, out_dir: str | Path, *,
                          title: str | None = None,
                          release_qc: dict | None = None) -> tuple[Path, Path]:
    """Write `analysis_report.md` and `analysis_report.json` for a registry run.

    Every analysis gets a line whether it ran, was skipped or failed, because the report is the
    record of what was attempted as much as what succeeded. An analysis that was skipped for a
    good reason is evidence of care; one that silently vanished is evidence of nothing.
    """
    import json
    import platform
    from datetime import datetime, timezone

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    dataset = getattr(context.release, "name", str(context.release))
    ran = [item for item in results if item.get("status") == "ran"]
    skipped = [item for item in results if item.get("status") == "skipped"]
    failed = [item for item in results if item.get("status") == "failed"]

    preparation = _preparation(context)
    payload = {
        "dataset": dataset,
        "preparation": preparation,
        "release_qc": release_qc,
        "generated_at": stamp,
        "environment": {"python": platform.python_version(),
                        "platform": platform.platform()},
        "summary": {"analyses": len(results), "ran": len(ran), "skipped": len(skipped),
                    "failed": len(failed)},
        "release": {"samples": context.n_samples, "features": context.n_features,
                    "tree": str(context.tree_path) if context.tree_path else None},
        "results": results,
    }
    json_path = out / "analysis_report.json"
    json_path.write_text(json.dumps(payload, indent=2, default=float) + "\n")

    lines = [f"# Analysis report: {title or dataset}", "",
             f"Generated {stamp}. Release `{dataset}` with {context.n_samples} samples and "
             f"{context.n_features} features.", "",
             f"{len(ran)} analyses ran, {len(skipped)} were skipped, {len(failed)} failed.", ""]
    if release_qc:
        lines += ["## Post-release QC", "",
                  f"Verdict: **{release_qc.get('verdict')}**. Checks run against the released "
                  f"files, before any analysis:", ""]
        for check in release_qc.get("checks") or []:
            lines.append(f"- **{check.get('check')}** ({check.get('status')}): "
                         f"{check.get('detail')}")
        lines.append("")
    if ran:
        lines += ["## Analyses that ran", ""]
        for item in ran:
            level = item.get("level")
            label = f"{item['analysis']} ({level.upper()})" if level else item["analysis"]
            lines.append(f"### {label}")
            for key, value in (item.get("result") or {}).items():
                lines.extend(_markdown_value(key, value))
            lines.append("")
    if skipped:
        lines += ["## Skipped, and why", ""]
        for item in skipped:
            lines.append(f"- **{item['analysis']}**: {item.get('reason', 'no reason recorded')}")
        lines.append("")
    if failed:
        lines += ["## Failed", ""]
        for item in failed:
            lines.append(f"- **{item['analysis']}**: {item.get('error', 'unknown error')}")
        lines.append("")
    from .depth import REDUNDANCY

    if REDUNDANCY:
        lines += ["## Metrics that are mostly redundant", "",
                  "Every metric was computed. These do not add independent evidence and should "
                  "not be read as separate findings:", ""]
        for metric, note in REDUNDANCY.items():
            lines.append(f"- **{metric}**: {note}")
        lines.append("")

    excluded_groups = getattr(context, "metadata", {}).get("excluded_method_groups") or []
    if excluded_groups:
        lines += ["## Groups excluded from these analyses", "",
                  "- " + ", ".join(excluded_groups) + " were kept in the release but left out "
                  "of every analysis: fewer than 20 percent of their features carry a phylum, "
                  "so they are not community data.", ""]

    if preparation:
        lines += ["## How the reads were prepared", ""]
        if preparation.get("read_source"):
            lines.append("- read source: " + ", ".join(
                f"{name} {count}" for name, count in preparation["read_source"].items()))
        if preparation.get("trim_status"):
            lines.append("- trim status: " + ", ".join(
                f"{name} {count}" for name, count in preparation["trim_status"].items()))
        if preparation.get("warning"):
            lines.append(f"- {preparation['warning']}")
        lines.append("")

    lines += ["## Caveats that travel with these numbers", "",
              "- Chao1 depends on singletons; on DADA2-denoised data it is a floor, not an estimate.",
              "- The differential test is Wilcoxon with Benjamini-Hochberg, a simple test rather "
              "than a compositionally aware method.",
              "- A null result is not automatically a biological finding: check that the count "
              "table and the metadata are aligned before reading any association as absence of "
              "effect.",
              ""]
    markdown_path = out / "analysis_report.md"
    markdown_path.write_text("\n".join(lines) + "\n")
    return markdown_path, json_path
