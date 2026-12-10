"""A plain-language report: what each analysis found, what it means, and how to read it.

The analysis report carries the numbers. This carries the reading: one short block per
analysis, in the same order, with the figure beside it and the caveat that limits it. It is
written from the same result objects, so it cannot drift from the numbers.
"""

from __future__ import annotations

import html
import json
from pathlib import Path
from typing import Any

FIGURE_OF = {
    "alpha": ("alpha_observed", "alpha_shannon", "alpha_inverse_simpson", "alpha_pielou"),
    "rarefaction": ("rarefaction",),
    "beta_pcoa": ("beta_pcoa", "beta_pcoa_bray-curtis", "beta_pcoa_jaccard"),
    "permanova": ("beta_effect",),
    "composition": ("composition_phylum",),
}

TITLE = {
    "alpha": "Diversity within each sample",
    "rarefaction": "Richness against sequencing depth",
    "permanova": "Do the groups differ, and by how much",
    "beta_pcoa": "How the samples sit relative to each other",
    "composition": "Which taxa are present",
    "phylogeny": "Evolutionary diversity",
    "network": "Which taxa co-occur",
    "network_spieceasi": "Co-occurrence estimated with a sparse model",
    "rmt_spectrum": "Is there structure beyond noise",
    "clustering": "Do the samples fall into groups",
    "clustering_dmm": "How many community types fit best",
    "dominance": "Is any sample dominated by one taxon",
    "pairwise_posthoc": "Which pairs of groups differ",
    "dynamics": "Do communities return to an earlier state",
    "alpha_depth": "Does depth explain the diversity difference",
    "differential_abundance": "Which features differ between groups",
}


def _band(r2: float) -> str:
    if r2 < 0.06:
        return "a small share"
    if r2 < 0.14:
        return "a moderate share"
    return "a large share"


def _permanova(result: dict) -> tuple[str, list[str]]:
    rows = result.get("rows") or []
    if not rows:
        return ("No grouping factor had enough samples per level, so no group test ran.", [])
    lines = []
    ranked = sorted(
        rows,
        key=lambda row: -max(
            float(cell.get("r2") or 0) for cell in (row.get("metrics") or {}).values()
        ),
    )
    for row in ranked[:4]:
        metrics = row.get("metrics") or {}
        best = max(metrics.items(), key=lambda item: float(item[1].get("r2") or 0), default=None)
        if not best:
            continue
        metric, cell = best
        r2 = float(cell.get("r2") or 0)
        p = cell.get("p")
        reading = (
            f"{row['factor']} explains {_band(r2)} of the difference between samples "
            f"({r2:.3f} of the distance, {metric})."
        )
        if p is not None:
            reading += f" The permutation p is {p}."
        if r2 < 0.06 and p is not None and p < 0.05:
            reading += (
                " The result is statistically detectable and small: with many samples a tiny "
                "effect reaches significance, so do not present it as a strong driver."
            )
        lines.append(reading)
    lines.append(
        "Read R2 before p. R2 is the size of the effect; p says how often chance would "
        "produce it. A large p means the data cannot separate the groups."
    )
    return (lines[0], lines[1:])


def _alpha(result: dict) -> tuple[str, list[str]]:
    observed = result.get("observed_median")
    shannon = result.get("shannon_median")
    lead = f"A typical sample holds {observed:.0f} features" if observed is not None else "Alpha diversity ran."
    if shannon is not None:
        lead += f" and a Shannon index of {shannon:.2f}."
    return (lead, [
        "Richness counts features. Shannon adds evenness: a sample with one dominant taxon "
        "scores lower than a sample with the same richness spread evenly.",
        "Compare these values only between samples at similar depth. A deeper sample finds "
        "more features without being more diverse.",
    ])


def _rarefaction(result: dict) -> tuple[str, list[str]]:
    depth = result.get("depth")
    mean = result.get("mean_observed")
    lead = "Richness is plotted against sequencing depth for every sample."
    if depth is not None and mean is not None:
        lead = (f"At the common depth of {depth:,} reads the mean richness is {mean:.0f} "
                "features.")
    return (lead, [
        "A curve that has flattened means the depth captured the richness of that sample. A "
        "curve still rising means more reads would have found more features.",
    ])


def _composition(result: dict) -> tuple[str, list[str]]:
    phylum = result.get("phylum")
    lead = "Each bar is one sample, split by phylum and summing to one."
    if phylum:
        lead = f"The table resolves {phylum} phyla."
    return (lead, [
        "Read the broad groups, not small slices. A phylum that appears in one bar and not "
        "another can be a real difference or a depth effect.",
    ])


def _pcoa(result: dict) -> tuple[str, list[str]]:
    pc1 = result.get("pc1_explained")
    pc2 = result.get("pc2_explained")
    bit = ""
    if pc1 is not None and pc2 is not None:
        bit = f" The first two axes explain {pc1:.1%} and {pc2:.1%} of the distance."
    return ("Each point is a sample; closer points are more similar communities." + bit, [
        "A small explained share on both axes means the picture is close to noise. Do not "
        "read clusters into it.",
        "Aitchison, Bray-Curtis and Jaccard answer different questions. A pattern that "
        "appears on one distance and not the others is a property of that distance.",
    ])


def _network(result: dict) -> tuple[str, list[str]]:
    edges = result.get("edges")
    nodes = result.get("nodes")
    q = result.get("modularity")
    lead = f"The network has {edges} edges between {nodes} features."
    if q is not None:
        lead += f" Modularity is {q:.2f}."
    lines = [
        "An edge means the two features vary together more than chance would give, after "
        "the correction stated in the result.",
        "A high modularity on a graph split into many disconnected pieces is a statement "
        "about fragmentation, not about modules. Read it beside the component count.",
    ]
    if result.get("warning"):
        lines.insert(0, str(result["warning"]))
    return (lead, lines)


def _generic(name: str, result: dict) -> tuple[str, list[str]]:
    if result.get("verdict"):
        return (str(result["verdict"]), [])
    if result.get("chosen_k") is not None:
        return (f"The best fit is {result['chosen_k']} groups.", [
            "A silhouette near zero means the samples do not separate into groups at all.",
        ])
    return (f"{TITLE.get(name, name)} ran.", [])


INTERPRETERS = {
    "alpha": _alpha,
    "rarefaction": _rarefaction,
    "composition": _composition,
    "permanova": _permanova,
    "beta_pcoa": _pcoa,
    "network": _network,
}


def _block(name: str, status: str, result: dict, figures: dict[str, Path]) -> dict[str, Any]:
    if status != "ran":
        reason = result.get("skipped") or result.get("reason") or "not run"
        return {"name": name, "title": TITLE.get(name, name), "lead": f"Not run: {reason}",
                "lines": [], "figures": []}
    interpreter = INTERPRETERS.get(name, lambda r: _generic(name, r))
    lead, lines = interpreter(result)
    return {"name": name, "title": TITLE.get(name, name), "lead": lead, "lines": lines,
            "figures": [figures[key] for key in FIGURE_OF.get(name, ()) if key in figures]}


def write_plain_report(
    results: list[dict], target: str | Path, figures: dict[str, str | Path] | None = None
) -> tuple[Path, Path]:
    """Write `plain_report.md` and `plain_report.html` beside the analysis."""
    out = Path(target)
    out.mkdir(parents=True, exist_ok=True)
    figure_paths = {name: Path(path) for name, path in (figures or {}).items()}
    blocks = [
        _block(item.get("analysis", ""), item.get("status", ""), item.get("result") or {},
               figure_paths)
        for item in results
    ]
    ran = sum(1 for item in results if item.get("status") == "ran")
    md = [f"# Plain-language report\n", f"{ran} of {len(results)} analyses ran.\n"]
    for block in blocks:
        md.append(f"## {block['title']}\n")
        md.append(f"{block['lead']}\n")
        for line in block["lines"]:
            md.append(f"- {line}")
        for figure in block["figures"]:
            try:
                link = figure.relative_to(out).as_posix()
            except ValueError:
                link = figure.as_posix()
            md.append(f"\n![{block['title']}]({link})\n")
        md.append("")
    md_path = out / "plain_report.md"
    md_path.write_text("\n".join(md), encoding="utf-8")

    parts = [
        "<!doctype html><html lang='en'><head><meta charset='utf-8'>",
        "<title>Plain-language analysis report</title>",
        "<style>body{font-family:system-ui,sans-serif;max-width:60rem;margin:2rem auto;",
        "padding:0 1rem;line-height:1.5;color:#222}",
        "section{border-top:1px solid #ddd;padding:1rem 0}",
        "h2{font-size:1.15rem;margin:0 0 .4rem}p.lead{font-weight:600}",
        "figure{margin:.8rem 0}img{max-width:100%;border:1px solid #eee}",
        "li{margin:.25rem 0}.skipped{color:#666}</style></head><body>",
        f"<h1>Plain-language analysis report</h1><p>{ran} of {len(results)} analyses ran.</p>",
    ]
    for block in blocks:
        cls = "" if block["figures"] or block["lines"] else " class='skipped'"
        parts.append(f"<section{cls}><h2>{html.escape(block['title'])}</h2>")
        parts.append(f"<p class='lead'>{html.escape(block['lead'])}</p>")
        if block["lines"]:
            parts.append("<ul>" + "".join(f"<li>{html.escape(line)}</li>" for line in block["lines"]) + "</ul>")
        for figure in block["figures"]:
            svg = figure.read_text(encoding="utf-8", errors="replace")
            parts.append(f"<figure>{svg}</figure>")
        parts.append("</section>")
    parts.append("</body></html>")
    html_path = out / "plain_report.html"
    html_path.write_text("\n".join(parts), encoding="utf-8")
    return md_path, html_path
