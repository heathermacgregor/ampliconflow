"""A plain-language report: what the release carries, what each analysis found, and the reading.

The numbers live in `analysis_report`. This carries the interpretation: one element per
metadata column for the grouped tests, the figure beside the statement, and the caveat that
limits it. Everything is generated from the result objects, so the text cannot drift from the
numbers it describes.
"""

from __future__ import annotations

import html
from pathlib import Path
from typing import Any

import numpy as np

ALPHA_FIGURES = ("alpha_observed", "alpha_shannon", "alpha_inverse_simpson", "alpha_pielou")
BETA_FIGURES = ("beta_pcoa", "beta_pcoa_bray-curtis", "beta_pcoa_jaccard")
FIGURE_OF = {
    "alpha": ALPHA_FIGURES,
    "rarefaction": ("rarefaction",),
    "beta_pcoa": BETA_FIGURES,
    "permanova": ("beta_effect",),
    "composition": ("composition_phylum",),
}

TITLE = {
    "alpha": "Diversity within each sample",
    "rarefaction": "Richness against sequencing depth",
    "permanova": "Beta diversity: do the groups differ",
    "beta_pcoa": "Beta diversity: how the samples sit relative to each other",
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

METRIC_LABEL = {"aitchison": "Aitchison", "bray-curtis": "Bray-Curtis", "jaccard": "Jaccard",
                "observed": "Observed richness", "shannon": "Shannon", "evenness": "Evenness"}


def _is_diagnostic(name: str) -> bool:
    return str(name).startswith(("qc_", "run_"))


METRIC_MEANING = {
    "observed": "the number of features seen in a sample",
    "shannon": "richness weighted by evenness: one dominant taxon lowers it",
    "evenness": "how evenly the reads are spread across the features present",
    "aitchison": "difference in log-ratios: ignores depth and absolute abundance",
    "bray-curtis": "difference in shared abundance: sensitive to dominant taxa",
    "jaccard": "difference in presence and absence only",
}


def _fmt_p(value: float | None) -> str:
    if value is None:
        return "not computed"
    if value < 0.001:
        return "below 0.001"
    return f"{value:.3f}"


def _significant(value: float | None, level: float = 0.05) -> str:
    if value is None:
        return "could not be tested"
    return "differ" if value < level else "do not differ"


def _effect_words(size: float) -> str:
    if size < 0.06:
        return "small"
    if size < 0.14:
        return "moderate"
    return "large"


def column_inventory(context) -> list[dict[str, Any]]:
    """Every metadata column, its type, and what it holds."""
    if context is None:
        return []
    rows = []
    samples = context.samples
    for name in samples.columns:
        series = samples[name]
        present = [value for value in series.tolist()
                   if value is not None and str(value) not in ("", "None", "nan")]
        if not present:
            continue
        numeric = []
        for value in present:
            try:
                numeric.append(float(str(value)))
            except (TypeError, ValueError):
                numeric = []
                break
        if numeric:
            kind = "numeric"
            detail = f"{min(numeric):.3g} to {max(numeric):.3g}, {len(set(numeric))} distinct"
        else:
            distinct = len({str(value) for value in present})
            kind = "categorical" if distinct <= 30 else "text"
            detail = f"{distinct} distinct value{'s' if distinct != 1 else ''}"
        if name in ("sample_accession", "study_accession", "sample_id", "sample_alias",
                    "sample_description", "sample_title", "insdc_secondary_accession", "lat_lon"):
            kind = "identifier"
        elif name.startswith(("qc_", "ena_", "run_")):
            kind = f"{kind} (pipeline diagnostic)"
        rows.append({"column": name, "type": kind, "detail": detail,
                     "coverage": round(len(present) / max(len(series), 1), 3)})
    return rows


def _alpha_section(result: dict, factors: dict) -> list[dict[str, Any]]:
    blocks = []
    for name, cell in (result.get("by_factor") or {}).items():
        if _is_diagnostic(name):
            continue
        tests = cell.get("tests") or {}
        lines = []
        for metric in ("observed", "shannon", "evenness"):
            test = tests.get(metric)
            if not test:
                continue
            q = test.get("q")
            lines.append(
                f"{metric.capitalize()} measures {METRIC_MEANING[metric]}. Across the "
                f"{cell['levels']} levels of {name}, the groups {_significant(q)} on it "
                f"(q = {_fmt_p(q)}, effect {test['effect']:.2f}, {_effect_words(test['effect'])})."
            )
        if not lines:
            continue
        blocks.append({"key": f"alpha:{name}", "title": f"Diversity by {name}",
                       "lead": f"{cell['levels']} levels, {sum(cell['n'].values())} samples.",
                       "lines": lines, "figures": [factors[k] for k in ALPHA_FIGURES if k in factors]})
    overall = (
        f"Median richness {result.get('observed_median', 0):.0f} features, "
        f"Shannon {result.get('shannon_median', 0):.2f}, evenness "
        f"{result.get('evenness_median', 0):.2f}."
    )
    if not blocks:
        blocks.append({"key": "alpha", "title": "Diversity within each sample", "lead": overall,
                       "lines": [
                           "Richness counts features seen in a sample.",
                           "Shannon adds evenness: one dominant taxon lowers it at the same "
                           "richness.",
                           "Evenness is how evenly the reads are spread across the features "
                           "present.",
                           "No metadata column had three samples per level, so no group "
                           "comparison ran."],
                       "figures": [factors[k] for k in ALPHA_FIGURES if k in factors]})
    else:
        blocks[0]["lead"] = overall + " " + blocks[0]["lead"]
    return blocks


def _rarefaction_section(result: dict, factors: dict) -> dict[str, Any]:
    flat = result.get("flattened") or []
    rising = result.get("rising") or []
    gain = result.get("median_gain_from_doubling")
    lines = [
        f"At the common depth of {int(result.get('depth') or 0):,} reads, a sample gains "
        f"{'little' if (gain is not None and gain < 0.10) else 'more'} richness from doubling "
        f"depth (median gain {gain:.1%})." if gain is not None else "The curves are plotted per sample.",
        f"Flattened at this depth: {len(flat)} sample(s). Their richness is captured; adding "
        "reads would find few new features.",
        f"Still rising: {len(rising)} sample(s). Their richness is under-counted; compare them "
        "only at the same depth.",
    ]
    return {"key": "rarefaction", "title": TITLE["rarefaction"],
            "lead": f"{len(flat)} of {len(flat) + len(rising)} samples have flattened curves.",
            "lines": lines, "figures": [factors[k] for k in FIGURE_OF["rarefaction"] if k in factors]}


def _beta_section(permanova: dict, factors: dict) -> list[dict[str, Any]]:
    rows = permanova.get("rows") or []
    by_factor: dict[str, dict] = {}
    for row in rows:
        if row.get("type") == "continuous" or _is_diagnostic(row["factor"]):
            continue
        by_factor[row["factor"]] = row
    blocks = []
    for name, row in by_factor.items():
        lines = []
        for metric in ("aitchison", "bray-curtis", "jaccard"):
            cell = (row.get("metrics") or {}).get(metric)
            if not cell:
                continue
            r2 = float(cell.get("r2") or 0)
            p = cell.get("p")
            lines.append(
                f"{METRIC_LABEL.get(metric, metric)} measures {METRIC_MEANING[metric]}. "
                f"Between the {row['levels']} levels of {name} the groups "
                f"{_significant(p)} (R2 {r2:.3f}, {_effect_words(r2)}; p = {_fmt_p(p)})."
            )
            if r2 < 0.06 and p is not None and p < 0.05:
                lines.append(
                    "The effect is detectable and small: with many samples a tiny difference "
                    "reaches significance, so do not present it as a strong driver."
                )
        if row.get("warning"):
            lines.append(row["warning"])
        if lines:
            blocks.append({"key": f"beta:{name}", "title": f"Beta diversity by {name}",
                           "lead": f"{row['levels']} levels; each distance answers a different question.",
                           "lines": lines,
                           "figures": [factors[k] for k in BETA_FIGURES if k in factors]})
    continuous = [row for row in rows if row.get("type") == "continuous"]
    if continuous:
        best = sorted(continuous,
                      key=lambda row: -float((row["metrics"].get("aitchison") or {}).get("r2") or 0))[:5]
        lines = []
        for row in best:
            cell = row["metrics"].get("aitchison") or {}
            r2 = float(cell.get("r2") or 0)
            lines.append(
                f"{row['factor']} explains {r2:.3f} of the Aitchison distance "
                f"({_effect_words(r2)}; p = {_fmt_p(cell.get('p'))})."
            )
        blocks.append({"key": "beta:covariates", "title": "Beta diversity along measurements",
                       "lead": "Each measurement is fitted as a continuous predictor.",
                       "lines": lines, "figures": [factors[k] for k in BETA_FIGURES if k in factors]})
    if not blocks:
        blocks.append({"key": "beta", "title": TITLE["permanova"],
                       "lead": "No grouping column had three samples per level, so no beta test ran.",
                       "lines": [], "figures": [factors[k] for k in BETA_FIGURES if k in factors]})
    return blocks


def _network(result: dict) -> tuple[str, list[str]]:
    q = result.get("modularity")
    lead = (f"{result.get('edges')} edges between {result.get('nodes')} features"
            + (f", modularity {q:.2f}." if q is not None else "."))
    lines = [
        "An edge means two features vary together more than chance would give, after the "
        "stated correction.",
        "Read modularity beside the component count: a graph split into many pieces has a high "
        "Q because each piece is its own community, not because it is modular.",
    ]
    if result.get("warning"):
        lines.insert(0, str(result["warning"]))
    return lead, lines


def _interpret(name: str, result: dict) -> tuple[str, list[str]]:
    if name == "phylogeny":
        return (f"Faith's PD has a median of {result.get('pd_median', 0):.1f} over "
                f"{result.get('tips_matched', 0):,} matched tips.",
                ["PD sums branch length, so a sample with more distinct lineages scores higher "
                 "than a sample with the same richness of close relatives."])
    if name == "network":
        return _network(result)
    if name == "network_spieceasi":
        lines = ["The sparse model estimates edges while penalising their number.",
                 "Instability is the share of edges that changed between stability draws; "
                 "above 0.05 the edge set is not reproducible."]
        if result.get("warning"):
            lines.insert(0, str(result["warning"]))
        return (f"{result.get('edges')} edges at penalty {result.get('penalty', 0):.3f}, "
                f"instability {result.get('instability', 0):.3f}.", lines)
    if name == "rmt_spectrum":
        lines = ["Eigenvalues above the Marchenko-Pastur bulk are structure that noise cannot "
                 "produce at this sample size.",
                 "A dominant eigenvalue far above the edge means one gradient carries the data, "
                 "so a correlation threshold either removes it or keeps the noise."]
        if result.get("warning"):
            lines.insert(0, str(result["warning"]))
        return (f"{result.get('signal')} eigenvalues above the bulk, largest "
                f"{result.get('dominant', 0):.2f} against an edge of {result.get('upper', 0):.2f}.",
                lines)
    if name == "clustering":
        silhouette = (result.get("silhouette") or {})
        chosen = result.get("chosen_k")
        value = silhouette.get(str(chosen))
        return (f"The best fit is {chosen} groups"
                + (f" at silhouette {value:.2f}." if value is not None else "."),
                ["Silhouette below about 0.25 means the groups overlap; treat the split as a "
                 "description, not a classification."])
    if name == "clustering_dmm":
        return (f"The best fit is {result.get('chosen_k')} community types by BIC.",
                ["A BIC that changes little between k values means the number of types is not "
                 "identified by the data."])
    if name == "dominance":
        return (str(result.get("verdict") or "Dominance was tested."),
                [f"The threshold is {result.get('threshold', 0):.0%} of reads in one taxon; "
                 f"{result.get('no_dominant_taxon', 0)} sample(s) had none."])
    if name == "pairwise_posthoc":
        strongest = result.get("strongest") or {}
        return (f"{result.get('significant_after_correction', 0)} of {result.get('pairs', 0)} "
                f"pairs differ on {result.get('factor')} after correction.",
                [f"Strongest pair {strongest.get('pair')}: R2 {strongest.get('r2')}, "
                 f"q {_fmt_p(strongest.get('q'))}.",
                 "Pairs are tested only after the omnibus test; a non-significant omnibus makes "
                 "them descriptive."])
    if name == "alpha_depth":
        lines = []
        for metric, cell in result.items():
            if isinstance(cell, dict) and "verdict" in cell:
                lines.append(f"{metric.capitalize()}: {cell['verdict']} "
                             f"(depth ratio {cell.get('depth_ratio')}, "
                             f"correlation with depth {cell.get('metric_vs_depth_r')}).")
        return (f"The factor is {result.get('factor')}.", lines)
    if name == "differential_abundance":
        return (f"{result.get('significant')} of {result.get('tested')} features differ "
                f"between the levels of {result.get('factor')} "
                f"({float(result.get('share_significant') or 0):.1%}).",
                ["The null calibration rate is the share of features flagged between two random "
                 "halves of one group; near zero means the count reflects the data.",
                 "Compositional data propagate change: with one strongly changing feature, "
                 "unrelated features can appear to differ."])
    if name == "composition":
        return (f"The table resolves {result.get('phylum')} phyla and {result.get('genus')} genera.",
                ["Read the broad groups. A phylum present in one sample and not another can be "
                 "a real difference or a depth effect."])
    if name == "dynamics":
        return (str(result.get("skipped") or "Dynamics ran."), [])
    return (f"{TITLE.get(name, name)} ran.", [])


def write_plain_report(
    results: list[dict], target: str | Path, figures: dict[str, str | Path] | None = None,
    context=None,
) -> tuple[Path, Path]:
    """Write `plain_report.md` and `plain_report.html` beside the analysis."""
    out = Path(target)
    out.mkdir(parents=True, exist_ok=True)
    figure_paths = {name: Path(path) for name, path in (figures or {}).items()}
    by_name = {item.get("analysis"): item for item in results}
    inventory = column_inventory(context)

    alpha = by_name.get("alpha") or {}
    alpha_blocks = _alpha_section(alpha.get("result") or {}, figure_paths) \
        if alpha.get("status") == "ran" else []
    beta = by_name.get("permanova") or {}
    beta_blocks = _beta_section(beta.get("result") or {}, figure_paths) \
        if beta.get("status") == "ran" else []
    rare = by_name.get("rarefaction")
    rare_block = _rarefaction_section(rare["result"], figure_paths) \
        if rare and rare.get("status") == "ran" else None

    others = []
    for item in results:
        name = item.get("analysis")
        if name in ("alpha", "permanova", "rarefaction", "beta_pcoa"):
            continue
        status = item.get("status")
        result = item.get("result") or {}
        if status != "ran":
            reason = result.get("skipped") or result.get("reason") or "not run"
            others.append({"key": name, "title": TITLE.get(name, name),
                           "lead": f"Not run: {reason}", "lines": [],
                           "figures": [figure_paths[k] for k in FIGURE_OF.get(name, ()) if k in figure_paths]})
            continue
        lead, lines = _interpret(name, result)
        others.append({"key": name, "title": TITLE.get(name, name), "lead": lead, "lines": lines,
                       "figures": [figure_paths[k] for k in FIGURE_OF.get(name, ()) if k in figure_paths]})

    ran = sum(1 for item in results if item.get("status") == "ran")
    md: list[str] = ["# Plain-language report", "",
                     f"{ran} of {len(results)} analyses ran.", ""]
    md.append("## What this release carries")
    md.append("")
    if inventory:
        md.append("| column | type | what it holds |")
        md.append("| --- | --- | --- |")
        for row in inventory:
            md.append(f"| {row['column']} | {row['type']} | {row['detail']} |")
    else:
        md.append("The column inventory needs the release context.")
    md.append("")

    def append_md(block):
        md.append(f"## {block['title']}")
        md.append("")
        md.append(block["lead"])
        md.append("")
        for line in block["lines"]:
            md.append(f"- {line}")
        if block["lines"]:
            md.append("")
        for figure in block["figures"]:
            try:
                link = figure.relative_to(out).as_posix()
            except ValueError:
                link = figure.as_posix()
            md.append(f"![{block['title']}]({link})")
            md.append("")

    for block in alpha_blocks:
        append_md(block)
    if rare_block:
        append_md(rare_block)
    for block in beta_blocks:
        append_md(block)
    for block in others:
        append_md(block)

    md_path = out / "plain_report.md"
    md_path.write_text("\n".join(md), encoding="utf-8")

    css = (
        "body{font-family:system-ui,sans-serif;max-width:64rem;margin:2rem auto;padding:0 1rem;"
        "line-height:1.55;color:#1d1d1f}"
        "section{border-top:1px solid #ddd;padding:1.1rem 0}"
        "h2{font-size:1.15rem;margin:0 0 .4rem}p.lead{font-weight:600;margin:.2rem 0 .6rem}"
        ".figs{display:grid;grid-template-columns:repeat(auto-fit,minmax(280px,1fr));gap:.8rem}"
        "figure{margin:0}figure svg{max-width:100%;height:auto;border:1px solid #eee}"
        "li{margin:.25rem 0}table{border-collapse:collapse;font-size:.9rem}"
        "th,td{border-bottom:1px solid #e5e5e5;padding:.3rem .5rem;text-align:left}"
        ".skipped{color:#666}"
    )
    parts = ["<!doctype html><html lang='en'><head><meta charset='utf-8'>",
             "<title>Plain-language analysis report</title>", f"<style>{css}</style></head><body>",
             "<h1>Plain-language analysis report</h1>",
             f"<p>{ran} of {len(results)} analyses ran.</p>"]
    parts.append("<section><h2>What this release carries</h2>")
    if inventory:
        parts.append("<table><tr><th>column</th><th>type</th><th>what it holds</th></tr>")
        for row in inventory:
            parts.append(f"<tr><td>{html.escape(row['column'])}</td>"
                         f"<td>{row['type']}</td><td>{html.escape(row['detail'])}</td></tr>")
        parts.append("</table>")
    parts.append("</section>")

    def append_html(block):
        cls = "" if block["lines"] or block["figures"] else " class='skipped'"
        parts.append(f"<section{cls}><h2>{html.escape(block['title'])}</h2>")
        parts.append(f"<p class='lead'>{html.escape(block['lead'])}</p>")
        if block["lines"]:
            parts.append("<ul>" + "".join(f"<li>{html.escape(line)}</li>"
                                          for line in block["lines"]) + "</ul>")
        if block["figures"]:
            parts.append("<div class='figs'>")
            for figure in block["figures"]:
                parts.append(f"<figure>{figure.read_text(encoding='utf-8', errors='replace')}</figure>")
            parts.append("</div>")
        parts.append("</section>")

    for block in alpha_blocks + ([rare_block] if rare_block else []) + beta_blocks + others:
        append_html(block)
    parts.append("</body></html>")
    html_path = out / "plain_report.html"
    html_path.write_text("\n".join(parts), encoding="utf-8")
    return md_path, html_path
