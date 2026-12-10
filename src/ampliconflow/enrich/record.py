"""One record per study: what the paper says and what the archive holds, side by side.

The two sources are kept in one object because a reader needs both at once: which paper described
these samples, and what the archive received, when, and under which accession. Several papers can
describe one dataset, so publications are a list and the first is marked primary.
"""

from __future__ import annotations

from typing import Any


def publications(*sources: dict | None) -> list[dict]:
    """Merge publication records, keeping order and dropping repeats by DOI or ID."""
    out: list[dict] = []
    seen: set[str] = set()
    for source in sources:
        if not source:
            continue
        items = source if isinstance(source, list) else [source]
        for item in items:
            key = str(item.get("doi") or item.get("id") or item.get("title") or "").lower()
            if not key or key in seen:
                continue
            seen.add(key)
            out.append({
                "title": item.get("title"),
                "authors": item.get("authors") or [],
                "journal": item.get("journal"),
                "year": item.get("year"),
                "doi": item.get("doi"),
                "pmid": item.get("pmid"),
                "pmcid": item.get("pmcid"),
                "source": item.get("source"),
                "primary": not out,
            })
    return out


def archive(summary: dict, manifest: dict) -> dict:
    """The archival facts: what was deposited, where, and when."""
    counts = summary.get("counts") or {}
    processing = manifest.get("processing") or {}
    return {
        "accession": summary.get("study_accession") or manifest.get("study_accession"),
        "dataset_id": manifest.get("dataset_id"),
        "submitted": manifest.get("created_at", "")[:10] or None,
        "samples": counts.get("samples"),
        "runs": counts.get("runs"),
        "reads": counts.get("reads"),
        "features": counts.get("features"),
        "pipeline": manifest.get("pipeline_version"),
        "title_source": summary.get("title_source"),
        "steps": processing.get("steps") if isinstance(processing, dict) else None,
    }


def build(summary: dict, manifest: dict, extraction: dict | None = None,
          extra_publications: list | None = None) -> dict:
    """The merged record for one study."""
    extraction = extraction or {}
    pubs = publications(manifest.get("publication"), summary.get("publication"),
                        extraction.get("publications"), extra_publications)
    return {
        "publications": pubs,
        "archive": archive(summary, manifest),
        "conflicts": _conflicts(pubs, extraction),
    }


def _conflicts(pubs: list[dict], extraction: dict) -> list[dict]:
    """Where the paper and the archive disagree about the same fact."""
    out = []
    stated = (extraction.get("climate_conflict") if isinstance(extraction, dict) else None)
    if stated:
        out.append({"fact": "annual precipitation", "paper": stated.get("paper"),
                    "computed": stated.get("computed")})
    years = {p.get("year") for p in pubs if p.get("year")}
    if len(years) > 1:
        out.append({"fact": "publication year", "values": sorted(years)})
    return out
