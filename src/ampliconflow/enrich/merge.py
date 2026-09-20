"""Merge the two metadata sources a study has: the archive record and the paper with its SI.

Either source may carry any field. The archive is the structured record; the paper and its
supplementary tables are where the real sample metadata usually sits, the soil pH, the depth, the
treatment, the coordinates. So this module merges them field by field and keeps, for every field,
where the value came from and what disagreed. Nothing is silently overwritten: a field the paper
contradicts carries a ``conflict`` with the paper value and the sentence it came from.

Scope matters as much as source. A value read out of an archive row belongs to that sample. A
value read out of prose belongs to the study and is not evidence about one sample, so it is
marked ``scope: study`` and must not be presented as a per-sample fact. The first version of this
module did not distinguish the two and put one oven temperature and one vocabulary word on every
sample of a study (2026-09-19).
"""

from __future__ import annotations

import re
from typing import Any

# A pattern has to be specific enough that a match is evidence: a number with a unit and a word,
# or a named sample type, not a bare number. A wrong value here is worse than an empty field, and
# a value that is true of the whole study is not a value for each of its samples.
PROSE_PATTERNS: dict[str, re.Pattern[str]] = {
    "depth": re.compile(
        r"(?:at\s+(?:a\s+)?)?(?:depth\s+of\s+|depth\s+)?(\d+(?:\.\d+)?)\s*(cm|m)\s*"
        r"(?:depth|below\s+surface|below\s+the\s+surface|bsf|from\s+the\s+surface)",
        re.I,
    ),
    "ph": re.compile(r"\bpH\s*(?:value\s*)?(?:of|was|were|=|:|is)?\s*(\d+(?:\.\d+)?)", re.I),
    # A unit alone is not evidence: "dried at 80 °C" is an oven, and the first version of this
    # module put that temperature on every sample of the study. The word is required.
    "temperature": re.compile(
        r"(?:temperature|temp)[^.\n]{0,40}?(\d+(?:\.\d+)?)\s*(?:°\s*C|degrees?\s+C)",
        re.I,
    ),
    "collection_date": re.compile(
        r"(?:collected|sampled|sampling|coring)\s+(?:on|in|during)\s+"
        r"([A-Z][a-z]+\s+\d{4}|\d{1,2}\s+[A-Z][a-z]+\s+\d{4}|[A-Z][a-z]+\s+\d{1,2},?\s+\d{4})"
    ),
    "sample_type": re.compile(
        r"\b(bulk\s+soil|rhizosphere\s+soil|rhizoplane|hyphosphere\s+soil|sediment|groundwater|"
        r"surface\s+water|activated\s+sludge|stool|faeces|feces|manure|compost|biofilm)\b",
        re.I,
    ),
    # Coordinates are read only as a pair. A lone N is the N of a normality: "0.5 N NaOH" became
    # a latitude for 2,032 samples in the first version (2026-09-19). A pair is evidence.
    "coordinates": re.compile(
        r"(-?\d{1,2}(?:\.\d+)?)\s*°?\s*([NS])\s*[,;]?\s*"
        r"(-?\d{1,3}(?:\.\d+)?)\s*°?\s*([EW])"
    ),
}

# Fields whose value is a fact about one sample when it comes from an archive row.
SAMPLE_SCOPE = "sample"
STUDY_SCOPE = "study"


def _normalise(field: str, match: re.Match[str]) -> Any:
    """The value a match carries, in a comparable form, or None when it is not plausible."""
    if field == "depth":
        value = float(match.group(1))
        value = value * 100 if match.group(2).lower() == "m" else value
        return value if 0 <= value <= 100_000 else None
    if field == "ph":
        value = float(match.group(1))
        return value if 0 <= value <= 14 else None
    if field == "temperature":
        value = float(match.group(1))
        return value if -90 <= value <= 150 else None
    if field == "sample_type":
        return " ".join(match.group(1).lower().split())
    return match.group(1).strip()


def _coordinates(match: re.Match[str]) -> tuple[float | None, float | None]:
    """The latitude and longitude a pair of coordinates carries, each None when implausible."""
    lat = float(match.group(1))
    if match.group(2).upper() == "S":
        lat = -lat
    lon = float(match.group(3))
    if match.group(4).upper() == "W":
        lon = -lon
    return (lat if -90 <= lat <= 90 else None, lon if -180 <= lon <= 180 else None)


def _same(a: Any, b: Any) -> bool:
    """Whether two values say the same thing, loosely enough for prose."""
    if a is None or b is None:
        return False
    if isinstance(a, float) or isinstance(b, float):
        try:
            return abs(float(a) - float(b)) < 0.01
        except (TypeError, ValueError):
            return False
    return str(a).strip().lower() == str(b).strip().lower()


def merge_fields(
    archive: dict[str, Any], prose: str, paper_fields: dict[str, Any] | None = None
) -> dict[str, Any]:
    """Field, to value, source, scope and any conflict, merging the archive with the paper.

    The archive value stands and the paper is recorded beside it, because the archive is the
    structured record and a paper restates a subset. A paper value in a field the archive does
    not carry is an addition, carries ``scope: study`` (it is a fact about the study, not about
    one sample), and carries the sentence it came from.

    ``paper_fields`` is the paper's own table row for this sample, already linked: a cell in
    that row is the paper speaking about *this* sample, so it carries ``scope: sample`` and
    names the table it came from. Before this, a linked value was labelled ``archive`` because
    the merge saw only the linked row and called every field in it an archive field (2026-09-19).
    """
    merged: dict[str, Any] = {}
    for field, value in (archive or {}).items():
        if value in (None, ""):
            continue
        merged[field] = {"value": value, "source": "archive", "scope": SAMPLE_SCOPE}
    for field, entry in (paper_fields or {}).items():
        value, evidence = entry if isinstance(entry, tuple) else (entry, None)
        if value in (None, ""):
            continue
        current = merged.get(field)
        if current is None:
            merged[field] = {
                "value": value,
                "source": "paper",
                "scope": SAMPLE_SCOPE,
                "evidence": evidence,
            }
        elif _same(current["value"], value):
            current.setdefault("also_in", "paper")
        else:
            current["conflict"] = {"paper": value, "scope": SAMPLE_SCOPE, "evidence": evidence}
    text = prose or ""
    coordinate_match = PROSE_PATTERNS["coordinates"].search(text)
    if coordinate_match:
        lat, lon = _coordinates(coordinate_match)
        for field, found in (("latitude", lat), ("longitude", lon)):
            if found is None:
                continue
            merged[field] = {
                "value": found,
                "source": "paper",
                "scope": STUDY_SCOPE,
                "evidence": " ".join(coordinate_match.group(0).split())[:120],
            }
    for field, pattern in PROSE_PATTERNS.items():
        if field == "coordinates":
            continue
        match = pattern.search(text)
        if not match:
            continue
        found = _normalise(field, match)
        if found is None:
            continue
        snippet = " ".join(match.group(0).split())[:120]
        current = merged.get(field)
        if current is None:
            merged[field] = {
                "value": found,
                "source": "paper",
                "scope": STUDY_SCOPE,
                "evidence": snippet,
            }
        elif _same(current["value"], found):
            current.setdefault("also_in", "paper")
        else:
            current["conflict"] = {"paper": found, "scope": STUDY_SCOPE, "evidence": snippet}
    return merged


def prose_from_artifact(artifact: dict[str, Any]) -> str:
    """The paper's own words for a study: abstracts, methods, the article text and its captions."""
    parts = [
        *[str((pub or {}).get("abstract") or "") for pub in (artifact.get("publications") or [])],
        *[str((pub or {}).get("methods") or "") for pub in (artifact.get("publications") or [])],
        str((artifact.get("article") or {}).get("text") or ""),
        *[
            str(cap.get("text") if isinstance(cap, dict) else cap)
            for cap in ((artifact.get("article") or {}).get("captions") or [])
        ],
    ]
    return "\n".join(part for part in parts if part)


def merge_sample_records(
    archive: dict[str, Any],
    linked: dict[str, Any],
    prose: str,
    table_of_sample: dict[str, str] | None = None,
) -> tuple[dict[str, Any], dict[str, int]]:
    """The merged per-sample fields and their totals, for archive rows and the paper's linked rows.

    Shared by the enrich command and the rebuild pass, so a study re-derived from a stored artifact
    reads exactly as one just enriched (2026-09-19).
    """
    table_of_sample = table_of_sample or {}
    merged_samples: dict[str, Any] = {}
    counts = {"fields": 0, "from_paper": 0, "conflicts": 0}
    for key, record in (archive or {}).items():
        if not isinstance(record, dict):
            continue
        paper_fields = {
            field: (value, str(table_of_sample.get(key) or "paper table"))
            for field, value in ((linked or {}).get(key) or {}).items()
            if value not in (None, "")
        }
        merged = merge_fields(record, prose, paper_fields)
        summary = summarise(merged)
        for name in counts:
            counts[name] += summary[name]
        merged_samples[str(key)] = {
            "fields": merged,
            "summary": summary,
            "source": "archive" if not prose else "archive + paper",
        }
    return merged_samples, counts


def summarise(merged: dict[str, Any]) -> dict[str, int]:
    """Counts for a release: fields the paper added, fields it contradicts, study-scoped ones."""
    added = sum(1 for value in merged.values() if value.get("source") == "paper")
    conflicts = sum(1 for value in merged.values() if "conflict" in value)
    study_scoped = sum(1 for value in merged.values() if value.get("scope") == STUDY_SCOPE)
    return {
        "fields": len(merged),
        "from_paper": added,
        "conflicts": conflicts,
        "study_scoped": study_scoped,
    }
