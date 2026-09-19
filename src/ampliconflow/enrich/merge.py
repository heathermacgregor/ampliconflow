"""Merge the two metadata sources a study has: the archive record and the paper with its SI.

Either source may carry any field. The archive is the structured record; the paper and its
supplementary tables are where the real sample metadata usually sits, the soil pH, the depth, the
treatment, the coordinates. So this module merges them field by field and keeps, for every field,
where the value came from and what disagreed. Nothing is silently overwritten: a field the paper
contradicts carries a ``conflict`` with the paper value and the sentence it came from, for review
(Rue, 2026-09-19: "Paper/SI could feed any fields!").
"""

from __future__ import annotations

import re
from typing import Any

# A pattern has to be specific enough that a match is evidence: a number with a unit and a word,
# or a named sample type, not a bare number. A wrong value here is worse than an empty field.
PROSE_PATTERNS: dict[str, re.Pattern[str]] = {
    "depth": re.compile(
        r"(?:at\s+(?:a\s+)?)?(?:depth\s+of\s+|depth\s+)?(\d+(?:\.\d+)?)\s*(cm|m)\s*"
        r"(?:depth|below\s+surface|below\s+the\s+surface|bsf|from\s+the\s+surface)",
        re.I,
    ),
    "ph": re.compile(r"\bpH\s*(?:value\s*)?(?:of|was|were|=|:|is)?\s*(\d+(?:\.\d+)?)", re.I),
    "temperature": re.compile(r"(-?\d+(?:\.\d+)?)\s*°\s*C|(-?\d+(?:\.\d+)?)\s*degrees?\s+C", re.I),
    "collection_date": re.compile(
        r"(?:collected|sampled|sampling|coring)\s+(?:on|in|during)\s+"
        r"([A-Z][a-z]+\s+\d{4}|\d{1,2}\s+[A-Z][a-z]+\s+\d{4}|[A-Z][a-z]+\s+\d{1,2},?\s+\d{4})"
    ),
    "sample_type": re.compile(
        r"\b(bulk\s+soil|rhizosphere\s+soil|rhizoplane|hyphosphere\s+soil|sediment|groundwater|"
        r"surface\s+water|activated\s+sludge|stool|faeces|feces|manure|compost|biofilm)\b",
        re.I,
    ),
    "latitude": re.compile(r"(\d{1,2}(?:\.\d+)?)\s*°?\s*([NS])\b"),
    "longitude": re.compile(r"(\d{1,3}(?:\.\d+)?)\s*°?\s*([EW])\b"),
}


def _normalise(field: str, match: re.Match[str]) -> Any:
    """The value a match carries, in a comparable form."""
    if field == "depth":
        value = float(match.group(1))
        return value * 100 if match.group(2).lower() == "m" else value
    if field in ("ph", "temperature"):
        value = match.group(1) if match.group(1) is not None else match.group(2)
        return float(value)
    if field == "sample_type":
        return " ".join(match.group(1).lower().split())
    if field in ("latitude", "longitude"):
        value = float(match.group(1))
        hemi = match.group(2).upper()
        return -value if hemi in ("S", "W") else value
    return match.group(1).strip()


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


def merge_fields(archive: dict[str, Any], prose: str) -> dict[str, Any]:
    """Field, to value, source and any conflict, merging the archive record with the paper text.

    The archive value stands and the paper is recorded beside it, because the archive is the
    structured record and a paper restates a subset. A paper value in a field the archive does
    not carry is an addition, and the sentence it came from travels with it.
    """
    merged: dict[str, Any] = {}
    for field, value in (archive or {}).items():
        if value in (None, ""):
            continue
        merged[field] = {"value": value, "source": "archive"}
    text = prose or ""
    for field, pattern in PROSE_PATTERNS.items():
        match = pattern.search(text)
        if not match:
            continue
        found = _normalise(field, match)
        if found is None:
            continue
        snippet = " ".join(match.group(0).split())[:120]
        current = merged.get(field)
        if current is None:
            merged[field] = {"value": found, "source": "paper", "evidence": snippet}
        elif _same(current["value"], found):
            current.setdefault("also_in", "paper")
        else:
            current["conflict"] = {"paper": found, "evidence": snippet}
    return merged


def summarise(merged: dict[str, Any]) -> dict[str, int]:
    """Counts for a release: how many fields the paper added, and how many it contradicts."""
    added = sum(1 for value in merged.values() if value.get("source") == "paper")
    conflicts = sum(1 for value in merged.values() if "conflict" in value)
    return {"fields": len(merged), "from_paper": added, "conflicts": conflicts}
