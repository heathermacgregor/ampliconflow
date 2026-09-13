"""A person's decisions about a study's papers, kept in a small JSON file.

The automatic pass never blocks: it writes its matches and its leads, and a person may
accept a lead or reject a false one whenever it suits them. The decisions live in one file
per study, small enough to edit by hand:

    {
      "accept": ["10.1/abc", "42576824"],
      "reject": ["10.2/xyz"]
    }

An identifier is a DOI, a PMID or a PMC id; case does not matter. An accepted paper the
search never found is fetched by that identifier, so "point the engine at a known match"
costs nothing more than the DOI. Nothing here overrides the reads: a review adds papers,
it never edits the fields a release carries.
"""

from __future__ import annotations

import json
from pathlib import Path

from pydantic import BaseModel, Field


class Review(BaseModel):
    """What a person accepted and rejected for one study."""

    accept: list[str] = Field(default_factory=list)
    reject: list[str] = Field(default_factory=list)

    def is_empty(self) -> bool:
        return not self.accept and not self.reject

    def rejected(self) -> set[str]:
        return {item.strip().lower() for item in self.reject if item.strip()}


def load_review(path: str | Path | None) -> Review:
    """Read a review file; a missing, empty or broken file is an empty review."""
    if path is None:
        return Review()
    file = Path(path)
    if not file.exists():
        return Review()
    try:
        data = json.loads(file.read_text() or "{}")
    except ValueError:
        return Review()
    return Review.model_validate(data if isinstance(data, dict) else {})


def save_review(path: str | Path, review: Review) -> None:
    """Write a review file, creating its directory, one key per line is not needed."""
    file = Path(path)
    file.parent.mkdir(parents=True, exist_ok=True)
    file.write_text(json.dumps(review.model_dump(), indent=2) + "\n")


def merge_review(review: Review, *, accept: list[str], reject: list[str]) -> Review:
    """One review with the new decisions added, newest last, without duplicates."""

    def extend(current: list[str], extra: list[str]) -> list[str]:
        seen = {item.strip().lower() for item in current}
        for item in extra:
            value = item.strip()
            if value and value.lower() not in seen:
                current.append(value)
                seen.add(value.lower())
        return current

    return Review(
        accept=extend(list(review.accept), accept),
        reject=extend(list(review.reject), reject),
    )


def identifier_query(identifier: str) -> str:
    """A Europe PMC query that names one paper by its DOI, PMID or PMC id."""
    text = identifier.strip()
    if text.upper().startswith("PMC"):
        return f"PMCID:{text}"
    if text.isdigit():
        return f"EXT_ID:{text}"
    return f'DOI:"{text}"'
