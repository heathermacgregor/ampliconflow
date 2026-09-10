"""Primer reference data: packaged probeBase snapshot, with provenance.

Origin: workflow_16s/src/workflow_16s/primer_db.py @ de25d93 (read-only copy).
Adopted: the reference data (175 entries, probeBase accessions pB-*).
Adapted: numeric fields normalised to float|None, name lookup indexed,
patterns compiled lazily from the sequence instead of trusting the stored
regex string, duplicate names exposed as explicit variants.
See PROVENANCE.md for the full ledger.
"""

from __future__ import annotations

import functools
import json
import re
from importlib import resources
from typing import Any

from pydantic import BaseModel, Field

SNAPSHOT_RESOURCE = "data/primer_snapshot.json"

IUPAC_TO_REGEX = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",
    "R": "[AG]",
    "Y": "[CT]",
    "S": "[GC]",
    "W": "[AT]",
    "K": "[GT]",
    "M": "[AC]",
    "B": "[CGT]",
    "D": "[AGT]",
    "H": "[ACT]",
    "V": "[ACG]",
    "N": "[ACGT]",
}

_NUMERIC = ("tm", "gc", "length_nt", "cov_bac", "cov_arc", "cov_euk")


class Primer(BaseModel):
    """One probeBase primer/probe entry."""

    name: str
    seq: str
    direction: str | None = None
    specificity: str | None = None
    position: str | None = None
    accession: str | None = None
    alm_name: str | None = None
    tm: float | None = None
    gc: float | None = None
    length_nt: int | None = None
    coverage: dict[str, float | None] = Field(default_factory=dict)
    legacy: dict[str, Any] = Field(default_factory=dict)

    def pattern(self) -> re.Pattern[str]:
        """IUPAC-aware regex, compiled once from `seq` and cached."""
        return _compile(self.seq)


def _to_float(value: Any) -> float | None:
    if value is None:
        return None
    text = str(value).strip()
    if text in ("", "-", "NA", "N/A"):
        return None
    try:
        return float(text)
    except ValueError:
        return None


def _to_int(value: Any) -> int | None:
    f = _to_float(value)
    return None if f is None else int(f)


def _normalise(entry: dict[str, Any]) -> Primer:
    return Primer(
        name=entry["name"],
        seq=entry["seq"],
        direction=entry.get("dir"),
        specificity=entry.get("spec"),
        position=entry.get("pos"),
        accession=entry.get("accession"),
        alm_name=entry.get("alm_name"),
        tm=_to_float(entry.get("tm")),
        gc=_to_float(entry.get("gc")),
        length_nt=_to_int(entry.get("length_nt")),
        coverage={
            "bacteria": _to_float(entry.get("cov_bac")),
            "archaea": _to_float(entry.get("cov_arc")),
            "eukarya": _to_float(entry.get("cov_euk")),
        },
        legacy=dict(entry),
    )


@functools.lru_cache(maxsize=1)
def load_snapshot() -> dict[str, Any]:
    """Load the packaged snapshot (cached). Returns the raw payload."""
    path = resources.files("ampliconflow").joinpath(SNAPSHOT_RESOURCE)
    return json.loads(path.read_text(encoding="utf-8"))


@functools.lru_cache(maxsize=1)
def primers() -> tuple[Primer, ...]:
    """All primers in snapshot order."""
    return tuple(_normalise(e) for e in load_snapshot()["entries"])


@functools.lru_cache(maxsize=1)
def by_name() -> dict[str, tuple[Primer, ...]]:
    """Name index. Duplicate names map to all variants (order preserved)."""
    index: dict[str, list[Primer]] = {}
    for primer in primers():
        index.setdefault(primer.name.upper(), []).append(primer)
    return {k: tuple(v) for k, v in index.items()}


def get(name: str) -> Primer | None:
    """First primer with this name (case-insensitive), or None."""
    variants = by_name().get(name.upper().strip())
    return variants[0] if variants else None


def variants(name: str) -> tuple[Primer, ...]:
    """All primers sharing this name."""
    return by_name().get(name.upper().strip(), ())


def duplicate_names() -> list[str]:
    return list(load_snapshot()["duplicate_names"])


@functools.cache
def _compile(seq: str) -> re.Pattern[str]:
    expression = "".join(IUPAC_TO_REGEX.get(base.upper(), base) for base in seq)
    return re.compile(expression, re.IGNORECASE)
