"""Reconcile a paper's tables against a release's samples.

The ask, literally: if a study has x samples and a paper table has x rows, flag it. So this
compares a table (from a supplement, a JATS `<table-wrap>`, or a PDF) with the sample set of
a release and returns a verdict. It flags; it never claims. Nothing here writes into the
release metadata: the output is evidence for a human to accept or reject, and the release
keeps saying what the archive said.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from typing import Any

# Accession shapes worth pulling out of a cell: ENA/SRA/DDBJ sample and run identifiers.
_ACCESSION = re.compile(r"\b((?:SAM[A-Z]?\d{4,})|(?:[SED]RR\d{5,})|(?:PRJ[EDN][AB]?\d{4,}))\b")

# Verdicts, strongest evidence first. `rows_match` is the count-only flag that was asked for.
IDS_MATCHED = "ids_matched"
ROWS_MATCH = "rows_match"
PARTIAL = "partial"
ROW_MISMATCH = "row_mismatch"
NO_OVERLAP = "no_overlap"
TOO_SMALL = "too_small"

FLAGGED = {IDS_MATCHED, ROWS_MATCH, PARTIAL}


@dataclass
class Reconciliation:
    """What a table looks like next to a release's samples."""

    label: str
    rows: int
    samples: int
    flag: str
    matched: list[str] = field(default_factory=list)
    missing: list[str] = field(default_factory=list)
    extra: list[str] = field(default_factory=list)
    columns: int = 0
    note: str = ""

    @property
    def flagged(self) -> bool:
        """True when the table plausibly is this study's sample table."""
        return self.flag in FLAGGED

    def as_dict(self) -> dict[str, Any]:
        return {
            "label": self.label,
            "rows": self.rows,
            "samples": self.samples,
            "flag": self.flag,
            "flagged": self.flagged,
            "matched": self.matched[:20],
            "matched_count": len(self.matched),
            "missing": self.missing[:20],
            "extra": self.extra[:20],
            "columns": self.columns,
            "note": self.note,
        }


def _normalize(value: str) -> str:
    """A sample label, freed of run suffixes and separators (`ERS1_1` -> `ERS1`)."""
    text = value.strip().strip('"').strip()
    return re.sub(r"[._-](?:r?\d+|\d+)$", "", text) if re.search(r"[._-]\d+$", text) else text


def table_accessions(rows: Iterable[Sequence[str]]) -> list[str]:
    """Every accession-shaped cell in the table, in the order it appears, deduplicated."""
    seen: dict[str, None] = {}
    for row in rows:
        for cell in row:
            for match in _ACCESSION.findall(str(cell or "")):
                seen.setdefault(match, None)
    return list(seen)


def reconcile(label: str, columns: Sequence[str], rows: Sequence[Sequence[str]],
              samples: Sequence[str], *, min_rows: int = 3) -> Reconciliation:
    """Compare one table with a study's samples.

    A table smaller than `min_rows` is not the sample table, whatever its count: it is a
    summary, a legend, or a fragment, and calling it a match would be noise.
    """
    wanted = {_normalize(sample) for sample in samples}
    wanted_lower = {sample.lower() for sample in wanted}
    body = [row for row in rows if any(str(cell or "").strip() for cell in row)]

    matched: dict[str, None] = {}
    for row in body:
        for cell in row:
            text = str(cell or "").strip()
            if not text:
                continue
            for candidate in (text, _normalize(text), *re.findall(r"\S+", text)):
                if candidate in wanted or candidate.lower() in wanted_lower:
                    matched.setdefault(candidate, None)
    accession_hits = [a for a in table_accessions(body) if a in wanted]

    result = Reconciliation(label=label, rows=len(body), samples=len(samples),
                            flag=NO_OVERLAP, columns=len(columns),
                            matched=sorted(set(matched) | set(accession_hits)))

    if result.rows < min_rows:
        result.flag = TOO_SMALL
        result.note = f"fewer than {min_rows} rows; not treated as a sample table"
        return result

    if result.matched:
        result.flag = IDS_MATCHED if len(result.matched) == len(wanted) else PARTIAL
    elif result.rows == len(samples):
        # The count-only case: the paper reports a table exactly as wide as the study.
        result.flag = ROWS_MATCH
        result.note = "row count equals the sample count; no identifiers to confirm it"
    elif result.rows != len(samples):
        result.flag = ROW_MISMATCH
        result.note = f"{result.rows} rows against {len(samples)} samples"

    if result.rows > len(samples):
        result.extra = ["(rows beyond the sample count)"]
    result.missing = sorted(wanted - set(result.matched))[:20]
    return result


def reconcile_table(table: Any, samples: Sequence[str], *, min_rows: int = 3) -> Reconciliation:
    """`reconcile` for a `SupplementTable` (or anything with label/columns/rows)."""
    return reconcile(getattr(table, "label", "table"), getattr(table, "columns", []),
                     getattr(table, "rows", []), samples, min_rows=min_rows)


def best(tables: Iterable[Any], samples: Sequence[str]) -> Reconciliation | None:
    """The strongest candidate among several tables, or None when none is flagged."""
    ranked = [reconcile_table(table, samples) for table in tables]
    flagged = [item for item in ranked if item.flagged]
    if not flagged:
        return None
    order = {IDS_MATCHED: 3, ROWS_MATCH: 2, PARTIAL: 1}
    return max(flagged, key=lambda item: (order.get(item.flag, 0), item.rows))
