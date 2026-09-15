"""Join a paper's tables to the study's samples, using every identifier the archive has.

The row count is a hint, not the test: a table with as many rows as there are samples is
worth a look, nothing more. The real work is the join. The archive gives us, per sample and
per run, accessions and a body of attributes (title, description, isolation source,
treatment, host, depth...). A paper or supplement table names its samples with those same
accessions, or with the words the submitters put in those attributes. So this builds an
index from the archive metadata and tries to match each table column against it, then says
which column joined, how, and how strongly. It flags candidates; it never claims a mapping.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

# Accession shapes worth pulling out of a cell: ENA/SRA/DDBJ sample, run, study, experiment.
_ACCESSION = re.compile(
    r"\b((?:SAM[A-Z]?\d{4,})|(?:[SED]RR\d{5,})|(?:[SED]RX\d{5,})|(?:PRJ[EDN][AB]?\d{4,}))\b"
)
_SPLIT = re.compile(r"[^0-9a-z]+")

# How a match was made, strongest first. `row_count` is the hint, not a join.
ACCESSION = "accession"
ATTRIBUTE = "attribute"
ROW_COUNT = "row_count"
NONE = "none"

_STRENGTH = {ACCESSION: 1.0, ATTRIBUTE: 0.7, ROW_COUNT: 0.3, NONE: 0.0}

# Attribute names that usually carry a human label for the sample, in the order we prefer.
LABEL_KEYS = (
    "sample_title",
    "title",
    "description",
    "sample_description",
    "isolation_source",
    "host",
    "strain",
    "cultivar",
    "treatment",
    "sample_alias",
    "alias",
    "sample_name",
    "library_name",
    "environment_material",
    "environmental_medium",
    "sample_attribute",
)


def _norm(value: Any) -> str:
    """A comparison form: lowercase, punctuation flattened to single spaces."""
    return " ".join(_SPLIT.split(str(value or "").lower())).strip()


def _tokens(value: Any) -> set[str]:
    return {token for token in _norm(value).split() if len(token) > 1}


class SampleIndex:
    """Every accession and every attribute value the archive carries, per sample.

    Built from the run directory's own tables, so the join uses exactly what the release
    ships: `metadata/<study>.samples.json` and `metadata/<study>.runs.json`.
    """

    def __init__(self) -> None:
        self.by_accession: dict[str, str] = {}  # accession (any level) -> sample
        self.by_phrase: dict[str, set[str]] = {}  # normalized attribute value -> samples
        self.by_token: dict[str, set[str]] = {}  # one word of an attribute -> samples
        self.labels: dict[str, set[str]] = {}  # sample -> its human labels
        self.samples: set[str] = set()
        self.runs_of: dict[str, set[str]] = {}

    # -- building ----------------------------------------------------------
    def add_sample(self, sample: str, attributes: Mapping[str, Any] | None = None) -> None:
        self.samples.add(sample)
        self.by_accession.setdefault(sample, sample)
        self.labels.setdefault(sample, set())
        for key, value in (attributes or {}).items():
            if value in (None, "", []):
                continue
            if isinstance(value, (list, tuple, set)):
                values = list(value)
            else:
                values = [value]
            for item in values:
                self._index_value(sample, str(item), key)

    def add_run(self, run: str, sample: str) -> None:
        self.by_accession.setdefault(run, sample)
        self.runs_of.setdefault(sample, set()).add(run)

    def _index_value(self, sample: str, value: str, key: str) -> None:
        if _ACCESSION.fullmatch(value.strip()):
            self.by_accession.setdefault(value.strip(), sample)
        phrase = _norm(value)
        if phrase:
            self.by_phrase.setdefault(phrase, set()).add(sample)
        for token in _tokens(value):
            self.by_token.setdefault(token, set()).add(sample)
        if key in LABEL_KEYS and phrase:
            self.labels.setdefault(sample, set()).add(phrase)

    @classmethod
    def from_tables(
        cls, samples: Sequence[Mapping[str, Any]], runs: Sequence[Mapping[str, Any]] | None = None
    ) -> SampleIndex:
        """From the ingest tables: samples.json rows, and optionally the run rows."""
        index = cls()
        for row in samples:
            accession = str(row.get("sample_accession") or row.get("accession") or "").strip()
            if accession:
                index.add_sample(accession, row)
        for row in runs or []:
            run = str(row.get("run_accession") or "").strip()
            sample = str(row.get("sample_accession") or "").strip()
            if run and sample:
                index.add_run(run, sample)
        return index

    # -- matching ----------------------------------------------------------
    def match_value(self, value: Any) -> tuple[str, str] | None:
        """(sample, how) for one cell, or None. Accessions beat attribute words."""
        text = str(value or "").strip()
        if not text:
            return None
        if text in self.by_accession:
            return self.by_accession[text], ACCESSION
        for accession in _ACCESSION.findall(text):
            if accession in self.by_accession:
                return self.by_accession[accession], ACCESSION
        phrase = _norm(text)
        hits = self.by_phrase.get(phrase)
        if hits and len(hits) < len(self.samples):
            return sorted(hits)[0], ATTRIBUTE
        tokens = _tokens(text)
        if tokens:
            shared: set[str] = set(self.samples)
            for token in tokens:
                shared &= self.by_token.get(token, set())
            # Only distinctive words count: a word every sample carries joins nothing.
            if shared and len(shared) < len(self.samples):
                return sorted(shared)[0], ATTRIBUTE
        return None


@dataclass
class ColumnJoin:
    """What one table column joins to."""

    name: str
    matched: dict[str, str]  # sample -> the table value that matched it
    how: str = NONE
    example: str = ""

    @property
    def count(self) -> int:
        return len(self.matched)

    def as_dict(self) -> dict[str, Any]:
        return {
            "column": self.name,
            "how": self.how,
            "matched": self.count,
            "example": self.example,
        }


@dataclass
class Reconciliation:
    """A table judged against the archive, with the reason it was flagged."""

    label: str
    rows: int
    samples: int
    columns: list[str] = field(default_factory=list)
    joins: list[ColumnJoin] = field(default_factory=list)
    hints: list[str] = field(default_factory=list)
    note: str = ""

    @property
    def best_join(self) -> ColumnJoin | None:
        return max(self.joins, key=lambda join: (join.count, _STRENGTH[join.how]), default=None)

    @property
    def how(self) -> str:
        join = self.best_join
        return join.how if join and join.count else (ROW_COUNT if self.hints else NONE)

    @property
    def matched(self) -> list[str]:
        join = self.best_join
        return sorted(join.matched) if join else []

    @property
    def confidence(self) -> float:
        join = self.best_join
        if join and join.count:
            coverage = join.count / max(self.samples, 1)
            return round(min(1.0, _STRENGTH[join.how] * (0.5 + 0.5 * coverage)), 3)
        return _STRENGTH[ROW_COUNT] if self.hints else 0.0

    @property
    def flagged(self) -> bool:
        """Worth a look: a join, or the row-count hint on a table big enough to be data."""
        return bool(self.best_join and self.best_join.count) or bool(self.hints)

    def as_dict(self) -> dict[str, Any]:
        return {
            "label": self.label,
            "rows": self.rows,
            "samples": self.samples,
            "flagged": self.flagged,
            "how": self.how,
            "confidence": self.confidence,
            "matched": self.matched[:20],
            "matched_count": len(self.matched),
            "joins": [join.as_dict() for join in sorted(self.joins, key=lambda j: -j.count)],
            "hints": self.hints,
            "columns": len(self.columns),
            "note": self.note,
        }


def _column_values(rows: Sequence[Sequence[str]], position: int) -> list[str]:
    return [str(row[position]).strip() if position < len(row) else "" for row in rows]


def reconcile(
    label: str,
    columns: Sequence[str],
    rows: Sequence[Sequence[str]],
    index: SampleIndex,
    *,
    min_rows: int = 3,
) -> Reconciliation:
    """Join every column of a table against the archive index.

    Every column is tried, because a paper's identifier column is rarely named in a way we
    can recognise. The strongest column is kept, plus the row-count hint when it applies.
    """
    body = [row for row in rows if any(str(cell or "").strip() for cell in row)]
    result = Reconciliation(
        label=label,
        rows=len(body),
        samples=len(index.samples),
        columns=[str(name) for name in columns],
    )
    if len(body) < min_rows:
        result.note = f"fewer than {min_rows} rows; too small to be a sample table"
        return result

    width = max((len(row) for row in body), default=0)
    for position in range(width):
        name = (
            result.columns[position] if position < len(result.columns) else f"column {position + 1}"
        )
        matched: dict[str, str] = {}
        how = NONE
        example = ""
        for value in _column_values(body, position):
            found = index.match_value(value)
            if found is None:
                continue
            sample, kind = found
            if sample in matched:
                continue
            matched[sample] = value
            if _STRENGTH[kind] > _STRENGTH[how]:
                how, example = kind, value
        if matched:
            result.joins.append(ColumnJoin(name=name, matched=matched, how=how, example=example))

    if result.rows == len(index.samples):
        result.hints.append("row count equals the sample count")
    if not result.joins:
        result.note = "no column joins to the archive on accessions or attributes"
    elif len(result.matched) < len(index.samples):
        result.note = f"{len(result.matched)} of {len(index.samples)} samples joined"
    else:
        result.note = "every sample joined"
    return result


def reconcile_table(table: Any, index: SampleIndex, *, min_rows: int = 3) -> Reconciliation:
    """`reconcile` for a `SupplementTable` (or anything with label/columns/rows)."""
    return reconcile(
        getattr(table, "label", "table"),
        getattr(table, "columns", []),
        getattr(table, "rows", []),
        index,
        min_rows=min_rows,
    )


def best(tables: Iterable[Any], index: SampleIndex) -> Reconciliation | None:
    """The strongest candidate among several tables, or None when none is flagged."""
    ranked = [reconcile_table(table, index) for table in tables]
    flagged = [item for item in ranked if item.flagged]
    if not flagged:
        return None
    order = {ACCESSION: 3, ATTRIBUTE: 2, ROW_COUNT: 1, NONE: 0}
    return max(flagged, key=lambda item: (order[item.how], item.confidence, item.rows))
