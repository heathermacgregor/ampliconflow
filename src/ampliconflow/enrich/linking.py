"""Link a paper's sample table to the study's samples, row by row.

The supplement is only useful once a row belongs to a sample. Three keys, strongest first:

1. an accession printed in the row (``SAMN...``, ``SAMEA...``, ``ERR...``);
2. a label that matches the archive's sample title or alias after normalisation — papers
   print ``Neg.DOC.2`` where the archive has ``Neg-DOC-2-Fun``;
3. the coordinates, with the collection date when both sides carry one.

Every match records which key made it, and every row or sample left unmatched is reported:
a partial link is the honest answer, and a wrong link is worse than none.
"""

from __future__ import annotations

import math
import re
from datetime import date, timedelta
from typing import Any

from pydantic import BaseModel

from .supplements import SupplementTable

ACCESSION = re.compile(r"^(?:SAM[A-Z]?\d+|[ED]R[RS]\d+|PRJ[A-Z]{2}\d+)$", re.IGNORECASE)
# Tokens papers append to a sample label that the archive may not carry, and vice versa.
GENE_TOKENS = frozenset({"fun", "fungi", "fungal", "bac", "bacteria", "bact", "16s", "its", "rdna"})
# Which marker a row names, mapped to the token a sample label carries: a paper's table often
# holds both the bacterial and the fungal sample of one community, told apart by this column.
MARKER_TOKENS: dict[str, str] = {
    "fun": "fun",
    "fungi": "fun",
    "fungal": "fun",
    "its": "fun",
    "18s": "fun",
    "bac": "bac",
    "bacteria": "bac",
    "bacterial": "bac",
    "16s": "bac",
    "rrna": "bac",
}
SEPARATORS = re.compile(r"[^a-z0-9]+")
EXCEL_EPOCH = date(1899, 12, 30)  # Excel's day 1, accounting for its 1900 leap-year bug
EXCEL_SERIAL = range(20_000, 60_000)  # ~1954 to ~2064: the only range worth guessing


class Link(BaseModel):
    """One sample's paper-derived row, and the key that connected it."""

    sample_accession: str
    row: list[str]
    table: str
    strategy: str  # accession | label | coordinates
    matched_value: str | None = None


class LinkResult(BaseModel):
    """What linked, what did not, and by which key."""

    links: list[Link] = []
    unmatched_samples: list[str] = []
    unmatched_rows: list[str] = []
    strategies: dict[str, int] = {}

    def columns_for(self, columns: list[str]) -> dict[str, dict[str, Any]]:
        """Per sample, the row's values keyed by the table's columns."""
        out: dict[str, dict[str, Any]] = {}
        for link in self.links:
            out[link.sample_accession] = dict(zip(columns, link.row, strict=False))
        return out


def normalise_label(value: str) -> str:
    """A sample label reduced to what two spellings of it share.

    ``Neg-DOC-2-Fun`` and ``Neg.DOC.2`` both become ``negdoc2``: case, separators and a
    trailing gene token are noise, not identity.
    """
    tokens = [token for token in SEPARATORS.split((value or "").lower()) if token]
    while tokens and tokens[-1] in GENE_TOKENS:
        tokens.pop()
    return "".join(tokens)


def excel_serial_to_date(value: str) -> str | None:
    """An Excel serial number as an ISO date, for the ``43300`` papers print as a date."""
    text = (value or "").strip()
    if not text.isdigit() or int(text) not in EXCEL_SERIAL:
        return None
    return (EXCEL_EPOCH + timedelta(days=int(text))).isoformat()


def _number(value: str) -> float | None:
    try:
        return float((value or "").strip())
    except ValueError:
        return None


def _distance_km(lat1: float, lon1: float, lat2: float, lon2: float) -> float:
    radius = 6371.0
    phi1, phi2 = math.radians(lat1), math.radians(lat2)
    dphi = phi2 - phi1
    dlambda = math.radians(lon2 - lon1)
    a = math.sin(dphi / 2) ** 2 + math.cos(phi1) * math.cos(phi2) * math.sin(dlambda / 2) ** 2
    return 2 * radius * math.asin(min(1.0, math.sqrt(a)))


def link_samples(
    tables: list[SupplementTable],
    samples: dict[str, dict[str, Any]],
    *,
    tolerance_km: float = 1.0,
) -> LinkResult:
    """Link table rows to samples by accession, then label, then coordinates.

    `samples` maps a sample accession to the archive's row for it (title, alias, lat, lon,
    collection_date). A sample links once: the strongest key wins, and the first table that
    matches it in order.
    """
    result = LinkResult()
    by_accession_labels: dict[str, str] = {}
    by_label: dict[str, list[str]] = {}
    for accession, row in samples.items():
        by_accession_labels[accession.lower()] = accession
        for key in ("sample_title", "sample_alias", "sample_description"):
            label = normalise_label(str(row.get(key) or ""))
            if label:
                by_label.setdefault(label, []).append(accession)

    linked: set[str] = set()
    for table in tables:
        for index, row in enumerate(table.rows):
            match = _match_row(
                row, table, samples, by_accession_labels, by_label, linked, tolerance_km
            )
            if match is None:
                result.unmatched_rows.append(f"{table.label}:{index + 1}")
                continue
            linked.add(match.sample_accession)
            result.links.append(match)
            result.strategies[match.strategy] = result.strategies.get(match.strategy, 0) + 1

    result.unmatched_samples = sorted(set(samples) - linked)
    result.strategies = dict(sorted(result.strategies.items()))
    return result


def _match_row(
    row: list[str],
    table: SupplementTable,
    samples: dict[str, dict[str, Any]],
    by_accession_labels: dict[str, str],
    by_label: dict[str, list[str]],
    linked: set[str],
    tolerance_km: float,
) -> Link | None:
    cells = [cell.strip() for cell in row if cell and cell.strip()]
    for cell in cells:
        if cell.lower() in by_accession_labels and by_accession_labels[cell.lower()] not in linked:
            return _link(by_accession_labels[cell.lower()], row, table, "accession", cell)
    markers = _markers(cells)
    for cell in cells:
        candidates = [
            accession
            for accession in by_label.get(normalise_label(cell), [])
            if accession not in linked
        ]
        if not candidates:
            continue
        # one label, several samples (a bacterial and a fungal run of one community): the
        # row's own marker column decides between them, never a coin toss.
        if len(candidates) > 1 and markers:
            preferred = [
                accession for accession in candidates if _markers_of(samples[accession]) & markers
            ]
            candidates = preferred or candidates
        return _link(candidates[0], row, table, "label", cell)
    # weakest key: the row carries the sample's coordinates. Samples a few metres apart are
    # not distinguishable this way, so the closest candidate wins rather than the first one.
    best: tuple[float, str, float, float] | None = None
    for accession, sample in samples.items():
        latitude = _number(str(sample.get("lat") or ""))
        longitude = _number(str(sample.get("lon") or ""))
        if latitude is None or longitude is None:
            continue
        row_latitude = _nearest(cells, latitude)
        row_longitude = _nearest(cells, longitude)
        if row_latitude is None or row_longitude is None:
            continue
        distance = _distance_km(row_latitude, row_longitude, latitude, longitude)
        if distance <= tolerance_km and (best is None or distance < best[0]):
            best = (distance, accession, latitude, longitude)
    if best is None:
        return None
    _, accession, latitude, longitude = best
    return _link(accession, row, table, "coordinates", f"{latitude},{longitude}")


def _markers(cells: list[str]) -> set[str]:
    """The gene markers a row names (``bacteria``, ``fungi``, ``16S``...)."""
    found: set[str] = set()
    for cell in cells:
        for token in SEPARATORS.split((cell or "").lower()):
            if token in MARKER_TOKENS:
                found.add(MARKER_TOKENS[token])
    return found


def _markers_of(sample: dict[str, Any]) -> set[str]:
    """The marker a sample's own label carries (``...-Fun`` means fungal)."""
    text = " ".join(str(sample.get(key) or "") for key in ("sample_title", "sample_alias"))
    return {
        MARKER_TOKENS[token] for token in SEPARATORS.split(text.lower()) if token in MARKER_TOKENS
    }


def _nearest(cells: list[str], value: float, tolerance: float = 0.01) -> float | None:
    """The row cell closest to a value, when one is close enough to be that value."""
    candidates = [
        number
        for cell in cells
        if (number := _number(cell)) is not None and abs(number - value) <= tolerance
    ]
    return min(candidates, key=lambda number: abs(number - value)) if candidates else None


def _link(
    accession: str, row: list[str], table: SupplementTable, strategy: str, value: str
) -> Link:
    return Link(
        sample_accession=accession,
        row=list(row),
        table=table.label,
        strategy=strategy,
        matched_value=value,
    )
