"""Link a paper's sample table to the study's samples, row by row.

The supplement is only useful once a row belongs to a sample. Three keys, strongest first:

1. an accession printed in the row (``SAMN...``, ``SAMEA...``, ``ERR...``);
2. a label that matches the archive's sample title, alias or description: first the
   archive's own spelling after normalisation (``Neg.DOC.2`` finds ``Neg-DOC-2-Fun``), then a
   looser spelling of it, because naming differs by digits and separators as well
   (``R1`` finds ``R_001``, ``S1A3`` finds ``S1_A_3``) and the strategy records which one hit;
3. the coordinates, with the collection date when both sides carry one.

Every match records which key made it, and every row or sample left unmatched is reported:
a partial link is the honest answer, and a wrong link is worse than none.
"""

from __future__ import annotations

import math
import re
import unicodedata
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
# A run of digits, so `R_001` and `R1` can be recognised as one identity.
_NUMERIC = re.compile(r"(\d+)")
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


# A label is short. A long value is a sentence from a description, not a sample name.
LABEL_MAX_LENGTH = 40


def row_labels(row: dict[str, Any]) -> list[str]:
    """Every place an archive row can name a sample.

    A sample has a title, alias and description; so does its experiment, and its run. A
    submitter's own identifier can sit in any of them, and each is cheap to ask for, so all of
    them are treated as labels. On top of that, every value of the sample's submitted XML
    attributes, which is where the archive's custom columns live.
    """
    values: list[str] = []
    for field in (
        "sample_title",
        "sample_alias",
        "sample_description",
        "experiment_title",
        "experiment_alias",
        "run_title",
        "run_alias",
        "description",
        "run_description",
        "library_name",
    ):
        text = str(row.get(field) or "").strip()
        if text and len(text) <= LABEL_MAX_LENGTH:
            values.append(text)
    attributes = row.get("attributes")
    if isinstance(attributes, dict):
        for value in attributes.values():
            text = str(value or "").strip()
            if text and len(text) <= LABEL_MAX_LENGTH:
                values.append(text)
    return values


def label_keys(value: str) -> tuple[str, ...]:
    """Every key a sample label can be found under, strongest first.

    Papers and archives spell one identity differently: `R_001`, `R1`, `r-1`; or `S1_A_3` and
    `S1A3`; or `Neg-DOC-2` and `Neg.DOC.2`. The first key is the compact form (case and
    separators are noise, and a trailing gene token is noise), which is what the archive's own
    aliases usually reduce to. The second drops leading zeros, so `R_001` finds `R1`. The
    third keeps the letter and number runs apart, so `S1A3` finds `S1_A_3` and `A1B2` finds
    `A_1_B_2`. A key only ever adds a candidate: the caller prefers the strongest key that
    matched, and an ambiguous row is left unlinked rather than guessed.
    """
    compact = normalise_label(value)
    if not compact:
        return ()
    keys = [compact]
    numbers_dropped = _NUMERIC.sub(lambda match: str(int(match.group(1))), compact)
    if numbers_dropped not in keys:
        keys.append(numbers_dropped)
    parts = [part for part in _NUMERIC.split(compact) if part]
    structured = ".".join(str(int(part)) if part.isdigit() else part for part in parts)
    if structured not in keys:
        keys.append(structured)
    return tuple(keys)


def label_prefix_keys(value: str) -> tuple[str, ...]:
    """Keys for an archive label that spells more than the paper does.

    A paper names a sample `Pi06` while the archive names each run of it `Pi06d.f`: the
    sample letter, then the strand. Each component of the archive's label also contributes
    its own prefixes, cut only at a non-digit boundary, so `Pi06` finds `Pi06d.f` and `Pi1`
    never finds `Pi17e.f` (2026-09-19).
    """
    keys: list[str] = []
    for component in SEPARATORS.split((value or "").lower()):
        if not _identifier_like(component):
            continue
        for index in range(2, len(component) + 1):
            if (
                index < len(component)
                and component[index].isdigit()
                and component[index - 1].isdigit()
            ):
                continue
            prefix = component[:index]
            if _identifier_like(prefix) and prefix not in keys:
                keys.append(prefix)
    return tuple(keys)


def _identifier_like(value: str) -> bool:
    """A sample id mixes letters and digits; a bare number or a word does not.

    The guard is what keeps the prefix key from matching a marker column: without it a cell
    reading `12` found a sample and a row of counts linked itself to one (2026-09-19, caught
    by `test_a_row_without_numbers_never_costs_a_scan_per_sample`).
    """
    return bool(re.search(r"[a-z]", value)) and bool(re.search(r"[0-9]", value))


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
    # Two indexes, so a link can say which kind of match it was: the archive's own spelling,
    # or a looser spelling of it (leading zeros, separators). The exact index is consulted
    # first, and a loose key only ever adds a candidate.
    by_label: dict[str, list[str]] = {}
    by_label_variant: dict[str, list[str]] = {}
    by_label_prefix: dict[str, list[str]] = {}
    for accession, row in samples.items():
        by_accession_labels[accession.lower()] = accession
        for value in row_labels(row):
            keys = label_keys(value)
            if not keys:
                continue
            by_label.setdefault(keys[0], []).append(accession)
            for key in keys[1:]:
                by_label_variant.setdefault(key, []).append(accession)
            for key in label_prefix_keys(value):
                by_label_prefix.setdefault(key, []).append(accession)

    linked: set[str] = set()
    for table in tables:
        for index, table_row in enumerate(table.rows):
            hit = _match_row(
                table_row,
                table,
                samples,
                by_accession_labels,
                by_label,
                by_label_variant,
                by_label_prefix,
                linked,
                tolerance_km,
            )
            if hit is None:
                result.unmatched_rows.append(f"{table.label}:{index + 1}")
                continue
            linked.add(hit.sample_accession)
            result.links.append(hit)
            result.strategies[hit.strategy] = result.strategies.get(hit.strategy, 0) + 1

    result.unmatched_samples = sorted(set(samples) - linked)
    result.strategies = dict(sorted(result.strategies.items()))
    return result


def samples_as_columns(
    table: SupplementTable, samples: dict[str, dict[str, Any]]
) -> SupplementTable | None:
    """A table whose columns name samples, flipped so each row is one sample's data.

    Papers publish feature tables with the samples across the top (``OTU | R_001 | R_002 |
    ...``), and the linker reads rows, so such a table links to nothing as it stands. Measured
    on rsos.181693: its supplement is exactly that shape, and the sample ids in the header are
    the only place the archive's samples are named. Flipping it puts the id in a row, where
    everything downstream (label, then coordinates) can see it. The label carries a
    `#columns` suffix so the source table is still identifiable.
    """
    labels = {
        normalise_label(str(row.get(key) or ""))
        for row in samples.values()
        for key in ("sample_title", "sample_alias", "sample_description")
    }
    labels.discard("")
    if len(table.columns) < 2 or not table.rows:
        return None
    if not any(normalise_label(name) in labels for name in table.columns[1:]):
        return None
    header = table.columns[0] or "feature"
    flipped = SupplementTable(
        label=f"{table.label}#columns",
        caption=table.caption,
        columns=[header] + [row[0] for row in table.rows],
        rows=[
            [name] + [row[index + 1] for row in table.rows]
            for index, name in enumerate(table.columns[1:])
        ],
        likely_sample_table=True,
    )
    return flipped


# The concepts a sample table keeps repeating under different headings. A consumer of the
# link should not have to know which paper a column came from, so the heading is reduced to
# one spelling and these are mapped onto it.
COLUMN_SYNONYMS: dict[str, str] = {
    "sample": "sample_label",
    "sample_id": "sample_label",
    "sampleid": "sample_label",
    "sample_name": "sample_label",
    "samplename": "sample_label",
    "sample_label": "sample_label",
    "name": "sample_label",
    "label": "sample_label",
    "id": "sample_label",
    "lat": "latitude",
    "latitude": "latitude",
    "lon": "longitude",
    "long": "longitude",
    "longitude": "longitude",
    "date": "collection_date",
    "collection_date": "collection_date",
    "sampling_date": "collection_date",
    "site": "site",
    "location": "site",
    "locality": "site",
    "place": "site",
    "treatment": "treatment",
    "group": "treatment",
    "condition": "treatment",
    "host": "host_state",
    "host_state": "host_state",
    "state": "host_state",
    "depth": "depth",
    "biomass": "biomass",
    "dry_mass": "biomass",
    "drymass": "biomass",
    "replicate": "replicate",
    "rep": "replicate",
    "otu": "feature_id",
    "asv": "feature_id",
    "feature": "feature_id",
    "taxon": "feature_id",
}

# How many columns a table may have before its heading mapping is left out of the summary:
# a wide feature table would put thousands of entries there for no reader's benefit.
COLUMN_MAP_LIMIT = 100


def canonical_column(name: str) -> str:
    """One standard spelling for a column heading.

    Papers head the same column a dozen ways: "Sample ID", "sample.name", "SAMPLE_ID" and,
    worse, bare numbers. The heading is reduced to ascii lower snake_case, a known concept is
    mapped onto its standard name, and a heading that is only a number is named for what it
    is rather than left as `50`.
    """
    raw = str(name or "").strip()
    text = unicodedata.normalize("NFKD", raw).encode("ascii", "ignore").decode()
    wordish = re.sub(r"[^0-9a-zA-Z]+", "_", text.strip().lower()).strip("_")
    if not wordish:
        return "unnamed"
    # An identifier the paper prints (P_0510, R_001, 1101:11673:24346) is a name, not a
    # concept heading: renaming it would break the only name its reader has for it. A short
    # bare number ("50") is a headingless column, and is named for what it is.
    has_letter = bool(re.search(r"[a-zA-Z]", wordish))
    has_digit = bool(re.search(r"[0-9]", wordish))
    if has_letter and has_digit:
        return raw[:60]
    if has_digit:
        return raw[:60] if (re.search(r"[^0-9]", raw) or len(raw) > 3) else f"column_{wordish}"
    return COLUMN_SYNONYMS.get(wordish, wordish)[:60]


def canonical_columns(columns: list[str]) -> list[str]:
    """Canonical names for a table's headings, with collisions made unique."""
    out: list[str] = []
    seen: dict[str, int] = {}
    for name in columns:
        canonical = canonical_column(name)
        if canonical in seen:
            seen[canonical] += 1
            canonical = f"{canonical}_{seen[canonical]}"
        else:
            seen[canonical] = 0
        out.append(canonical)
    return out


def link_artifact(
    artifact: dict[str, Any], samples: dict[str, dict[str, Any]]
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Link an artifact's supplement tables to samples.

    Returns the per-sample payload (the table's columns, filled from the matched row) and the
    link summary (how many linked, by which key, and what stayed unmatched). Lives here rather
    than in the CLI so it can be tested without a network or a run directory.
    """
    # Both the supplement's tables and the paper's own printed tables: the methods-adjacent
    # table is often the one that carries site, treatment and date per sample.
    tables = []
    raw_tables = (artifact.get("supplement") or {}).get("tables") or []
    raw_tables = list(raw_tables) + list((artifact.get("article") or {}).get("tables") or [])
    for table in raw_tables:
        parsed = SupplementTable.model_validate(table)
        tables.append(samples_as_columns(parsed, samples) or parsed)
    # The payload is keyed by standard column names, so a consumer reads the same key from
    # every paper. The raw heading is kept in the summary (the mapping, not the table) so
    # nothing is lost, except for a wide feature table where the mapping would be huge.
    columns_by_label = {table.label: canonical_columns(table.columns) for table in tables}
    linked = link_samples(tables, samples)
    payload = {
        item.sample_accession: dict(
            zip(columns_by_label.get(item.table, []), item.row, strict=False)
        )
        for item in linked.links
    }
    renamed = {
        table.label: {
            raw: canonical
            for raw, canonical in zip(table.columns, columns_by_label[table.label], strict=False)
            if raw.strip() and canonical_column(raw) != raw.strip()
        }
        for table in tables
        if len(table.columns) <= COLUMN_MAP_LIMIT
    }
    summary = {
        "linked": len(linked.links),
        "strategies": linked.strategies,
        "unmatched_samples": linked.unmatched_samples,
        "unmatched_rows": linked.unmatched_rows,
        "columns": {label: mapping for label, mapping in renamed.items() if mapping},
        # Which table each linked sample came from, so a consumer can name its source rather
        # than calling every linked value "the archive" (2026-09-19).
        "sample_table": {item.sample_accession: item.table for item in linked.links},
    }
    return payload, summary


def _match_row(
    row: list[str],
    table: SupplementTable,
    samples: dict[str, dict[str, Any]],
    by_accession_labels: dict[str, str],
    by_label: dict[str, list[str]],
    by_label_variant: dict[str, list[str]],
    by_label_prefix: dict[str, list[str]],
    linked: set[str],
    tolerance_km: float,
) -> Link | None:
    cells = [cell.strip() for cell in row if cell and cell.strip()]
    for cell in cells:
        if cell.lower() in by_accession_labels and by_accession_labels[cell.lower()] not in linked:
            return _link(by_accession_labels[cell.lower()], row, table, "accession", cell)
    markers = _markers(cells)
    for cell in cells:
        # the strongest key that matched decides, and the strategy says which one it was
        keys = label_keys(cell)
        candidates: list[str] = []
        strategy = "label"
        if keys:
            candidates = [a for a in by_label.get(keys[0], []) if a not in linked]
        if not candidates:
            for key in keys:
                candidates = [a for a in by_label_variant.get(key, []) if a not in linked]
                if candidates:
                    strategy = "label:variant"
                    break
        if keys and not candidates and _identifier_like(keys[0]):
            for key in keys:
                candidates = [a for a in by_label_prefix.get(key, []) if a not in linked]
                if candidates:
                    strategy = "label:prefix"
                    break
        if not candidates:
            continue
        # one label, several samples (a bacterial and a fungal run of one community): the
        # row's own marker column decides between them, never a coin toss.
        if len(candidates) > 1 and markers:
            preferred = [
                accession for accession in candidates if _markers_of(samples[accession]) & markers
            ]
            candidates = preferred or candidates
        return _link(candidates[0], row, table, strategy, cell)
    # weakest key: the row carries the sample's coordinates. Samples a few metres apart are
    # not distinguishable this way, so the closest candidate wins rather than the first one.
    # The row's numbers are read once: a feature table has thousands of cells per row and the
    # per-sample scan then costs cells x samples x rows (measured: 22 minutes for one study).
    row_numbers = [number for number in (_number(cell) for cell in cells) if number is not None]
    if len(row_numbers) < 2:
        return None
    best: tuple[float, str, float, float] | None = None
    for accession, sample in samples.items():
        latitude = _number(str(sample.get("lat") or ""))
        longitude = _number(str(sample.get("lon") or ""))
        if latitude is None or longitude is None:
            continue
        row_latitude = _nearest_number(row_numbers, latitude)
        row_longitude = _nearest_number(row_numbers, longitude)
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
    text = " ".join(row_labels(sample) or [""])
    return {
        MARKER_TOKENS[token] for token in SEPARATORS.split(text.lower()) if token in MARKER_TOKENS
    }


def _nearest_number(numbers: list[float], value: float, tolerance: float = 0.01) -> float | None:
    """The closest number in `numbers`, when one is close enough to be that value."""
    best: float | None = None
    for number in numbers:
        distance = abs(number - value)
        if distance <= tolerance and (best is None or distance < abs(best - value)):
            best = number
    return best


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
