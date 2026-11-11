"""Per-run metadata with provenance.

Every field is a value plus where it came from: a source, the time it was retrieved, and a
hash of the raw payload it came from. This is the layer docs/metadata-plan.md describes.

Rules, in the order the plan sets them:

- each field carries value, source, retrieved_at and payload hash;
- conflicting values are kept, not resolved silently. The documented source order decides
  which value is primary (FIELD_SOURCES, earlier wins); the rest are kept as alternates and
  the field is listed in `conflicts`;
- the column naming schema is snake_case with units in the name where a unit applies;
- bookkeeping, free text and internal identifiers are dropped (should_drop);
- method is a per-run property, so nothing here is study-level.

Nothing is invented: a field with no value from any source is simply absent.
"""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass, field, replace
from typing import Any

DETECTED = "detected_from_reads"
PUBLICATION = "publication"
ARCHIVE = "archive_metadata"

# Documented source order per field: earlier wins. A source not listed ranks last.
FIELD_SOURCES: dict[str, tuple[str, ...]] = {
    "target_gene": (DETECTED, PUBLICATION, ARCHIVE),
    "subfragment": (DETECTED, PUBLICATION, ARCHIVE),
    "primers": (DETECTED, PUBLICATION, ARCHIVE),
    "platform": (ARCHIVE, DETECTED),
    "instrument_model": (ARCHIVE, DETECTED),
    # A run's chemistry follows its declared instrument model (deterministic), and the
    # read-based fingerprint only fills in when the archive declares no model. The other way
    # round made one study look like several methods: measured on the Lawrencium run, runs on
    # one instrument were split 60% one chemistry and some another, because a 1000-read
    # statistic decided the method key for each run on its own.
    "chemistry": (ARCHIVE, DETECTED),
    "library_strategy": (ARCHIVE, PUBLICATION),
    "library_layout": (DETECTED, ARCHIVE),
    "library_source": (ARCHIVE, PUBLICATION),
    "library_selection": (ARCHIVE, PUBLICATION),
    "mean_read_length": (DETECTED, ARCHIVE),
}

# Source fields we never carry: submission bookkeeping, free text, internal identifiers.
DROP_PREFIXES = (
    "submission_",
    "internal_",
    "contributor",
    "submitter",
    "center_name",
    "broker_name",
    "checklist",
    "study_alias",
    "first_public",
    "last_updated",
)
DROP_EXACT = frozenset({"description", "remarks", "comment", "status"})


def should_drop(source_field: str) -> bool:
    """Whether a source field is on the drop list."""
    name = source_field.strip().lower()
    return name in DROP_EXACT or name.startswith(DROP_PREFIXES)


# Source field -> our column, matched case-insensitively. A field not listed and not on the
# drop list keeps its own lower-cased name. Units live in the column name (depth_m).
COLUMN_MAP: dict[str, str] = {
    "instrument_platform": "platform",
    "instrument_model": "instrument_model",
    "library_strategy": "library_strategy",
    "library_source": "library_source",
    "library_selection": "library_selection",
    "library_layout": "library_layout",
    "target_gene": "target_gene",
    "read_count": "read_count",
    "base_count": "base_count",
    "collection_date": "collection_date",
    "latitude": "latitude",
    "longitude": "longitude",
    "lat": "latitude",
    "lon": "longitude",
    "depth": "depth_m",
    "country": "country",
    "host": "host",
    "environment_biome": "environment",
    "environment_material": "environment",
    "environment_feature": "environment",
    "environment_site": "environment",
    # Partial-fill fields the ENA column survey named as worth carrying
    # (docs/metadata-coverage.md); units in the column name where one applies.
    "sample_title": "sample_title",
    "project_name": "project_name",
    "isolation_source": "isolation_source",
    "altitude": "altitude_m",
    "environmental_medium": "environment",
    "broad_scale_environmental_context": "environment",
    "local_environmental_context": "environment",
    # Measurement fields: not filled in the studies the column survey sampled, but they
    # are ordinary ENA columns, so carry them when present. A 0% survey row means "not in
    # this sample", never "never populated in ENA".
    "ph": "ph",
    "temperature": "temperature",
    "salinity": "salinity",
    "elevation": "elevation_m",
}


_NON_ALNUM = re.compile(r"[^a-z0-9]+")


def snake(name: str) -> str:
    """Our column name for a source field.

    A mapped name uses the mapping; otherwise the name is lower-cased and every run of
    non-alphanumeric characters becomes a single underscore, so a submitted BioSample tag
    such as "Soil type" or "Chemical oxygen demand (g/kg)" becomes a valid column name.
    """
    key = name.strip().lower()
    if key in COLUMN_MAP:
        return COLUMN_MAP[key]
    return _NON_ALNUM.sub("_", key).strip("_")


def map_archive_fields(raw: dict[str, Any]) -> dict[str, Any]:
    """Map raw source fields (ENA, BioSample) to our columns, dropping bookkeeping.

    A field with no value is skipped. When two source fields map to the same column
    (environment_biome and environment_material, say) the first non-null value wins; the
    caller can reconcile the rest if it cares.
    """
    mapped: dict[str, Any] = {}
    for name, value in raw.items():
        if value is None or should_drop(name):
            continue
        mapped.setdefault(snake(name), value)
    return mapped


def payload_hash(payload: dict[str, Any] | str) -> str:
    """Stable sha256 of a raw payload, before any parsing."""
    blob = payload if isinstance(payload, str) else json.dumps(payload, sort_keys=True, default=str)
    return hashlib.sha256(blob.encode()).hexdigest()


@dataclass(frozen=True)
class Provenance:
    """Where a value came from: the source, when it was fetched, from which URL, and a
    hash of the raw payload it was parsed from."""

    source: str
    retrieved_at: str | None = None
    payload_hash: str | None = None
    source_url: str | None = None
    snippet: str | None = None  # the sentence the value was read from


@dataclass(frozen=True)
class Field:
    """One value with its provenance, plus any conflicting values."""

    name: str
    value: Any
    provenance: Provenance
    alternates: tuple[tuple[Any, Provenance], ...] = ()

    @property
    def conflicted(self) -> bool:
        return bool(self.alternates)

    def to_json(self) -> dict[str, Any]:
        return {
            "value": self.value,
            "source": self.provenance.source,
            "retrieved_at": self.provenance.retrieved_at,
            "payload_hash": self.provenance.payload_hash,
            "source_url": self.provenance.source_url,
            "alternates": [
                {
                    "value": value,
                    "source": provenance.source,
                    "retrieved_at": provenance.retrieved_at,
                    "payload_hash": provenance.payload_hash,
                    "source_url": provenance.source_url,
                }
                for value, provenance in self.alternates
            ],
        }


def _rank(name: str, source: str) -> int:
    order = FIELD_SOURCES.get(name)
    if not order:
        return 0
    return order.index(source) if source in order else len(order)


@dataclass
class RunMetadata:
    """Everything we know about one run, each field with its provenance."""

    run_accession: str
    fields: dict[str, Field] = field(default_factory=dict)

    def add(
        self,
        name: str,
        value: Any,
        *,
        source: str,
        retrieved_at: str | None = None,
        payload_hash: str | None = None,
        source_url: str | None = None,
    ) -> None:
        """Add a value. None is ignored; a conflict is kept and ranked, not overwritten."""
        if value is None:
            return
        new = Field(name, value, Provenance(source, retrieved_at, payload_hash, source_url))
        existing = self.fields.get(name)
        if existing is None:
            self.fields[name] = new
            return
        if existing.value == value:
            return
        if _rank(name, source) < _rank(name, existing.provenance.source):
            self.fields[name] = replace(
                new, alternates=existing.alternates + ((existing.value, existing.provenance),)
            )
        else:
            self.fields[name] = replace(
                existing, alternates=existing.alternates + ((value, new.provenance),)
            )

    @property
    def conflicts(self) -> tuple[str, ...]:
        """Fields whose sources disagree."""
        return tuple(name for name, item in self.fields.items() if item.conflicted)

    def value(self, name: str) -> Any | None:
        item = self.fields.get(name)
        return None if item is None else item.value

    def columns(self) -> dict[str, Any]:
        """The snake_case columns for this run, one per present field."""
        return {name: item.value for name, item in sorted(self.fields.items())}

    def to_json(self) -> dict[str, Any]:
        return {
            "run_accession": self.run_accession,
            "columns": self.columns(),
            "conflicts": list(self.conflicts),
            "fields": {name: item.to_json() for name, item in sorted(self.fields.items())},
        }


def from_payload(
    run_accession: str,
    payload: dict[str, Any],
    *,
    archive: dict[str, Any] | None = None,
    retrieved_at: str | None = None,
    archive_hash: str | None = None,
    source_url: str | None = None,
) -> RunMetadata:
    """Build run metadata from a QC payload, then layer any archive fields on top.

    The payload is what our checkers measured, so those values are `detected_from_reads`.
    Archive fields may be raw source names (from ENA or BioSample); `map_archive_fields`
    renames them to our columns and drops the bookkeeping fields.
    """
    metadata = RunMetadata(run_accession)
    identity = payload.get("identity") or {}
    if identity.get("call") == "16S":
        metadata.add("target_gene", "16S", source=DETECTED)

    verdict = payload.get("verdict") or {}
    metadata.add("subfragment", verdict.get("subfragment"), source=DETECTED)
    primers = verdict.get("primers") or []
    if primers:
        metadata.add("primers", tuple(sorted(primers)), source=DETECTED)

    instrument = payload.get("instrument") or {}
    metadata.add("platform", instrument.get("platform"), source=DETECTED)

    fingerprint = payload.get("fingerprint") or {}
    # Corroboration only: the declared model decides, and this fills in when nothing is
    # declared. `qc.instrument.verify_instrument` reports the two when they disagree.
    metadata.add("chemistry", fingerprint.get("chemistry"), source=DETECTED)

    reads = payload.get("reads") or {}
    if reads.get("length_mean"):
        metadata.add("mean_read_length", round(float(reads["length_mean"]), 1), source=DETECTED)

    files = payload.get("files") or []
    metadata.add("library_layout", "paired" if len(files) >= 2 else "single", source=DETECTED)

    from .qc.instrument import chemistry_family

    for name, value in map_archive_fields(archive or {}).items():
        if name == "instrument_model":
            family = chemistry_family(str(value or ""))
            if family:
                metadata.add("chemistry", family, source=ARCHIVE)
        metadata.add(
            name,
            value,
            source=ARCHIVE,
            retrieved_at=retrieved_at,
            payload_hash=archive_hash,
            source_url=source_url,
        )
    return metadata
