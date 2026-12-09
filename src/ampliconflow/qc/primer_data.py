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
import os
import re
from datetime import datetime, timezone
from importlib import resources
from pathlib import Path
from typing import Any

from pydantic import BaseModel, Field

SNAPSHOT_RESOURCE = "data/primer_snapshot.json"
LOCAL_DB_ENV = "AMPLICONFLOW_PRIMER_DB"
LOCAL_DB_NAME = "primers_local.json"
IUPAC_BASES = set("ACGTURYSWKMBDHVN")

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
    """All primers: the packaged snapshot in order, then the local additions.

    Local entries come last so a user addition can never shadow a snapshot name by
    accident, and they carry their own provenance in `legacy`.
    """
    snapshot = tuple(_normalise(e) for e in load_snapshot()["entries"])
    local = tuple(_normalise(e) for e in load_local())
    return snapshot + local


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


def local_db_path() -> Path:
    """Where locally added primers live.

    `AMPLICONFLOW_PRIMER_DB` wins; otherwise the XDG data directory. This is a user
    file, not package data, so adding a primer never modifies the shipped snapshot.
    """
    override = os.environ.get(LOCAL_DB_ENV)
    if override:
        return Path(override).expanduser()
    base = os.environ.get("XDG_DATA_HOME")
    root = Path(base).expanduser() if base else Path.home() / ".local" / "share"
    return root / "ampliconflow" / LOCAL_DB_NAME


@functools.lru_cache(maxsize=1)
def load_local() -> tuple[dict[str, Any], ...]:
    """Entries added with `add_local_primer`, in file order. Empty when absent."""
    path = local_db_path()
    if not path.exists():
        return ()
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return ()
    entries = payload.get("entries") if isinstance(payload, dict) else payload
    if not isinstance(entries, list):
        return ()
    return tuple(entry for entry in entries if isinstance(entry, dict) and entry.get("name"))


def _check_sequence(sequence: str) -> str:
    text = (sequence or "").strip().upper().replace(" ", "")
    if len(text) < 12:
        raise ValueError("a primer must be at least 12 bases")
    bad = set(text) - IUPAC_BASES
    if bad:
        raise ValueError(f"not an IUPAC nucleotide sequence: {sorted(bad)}")
    return text


def add_local_primer(
    *,
    name: str,
    seq: str,
    direction: str | None = None,
    position: str | None = None,
    source: str | None = None,
    evidence: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Add one primer to the local database and return the entry written.

    The entry is a snapshot-shaped record with `legacy` carrying the provenance:
    where the sequence came from and what evidence produced it. Raises ValueError
    for a bad name, sequence or direction, and never writes a partial file: the
    payload is written to a temporary path and moved into place.
    """
    clean_name = (name or "").strip()
    if not clean_name:
        raise ValueError("a primer needs a name")
    clean_seq = _check_sequence(seq)
    if direction is not None:
        direction = direction.strip().lower()
        if direction not in ("forward", "reverse"):
            raise ValueError("direction must be 'forward', 'reverse' or None")
    if position is not None and not re.fullmatch(r"\d+\s*-\s*\d+", position.strip()):
        raise ValueError("position must look like '907-926'")

    existing = load_local()
    for entry in existing:
        if entry.get("name", "").upper() == clean_name.upper() and (entry.get("seq") or "").upper() == clean_seq:
            raise ValueError(f"{clean_name} is already in the local database with that sequence")

    entry: dict[str, Any] = {
        "name": clean_name,
        "seq": clean_seq,
        "dir": direction,
        "pos": position.strip() if position else None,
        "accession": None,
        "spec": "local",
        "len": len(clean_seq),
        "legacy": {
            "source": source or "user",
            "added_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "evidence": dict(evidence or {}),
        },
    }
    payload = {"source": "local additions", "count": len(existing) + 1, "entries": [*existing, entry]}
    path = local_db_path()
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=1) + "\n", encoding="utf-8")
    temporary.replace(path)

    load_local.cache_clear()
    primers.cache_clear()
    by_name.cache_clear()
    return entry


@functools.cache
def _compile(seq: str) -> re.Pattern[str]:
    expression = "".join(IUPAC_TO_REGEX.get(base.upper(), base) for base in seq)
    return re.compile(expression, re.IGNORECASE)
