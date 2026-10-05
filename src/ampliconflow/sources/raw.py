"""Raw metadata records, kept before parsing.

Rue's requirement (2026-09-10): fetch every level raw first (study, project, sample,
experiment, run, submission), keep each record with its accession, URL, fetch date and
payload hash, and parse only afterwards. The raw submission, sample and experiment fields
(aliases, sample names, titles, descriptions) are usually what maps a run to the paper's
sample table, and a parse-first design discards them.

A record is written under `<root>/<accession>/<level>.json` (or `.xml` for a text payload)
and listed in its accession's shard, `<root>/index.d/<accession>.json`. Nothing is parsed here: the store is the recoverable
original that the metadata layer parses from.
"""

from __future__ import annotations

import fcntl
import hashlib
import json
import os
import time
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, replace
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

INDEX_NAME = "index.json"
INDEX_SHARD_DIR = "index.d"
# A wedged writer must fail loudly in minutes, not sit in flock() for a whole job wall clock.
LOCK_WAIT_SECONDS = 300


def _sha256(payload: Any) -> str:
    if isinstance(payload, bytes):
        return hashlib.sha256(payload).hexdigest()
    blob = payload if isinstance(payload, str) else json.dumps(payload, sort_keys=True, default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


@dataclass(frozen=True)
class RawRecord:
    """One raw record: an accession, a level, where it came from, and the payload."""

    accession: str
    level: str
    url: str
    fetched_at: str
    sha256: str
    payload: Any
    path: str | None = None

    def to_index(self) -> dict[str, Any]:
        return {
            "accession": self.accession,
            "level": self.level,
            "url": self.url,
            "fetched_at": self.fetched_at,
            "sha256": self.sha256,
            "path": self.path,
        }


def default_root() -> Path:
    """Where raw records live when a caller does not say: the state root, not /tmp.

    A shared temp directory is the wrong home for a study's raw payloads: it is wiped on a
    reboot, it is not visible to another host, and two passes over it interleave their writes
    into the same index. Measured 2026-09-15: the ENA source defaulted to /tmp while the rest
    of the pipeline wrote under the state root, and two concurrent passes corrupted the /tmp
    index (`JSONDecodeError: Extra data`).
    """
    root = os.environ.get("AMPLICONFLOW_ROOT") or Path.home() / ".local" / "share" / "ampliconflow"
    return Path(root) / "raw"


class RawStore:
    """Keeps the raw payload for every fetched record, hashed and dated."""

    def __init__(self, root: str | Path):
        self.root = Path(root)
        self.root.mkdir(parents=True, exist_ok=True)

    def _index_path(self) -> Path:
        return self.root / INDEX_NAME

    def index(self) -> dict[str, list[dict[str, Any]]]:
        """Every accession's index entries: the legacy single-file index, then the shards.

        The shards are the current write path (`_write_index`), so they win on a shared key;
        the legacy `index.json` is still read so records written before the sharding resolve.
        """
        result: dict[str, list[dict[str, Any]]] = {}
        path = self._index_path()
        if path.exists():
            text = path.read_text()
            try:
                value = json.loads(text)
            except json.JSONDecodeError:
                # A write that interleaved with another process, or a truncated one. The first
                # complete object is still the index we had; failing every later fetch over a
                # cache index is worse than losing the entries that came after it.
                try:
                    value, _ = json.JSONDecoder().raw_decode(text)
                except json.JSONDecodeError:
                    value = {}
            if isinstance(value, dict):
                result.update(value)
        shard_dir = self.root / INDEX_SHARD_DIR
        if shard_dir.is_dir():
            for shard in shard_dir.glob("*.json"):
                try:
                    text = shard.read_text()
                except OSError:
                    continue
                try:
                    value = json.loads(text)
                except json.JSONDecodeError:
                    # Same recovery as the legacy file: an interleaved or truncated write still
                    # yields its first complete object, so one bad shard cannot hide an accession.
                    try:
                        value, _ = json.JSONDecoder().raw_decode(text)
                    except json.JSONDecodeError:
                        continue
                if isinstance(value, list):
                    result[shard.stem] = value
        return result

    @contextmanager
    def _lock(self) -> Iterator[None]:
        """One writer at a time.

        Two passes over the same store (a release sweep and a relink, say) both read-modify-
        write the index, and an unlocked pair interleaves into a file no reader can parse.
        Measured: exactly that happened on 2026-09-15 and broke every fetch afterwards.
        """
        path = self.root / ".index.lock"
        deadline = time.monotonic() + LOCK_WAIT_SECONDS
        # "a", not "w": a waiter has no reason to truncate the lock file, and on NFS, where
        # flock is emulated, rewriting it can disturb the lock another process holds.
        with open(path, "a") as handle:
            while True:
                try:
                    fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
                    break
                except OSError:
                    if time.monotonic() >= deadline:
                        raise RuntimeError(
                            f"index lock {path} still held after {LOCK_WAIT_SECONDS}s: "
                            "another ampliconflow writer is wedged"
                        ) from None
                    time.sleep(0.5)
            try:
                yield
            finally:
                fcntl.flock(handle, fcntl.LOCK_UN)

    def _shard_path(self, accession: str) -> Path:
        return self.root / INDEX_SHARD_DIR / f"{accession}.json"

    def _write_index(self, record: RawRecord) -> None:
        """Add this record to its accession's shard: O(1), and no global lock.

        The single index.json was read, edited and rewritten in full for every fetched record,
        138 MB at 125,618 accessions, behind one exclusive flock on NFS. With six array tasks
        per node, every fetch queued on that lock and the wait was unbounded, so tasks sat in
        flock() with no output until their wall clock ran out (measured 2026-09-25: six tasks,
        20+ minutes silent, no run directory created). One small shard per accession removes the
        contention. The legacy index.json is still read through `index()`, so old records resolve.
        """
        shard = self._shard_path(record.accession)
        shard.parent.mkdir(parents=True, exist_ok=True)
        try:
            value = json.loads(shard.read_text()) if shard.exists() else []
            entries = value if isinstance(value, list) else []
        except json.JSONDecodeError:
            entries = []
        entries = [entry for entry in entries if entry.get("level") != record.level]
        entries.append(record.to_index())
        temporary = shard.with_name(f".{shard.name}.{os.getpid()}.tmp")
        temporary.write_text(json.dumps(entries, indent=2, sort_keys=True))
        os.replace(temporary, shard)

    def entries_for(self, accession: str) -> list[dict[str, Any]]:
        """The index entries for one accession: its shard when present, else the legacy index."""
        shard = self._shard_path(accession)
        if shard.exists():
            try:
                value = json.loads(shard.read_text())
                if isinstance(value, list):
                    return value
            except json.JSONDecodeError:
                pass
        return self.index().get(accession, [])

    def put(
        self,
        accession: str,
        level: str,
        payload: Any,
        url: str,
        *,
        fetched_at: str | None = None,
    ) -> RawRecord:
        record = RawRecord(
            accession=accession,
            level=level,
            url=url,
            fetched_at=fetched_at or _now(),
            sha256=_sha256(payload),
            payload=payload,
        )
        destination = self.root / accession / f"{level}.json"
        destination.parent.mkdir(parents=True, exist_ok=True)
        if isinstance(payload, bytes):
            destination = destination.with_suffix(".zip")
            destination.write_bytes(payload)
        elif isinstance(payload, str):
            destination = destination.with_suffix(".xml")
            destination.write_text(payload)
        else:
            destination.write_text(json.dumps(payload, indent=2, sort_keys=True, default=str))
        record = replace(record, path=str(destination))
        self._write_index(record)
        return record

    def get(self, accession: str, level: str) -> RawRecord | None:
        for entry in self.entries_for(accession):
            if entry["level"] != level:
                continue
            path = Path(entry["path"])
            # A payload is not always text: `put` stores bytes with a `.zip` suffix (a
            # supplementary archive, for example), and reading one of those back as JSON raised
            # UnicodeDecodeError and took the whole enrichment step down with it (measured on
            # PRJEB102573: "enrich failed (continuing)" with no reason in the log).
            if path.suffix == ".json":
                payload: Any = json.loads(path.read_text())
            elif path.suffix in (".xml", ".txt"):
                payload = path.read_text()
            else:
                payload = path.read_bytes()
            return RawRecord(
                accession=entry["accession"],
                level=entry["level"],
                url=entry["url"],
                fetched_at=entry["fetched_at"],
                sha256=entry["sha256"],
                payload=payload,
                path=entry["path"],
            )
        return None
