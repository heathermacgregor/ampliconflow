"""Disk cache for metadata API responses (docs/config-plan.md).

Adapted from the legacy `api/sequence/ena/ena_cache.py`: one gzipped JSON file per
request, keyed by the request URL, with a TTL and an atomic write (tmp + rename). Three
deliberate changes: the key is sha256 of the canonical request rather than the legacy MD5,
the TTL is in days (matching `Config.cache_ttl_days`), and the store lives under the state
root so there is one canonical copy.

A stale or corrupt entry is a miss, never an error: the caller re-fetches.
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import time
from pathlib import Path
from urllib.parse import urlencode

DEFAULT_TTL_DAYS = 7


def cache_key(url: str, params: dict | None = None) -> str:
    """sha256 of the request, so a URL and its parameters key one entry."""
    canonical = url
    if params:
        canonical = f"{url}?{urlencode(sorted(params.items()))}"
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


class MetadataCache:
    """A directory of gzipped JSON entries, each with a fetch time and a TTL."""

    def __init__(self, directory: str | Path, ttl_days: int = DEFAULT_TTL_DAYS, *, clock=time.time):
        self.directory = Path(directory)
        self.ttl_seconds = ttl_days * 86_400
        self._clock = clock

    def _path(self, key: str) -> Path:
        return self.directory / f"{key}.json.gz"

    def get(self, key: str) -> str | None:
        """The cached body when the entry exists and is fresh, else None."""
        path = self._path(key)
        if not path.is_file():
            return None
        try:
            with gzip.open(path, "rt", encoding="utf-8") as handle:
                entry = json.load(handle)
        except (OSError, ValueError):
            return None
        if self._clock() - float(entry.get("fetched_at", 0)) > self.ttl_seconds:
            return None
        return entry.get("body")

    def put(self, key: str, body: str, *, url: str | None = None) -> Path:
        """Store a body atomically (temp file then rename).

        An empty body is not stored: a blank entry would outlive the request and make every
        later read of that URL fail on the blank, so a miss is the better state.
        """
        self.directory.mkdir(parents=True, exist_ok=True)
        path = self._path(key)
        if not body:
            return path
        temp = path.with_name(path.name + ".tmp")
        with gzip.open(temp, "wt", encoding="utf-8") as handle:
            json.dump({"url": url, "fetched_at": self._clock(), "body": body}, handle)
        if not body:
            path.unlink(missing_ok=True)
            return path
        os.replace(temp, path)
        return path

    def clear(self) -> int:
        """Remove every entry; returns how many files were removed."""
        if not self.directory.is_dir():
            return 0
        removed = 0
        for path in self.directory.glob("*.json.gz"):
            path.unlink(missing_ok=True)
            removed += 1
        return removed

    def stats(self) -> dict:
        """Entry count and total bytes on disk."""
        if not self.directory.is_dir():
            return {"count": 0, "size_bytes": 0}
        paths = list(self.directory.glob("*.json.gz"))
        return {
            "count": len(paths),
            "size_bytes": sum(path.stat().st_size for path in paths),
            "ttl_days": self.ttl_seconds // 86_400,
        }
