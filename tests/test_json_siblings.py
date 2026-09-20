"""A file written in one form leaves no older copy in the other.

A manifest or an enrichment artifact that was plain while small and gzipped once it grew leaves both
names on disk; a reader asking for the plain name then reads the older file (2026-09-19: publish read
a stale enrichment artifact while the enrich rebuild had written a fresh gzipped one).
"""

from __future__ import annotations

import json
import os
import time

from ampliconflow.storage.formats import resolve_json, write_json, write_text


def test_a_large_write_removes_a_stale_plain_copy(tmp_path):
    path = tmp_path / "artifact.json"
    path.write_text("old")
    written = write_json(path, {"payload": "x" * 200}, pretty_under_bytes=50)
    assert written.name == "artifact.json.gz"
    assert written.exists()
    assert not path.exists()


def test_a_small_write_removes_a_stale_gzipped_copy(tmp_path):
    path = tmp_path / "artifact.json"
    write_json(path, {"payload": "x" * 200}, pretty_under_bytes=50)
    gzipped = path.with_suffix(".json.gz")
    assert gzipped.exists()
    written = write_json(path, {"a": 1}, pretty_under_bytes=10_000)
    assert written == path and path.exists()
    assert not gzipped.exists()


def test_resolve_reads_the_newer_of_two_copies(tmp_path):
    path = tmp_path / "artifact.json"
    gzipped = path.with_suffix(".json.gz")
    path.write_text(json.dumps({"age": "old"}))
    gzipped.write_text("placeholder")
    os.utime(gzipped, (time.time() + 5, time.time() + 5))
    assert resolve_json(path) == gzipped


def test_write_text_leaves_one_copy(tmp_path):
    path = tmp_path / "notes.txt"
    write_text(path, "small", keep_under_bytes=10_000)
    assert path.exists()
    written = write_text(path, "x" * 200, keep_under_bytes=10)
    assert written.name == "notes.txt.gz"
    assert not path.exists()
