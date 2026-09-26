"""The raw store's index: one shard per accession, and no global lock on the write path.

Measured 2026-09-25: `index.json` had reached 138 MB (125,618 accessions) and `_write_index`
read, edited and rewrote the whole file on every fetched record under one exclusive flock,
on NFS. Six array tasks per node queued behind that lock, the wait was unbounded, and tasks
sat in flock() for 20+ minutes producing no output and no run directory. These tests pin the
fix: per-accession shards, atomic replace, the legacy index still readable, and concurrent
writers finishing without a lock.
"""

from __future__ import annotations

import json
import multiprocessing as mp
from pathlib import Path

from ampliconflow.sources.raw import INDEX_SHARD_DIR, RawStore


def test_put_get_roundtrip(tmp_path: Path) -> None:
    store = RawStore(tmp_path)
    store.put("PRJEB1", "study", {"a": 1}, "http://example/1")
    store.put("PRJEB1", "sample", {"b": 2}, "http://example/2")
    assert store.get("PRJEB1", "study").payload == {"a": 1}
    assert store.get("PRJEB1", "sample").payload == {"b": 2}
    assert store.get("PRJEB1", "run") is None
    assert (tmp_path / INDEX_SHARD_DIR / "PRJEB1.json").is_file()


def test_reput_replaces_the_level(tmp_path: Path) -> None:
    store = RawStore(tmp_path)
    store.put("PRJEB1", "study", {"a": 1}, "http://example/1")
    store.put("PRJEB1", "study", {"a": 9}, "http://example/2")
    assert store.get("PRJEB1", "study").payload == {"a": 9}
    assert len(store.entries_for("PRJEB1")) == 1


def test_legacy_index_json_is_still_read(tmp_path: Path) -> None:
    payload = tmp_path / "PRJOLD" / "study.json"
    payload.parent.mkdir(parents=True)
    payload.write_text(json.dumps({"old": True}))
    (tmp_path / "index.json").write_text(
        json.dumps(
            {
                "PRJOLD": [
                    {
                        "accession": "PRJOLD",
                        "level": "study",
                        "url": "u",
                        "fetched_at": "t",
                        "sha256": "s",
                        "path": str(payload),
                    }
                ]
            }
        )
    )
    record = RawStore(tmp_path).get("PRJOLD", "study")
    assert record is not None and record.payload == {"old": True}


def _writer(root: str, index: int) -> None:
    store = RawStore(root)
    for item in range(10):
        store.put(f"ACC{index}_{item}", "study", {"i": index, "j": item}, "http://example")


def test_concurrent_writers_do_not_block(tmp_path: Path) -> None:
    procs = [mp.Process(target=_writer, args=(str(tmp_path), i)) for i in range(4)]
    [p.start() for p in procs]
    [p.join(60) for p in procs]
    assert all(p.exitcode == 0 for p in procs)
    store = RawStore(tmp_path)
    assert all(store.get(f"ACC{i}_{j}", "study") is not None for i in range(4) for j in range(10))
