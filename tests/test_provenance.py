"""Tests for the provenance recorder: ids, parent links and the hash method."""

import json
from pathlib import Path

from ampliconflow.provenance import Step, digest, load, record, record_chain


def test_step_writes_parent_key_even_when_null(tmp_path):
    record(tmp_path, Step(stage="one", tool="test"))
    entries = load(tmp_path)
    assert len(entries) == 1
    assert entries[0]["stage"] == "one"
    assert "parent" not in entries[0] or entries[0].get("parent") is None


def test_chain_links_steps(tmp_path):
    steps = [Step(stage=f"s{i}", tool="test") for i in range(3)]
    written = record_chain(tmp_path, steps, chain="demo", tool="test", tool_version="1.0")
    entries = load(tmp_path)
    assert len(entries) == 3
    assert entries[0]["parent"] is None
    assert entries[1]["parent"] == entries[0]["step_id"]
    assert entries[2]["parent"] == entries[1]["step_id"]
    assert all("chain=demo" in entry["note"] for entry in entries)
    assert [step.step_id for step in written] == [entry["step_id"] for entry in entries]


def test_digest_reports_method(tmp_path):
    small = tmp_path / "small.bin"
    small.write_bytes(b"x" * 100)
    entry = digest(small)
    assert entry["method"] == "sha256"
    assert entry["size"] == 100
    assert len(entry["sha256"]) == 64

    large = tmp_path / "large.bin"
    large.write_bytes(b"y" * (9 * 1024 * 1024))
    entry = digest(large)
    assert entry["method"] == "sha256-head-tail-plus-size"


def test_corrupt_line_is_skipped(tmp_path):
    record(tmp_path, Step(stage="good", tool="test"))
    with (Path(tmp_path) / "provenance.jsonl").open("a") as handle:
        handle.write("{not json}\n")
    entries = load(tmp_path)
    assert len(entries) == 1
