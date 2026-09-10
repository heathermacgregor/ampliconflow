"""Tests for the storage-format policy helpers."""

import gzip
import json

from ampliconflow.storage import formats


def test_small_json_stays_plain(tmp_path):
    target = tmp_path / "small.json"
    written = formats.write_json(target, {"entry": 1})
    assert written == target
    assert written.exists()
    assert json.loads(written.read_text())["entry"] == 1
    assert formats.read_json(written) == {"entry": 1}


def test_large_json_is_gzipped(tmp_path):
    target = tmp_path / "big.json"
    payload = {"blob": "x" * 2_000_000}
    written = formats.write_json(target, payload)
    assert written.name == "big.json.gz"
    assert written.exists()
    assert not target.exists()
    with gzip.open(written, "rt") as handle:  # actually compressed on disk
        assert json.load(handle)["blob"].startswith("xxx")
    assert formats.read_json(written)["blob"] == payload["blob"]


def test_text_policy_round_trip(tmp_path):
    small = formats.write_text(tmp_path / "a.txt", "hello")
    assert small.suffix == ".txt"
    assert formats.read_text(small) == "hello"

    big = formats.write_text(tmp_path / "b.txt", "y" * 1_500_000)
    assert big.name == "b.txt.gz"
    assert formats.read_text(big).startswith("yyy")


def test_footprint_groups_by_suffix(tmp_path):
    formats.write_json(tmp_path / "one.json", {"a": 1})
    (tmp_path / "sub").mkdir()
    (tmp_path / "sub" / "two.tsv").write_text("a\tb\n")
    totals = formats.footprint(tmp_path)
    assert set(totals) == {".json", ".tsv"}
    assert totals[".tsv"] == 4
    assert totals[".json"] > 0
