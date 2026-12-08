"""Tests for the analysis stage: gates, written files and the summary contract."""

import json

from ampliconflow.analysis_stage import write_analysis


def _table(n=40, features=30, seed_offset=0):
    counts = {}
    for i in range(n):
        group = "A" if i < n // 2 else "B"
        counts[f"s{i}"] = {f"f{j}": (20 if (j % 2 == 0) == (group == "A") else 3) + seed_offset
                           for j in range(features)}
    metadata = {f"s{i}": {"group": "A" if i < n // 2 else "B"} for i in range(n)}
    return counts, metadata


def test_writes_analysis_and_summary(tmp_path):
    counts, metadata = _table()
    summary = write_analysis(tmp_path, counts, metadata, permutations=19, seed=1)
    assert summary["status"] == "ok", summary.get("reason")
    assert "group" in summary["factors"]
    assert (tmp_path / "analysis" / "summary.json").is_file()
    assert (tmp_path / "analysis" / "provenance.jsonl").is_file()
    written = {item["analysis"] for item in summary["analyses"]}
    assert "alpha_diversity" in written
    assert "permanova" in written
    stored = json.loads((tmp_path / "analysis" / "summary.json").read_text())
    assert stored["status"] == "ok"
    assert stored["provenance"]["steps"] == len(summary["analyses"])


def test_small_table_is_skipped_with_a_reason(tmp_path):
    counts = {"s0": {"f0": 1}, "s1": {"f0": 2}}
    summary = write_analysis(tmp_path, counts, {"s0": {}, "s1": {}}, permutations=9)
    # Two samples is enough to run the stage but not enough for any test to mean anything:
    # the stage reports ok with every analysis marked not_run and a reason.
    assert summary["status"] == "ok"
    assert all(item["status"] == "not_run" for item in summary["analyses"])
    # The summary must exist even when nothing was computed.
    assert (tmp_path / "analysis" / "summary.json").is_file()


def test_republish_clears_stale_files(tmp_path):
    counts, metadata = _table()
    (tmp_path / "analysis").mkdir()
    (tmp_path / "analysis" / "stale-9.json").write_text("{}")
    write_analysis(tmp_path, counts, metadata, permutations=9, seed=1)
    assert not (tmp_path / "analysis" / "stale-9.json").exists()
