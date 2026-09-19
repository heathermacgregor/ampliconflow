"""Tests for the release ledger: the accounting that counts the disk, not the logs."""

import importlib.util
import sys
from pathlib import Path

import pytest

TOOL = Path(__file__).resolve().parents[1] / "tools" / "release_status.py"
spec = importlib.util.spec_from_file_location("release_status", TOOL)
release_status = importlib.util.module_from_spec(spec)
sys.modules["release_status"] = release_status
spec.loader.exec_module(release_status)


def make_release(root: Path, name: str, quarantined: bool = False, stamp: str = "") -> Path:
    base = root / f"_stale-{stamp}" / name if quarantined else root / name
    base.mkdir(parents=True)
    (base / "summary.json").write_text("{}")
    (base / "tables").mkdir()
    return base


def test_accession_strips_only_a_date_suffix():
    assert release_status.accession("PRJEB12113-20260917") == "PRJEB12113"
    assert release_status.accession("PRJDB37670-20260916") == "PRJDB37670"
    assert release_status.accession("PRJEB12113") == "PRJEB12113"
    assert release_status.accession("PRJNA597083-20260918") == "PRJNA597083"


def test_scan_counts_live_and_quarantined_by_accession(tmp_path):
    make_release(tmp_path, "PRJEB1-20260918")
    make_release(tmp_path, "PRJEB2-20260916")
    make_release(tmp_path, "PRJEB2-20260915", quarantined=True, stamp="20260915-212207")
    ledger = release_status.scan_releases(tmp_path)
    assert sorted(ledger.live) == ["PRJEB1", "PRJEB2"]
    assert sorted(ledger.stale) == ["PRJEB2"]
    assert ledger.stranded == []


def test_a_study_only_in_quarantine_is_stranded_and_its_newest_copy_is_kept(tmp_path):
    make_release(tmp_path, "PRJEB9-20260915", quarantined=True, stamp="20260915-212207")
    make_release(tmp_path, "PRJEB9-20260916", quarantined=True, stamp="20260917-133642")
    make_release(tmp_path, "PRJEB1-20260918")
    make_release(tmp_path, "PRJEB1-20260916", quarantined=True, stamp="20260916-114342")
    ledger = release_status.scan_releases(tmp_path)

    assert ledger.stranded == ["PRJEB9"]
    keepers = ledger.keepers
    assert [r.name for r in keepers] == ["PRJEB9-20260916"]  # the newest, not the 0915 copy

    prunable = {r.name for r in ledger.prunable}
    assert prunable == {"PRJEB9-20260915", "PRJEB1-20260916"}  # older duplicate, superseded copy
    assert "PRJEB9-20260916" not in prunable


def test_restore_moves_the_keeper_to_the_live_root(tmp_path):
    stale = make_release(tmp_path, "PRJEB9-20260916", quarantined=True, stamp="20260917-133642")
    ledger = release_status.scan_releases(tmp_path)
    moved = release_status.restore(ledger)
    assert moved == 1
    assert not stale.exists()
    assert (tmp_path / "PRJEB9-20260916" / "summary.json").is_file()


def test_prune_removes_superseded_and_older_copies_only(tmp_path):
    make_release(tmp_path, "PRJEB1-20260918")
    stale = make_release(tmp_path, "PRJEB1-20260916", quarantined=True, stamp="20260916-114342")
    make_release(tmp_path, "PRJEB9-20260915", quarantined=True, stamp="20260915-212207")
    keep = make_release(tmp_path, "PRJEB9-20260916", quarantined=True, stamp="20260917-133642")

    removed = release_status.prune(release_status.scan_releases(tmp_path))

    assert removed == 2
    assert not stale.exists()
    assert keep.is_dir()  # a keeper survives the same pass
    assert (tmp_path / "PRJEB1-20260918" / "summary.json").is_file()


def test_study_lists_read_one_accession_per_task(tmp_path):
    batch = tmp_path / "batch"
    batch.mkdir()
    (batch / "studies-small.txt").write_text("PRJEB1\n# a comment\nPRJEB2  # trailing\n")
    (batch / "studies-large.txt").write_text("PRJNA3\n")
    lists = release_status.study_lists(batch)
    assert lists["ampflow-batch-small"] == ["PRJEB1", "PRJEB2"]
    assert lists["ampflow-batch-large"] == ["PRJNA3"]
    assert release_status.study_lists(batch, batch / "studies-large.txt")[
        next(iter(release_status.STUDY_LISTS))
    ] == ["PRJNA3"]


def test_failures_are_sorted_by_what_happened_not_by_exit_code(tmp_path):
    logs = tmp_path / "logs"
    logs.mkdir()
    (logs / "26099706_0.out").write_text("run done\ngate failed for at least one run\n")
    (logs / "26099706_1.out").write_text("Traceback (most recent call last):\nboom\n")
    (logs / "26099706_2.out").write_text("publish -> /releases/PRJEB3-20260918\ndone\n")
    (logs / "26099706_3.out").write_text("publish -> /releases/PRJEB9-20260918\ndone\n")
    rows = [("ampflow-batch-small", f"26099706_{i}", "FAILED") for i in range(4)]
    rows.append(("ampflow-batch-small", "26099706_4", "COMPLETED"))
    lists = {"ampflow-batch-small": ["PRJEB1", "PRJEB2", "PRJEB3", "PRJEB9", "PRJEB5"]}
    live = {"PRJEB3": object()}
    result = release_status.classify_failures(rows, lists, live, logs)

    assert result["failed_jobs"] == 4
    assert result["gate_refused"] == 1
    assert result["real_failure"] == 1
    assert result["published_live"] == 1  # exit code 1 but the release is on disk
    assert result["published_missing"] == 1  # published, but no live release now
    assert result["failed_studies"] == ["PRJEB1", "PRJEB2", "PRJEB3", "PRJEB9"]
    # a gate refusal is a decision, not a retry; the rest with no live release are the queue
    assert result["failed_without_release"] == ["PRJEB2", "PRJEB9"]


def test_missing_roots_report_zero_rather_than_raising(tmp_path):
    ledger = release_status.scan_releases(tmp_path / "nope")
    assert ledger.live == {} and ledger.stale == {}


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-q"]))
