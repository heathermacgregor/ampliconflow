"""Tests for local discovery (sources.local)."""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from ampliconflow.models import LibraryLayout
from ampliconflow.sources import local

FIXTURES = Path(__file__).parent / "fixtures"
MOCK = FIXTURES / "mock_DRR409460_r1_200.fastq.gz"


def build_tree(tmp_path: Path) -> Path:
    root = tmp_path / "PRJNA999999"
    root.mkdir()
    shutil.copy(MOCK, root / "SRR111_1.fastq.gz")
    shutil.copy(MOCK, root / "SRR111_2.fastq.gz")
    shutil.copy(MOCK, root / "SRR222.fastq.gz")
    (root / "README.txt").write_text("not reads")
    (root / "notes.log").write_text("also not reads")
    return root


def test_discovery_groups_mates_and_ignores_other_files(tmp_path: Path) -> None:
    bundle = local.discover(build_tree(tmp_path))

    accessions = sorted(bundle.files)
    assert accessions == ["SRR111", "SRR222"]
    assert len(bundle.files["SRR111"]) == 2
    assert len(bundle.files["SRR222"]) == 1
    runs = {run.accession: run for run in bundle.runs}
    assert runs["SRR111"].layout is LibraryLayout.PAIRED
    assert runs["SRR222"].layout is LibraryLayout.SINGLE
    assert sorted(sample.accession for sample in bundle.samples) == ["SRR111", "SRR222"]


def test_study_and_sample_accessions_come_from_names(tmp_path: Path) -> None:
    bundle = local.discover(build_tree(tmp_path))

    assert bundle.study.accession == "PRJNA999999"
    assert bundle.study.sample_count == 2
    assert local.likely_accession("PRJNA999999") is True
    assert local.likely_accession("my_lab_run") is False


def test_read_count_is_capped_and_flagged(tmp_path: Path) -> None:
    root = build_tree(tmp_path)
    full = local.discover(root)
    capped = local.discover(root, read_cap=50)

    assert full.runs[0].read_count == 200
    assert full.capped == frozenset()
    assert capped.runs[0].read_count == 50
    assert "SRR111" in capped.capped
    run_file = next(item for item in capped.run_files if item.accession == "SRR111")
    assert run_file.read_count_capped is True


def test_missing_directory_raises(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError):
        local.discover(tmp_path / "nope")


def test_source_protocol_methods(tmp_path: Path) -> None:
    source = local.LocalSource(build_tree(tmp_path))

    assert source.fetch_study().accession == "PRJNA999999"
    assert len(source.fetch_samples()) == 2
    assert len(source.fetch_runs()) == 2
    with pytest.raises(NotImplementedError):
        source.search(term="anything")


def test_a_corrupt_index_does_not_break_every_later_fetch(tmp_path):
    """Two passes writing the same index interleaved it; the store must recover, not fail."""
    from ampliconflow.sources.raw import RawStore

    store = RawStore(tmp_path)
    from ampliconflow.sources.raw import INDEX_SHARD_DIR

    store.put("X1", "study", {"a": 1}, "http://example/1")
    # Records are written to a per-accession shard, so the interleaving happens there.
    shard = tmp_path / INDEX_SHARD_DIR / "X1.json"
    good = shard.read_text()
    shard.write_text(good + good)  # what an interleaved pair of writes looks like

    assert store.index().get("X1")  # the first complete object is still read
    store.put("X2", "study", {"b": 2}, "http://example/2")
    assert store.index()["X2"][0]["level"] == "study"


def test_run_files_orders_mate_one_before_two(tmp_path):
    """A run with an unlabelled file plus a _1/_2 pair must not open two mate-1 files."""
    from ampliconflow.sources.local import RunFiles, _mate_sort_key
    from pathlib import Path

    names = ["ERR1.fastq.gz", "ERR1_1.fastq.gz", "ERR1_2.fastq.gz"]
    ordered = [p.name for p in sorted((tmp_path / n for n in names), key=_mate_sort_key)]
    assert ordered == ["ERR1_1.fastq.gz", "ERR1_2.fastq.gz", "ERR1.fastq.gz"]

    files = RunFiles(
        accession="ERR1",
        files=tuple(sorted((tmp_path / n for n in names), key=_mate_sort_key)),
        layout="PAIRED",
        read_count=None,
        read_count_capped=False,
    )
    assert files.files[0].name.endswith("_1.fastq.gz")
    assert files.files[1].name.endswith("_2.fastq.gz")
