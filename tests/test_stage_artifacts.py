"""A manifest may not claim the table stage when it wrote no table.

Lawrencium, 2026-09-19: 13 studies carried every stage in the manifest, `table` included, with an
empty table/ directory. The manifest read as finished, publish found nothing to publish, and the
study was re-run on every resubmission.
"""

from __future__ import annotations

from ampliconflow.pipeline import _table_stage_wrote_a_table


def test_an_empty_table_directory_is_not_evidence(tmp_path):
    (tmp_path / "table").mkdir()
    assert not _table_stage_wrote_a_table(tmp_path)
    (tmp_path / "table" / "counts.parquet").write_bytes(b"x")
    assert _table_stage_wrote_a_table(tmp_path)


def test_a_non_parquet_file_is_not_a_table(tmp_path):
    (tmp_path / "table").mkdir()
    (tmp_path / "table" / "notes.txt").write_text("nothing")
    assert not _table_stage_wrote_a_table(tmp_path)


def test_a_table_under_a_method_group_counts(tmp_path):
    group = tmp_path / "groups" / "16s-v4"
    (group / "table").mkdir(parents=True)
    assert not _table_stage_wrote_a_table(tmp_path)
    (group / "table" / "counts.parquet").write_bytes(b"x")
    assert _table_stage_wrote_a_table(tmp_path)
