"""Tests for the samplesheet reads input (the friendly local-reads entry point)."""

from __future__ import annotations

from pathlib import Path

import pytest

from ampliconflow.errors import SourceError
from ampliconflow.sources.local import discover, read_samplesheet


def _touch(directory: Path, *names: str) -> None:
    for name in names:
        (directory / name).write_bytes(b"")


def test_reads_a_tsv_with_mates(tmp_path: Path) -> None:
    _touch(tmp_path, "a_R1.fastq.gz", "a_R2.fastq.gz")
    sheet = tmp_path / "s.tsv"
    sheet.write_text("sample\tr1\tr2\nA\ta_R1.fastq.gz\ta_R2.fastq.gz\n")
    run = read_samplesheet(sheet).run_files[0]
    assert run.accession == "A"
    assert run.layout.value == "paired"
    assert len(run.files) == 2


def test_reads_a_csv_with_aliased_headers(tmp_path: Path) -> None:
    _touch(tmp_path, "x.fastq.gz")
    sheet = tmp_path / "s.csv"
    sheet.write_text("sample_id,read1\nS1,x.fastq.gz\n")
    assert read_samplesheet(sheet).run_files[0].accession == "S1"


def test_missing_column_is_named(tmp_path: Path) -> None:
    sheet = tmp_path / "s.tsv"
    sheet.write_text("foo\tbar\n1\t2\n")
    with pytest.raises(SourceError, match="missing column"):
        read_samplesheet(sheet)


def test_missing_file_names_the_line(tmp_path: Path) -> None:
    sheet = tmp_path / "s.tsv"
    sheet.write_text("sample\tr1\nA\tgone.fastq.gz\n")
    with pytest.raises(SourceError, match="line 2"):
        read_samplesheet(sheet)


def test_discover_routes_a_samplesheet_file(tmp_path: Path) -> None:
    _touch(tmp_path, "a.fastq.gz")
    sheet = tmp_path / "s.tsv"
    sheet.write_text("sample\tr1\tstudy\nA\ta.fastq.gz\tPRJZ\n")
    assert discover(sheet).study.accession == "PRJZ"
