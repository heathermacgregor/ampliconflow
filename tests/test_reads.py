"""Tests for read-level metrics (qc.reads)."""

from __future__ import annotations

from pathlib import Path

import pytest

from ampliconflow.qc import reads


def write_fastq(path: Path, records: list[tuple[str, str]]) -> Path:
    payload = "".join(
        f"@r{index}\n{sequence}\n+\n{quality}\n"
        for index, (sequence, quality) in enumerate(records, start=1)
    )
    path.write_text(payload)
    return path


def test_length_and_quality_summary(tmp_path: Path) -> None:
    # 40 bp at Q40 ('I' = 40 + 33) and 80 bp at Q0 ('!' = 0 + 33).
    records = [("ACGT" * 10, "I" * 40), ("ACGT" * 20, "!" * 80)]
    stats = reads.read_stats(write_fastq(tmp_path / "mixed.fastq", records))

    assert stats.reads_examined == 2
    assert stats.length_min == 40
    assert stats.length_max == 80
    assert stats.length_mean == 60
    assert stats.length_median == 60
    assert stats.length_p10 == pytest.approx(44.0)
    assert stats.length_p90 == pytest.approx(76.0)
    assert stats.gc_rate == pytest.approx(0.5)
    assert stats.n_rate == 0.0
    assert stats.mean_quality == pytest.approx(40 * 40 / 120)
    assert stats.q30_rate == pytest.approx(40 / 120)


def test_ambiguous_bases_and_range_check(tmp_path: Path) -> None:
    records = [("ANNN", "IIII"), ("GGCC", "IIII")]
    stats = reads.read_stats(write_fastq(tmp_path / "ns.fastq", records))

    assert stats.n_rate == pytest.approx(3 / 8)
    assert stats.length_in_range(4, 4) is True
    assert stats.length_in_range(200, 300) is False


def test_empty_file_is_safe(tmp_path: Path) -> None:
    stats = reads.read_stats(write_fastq(tmp_path / "empty.fastq", []))

    assert stats.reads_examined == 0
    assert stats.length_mean == 0.0
    assert stats.mean_quality is None
