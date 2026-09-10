"""Tests for chemistry fingerprints (qc.fingerprint)."""

from __future__ import annotations

from pathlib import Path

from ampliconflow.qc import fingerprint


def write_fastq(path: Path, records: list[tuple[str, str]]) -> Path:
    payload = "".join(
        f"@r{index}\n{sequence}\n+\n{quality}\n"
        for index, (sequence, quality) in enumerate(records, start=1)
    )
    path.write_text(payload)
    return path


def test_poly_g_tails_flag_two_channel_chemistry(tmp_path: Path) -> None:
    sequence = "ACGT" * 30 + "AAAAAGGGG"
    records = [(sequence, "I" * len(sequence))] * 10
    report = fingerprint.fingerprint(write_fastq(tmp_path / "polyg.fastq", records))

    assert report.poly_g_rate == 1.0
    assert report.chemistry is not None
    assert "two-channel" in report.chemistry
    assert report.confidence == "medium"


def test_long_reads_flag_long_read_chemistry(tmp_path: Path) -> None:
    sequence = "ACGT" * 400  # 1600 bp
    report = fingerprint.fingerprint(
        write_fastq(tmp_path / "long.fastq", [(sequence, "I" * len(sequence))] * 5)
    )

    assert report.median_length == 1600
    assert report.chemistry is not None
    assert "long-read" in report.chemistry


def test_fixed_length_kit_hint(tmp_path: Path) -> None:
    sequence = "ACGTAC" * 42  # 252 bp, no poly-G
    report = fingerprint.fingerprint(
        write_fastq(tmp_path / "fixed.fastq", [(sequence, "I" * len(sequence))] * 20)
    )

    assert report.common_lengths[0] == (252, 20)
    assert report.poly_g_rate == 0.0
    assert report.chemistry is not None
    assert "fixed-length kit" in report.chemistry
    assert report.confidence == "low"


def test_quality_profile_records_the_three_prime_drop(tmp_path: Path) -> None:
    sequence = "ACGT" * 25  # 100 bp
    quality = "I" * 10 + "!" * 90  # Q40 then Q0
    report = fingerprint.fingerprint(
        write_fastq(tmp_path / "qual.fastq", [(sequence, quality)] * 5)
    )

    assert report.mean_q_start == 40.0
    assert report.mean_q_end == 0.0
    assert report.quality_drop == 40.0
    assert report.distinct_quality_values == 2


def test_empty_file_is_safe(tmp_path: Path) -> None:
    report = fingerprint.fingerprint(write_fastq(tmp_path / "empty.fastq", []))

    assert report.reads_examined == 0
    assert report.chemistry is None
    assert report.confidence == "none"
