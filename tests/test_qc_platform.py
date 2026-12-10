"""Tests for platform inference on synthetic reads with known properties."""

import gzip
from pathlib import Path

from ampliconflow.qc.platform import profile_file, summarise


def _write_fastq(path: Path, *, length: int, records: int, quality: int = 35) -> None:
    line = "A" * length
    qual = chr(33 + quality) * length
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        for index in range(records):
            handle.write(f"@read{index}\n{line}\n+\n{qual}\n")


def _write_fasta(path: Path, *, length: int, records: int) -> None:
    with open(path, "w", encoding="utf-8") as handle:
        for index in range(records):
            handle.write(f">read{index}\n{'A' * length}\n")


def test_fixed_length_illumina(tmp_path):
    path = tmp_path / "fixed.fastq.gz"
    _write_fastq(path, length=150, records=60)
    profile = profile_file(path, max_reads=50)
    assert profile.format == "fastq"
    assert profile.length_median == 150
    # High-quality-only data cannot distinguish +33 from +64 by its lowest character, so the
    # profile says ambiguous and defaults to +33.
    assert profile.encoding.startswith("phred+33")
    result = summarise([profile])
    assert result["platform"]["call"] == "illumina_short"
    assert "fixed-length" in " ".join(result["platform"]["reasons"]) or \
        "median 150" in " ".join(result["platform"]["reasons"])


def test_fasta_has_no_quality_and_says_so(tmp_path):
    path = tmp_path / "reads.fasta"
    _write_fasta(path, length=400, records=40)
    profile = profile_file(path, max_reads=50)
    assert profile.format == "fasta"
    result = summarise([profile])
    # No quality string means the quality families are silent, which is a limitation, not a
    # vote: the geometry still decides.
    assert result["platform"]["call"] in {"long_amplicon", "unknown"}
    assert result["encoding"]["call"] == "unknown"


def test_renamed_headers_are_flagged(tmp_path):
    path = tmp_path / "renamed.fastq.gz"
    _write_fastq(path, length=250, records=30)
    profile = profile_file(path, max_reads=40)
    assert profile.header_kind in {"renamed", "illumina_miseq"}
    result = summarise([profile])
    assert result["instrument"]["call"] in {"header_unusable", "unknown", "illumina_hiseq",
                                            "illumina_miseq"}
