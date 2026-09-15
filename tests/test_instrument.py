"""Tests for instrument inference from FASTQ headers (qc.instrument)."""

from __future__ import annotations

import gzip
from pathlib import Path

from ampliconflow.qc import instrument

ILLUMINA = "@A00488:123:HGVJYDSXY:1:1101:1000:1000 1:N:0:ACGTACGT"
MISEQ = "@M00967:43:000000000-A5B7C:1:1101:15000:1500 1:N:0:1"
SRA_REWRITTEN = "@SRR13730750.1 1/1"
MGI = "@V300012345L1C001R0010000001/1"
ONT = (
    "@8f3d2c1b-4a5e-4f6a-9b8c-1d2e3f4a5b6c runid=abc123def456 read=42 ch=512 "
    "start_time=2026-01-01T00:00:00Z"
)
PACBIO = "@m64011_190830_220126/1/ccs"


def write_fastq(path: Path, headers: list[str], *, gzipped: bool = False) -> Path:
    payload = "".join(f"{header}\nACGTACGTACGT\n+\nIIIIIIIIIIII\n" for header in headers)
    if gzipped:
        with gzip.open(path, "wt") as handle:
            handle.write(payload)
    else:
        path.write_text(payload)
    return path


def test_illumina_coordinate_headers_name_the_instrument(tmp_path: Path) -> None:
    report = instrument.infer_instrument(write_fastq(tmp_path / "r.fastq", [ILLUMINA] * 10))

    assert report.platform == "illumina"
    assert report.instrument_id == "A00488"
    assert report.model_hint == "NovaSeq 6000"
    assert report.confidence == "high"
    assert "A00488" in report.summary


def test_miseq_prefix_hint(tmp_path: Path) -> None:
    report = instrument.infer_instrument(write_fastq(tmp_path / "m.fastq", [MISEQ] * 5))

    assert report.instrument_id == "M00967"
    assert report.model_hint == "MiSeq"


def test_sra_rewritten_headers_state_the_limit(tmp_path: Path) -> None:
    report = instrument.infer_instrument(write_fastq(tmp_path / "s.fastq", [SRA_REWRITTEN] * 5))

    assert report.platform is None
    assert report.instrument_id is None
    assert report.confidence == "none"
    assert report.summary == "unknown"
    assert any("rewritten by SRA/ENA" in line for line in report.evidence)


def test_other_platforms_are_recognised(tmp_path: Path) -> None:
    mgi = instrument.infer_instrument(write_fastq(tmp_path / "mgi.fastq", [MGI] * 5))
    ont = instrument.infer_instrument(
        write_fastq(tmp_path / "ont.fastq.gz", [ONT] * 5, gzipped=True)
    )
    pacbio = instrument.infer_instrument(write_fastq(tmp_path / "pb.fastq", [PACBIO] * 5))

    assert mgi.platform == "mgi"
    assert mgi.instrument_id == "V300012345"
    assert ont.platform == "oxford-nanopore"
    assert (
        ont.run_id == "abc123def456"
        or "abc123def456" in ont.evidence[0]
        or ont.confidence == "high"
    )
    assert pacbio.platform == "pacbio"
    assert pacbio.instrument_id == "m64011"


def test_mate_number_is_read_from_the_comment() -> None:
    assert instrument.classify_header(ILLUMINA).mate == 1
    assert instrument.classify_header("@A00488:1:X:1:1:1:1 2:N:0:ACGT").mate == 2


def test_unknown_headers_fall_back_safely(tmp_path: Path) -> None:
    report = instrument.infer_instrument(write_fastq(tmp_path / "u.fastq", ["@weird-header-1"] * 5))

    assert report.platform is None
    assert report.confidence == "none"
    assert report.styles == {"unknown": 5}


def test_chemistry_follows_the_declared_instrument_model():
    """The deterministic source, so one instrument cannot look like several chemistries."""
    from ampliconflow.qc.instrument import chemistry_family

    assert chemistry_family("Illumina NextSeq 500") == "two-channel"
    assert chemistry_family("Illumina MiSeq") == "four-channel"
    assert chemistry_family("PacBio Sequel IIe") == "long-read"
    assert chemistry_family(None) is None
