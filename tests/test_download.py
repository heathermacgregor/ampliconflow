"""Tests for the read downloader (offline; respx mocks httpx)."""

from __future__ import annotations

import hashlib
from pathlib import Path

import httpx
import pytest
import respx

from ampliconflow.download import (
    DEFAULT_MAX_READS_PER_RUN,
    download_file,
    download_study,
    local_name,
    select_runs,
)
from ampliconflow.errors import SourceError
from ampliconflow.models import Run

BODY = b"@r1\nACGT\n+\nIIII\n"
MD5 = hashlib.md5(BODY).hexdigest()


def test_local_name() -> None:
    assert local_name("https://host/vol1/x/ERR1_2.fastq.gz") == "ERR1_2.fastq.gz"


@respx.mock
def test_download_verifies_md5_and_writes(tmp_path: Path) -> None:
    respx.route(host="host").mock(return_value=httpx.Response(200, content=BODY))
    record = download_file("https://host/ERR1_1.fastq.gz", tmp_path / "ERR1_1.fastq.gz", md5=MD5)
    assert record["skipped"] is False and record["md5_ok"] is True
    assert (tmp_path / "ERR1_1.fastq.gz").read_bytes() == BODY


@respx.mock
def test_download_skips_a_file_already_present(tmp_path: Path) -> None:
    route = respx.route(host="host").mock(return_value=httpx.Response(200, content=BODY))
    dest = tmp_path / "ERR1_1.fastq.gz"
    dest.write_bytes(BODY)
    record = download_file("https://host/ERR1_1.fastq.gz", dest, md5=MD5)
    assert record["skipped"] is True
    assert route.call_count == 0


@respx.mock
def test_download_rejects_a_bad_checksum(tmp_path: Path) -> None:
    respx.route(host="host").mock(return_value=httpx.Response(200, content=BODY))
    with pytest.raises(SourceError, match="download failed"):
        download_file(
            "https://host/ERR1_1.fastq.gz", tmp_path / "ERR1_1.fastq.gz", md5="0" * 32, retries=1
        )
    assert not (tmp_path / "ERR1_1.fastq.gz").exists()  # partial cleaned up


@respx.mock
def test_download_retries_a_transient_failure(tmp_path: Path) -> None:
    route = respx.route(host="host").mock(
        side_effect=[httpx.Response(503), httpx.Response(200, content=BODY)]
    )
    record = download_file(
        "https://host/ERR1_1.fastq.gz", tmp_path / "ERR1_1.fastq.gz", md5=MD5, sleep=lambda _: None
    )
    assert record["bytes"] == len(BODY)
    assert route.call_count == 2


@respx.mock
def test_download_study_reports_the_summary(tmp_path: Path) -> None:
    respx.route(host="host").mock(return_value=httpx.Response(200, content=BODY))
    run = Run(
        accession="ERR1",
        sample_accession="ERS1",
        urls=["https://host/ERR1_1.fastq.gz", "https://host/ERR1_2.fastq.gz"],
        checksums=[MD5, MD5],
    )
    summary = download_study([run], tmp_path / "reads", jobs=2)
    assert summary["files"] == 2
    assert summary["failed"] == 0
    assert summary["bytes"] == 2 * len(BODY)
    assert (tmp_path / "reads" / "ERR1_1.fastq.gz").is_file()
    assert (tmp_path / "reads" / "ERR1_2.fastq.gz").is_file()


def test_select_runs_drops_non_amplicon_and_oversized() -> None:
    """The pre-download filter: a declared non-amplicon strategy or an oversized run goes."""
    runs = [
        Run(accession="A", sample_accession="S1", library_strategy="AMPLICON", read_count=1_000),
        Run(accession="B", sample_accession="S2", library_strategy="WGS", read_count=1_000),
        Run(
            accession="C",
            sample_accession="S3",
            library_strategy="AMPLICON",
            read_count=DEFAULT_MAX_READS_PER_RUN + 1,
        ),
        Run(accession="D", sample_accession="S4"),  # no strategy, no count: kept on both axes
        Run(accession="E", sample_accession="S5", library_strategy="RNA-Seq"),
    ]
    keep, dropped = select_runs(runs)
    assert [run.accession for run in keep] == ["A", "D"]
    assert [accession for accession, _ in dropped] == ["B", "C", "E"]
    assert "WGS" in dict(dropped)["B"]
    assert "cap" in dict(dropped)["C"]


def test_select_runs_can_be_disabled() -> None:
    runs = [Run(accession="B", sample_accession="S", library_strategy="WGS", read_count=10**9)]
    keep, dropped = select_runs(runs, strategies=(), max_reads_per_run=0)
    assert [run.accession for run in keep] == ["B"]
    assert dropped == []
