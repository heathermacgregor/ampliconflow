"""Tests for the read downloader (offline; respx mocks httpx)."""

from __future__ import annotations

import hashlib
from pathlib import Path

import httpx
import pytest
import respx

from ampliconflow.download import download_file, download_study, local_name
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
