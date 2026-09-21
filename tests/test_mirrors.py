"""Tests for the NCBI read fallback (offline; respx mocks httpx, a stub stands in for the tool)."""

from __future__ import annotations

import gzip
from pathlib import Path

import httpx
import pytest
import respx

from ampliconflow.download import download_study
from ampliconflow.mirrors import fetch_run_from_ncbi, odp_url, tool_available
from ampliconflow.models import Run

READS = b"@r1\nACGT\n+\nIIII\n"


def _stub_tool(tmp_path: Path, accession: str) -> Path:
    """A shell script that stands in for fasterq-dump: writes both mates into the -O dir."""
    tool = tmp_path / "fasterq-dump"
    tool.write_text(
        "#!/bin/sh\n"
        'out=""\n'
        'while [ $# -gt 0 ]; do\n'
        '  if [ "$1" = "-O" ]; then out="$2"; shift 2; else shift; fi\n'
        "done\n"
        f'printf "@r1\\nACGT\\n+\\nIIII\\n" > "$out/{accession}_1.fastq"\n'
        f'printf "@r2\\nACGT\\n+\\nIIII\\n" > "$out/{accession}_2.fastq"\n'
    )
    tool.chmod(0o755)
    return tool


def test_odp_url() -> None:
    assert odp_url("SRR1") == "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR1/SRR1"


def test_tool_available() -> None:
    assert tool_available("/no/such/fasterq-dump") is False


def test_fetch_reports_missing_tool(tmp_path: Path) -> None:
    record = fetch_run_from_ncbi("SRR1", tmp_path, fasterq_dump="/no/such/fasterq-dump")
    assert record["ok"] is False
    assert "not found" in record["error"]


@respx.mock
def test_fetch_writes_both_mates(tmp_path: Path) -> None:
    respx.route(host="sra-pub-run-odp.s3.amazonaws.com").mock(
        return_value=httpx.Response(200, content=b"SRADATA")
    )
    tool = _stub_tool(tmp_path, "SRR1")
    record = fetch_run_from_ncbi("SRR1", tmp_path / "reads", fasterq_dump=str(tool))
    assert record["ok"] is True
    first = tmp_path / "reads" / "SRR1_1.fastq.gz"
    second = tmp_path / "reads" / "SRR1_2.fastq.gz"
    assert first.is_file() and second.is_file()
    assert gzip.decompress(first.read_bytes()) == READS
    # no ENA checksum exists for an NCBI file: it is never claimed verified
    assert all(item["md5_ok"] is None for item in record["files"])
    assert all(item["source"] == "ncbi-sra" for item in record["files"])


@respx.mock
def test_fetch_reports_a_failed_tool(tmp_path: Path) -> None:
    respx.route(host="sra-pub-run-odp.s3.amazonaws.com").mock(
        return_value=httpx.Response(200, content=b"SRADATA")
    )
    tool = tmp_path / "fasterq-dump"
    tool.write_text("#!/bin/sh\necho boom >&2\nexit 2\n")
    tool.chmod(0o755)
    record = fetch_run_from_ncbi("SRR1", tmp_path / "reads", fasterq_dump=str(tool))
    assert record["ok"] is False
    assert "exit 2" in record["error"]


@respx.mock
def test_download_study_falls_back_to_ncbi(tmp_path: Path) -> None:
    respx.route(host="host").mock(return_value=httpx.Response(503))
    respx.route(host="sra-pub-run-odp.s3.amazonaws.com").mock(
        return_value=httpx.Response(200, content=b"SRADATA")
    )
    run = Run(
        accession="SRR1",
        sample_accession="SRS1",
        urls=["https://host/SRR1_1.fastq.gz", "https://host/SRR1_2.fastq.gz"],
        checksums=["0" * 32, "0" * 32],
    )
    dest = tmp_path / "reads"
    summary = download_study(
        [run], dest, jobs=2, retries=1, fasterq_dump=str(_stub_tool(tmp_path, "SRR1"))
    )
    assert summary["failed"] == 0
    assert summary["fallback_runs"] == 1
    assert summary["fallback_failed"] == 0
    assert (dest / "SRR1_1.fastq.gz").is_file()
    assert (dest / "SRR1_2.fastq.gz").is_file()


@respx.mock
def test_download_study_fallback_can_be_disabled(tmp_path: Path) -> None:
    respx.route(host="host").mock(return_value=httpx.Response(503))
    run = Run(
        accession="SRR1",
        sample_accession="SRS1",
        urls=["https://host/SRR1_1.fastq.gz"],
        checksums=["0" * 32],
    )
    summary = download_study([run], tmp_path / "reads", jobs=1, retries=1, fallback=False)
    assert summary["failed"] == 1
    assert summary["fallback_runs"] == 0
