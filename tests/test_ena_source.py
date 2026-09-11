"""Tests for the ENA source and the raw store (offline; respx mocks httpx)."""

from __future__ import annotations

from pathlib import Path

import httpx
import respx

from ampliconflow.sources.ena import ENASource
from ampliconflow.sources.raw import RawStore

RUN_ROW = {
    "study_accession": "PRJEB1",
    "secondary_study_accession": "PRJEB1",
    "sample_accession": "SAMEA1",
    "secondary_sample_accession": "ERS1",
    "experiment_accession": "ERX1",
    "run_accession": "ERR1",
    "submission_accession": "ERA1",
    "library_strategy": "AMPLICON",
    "library_layout": "PAIRED",
    "instrument_platform": "ILLUMINA",
    "read_count": "1000",
    "fastq_ftp": "ftp.example/ERR1_1.fastq.gz;ftp.example/ERR1_2.fastq.gz",
    "study_title": "A study",
    "sample_title": "A sample",
}


def handler(request: httpx.Request) -> httpx.Response:
    path = request.url.path
    params = dict(request.url.params)
    if path.endswith("/filereport"):
        if params.get("result") == "read_run":
            return httpx.Response(200, json=[RUN_ROW])
        return httpx.Response(
            200, json=[{"accession": params.get("accession"), "result": params.get("result")}]
        )
    return httpx.Response(200, text=f"<ROOT><ID>{path.rsplit('/', 1)[-1]}</ID></ROOT>")


@respx.mock
def test_fetch_bundle_keeps_every_level_raw(tmp_path: Path) -> None:
    respx.route(host="www.ebi.ac.uk").mock(side_effect=handler)
    store = RawStore(tmp_path / "raw")
    source = ENASource(store=store)

    bundle = source.fetch_bundle("ERR1")

    assert set(bundle) == {"run", "study", "sample", "experiment", "submission", "project"}
    for record in bundle.values():
        assert record.url.startswith("https://")
        assert record.sha256
        assert record.path and Path(record.path).exists()
    # The raw payloads survive, unparsed.
    assert bundle["run"].payload[0]["run_accession"] == "ERR1"
    assert bundle["submission"].payload.startswith("<ROOT>")
    # Every record is listed in the index, keyed by its own accession.
    index = store.index()
    assert "ERR1" in index
    assert "ERA1" in index


@respx.mock
def test_raw_store_round_trips(tmp_path: Path) -> None:
    store = RawStore(tmp_path / "raw")
    record = store.put("ERR1", "run", [{"run_accession": "ERR1"}], "https://example/ERR1")

    again = store.get("ERR1", "run")
    assert again is not None
    assert again.sha256 == record.sha256
    assert again.payload == [{"run_accession": "ERR1"}]


@respx.mock
def test_fetch_runs_parses_thin_models(tmp_path: Path) -> None:
    respx.route(host="www.ebi.ac.uk").mock(side_effect=handler)
    source = ENASource(store=tmp_path / "raw")

    runs = source.fetch_runs("PRJEB1")

    assert runs[0].accession == "ERR1"
    assert runs[0].layout.value == "paired"
    assert runs[0].read_count == 1000
    assert runs[0].urls[0] == "https://ftp.example/ERR1_1.fastq.gz"
