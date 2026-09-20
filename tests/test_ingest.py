"""Tests for the ENA ingest path (offline; respx mocks httpx)."""

from __future__ import annotations

import json
from pathlib import Path

import httpx
import respx
from click.testing import CliRunner

from ampliconflow.cli import main
from ampliconflow.ingest import ingest_study
from ampliconflow.sources.ena import ENASource

STUDY_ROW = {
    "study_accession": "PRJEB1",
    "study_title": "A study",
    "instrument_platform": "ILLUMINA",
}
RUN_ROWS = [
    {
        "run_accession": "ERR1",
        "study_accession": "PRJEB1",
        "sample_accession": "SAMEA1",
        "experiment_accession": "ERX1",
        "submission_accession": "ERA1",
        "library_strategy": "AMPLICON",
        "instrument_platform": "ILLUMINA",
        "read_count": "10",
    },
    {
        "run_accession": "ERR2",
        "study_accession": "PRJEB1",
        "sample_accession": "SAMEA2",
        "experiment_accession": "ERX2",
        "submission_accession": "ERA1",
        "library_strategy": "AMPLICON",
        "instrument_platform": "ILLUMINA",
        "read_count": "20",
    },
]
SAMPLE_ROWS = [
    {"sample_accession": "SAMEA1", "host": "soil", "collection_date": "2019-06-01", "depth": "5"},
    {"sample_accession": "SAMEA2", "host": "soil", "collection_date": "2019-06-02", "depth": "10"},
]
# The ENA `sample` report carries no title or alias unless they are asked for, so the mock
# answers the same way: the labeled rows come back only when the request names the fields.
SAMPLE_LABELED_ROWS = [
    {**row, "sample_title": f"Sample {row['sample_accession']}", "sample_alias": f"R_{index}"}
    for index, row in enumerate(SAMPLE_ROWS, start=1)
]


def handler(request: httpx.Request) -> httpx.Response:
    params = dict(request.url.params)
    if request.url.path.endswith(("/search", "/filereport")):
        result = params.get("result")
        query = params.get("query", "")
        if result == "study":
            return httpx.Response(200, json=[STUDY_ROW])
        if result == "read_run":
            if query.startswith("study_accession="):
                return httpx.Response(200, json=RUN_ROWS)
            row = next((r for r in RUN_ROWS if r["run_accession"] == params.get("accession")), None)
            return httpx.Response(200, json=[row] if row else [])
        if result == "sample":
            if query.startswith("study_accession="):
                fields = params.get("fields", "")
                rows = SAMPLE_LABELED_ROWS if "sample_title" in fields else SAMPLE_ROWS
                return httpx.Response(200, json=rows)
            return httpx.Response(200, json=[{"sample_accession": params.get("accession")}])
        return httpx.Response(200, json=[{"accession": params.get("accession"), "result": result}])
    return httpx.Response(200, text="<ROOT/>")


@respx.mock
def test_ingest_study_writes_run_and_sample_tables(tmp_path: Path) -> None:
    respx.route(host="www.ebi.ac.uk").mock(side_effect=handler)
    source = ENASource(store=tmp_path / "raw")

    summary = ingest_study(source, "PRJEB1", tmp_path / "out", max_runs=1)

    assert summary["runs"] == 2
    assert summary["samples"] == 2
    assert summary["bundles"] == 1

    runs = json.loads(Path(summary["runs_path"]).read_text())
    assert runs["ERR1"]["library_strategy"] == "AMPLICON"
    assert runs["ERR1"]["read_count"] == "10"

    samples = json.loads(Path(summary["samples_path"]).read_text())
    assert samples["SAMEA1"]["host"] == "soil"
    assert samples["SAMEA1"]["depth_m"] == "5"  # depth -> depth_m
    assert samples["SAMEA1"]["collection_date"] == "2019-06-01"


@respx.mock
def test_ingest_keeps_the_submitter_sample_id(tmp_path: Path) -> None:
    """The sample table carries ``sample_title``/``sample_alias``, the label a paper links on.

    The sample report's default fields omit both, so an ingest that asks for no fields
    erases the labels a metadata refresh restored, once per pipeline run.
    """
    respx.route(host="www.ebi.ac.uk").mock(side_effect=handler)
    source = ENASource(store=tmp_path / "raw")

    summary = ingest_study(source, "PRJEB1", tmp_path / "out", max_runs=1)

    samples = json.loads(Path(summary["samples_path"]).read_text())
    assert samples["SAMEA1"]["sample_title"] == "Sample SAMEA1"
    assert samples["SAMEA1"]["sample_alias"] == "R_1"
    assert samples["SAMEA2"]["sample_alias"] == "R_2"


@respx.mock
def test_cli_run_source_ena_ingests_a_study(tmp_path: Path) -> None:
    respx.route(host="www.ebi.ac.uk").mock(side_effect=handler)
    runner = CliRunner()

    result = runner.invoke(
        main,
        [
            "--root",
            str(tmp_path),
            "run",
            "PRJEB1",
            "--source",
            "ena",
            "--out",
            str(tmp_path / "out"),
            "--max-runs",
            "1",
        ],
    )

    assert result.exit_code == 0, result.output
    assert "2 run(s)" in result.output
    assert "2 sample(s)" in result.output
    assert (tmp_path / "out" / "metadata" / "PRJEB1.samples.json").exists()


SAMPLE_XML = """<?xml version="1.0"?>
<SAMPLE_SET>
  <SAMPLE accession="SAMEA1"><SAMPLE_ATTRIBUTES>
    <SAMPLE_ATTRIBUTE><TAG>pH</TAG><VALUE>6.4</VALUE></SAMPLE_ATTRIBUTE>
    <SAMPLE_ATTRIBUTE><TAG>Soil type</TAG><VALUE>loam</VALUE></SAMPLE_ATTRIBUTE>
  </SAMPLE_ATTRIBUTES></SAMPLE>
  <SAMPLE accession="SAMEA2"><SAMPLE_ATTRIBUTES>
    <SAMPLE_ATTRIBUTE><TAG>pH</TAG><VALUE>7.1</VALUE></SAMPLE_ATTRIBUTE>
  </SAMPLE_ATTRIBUTES></SAMPLE>
</SAMPLE_SET>"""


EXPERIMENT_XML = """<?xml version="1.0"?>
<EXPERIMENT_SET>
  <EXPERIMENT accession="ERX1"><DESIGN><LIBRARY_DESCRIPTOR>
    <LIBRARY_CONSTRUCTION_PROTOCOL>PCR with 341F/806R</LIBRARY_CONSTRUCTION_PROTOCOL>
    <LIBRARY_LAYOUT><SINGLE/></LIBRARY_LAYOUT>
  </LIBRARY_DESCRIPTOR></DESIGN></EXPERIMENT>
  <EXPERIMENT accession="ERX2"><DESIGN><LIBRARY_DESCRIPTOR>
    <LIBRARY_CONSTRUCTION_PROTOCOL>PCR with 515F/926R</LIBRARY_CONSTRUCTION_PROTOCOL>
    <LIBRARY_LAYOUT><PAIRED/></LIBRARY_LAYOUT>
  </LIBRARY_DESCRIPTOR></DESIGN></EXPERIMENT>
</EXPERIMENT_SET>"""


def xml_handler(request: httpx.Request) -> httpx.Response:
    if "/xml/" in request.url.path:
        if "ERX" in request.url.path:
            return httpx.Response(200, text=EXPERIMENT_XML)
        return httpx.Response(200, text=SAMPLE_XML)
    return handler(request)


@respx.mock
def test_ingest_adds_sample_custom_columns(tmp_path: Path) -> None:
    respx.route(host="www.ebi.ac.uk").mock(side_effect=xml_handler)
    source = ENASource(store=tmp_path / "raw")

    summary = ingest_study(source, "PRJEB1", tmp_path / "out", max_runs=1)

    samples = json.loads(Path(summary["samples_path"]).read_text())
    # custom columns come from the sample XML
    assert samples["SAMEA1"]["ph"] == "6.4"
    assert samples["SAMEA1"]["soil_type"] == "loam"
    assert samples["SAMEA2"]["ph"] == "7.1"
    # the portal value is kept where both carry a column
    assert samples["SAMEA1"]["host"] == "soil"


@respx.mock
def test_ingest_adds_experiment_library_columns(tmp_path: Path) -> None:
    respx.route(host="www.ebi.ac.uk").mock(side_effect=xml_handler)
    source = ENASource(store=tmp_path / "raw")

    summary = ingest_study(source, "PRJEB1", tmp_path / "out", max_runs=1)

    runs = json.loads(Path(summary["runs_path"]).read_text())
    assert runs["ERR1"]["library_construction_protocol"] == "PCR with 341F/806R"
    assert runs["ERR2"]["library_construction_protocol"] == "PCR with 515F/926R"
    # the portal value wins where both carry the column
    assert runs["ERR1"]["library_strategy"] == "AMPLICON"
