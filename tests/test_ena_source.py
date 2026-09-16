"""Tests for the ENA source and the raw store (offline; respx mocks httpx)."""

from __future__ import annotations

from pathlib import Path

import httpx
import respx

from ampliconflow.sources.ena import ENASource, parse_experiment_xml, parse_sample_xml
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
    if path.endswith("/search"):
        return httpx.Response(200, json=[RUN_ROW])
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


@respx.mock
def test_study_rows_use_the_search_endpoint(tmp_path: Path) -> None:
    """Study-scoped rows come from /search: filereport needs `accession` and rejects samples."""
    route = respx.route(host="www.ebi.ac.uk").mock(return_value=httpx.Response(200, json=[RUN_ROW]))
    runs = ENASource(store=tmp_path / "raw").fetch_runs("PRJEB1")

    assert runs[0].accession == "ERR1"
    call = route.calls[0].request
    assert call.url.path.endswith("/search")
    assert call.url.params["query"] == "study_accession=PRJEB1"
    assert call.url.params["result"] == "read_run"
    assert "accession" not in call.url.params


@respx.mock
def test_experiment_level_uses_read_experiment(tmp_path: Path) -> None:
    """`experiment` is not a valid filereport result; the name is `read_experiment`."""
    route = respx.route(host="www.ebi.ac.uk").mock(
        return_value=httpx.Response(200, json=[{"experiment_accession": "ERX1"}])
    )
    record = ENASource(store=tmp_path / "raw").fetch_portal("experiment", "ERX1")

    assert route.calls[0].request.url.params["result"] == "read_experiment"
    assert record.payload[0]["experiment_accession"] == "ERX1"


SAMPLE_XML = """<?xml version="1.0" encoding="UTF-8"?>
<SAMPLE_SET>
  <SAMPLE accession="SAMEA1">
    <TITLE>A sample</TITLE>
    <SAMPLE_NAME><SCIENTIFIC_NAME>soil metagenome</SCIENTIFIC_NAME></SAMPLE_NAME>
    <SAMPLE_ATTRIBUTES>
      <SAMPLE_ATTRIBUTE><TAG>pH</TAG><VALUE>6.4</VALUE></SAMPLE_ATTRIBUTE>
      <SAMPLE_ATTRIBUTE><TAG>Soil type</TAG><VALUE>loam</VALUE></SAMPLE_ATTRIBUTE>
      <SAMPLE_ATTRIBUTE><TAG>collection date</TAG><VALUE>2019-06-01</VALUE></SAMPLE_ATTRIBUTE>
    </SAMPLE_ATTRIBUTES>
  </SAMPLE>
</SAMPLE_SET>"""


def test_parse_sample_xml_reads_custom_tags() -> None:
    records = parse_sample_xml(SAMPLE_XML)
    assert records[0]["accession"] == "SAMEA1"
    assert records[0]["title"] == "A sample"
    assert records[0]["scientific_name"] == "soil metagenome"
    assert records[0]["attributes"]["pH"] == "6.4"
    assert records[0]["attributes"]["Soil type"] == "loam"


@respx.mock
def test_fetch_sample_xml_keeps_raw_and_custom_attributes(tmp_path: Path) -> None:
    respx.route(host="www.ebi.ac.uk").mock(return_value=httpx.Response(200, text=SAMPLE_XML))
    store = RawStore(tmp_path / "raw")
    source = ENASource(store=store)

    sample = source.fetch_sample_xml("SAMEA1", study_accession="PRJEB1")

    assert sample.accession == "SAMEA1"
    assert sample.attributes["pH"] == "6.4"
    kept = store.get("SAMEA1", "sample")
    assert kept is not None and kept.payload.startswith("<?xml")


@respx.mock
def test_fetch_samples_xml_batches_into_one_request(tmp_path: Path) -> None:
    calls: list[str] = []
    one = SAMPLE_XML.split("<SAMPLE_SET>")[1].rsplit("</SAMPLE_SET>")[0]

    def handler_two(request: httpx.Request) -> httpx.Response:
        calls.append(request.url.path)
        body = (
            '<?xml version="1.0"?>\n<SAMPLE_SET>'
            + one
            + one.replace("SAMEA1", "SAMEA2")
            + "</SAMPLE_SET>"
        )
        return httpx.Response(200, text=body)

    respx.route(host="www.ebi.ac.uk").mock(side_effect=handler_two)
    source = ENASource(store=tmp_path / "raw")

    samples = source.fetch_samples_xml(["SAMEA1", "SAMEA2"], study_accession="PRJEB1", batch=100)

    assert {s.accession for s in samples} == {"SAMEA1", "SAMEA2"}
    assert len(calls) == 1  # one batched request, not two


def test_custom_tags_map_to_valid_columns() -> None:
    from ampliconflow import metadata

    mapped = metadata.map_archive_fields(
        {"pH": "6.4", "Soil type": "loam", "collection date": "2019-06-01"}
    )
    assert mapped["ph"] == "6.4"
    assert mapped["soil_type"] == "loam"
    assert mapped["collection_date"] == "2019-06-01"


EXPERIMENT_XML = """<?xml version="1.0"?>
<EXPERIMENT_SET>
  <EXPERIMENT accession="ERX1" alias="A">
    <TITLE>An experiment</TITLE>
    <STUDY_REF accession="PRJEB1"/>
    <DESIGN>
      <DESIGN_DESCRIPTION>16S V3-V4 library</DESIGN_DESCRIPTION>
      <SAMPLE_DESCRIPTOR accession="ERS1">
        <IDENTIFIERS><EXTERNAL_ID namespace="BioSample">SAMEA1</EXTERNAL_ID></IDENTIFIERS>
      </SAMPLE_DESCRIPTOR>
      <LIBRARY_DESCRIPTOR>
        <LIBRARY_NAME>lib1</LIBRARY_NAME>
        <LIBRARY_STRATEGY>AMPLICON</LIBRARY_STRATEGY>
        <LIBRARY_SOURCE>GENOMIC</LIBRARY_SOURCE>
        <LIBRARY_SELECTION>PCR</LIBRARY_SELECTION>
        <LIBRARY_LAYOUT><PAIRED/></LIBRARY_LAYOUT>
        <LIBRARY_CONSTRUCTION_PROTOCOL>PCR with 341F/806R</LIBRARY_CONSTRUCTION_PROTOCOL>
      </LIBRARY_DESCRIPTOR>
    </DESIGN>
    <PLATFORM><ILLUMINA><INSTRUMENT_MODEL>Illumina MiSeq</INSTRUMENT_MODEL></ILLUMINA></PLATFORM>
  </EXPERIMENT>
</EXPERIMENT_SET>"""


def test_parse_experiment_xml_reads_library_columns() -> None:
    record = parse_experiment_xml(EXPERIMENT_XML)[0]
    assert record["accession"] == "ERX1"
    assert record["biosample_accession"] == "SAMEA1"
    assert record["columns"]["library_strategy"] == "AMPLICON"
    assert record["columns"]["library_layout"] == "paired"
    assert record["columns"]["library_construction_protocol"] == "PCR with 341F/806R"
    assert record["columns"]["design_description"] == "16S V3-V4 library"
    assert record["columns"]["instrument_model"] == "Illumina MiSeq"


@respx.mock
def test_fetch_experiment_xml_keeps_raw(tmp_path: Path) -> None:
    respx.route(host="www.ebi.ac.uk").mock(return_value=httpx.Response(200, text=EXPERIMENT_XML))
    store = RawStore(tmp_path / "raw")
    source = ENASource(store=store)

    record = source.fetch_experiment_xml("ERX1")

    assert record["columns"]["library_name"] == "lib1"
    kept = store.get("ERX1", "experiment")
    assert kept is not None and kept.payload.startswith("<?xml")


@respx.mock
def test_run_by_accession_returns_a_single_run_with_urls(tmp_path: Path) -> None:
    respx.route(host="www.ebi.ac.uk").mock(side_effect=handler)
    source = ENASource(store=RawStore(tmp_path / "raw"))
    run = source.run_by_accession("ERR1")
    assert run is not None
    assert run.accession == "ERR1"
    assert run.layout.value == "paired"
    assert run.urls and run.urls[0].startswith("https://")


def test_the_ena_location_string_becomes_decimal_coordinates():
    from ampliconflow.sources.ena import location_to_lat_lon

    assert location_to_lat_lon("35.033 N 135.784 E") == (35.033, 135.784)
    assert location_to_lat_lon("33.9 S 151.2 W") == (-33.9, -151.2)
    assert location_to_lat_lon("Japan:Kyoto") == (None, None)
    assert location_to_lat_lon(None) == (None, None)


def test_the_raw_store_defaults_to_the_state_root(monkeypatch, tmp_path):
    """A study's raw payloads belong with the state, not in a shared /tmp that gets wiped."""
    home = tmp_path / "home"
    monkeypatch.setenv("HOME", str(home))

    from ampliconflow.sources.ena import ENASource
    from ampliconflow.sources.raw import default_root

    monkeypatch.delenv("AMPLICONFLOW_ROOT", raising=False)
    assert default_root() == home / ".local" / "share" / "ampliconflow" / "raw"

    monkeypatch.setenv("AMPLICONFLOW_ROOT", str(tmp_path / "state"))
    assert default_root() == tmp_path / "state" / "raw"
    assert ENASource()._raw_store().root == tmp_path / "state" / "raw"


def test_a_raw_store_payload_is_not_always_text(tmp_path):
    """A bytes payload (a supplement archive) must come back as bytes, not as JSON.

    Measured on Lawrencium: reading a cached supplementary zip back raised
    UnicodeDecodeError('utf-8' ... 0xb2 in position 11) inside RawStore.get, and the whole
    enrichment step failed with the reason only in stderr.
    """
    from ampliconflow.sources.raw import RawStore

    store = RawStore(tmp_path / "raw")
    store.put(
        "PRJTEST", "supplement_PMC1", b"PK\x03\x04\xb2\x00binary", "https://example.org/s.zip"
    )
    store.put("PRJTEST", "europepmc", {"resultList": {"result": []}}, "https://example.org/api")

    binary = store.get("PRJTEST", "supplement_PMC1")
    document = store.get("PRJTEST", "europepmc")

    assert binary is not None and binary.payload == b"PK\x03\x04\xb2\x00binary"
    assert document is not None and document.payload == {"resultList": {"result": []}}


def test_a_cached_binary_supplement_does_not_stop_the_enrichment(tmp_path):
    """The bytes are on disk, so a cache entry we cannot parse must not be fatal."""
    import httpx

    from ampliconflow.enrich import publications as pubs
    from ampliconflow.sources.raw import RawStore

    store = RawStore(tmp_path / "raw")
    store.put(
        "PRJTEST", "supplement_PMC1", b"PK\x03\x04\xb2\x00binary", "https://example.org/s.zip"
    )
    finder = pubs.PublicationFinder(client=httpx.Client(), raw=store)

    data = finder._get_bytes(
        "https://example.org/s.zip", accession="PRJTEST", level="supplement_PMC1"
    )

    assert data == b"PK\x03\x04\xb2\x00binary"
